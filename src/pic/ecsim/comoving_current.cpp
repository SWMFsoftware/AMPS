#include "comoving_current.h"
#include "../pic.h"
#include "gc_center_halo.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <unordered_map>
#include <vector>

#include "solenoidal_current.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent {
// Use the same time staggering as the native full-orbit deposit. Marker p
// contributes at X_p^(n+1/2) with laboratory velocity v_p^n. With W_gp the
// trilinear corner shape, Q_p the represented charge and V_g the uniform
// dual volume, write (G a)_p=sum_g W_gp a_g, (D z)_g=sum_p Q_p W_gp z_p/V_g.
// The midpoint Lorentz equation is
//   vbar_p = v_p^n + q_s dt/(2 m_s) [(G E_theta)_p + vbar_p cross B_p^n/c].
// Its local inverse is alpha_p (implemented at the shift deposit below).
// Thus Jhat_lab=D[alpha v^n] and M E=D[alpha (q_s dt/(2 m_s)) G E].
// The source correction is frozen before the linear solve. GMRES changes E
// and applies M; it never refits the bulk flow to a trial electric field.
namespace {
Mode mode=_PIC_ECSIM_COMOVING_CURRENT_==_PIC_MODE_ON_ ? Mode::LocalSmoothed : Mode::Laboratory;
bool started=false;
long double lastWork=0, accumulatedWork=0;
unsigned long long solveNumber=0;
unsigned long long haloBuilds=0;

[[noreturn]] void Fail(const char* reason) {
  exit(__LINE__,__FILE__,reason);
  std::abort();
}

bool NormalizedDrift() {
  return mode==Mode::SupportNormalized || mode==Mode::Advective || mode==Mode::Solenoidal;
}

bool UsesSupportMask() {return NormalizedDrift() || mode==Mode::ZeroFilled;}

#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
using Center=Mesh::cDataCenterNode;
using Vector=std::array<double,3>;
constexpr int nx=_BLOCK_CELLS_X_, ny=_BLOCK_CELLS_Y_, nz=_BLOCK_CELLS_Z_;
// Native CIC enumerates 00,10,11,01 on each z plane. The consistent
// mass stencil uses a different ordering: [0,-1,+1] on every axis.
constexpr int cx[]={0,1,1,0,0,1,1,0}, cy[]={0,0,1,1,0,0,1,1}, cz[]={0,0,0,0,1,1,1,1};
constexpr int massShift[]={0,-1,1};

struct Site {
  // One physical index has multiple roles across the sequential passes.
  // work holds mass/momentum, the two stride-two relay samples, Jshift,
  // then the signed final current difference for RecordWork. field holds
  // smoothed velocity and later current; its fourth slot retains the final
  // mask throughout all three-component current exchanges. delta holds
  // E_m on the original branch or the unsmoothed peculiar current on the
  // advective branch. The staggered AMPS field buffers keep their native roles.
  std::array<double,8> work{}; // partial moments or two first-neighbour records
  std::array<double,4> field{}; // first three slots reused for peculiar/current source
  Vector magnetic{},delta{};
};

// A uniform periodic lattice has one lower corner for every physical cell.
// Use its integer cell index also for the field at that lower corner. This
// bijection allows the production centre ownership/halo map to communicate
// the scratch vectors without moving the actual AMPS staggered E or B data.
// Storage scales with locally owned blocks and one layer of replicas.
struct Brick {
  Block* block;
  Vector curlScale; // h_min/h_d for the uniform periodic block geometry
  double volume; // solver volume, cm^3 in SI, code volume in NORM
  std::vector<Site*> index;
  Site*& at(int i,int j,int k) {
    return index[(i+1)+(nx+2)*((j+1)+(ny+2)*(k+1))];
  }
  double* electric(int i,int j,int k) const {
    auto* c=block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    if (!c) Fail("ECSIM comoving current: missing corner on physical mesh");
    return reinterpret_cast<double*>(c->GetAssociatedDataBufferPointer()+
        CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
  }
};

struct MeshPlan {
  CenterMagnetizationHalo halo;
  // Prepare exchanges velocity, occupancy and current in sequence on this
  // mesh. Reuse the packing memory across those blocking MPI calls. The
  // workspace dies with this plan when any rank invalidates the topology;
  // the replacement plan sizes it from the new owner and replica counts.
  CenterMagnetizationHalo::Workspace halo_workspace;
  std::unordered_map<Center*,Site> sites;
  std::unordered_map<const char*,Site*> corners;
  std::vector<Brick> bricks;
  decltype(Mesh::mesh) tree=Mesh::mesh;
  decltype(Mesh::mesh->nMeshModificationCounter) version=Mesh::mesh->nMeshModificationCounter;

  explicit MeshPlan(bool sparse):halo(MPI_GLOBAL_COMMUNICATOR,sparse,true),
      halo_workspace(halo.MakeWorkspace()) {
    for (auto* block:halo.PhysicalBlocks()) {
      const int count[]={nx,ny,nz};
      double volume=1;
      for (int d=0;d<3;++d) volume*=(block->xmax[d]-block->xmin[d])*length_conv/count[d];
      if (!(volume>0) || !std::isfinite(volume)) Fail("ECSIM comoving current: invalid cell volume");
      Vector spacing;
      for (int d=0;d<3;++d) spacing[d]=(block->xmax[d]-block->xmin[d])/count[d];
      const double shortest=*std::min_element(spacing.begin(),spacing.end());
      for (double& value:spacing) value=shortest/value;
      bricks.push_back({block,spacing,volume,std::vector<Site*>((nx+2)*(ny+2)*(nz+2))});
      auto& b=bricks.back();
      for (int k=-1;k<=nz;++k) for (int j=-1;j<=ny;++j) for (int i=-1;i<=nx;++i) {
        auto* center=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (!center) Fail("ECSIM comoving current: incomplete centre halo");
        b.at(i,j,k)=&sites[center];
        if (i>=0 && j>=0 && k>=0) {
          // Different ghost-centre objects may represent the same physical
          // corner. The forward exchange gives each the same final current.
          corners.emplace(reinterpret_cast<char*>(b.electric(i,j,k)),b.at(i,j,k));
        }
      }
    }
  }

  template<class F> void owners(F f) {
    for (auto& b:bricks) for (int k=0;k<nz;++k) for (int j=0;j<ny;++j)
      for (int i=0;i<nx;++i) f(b,i,j,k,*b.at(i,j,k));
  }
  template<class F> void particles(F f) {
    // Visit each owned marker once. The represented number is the block's
    // species weight times the individual correction. Use the same W_gp
    // for gathering U and scattering Q_p alpha_p U as the native Jhat/M
    // deposit uses for the midpoint response. Ghost contributions return
    // to their owner before either normalization or smoothing.
    owners([&](Brick& b,int i,int j,int k,Site&) {
      Site* corners8[8];
      for (int c=0;c<8;++c) corners8[c]=b.at(i+cx[c],j+cy[c],k+cz[c]);
      for (long id=b.block->block->FirstCellParticleTable[i+nx*(j+ny*k)];id!=-1;) {
        auto* data=ParticleBuffer::GetParticleDataPointer(id);
        id=ParticleBuffer::GetNext(data);
        const int s=ParticleBuffer::GetI(data);
        const auto unit=Units::ParticleChargeMass(s);
        if (unit.qGaussian==0) continue; // the plasma background excludes neutral particles
        const double weight=b.block->block->GetLocalParticleWeight(s)*ParticleBuffer::GetIndividualStatWeightCorrection(data);
        if (!(weight>0 && unit.mGaussian>0) || !std::isfinite(weight) ||
            !std::isfinite(unit.mGaussian) || !std::isfinite(unit.qGaussian))
          Fail("ECSIM comoving current: invalid represented charge or mass");
        Vector x;
        ParticleBuffer::GetX(x.data(),data);
        InterpolationRoutines::CornerBased::cStencil stencil(false);
        double w[8];
        InterpolationRoutines::CornerBased::InitStencil(x.data(),b.block,stencil,w);
        f(b,data,x,unit,weight,corners8,w);
      }
    });
  }

  void exchangeWork(int n,bool sum=false) {
    halo.ExchangeValues(n,sum,halo_workspace,[&](Center* c) {return sites.at(c).work.data();});
  }
  void forward(Vector Site::*member) {
    halo.ExchangeValues(3,false,halo_workspace,[&](Center* c) {return (sites.at(c).*member).data();});
  }
  void forwardField(int components) {
    halo.ExchangeValues(components,false,halo_workspace,[&](Center* c) {return sites.at(c).field.data();});
  }

  // For each axis S_s a_i = (a_{i-s}+2a_i+a_{i+s})/4. Each axis
  // consumes an immutable previous pass, including the other ranks' values.
  // For s=2 relay both first neighbours through a one-cell halo. Applying
  // S_1 twice would have a different Fourier symbol from S_2.
  // The axial Fourier multiplier is (1+cos(s*k*h))/2. Multiplying the
  // three axial operators gives the separable 3-D filter. Each preserves a
  // constant exactly in real arithmetic, including across an MPI boundary
  // when the halo carries the completed previous pass.
  void smooth(int stride,int components) {
    for (int axis=0;axis<3;++axis) {
      const int x=axis==0,y=axis==1,z=axis==2;
      owners([&](Brick& b,int i,int j,int k,Site& s) {
        const auto& lo=b.at(i-x,j-y,k-z)->field;
        const auto& hi=b.at(i+x,j+y,k+z)->field;
        for (int d=0;d<components;++d) {
          if (stride==1) s.work[d]=0.5*s.field[d]+0.25*(lo[d]+hi[d]);
          else {s.work[d]=lo[d]; s.work[d+components]=hi[d];}
        }
      });
      if (stride==2) exchangeWork(2*components);
      owners([&](Brick& b,int i,int j,int k,Site& s) {
        for (int d=0;d<components;++d) s.field[d]=stride==1 ? s.work[d] :
          0.5*s.field[d]+0.25*(b.at(i-x,j-y,k-z)->work[d]+b.at(i+x,j+y,k+z)->work[d+components]);
      });
      forwardField(components);
    }
  }

  void prepare(BulkObserver observer) {
    // Deposit mass and lab momentum with the same CIC and particle weights
    // as the field solver. Form U=P/rho AFTER parallel summation, then smooth
    // U (not P and rho separately). v and B below are in Gaussian solver
    // units throughout, so the motional E is -U cross B / c in both unit modes.
    for (auto& entry:sites) entry.second.work.fill(0);
    particles([](Brick&,auto* data,const Vector&,const auto& unit,double weight,Site** c,const double* w) {
      Vector v;
      ParticleBuffer::GetV(v.data(),data);
      for (int a=0;a<8;++a) {
        const double m=w[a]*weight*unit.mGaussian;
        c[a]->work[0]+=m;
        for (int d=0;d<3;++d) c[a]->work[d+1]+=m*(length_conv*v[d]);
      }
    });
    // The additive reduction and owner publication need exactly rho_m and
    // the three components of momentum. The two stride-relay scratch slots
    // have no contribution at this stage. Keep the same sender and sum order.
    exchangeWork(4,true);
    const bool sparse=UsesSupportMask();
    // The velocity is mass-weighted across charged species. chi describes
    // occupancy, not charge sign: a locally neutral plasma can carry mass
    // and a common drift. Dividing by net charge here would be singular in
    // precisely the co-drifting control. In zero-fill mode the missing
    // velocity is part of the convolution; support normalization removes
    // that attenuation once, wherever its denominator is positive.
    owners([&](Brick&,int,int,int,Site& s) {
      const double mass=s.work[0];
      if ((!sparse && !(mass>0)) || !std::isfinite(mass) || mass<0)
        Fail("ECSIM comoving current requires positive finite represented plasma mass at every corner");
      s.field[3]=mass>0 ? 1 : 0;
      for (int d=0;d<3;++d) {
        if (!std::isfinite(s.work[d+1])) Fail("ECSIM comoving current: nonfinite plasma momentum");
        s.field[d]=mass>0 ? s.work[d+1]/mass : 0;
      }
    });
    // Evolve numerator F(chi*u) and support F(chi) with identical kernels,
    // including at rank seams. Dividing between stride passes would change
    // the convolution. Divide both owners and their just-published replicas
    // once so the CIC gather at a particle sees the same prepared velocity.
    const int components=sparse ? 4 : 3;
    forwardField(components);
    for (int stride:{1,2,1,2,1}) smooth(stride,components);
    if (NormalizedDrift())
      for (auto& entry:sites) {
        auto& f=entry.second.field;
        if (f[3]>0) for (int d=0;d<3;++d) f[d]/=f[3];
      }
    if (observer) owners([&](Brick& b,int i,int j,int k,Site& s) {
      observer(reinterpret_cast<const char*>(b.electric(i,j,k)),s.field.data(),s.field[3]);
    });

    for (auto& entry:sites) entry.second.work.fill(0);
    particles([](Brick& b,auto*,Vector x,const auto& unit,double weight,Site** c,const double* w) {
      Vector u{},t{};
      for (int a=0;a<8;++a) for (int d=0;d<3;++d) u[d]+=w[a]*c[a]->field[d];
      InterpolationRoutines::CellCentered::cStencil stencil(false);
      InterpolationRoutines::CellCentered::Linear::InitStencil(x.data(),b.block,stencil);
      for (int a=0;a<stencil.Length;++a) {
        const auto* B=reinterpret_cast<const double*>(stencil.cell[a]->GetAssociatedDataBufferPointer()+
            CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
        for (int d=0;d<3;++d) t[d]+=stencil.Weight[a]*B[d];
      }
      // Same rotation as the production full-orbit deposit:
      // t=q*dt*B_p/(2mc), alpha u=(u+u cross t+t*(u dot t))/(1+t dot t).
      // B_p is trilinear from centres at X_p^(n+1/2). Replacing this term
      // by rho_q U would lose the particle-specific rotation and CIC gathers.
      double ut=0,den=1;
      for (int d=0;d<3;++d) {
        t[d]*=B_conv*unit.qGaussian*dtTotal/(2*unit.mGaussian*LightSpeed);
        den+=t[d]*t[d]; ut+=u[d]*t[d];
      }
      for (int d=0;d<3;++d) {
        const int y=(d+1)%3,z=(d+2)%3;
        const double shift=weight*unit.qGaussian/b.volume*(u[d]+u[y]*t[z]-u[z]*t[y]+t[d]*ut)/den;
        for (int a=0;a<8;++a) c[a]->work[d]+=w[a]*shift;
      }
    });
    exchangeWork(3,true);
    if (mode==Mode::Advective || mode==Mode::Solenoidal) {
      // Let P = Jhat_lab - Jshift, the explicit rotated peculiar current,
      // in Gaussian current density units. Jshift uses the same gather,
      // gyro-rotation and charge scatter as Jhat_lab above. With S the
      // single stride-one 3-D binomial filter, prescribe
      //     J_Maxwell(E) = Jhat_lab + M E + (S-I) P.
      // Only the explicit RHS changes, by delta J = S P - P; GMRES and
      // the implicit particle midpoint response retain the native M.
      // At common uniform drift P=0, including when there is a resolved
      // signed rho_q U. Subtracting M E_m again here would remove part
      // of that advective response. Keep the raw P until S has finished.
      // In uniform B with E=-U cross B/c, the midpoint equation gives
      // vbar_p=U at common drift. Consequently Jhat_lab + M E = D[U],
      // even on a signed, spatially modulated charge distribution with
      // zero domain integral. The old peculiar-current source vanishes in
      // this limit. This is the distinction the signed taper test measures.
      owners([](Brick& b,int i,int j,int k,Site& s) {
        const double* lab=b.electric(i,j,k)+JxOffsetIndex;
        for (int d=0;d<3;++d) s.delta[d]=s.field[d]=lab[d]-s.work[d];
      });
      forwardField(3);
      if (mode==Mode::Solenoidal) {
        // With P on corners, C P lives on physical centres. Publish it
        // before the adjoint C* reads neighbouring centres. D C*=0 on this
        // uniform periodic grid. Applying a position-dependent mask AFTER
        // the adjoint would destroy that identity. A completely dry stencil
        // already has P=0. Neither this term nor the binomial arm changes M.
        owners([](Brick& b,int i,int j,int k,Site& s) {
          s.magnetic=ScaledStaggeredCurl(b.curlScale,true,[&](const auto& off)->const auto& {
            return b.at(i+off[0],j+off[1],k+off[2])->field;
          });
        });
        forward(&Site::magnetic);
        owners([](Brick& b,int i,int j,int k,Site& s) {
          const auto curl=ScaledStaggeredCurl(b.curlScale,false,[&](const auto& off)->const auto& {
            return b.at(i+off[0],j+off[1],k+off[2])->magnetic;
          });
          for (int d=0;d<3;++d) s.field[d]=-0.25*curl[d];
        });
      }
      else smooth(1,3);
      owners([](Brick& b,int i,int j,int k,Site& s) {
        const double* lab=b.electric(i,j,k)+JxOffsetIndex;
        for (int d=0;d<3;++d) {
          // F(chi)=0 designates a laboratory row. RecordWork reads the
          // actual representable change applied in the solver's units.
          const double correction=mode==Mode::Solenoidal ? s.field[d] : s.field[3]>0 ? s.field[d]-s.delta[d] : 0.;
          s.field[d]=lab[d]+correction;
          s.work[d]=s.field[d]-lab[d];
          if (!std::isfinite(s.work[d])) Fail("ECSIM advective current: nonfinite corrected source");
        }
      });
      forwardField(3);
      return;
    }
    owners([](Brick& b,int i,int j,int k,Site& s) {
      auto* center=b.block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const auto* v=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
          CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
      for (int d=0;d<3;++d) s.magnetic[d]=B_conv*v[d];
    });
    forward(&Site::magnetic);
    // The motional field lives at an electric corner, so this branch needs
    // the arithmetic mean of its eight incident B^n centres. The earlier
    // particle rotation used B_p^n interpolated at the marker's position.
    // At a gradient these operations differ. Replacing either with the
    // launch B or with the other gather changes the discrete source.
    owners([](Brick& b,int i,int j,int k,Site& s) {
      Vector B{};
      for (int z=-1;z<=0;++z) for (int y=-1;y<=0;++y) for (int x=-1;x<=0;++x)
        for (int d=0;d<3;++d) B[d]+=0.125*b.at(i+x,j+y,k+z)->magnetic[d];
      const auto& u=s.field;
      const auto* raw=b.electric(i,j,k)+JxOffsetIndex;
      // Finish all three cross-product components before reusing field for J.
      for (int d=0;d<3;++d) {
        const int y=(d+1)%3,z=(d+2)%3;
        s.delta[d]=-(u[y]*B[z]-u[z]*B[y])/LightSpeed; // E_m, temporarily
      }
      for (int d=0;d<3;++d) s.field[d]=raw[d]-s.work[d]; // peculiar explicit J
    });
    forward(&Site::delta);
    forwardField(3);
    smooth(1,3);
    // J_Maxwell(E_theta)=S[Jhat_lab-Jshift]+M(E_theta-E_m).
    // Contract all 27 production 3x3 blocks. In particular M is not
    // diagonal, and neither M nor the implicit particle push is smoothed.
    owners([&](Brick& b,int i,int j,int k,Site& s) {
      auto* electric=b.electric(i,j,k);
      // No occupied corner lies within the entire velocity filter support.
      // Return the original laboratory explicit row (delta J=0). Its field
      // column E_m=0 was still present in every neighbouring contraction.
      if (sparse && s.field[3]==0) {
        for (int d=0;d<3;++d) {s.field[d]=electric[JxOffsetIndex+d]; s.work[d]=0;}
        return;
      }
      const auto* m=electric+MassMatrixOffsetIndex;
      for (int d=0;d<3;++d) {
        long double me=0;
        for (int z=0;z<3;++z) for (int y=0;y<3;++y) for (int x=0;x<3;++x) {
          const auto& em=b.at(i+massShift[x],j+massShift[y],k+massShift[z])->delta;
          for (int e=0;e<3;++e)
            me+=static_cast<long double>(m[MassMatrixOffsetTable[d][27*e+x+3*y+9*z]])*em[e];
        }
        s.field[d]-=static_cast<double>(me);
        s.work[d]=s.field[d]-electric[JxOffsetIndex+d];
        if (!std::isfinite(s.work[d])) Fail("ECSIM comoving current: nonfinite corrected source");
      }
    });
    forwardField(3);
  }
};

std::unique_ptr<MeshPlan> meshPlan;
#endif
} // namespace

bool Enabled() {return mode!=Mode::Laboratory;}
Mode Selection() {return mode;}
const char* Name(Mode selection) {
  switch (selection) {
    case Mode::Laboratory: return "laboratory";
    case Mode::LocalSmoothed: return "local-smoothed";
    case Mode::ZeroFilled: return "zero-filled";
    case Mode::SupportNormalized: return "support-normalized";
    case Mode::Advective: return "advective";
    case Mode::Solenoidal: return "solenoidal";
  }
  Fail("ECSIM current: invalid selection");
}
long double LastWork() {return lastWork;}
unsigned long long HaloBuildCount() {return haloBuilds;}

void Configure(Mode selection) {
  int value=static_cast<int>(selection),lo,hi;
  MPI_Allreduce(&value,&lo,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&value,&hi,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (started || lo!=hi || value<int(Mode::Laboratory) || value>int(Mode::Solenoidal))
    Fail("ECSIM comoving current: configure one agreed mode before the first solve");
  mode=selection;
}

void Prepare() {
  Prepare(nullptr);
}

void Prepare(BulkObserver observer) {
  started=true;
  if (!Enabled()) return;
  PIC::Mover::RequireECSIMFullOrbitMover();
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
#if _SIMULATION_TIME_STEP_MODE_ != _SINGLE_GLOBAL_TIME_STEP_
  // J_shift uses the same rotation interval as the mover and M. A single
  // dtTotal cannot represent local or species-specific particle intervals.
  Fail("ECSIM comoving current requires one global particle timestep");
#endif
  if (theta!=0.5 || DoDivECorrection || corrCoeff!=0 || !(dtTotal>0) || !std::isfinite(dtTotal) ||
      _PIC_FIELD_SOLVER_B_MODE_!=_PIC_FIELD_SOLVER_B_CENTER_BASED_ ||
      _PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_ || _PIC_PARTICLE_MOVER__RELATIVITY_MODE_!=_PIC_MODE_OFF_)
    Fail("ECSIM comoving current requires standalone midpoint full-orbit ECSIM, centre B and both Gauss corrections off");
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  for (int s=0;s<nTotalSpecies;++s) if (GYROKINETIC::IsGuidingCenterSpecies(s))
    Fail("ECSIM comoving current requires full-orbit species; GC current is unsupported");
  if (SpatialFilter::IsEnabled()) Fail("ECSIM comoving current cannot be combined with the matched field filter");
#endif
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  if (!Mesh::mesh->InternalBoundaryList.empty()) Fail("ECSIM comoving current does not support internal surfaces");
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  if (CutCell::nBoundaryTriangleFaces) Fail("ECSIM comoving current does not support cut-cell surfaces");
#endif
#if _CUDA_MODE_ == _ON_
  Fail("ECSIM comoving current requires host-resident particle and field arrays");
#endif
  // Topology counters are local. One rank can change its mesh while a peer
  // retains its old counter, even on a uniform mesh. Building the halo calls
  // MPI_Alltoall(v) to construct owner/replica schedules. Every rank must
  // rebuild together before any enters the next moment reduction.
  int rebuild=!meshPlan || meshPlan->tree!=Mesh::mesh ||
              meshPlan->version!=Mesh::mesh->nMeshModificationCounter;
  if (nTotalThreads>1)
    MPI_Allreduce(MPI_IN_PLACE,&rebuild,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (rebuild) {
    meshPlan=std::make_unique<MeshPlan>(UsesSupportMask());
    ++haloBuilds;
  }
  meshPlan->prepare(observer);
#else
  Fail("ECSIM comoving current requires a three-dimensional periodic uniform mesh");
#endif
}

double Explicit(const char* electricBase,int component) {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
  if (meshPlan && component>=0 && component<3) {
    const auto pos=meshPlan->corners.find(electricBase);
    if (pos!=meshPlan->corners.end()) return pos->second->field[component];
  }
#endif
  Fail("ECSIM comoving current: missing prepared RHS corner or component");
}

void LastOwnerCorrection(const char* ownerElectricBase,double correction[3]) {
  if (!Enabled()) {
    std::fill_n(correction,3,0.);
    return;
  }
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
  if (meshPlan && solveNumber>0 && meshPlan->tree==Mesh::mesh &&
      meshPlan->version==Mesh::mesh->nMeshModificationCounter) {
    const auto pos=meshPlan->corners.find(ownerElectricBase);
    if (pos!=meshPlan->corners.end()) {
      std::copy_n(pos->second->work.data(),3,correction);
      return;
    }
  }
#endif
  Fail("ECSIM comoving current: missing source history on requested owner");
}

void RecordWork() {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_
  // With midpoint Maxwell and laboratory particles the change attributable
  // to this source is dt*sum V E_theta.(J_lab-J_Maxwell). M E_theta cancels.
  // Each physical corner is owned once. Use signed work in solver energy
  // units (erg for SI storage); this scheme has no exact energy invariant.
  long double local=0;
  meshPlan->owners([&](Brick& b,int i,int j,int k,Site& s) {
    const double* e=b.electric(i,j,k)+OffsetE_HalfTimeStep/sizeof(double);
    for (int d=0;d<3;++d) local-=static_cast<long double>(e[d])*E_conv*s.work[d]*b.volume*dtTotal;
  });
  MPI_Allreduce(&local,&lastWork,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  accumulatedWork+=lastWork;
  if (!std::isfinite(accumulatedWork)) Fail("ECSIM comoving current: nonfinite signed field-particle work");
  ++solveNumber;
  if (!ThisThread) std::printf("ECSIM_COMOVING_WORK %llu %.17Le %.17Le\n",solveNumber,lastWork,accumulatedWork);
#endif
}
}
