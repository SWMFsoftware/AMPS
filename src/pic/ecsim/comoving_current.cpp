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

namespace PIC::FieldSolver::Electromagnetic::ECSIM::ComovingCurrent {
namespace {
Mode mode=_PIC_ECSIM_COMOVING_CURRENT_==_PIC_MODE_ON_ ? Mode::LocalSmoothed : Mode::Laboratory;
bool started=false;
long double lastWork=0, accumulatedWork=0;
unsigned long long solveNumber=0;

[[noreturn]] void Fail(const char* reason) {
  exit(__LINE__,__FILE__,reason);
  std::abort();
}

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
  std::array<double,6> work{}; // partial moments, or the two first-neighbour vectors
  Vector field{},magnetic{},delta{};
};

// A uniform periodic lattice has one lower corner for every physical cell.
// Use its integer cell index also for the field at that lower corner. This
// bijection allows the production centre ownership/halo map to communicate
// the scratch vectors without moving the actual AMPS staggered E or B data.
// Storage scales with locally owned blocks and one layer of replicas.
struct Brick {
  Block* block;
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
  std::unordered_map<Center*,Site> sites;
  std::unordered_map<const char*,Site*> corners;
  std::vector<Brick> bricks;
  decltype(Mesh::mesh->nMeshModificationCounter) version=Mesh::mesh->nMeshModificationCounter;

  MeshPlan() {
    for (auto* block:halo.PhysicalBlocks()) {
      const int count[]={nx,ny,nz};
      double volume=1;
      for (int d=0;d<3;++d) volume*=(block->xmax[d]-block->xmin[d])*length_conv/count[d];
      if (!(volume>0) || !std::isfinite(volume)) Fail("ECSIM comoving current: invalid cell volume");
      bricks.push_back({block,volume,std::vector<Site*>((nx+2)*(ny+2)*(nz+2))});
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
    halo.ExchangeValues(n,sum,[&](Center* c) {return sites.at(c).work.data();});
  }
  void forward(Vector Site::*member) {
    halo.ExchangeValues(3,false,[&](Center* c) {return (sites.at(c).*member).data();});
  }

  // For each axis S_s a_i = (a_{i-s}+2a_i+a_{i+s})/4. Each axis
  // consumes an immutable previous pass, including the other ranks' values.
  // For s=2 relay both first neighbours through a one-cell halo. Applying
  // S_1 twice would have a different Fourier symbol from S_2.
  void smooth(int stride) {
    for (int axis=0;axis<3;++axis) {
      const int x=axis==0,y=axis==1,z=axis==2;
      owners([&](Brick& b,int i,int j,int k,Site& s) {
        const auto& lo=b.at(i-x,j-y,k-z)->field;
        const auto& hi=b.at(i+x,j+y,k+z)->field;
        for (int d=0;d<3;++d) {
          if (stride==1) s.work[d]=0.5*s.field[d]+0.25*(lo[d]+hi[d]);
          else {s.work[d]=lo[d]; s.work[d+3]=hi[d];}
        }
      });
      if (stride==2) exchangeWork(6);
      owners([&](Brick& b,int i,int j,int k,Site& s) {
        for (int d=0;d<3;++d) s.field[d]=stride==1 ? s.work[d] :
          0.5*s.field[d]+0.25*(b.at(i-x,j-y,k-z)->work[d]+b.at(i+x,j+y,k+z)->work[d+3]);
      });
      forward(&Site::field);
    }
  }

  void prepare() {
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
    exchangeWork(6,true);
    owners([](Brick&,int,int,int,Site& s) {
      if (!(s.work[0]>0) || !std::isfinite(s.work[0]))
        Fail("ECSIM comoving current requires positive finite represented plasma mass at every corner");
      for (int d=0;d<3;++d) s.field[d]=s.work[d+1]/s.work[0];
    });
    forward(&Site::field);
    for (int stride:{1,2,1,2,1}) smooth(stride);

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
    owners([](Brick& b,int i,int j,int k,Site& s) {
      auto* center=b.block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const auto* v=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
          CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
      for (int d=0;d<3;++d) s.magnetic[d]=B_conv*v[d];
    });
    forward(&Site::magnetic);
    owners([](Brick& b,int i,int j,int k,Site& s) {
      Vector B{};
      for (int z=-1;z<=0;++z) for (int y=-1;y<=0;++y) for (int x=-1;x<=0;++x)
        for (int d=0;d<3;++d) B[d]+=0.125*b.at(i+x,j+y,k+z)->magnetic[d];
      const Vector u=s.field;
      const auto* raw=b.electric(i,j,k)+JxOffsetIndex;
      for (int d=0;d<3;++d) {
        const int y=(d+1)%3,z=(d+2)%3;
        s.delta[d]=-(u[y]*B[z]-u[z]*B[y])/LightSpeed; // E_m, temporarily
        s.field[d]=raw[d]-s.work[d];                  // peculiar explicit J
      }
    });
    forward(&Site::delta);
    forward(&Site::field);
    smooth(1);
    // J_Maxwell(E_theta)=S[Jhat_lab-Jshift]+M(E_theta-E_m).
    // Contract all 27 production 3x3 blocks. In particular M is not
    // diagonal, and neither M nor the implicit particle push is smoothed.
    owners([](Brick& b,int i,int j,int k,Site& s) {
      auto* electric=b.electric(i,j,k);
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
    forward(&Site::field);
  }
};

std::unique_ptr<MeshPlan> meshPlan;
#endif
} // namespace

bool Enabled() {return mode==Mode::LocalSmoothed;}
long double LastWork() {return lastWork;}

void Configure(Mode selection) {
  int value=static_cast<int>(selection),lo,hi;
  MPI_Allreduce(&value,&lo,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&value,&hi,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (started || lo!=hi || (selection!=Mode::Laboratory && selection!=Mode::LocalSmoothed))
    Fail("ECSIM comoving current: configure one agreed mode before the first solve");
  mode=selection;
}

void Prepare() {
  started=true;
  if (!Enabled()) return;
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
  if (!meshPlan || meshPlan->version!=Mesh::mesh->nMeshModificationCounter)
    meshPlan=std::make_unique<MeshPlan>();
  meshPlan->prepare();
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
