#include "magnetic_input.h"
#include "magnetic_diffusion.h"
#include "gc_center_halo.h"
#include "solenoidal_current.h"
#include "comoving_current.h"
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _MESH_DIMENSION_ == 3
#include "spatial_filter.h"
#endif
#include <memory>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
namespace {
Settings active;
const Vector& speed=active.speedOverC;
bool started=false, frozen=false;
Work work{};
[[noreturn]] void Fail(const char* reason) { exit(__LINE__,__FILE__,reason); std::abort(); }

#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
using Center=Mesh::cDataCenterNode;
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
using Index=std::array<int,3>;
constexpr Index count={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
struct Values {
  Vector oldB{}, slopes{}, jump{}, emf{}, increment{};
};
Center* At(Block* n,const Index& x) {
  return n->block->GetCenterNode(_getCenterNodeLocalNumber(x[0],x[1],x[2]));
}
Index Shift(Index x,int d,int offset) {
  x[d]+=offset;
  return x;
}
const double* Magnetic(Center* c) {
  return reinterpret_cast<const double*>(c->GetAssociatedDataBufferPointer()+
      CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
}
struct Builder {
  // Reset per physical step. Count only transverse cell/component slopes
  // used by e_d cross jump. An altered unlimited centred increment is one
  // limiter activation. Extrema below refer to the reconstructed face jump.
  long double slopesTested=0, slopesChanged=0;
  double maxCourant=0, maxJump=0;
  CenterMagnetizationHalo halo;
  std::unordered_map<Center*,Values> sites;
  decltype(Mesh::mesh) tree=Mesh::mesh;
  decltype(tree->nMeshModificationCounter) generation=tree->nMeshModificationCounter;

  Builder() {
    // Use one centre key for the centre and its lower corner. Periodic edge
    // and corner replicas consequently receive the same owner EMF. A single
    // halo layer suffices since slopes and face jumps are published in turn.
    for (auto n:halo.PhysicalBlocks())
      for (int k=-1;k<=count[2];++k) for (int j=-1;j<=count[1];++j)
        for (int i=-1;i<=count[0];++i) sites.try_emplace(At(n,{i,j,k}));
  }
  template<class Function> void Owners(Function f) {
    for (auto n:halo.PhysicalBlocks()) {
      Vector h;
      for (int d=0;d<3;++d) h[d]=(n->xmax[d]-n->xmin[d])*length_conv/count[d];
      for (int k=0;k<count[2];++k) for (int j=0;j<count[1];++j)
        for (int i=0;i<count[0];++i) {
          Index x{i,j,k};
          f(n,x,h,sites.at(At(n,x)));
        }
    }
  }
  void Forward(Vector Values::*member) {
    // Owner-computed field publication. Never add ghost values to the owner.
    // The wire payload is exactly three doubles per site in each pass.
    halo.ExchangeValues(3,false,[&](Center* c){ return (sites.at(c).*member).data(); });
  }
  void Build() {
    Owners([&](Block* n,const Index& x,const Vector& h,Values& v) {
      const auto* old=Magnetic(At(n,x));
      double courant=0;
      for (int d=0;d<3;++d) {
        v.oldB[d]=B_conv*old[d];
        if (!std::isfinite(v.oldB[d])) Fail("ECSIM magnetic diffusion: nonfinite B on owner");
        courant+=dtTotal*LightSpeed*speed[d]/h[d];
      }
      maxCourant=std::max(courant,maxCourant);
      if (!(courant<=1)) Fail("ECSIM magnetic diffusion: sum_d a_d dt/h_d exceeds one");
      v.emf={};
    });
    Forward(&Values::oldB);
    for (int d=0;d<3;++d) {
      if (speed[d]==0) continue;
      const int a=(d+1)%3,b=(d+2)%3;
      if (active.space==Spatial::Minmod) {
        Owners([&](Block* n,const Index& x,const Vector&,Values& v) {
          const auto& left=sites.at(At(n,Shift(x,d,-1))).oldB;
          const auto& right=sites.at(At(n,Shift(x,d,1))).oldB;
          for (int c=0;c<3;++c) {
            const double l=v.oldB[c]-left[c],r=right[c]-v.oldB[c];
            v.slopes[c]=Slope(active.space,l,r);
            if (c!=d) {
              ++slopesTested;
              if (v.slopes[c]!=.5*l+.5*r) ++slopesChanged;
            }
          }
        });
        Forward(&Values::slopes);
      }
      Owners([&](Block* n,const Index& x,const Vector&,Values& right) {
        const auto& left=sites.at(At(n,Shift(x,d,-1)));
        // Face index x separates cells x-d and x. B_R-B_L is the jump of
        // the two face states, not the jump of the reconstructed slopes.
        for (int c=0;c<3;++c) {
          right.jump[c]=FaceJump(left.oldB[c],right.oldB[c],left.slopes[c],right.slopes[c]);
          if (c!=d) maxJump=std::max(maxJump,std::abs(right.jump[c]));
        }
      });
      Forward(&Values::jump);
      Owners([&](Block* n,const Index& x,const Vector&,Values& v) {
        // E_u = sum_d (a_d/2c) e_d cross <B_R-B_L>_4.
        // With zero slopes and isotropic a*h this is (a*h/2c) C^dagger B.
        for (int p:{0,-1}) for (int q:{0,-1}) {
          const auto& jump=sites.at(At(n,Shift(Shift(x,a,p),b,q))).jump;
          v.emf[a]-=speed[d]*jump[b]/8;
          v.emf[b]+=speed[d]*jump[a]/8;
        }
      });
    }
    Forward(&Values::emf);
    Owners([&](Block* n,const Index& x,const Vector& h,Values& v) {
      v.increment={};
      for (int d=0;d<3;++d) {
        const int a=(d+1)%3,b=(d+2)%3;
        const double scale=LightSpeed*dtTotal/(4*h[d]);
        for (int p:{0,1}) for (int q:{0,1}) {
          const Index lower=Shift(Shift(x,a,p),b,q);
          const auto& lo=sites.at(At(n,lower)).emf;
          const auto& hi=sites.at(At(n,Shift(lower,d,1))).emf;
          // Faraday uses -curl E_u at magnetic centres, hence the opposite
          // sign to e_d cross (high-low). Keep this single increment for
          // both Maxwell equations and the work diagnostic.
          v.increment[a]+=scale*(hi[b]-lo[b]);
          v.increment[b]-=scale*(hi[a]-lo[a]);
        }
      }
      for (double value:v.increment)
        if (!std::isfinite(value)) Fail("ECSIM magnetic diffusion: nonfinite frozen increment");
    });
    Forward(&Values::increment);
  }
};
std::unique_ptr<Builder> builder;
// The native matrix applies A=H+s²L, H=I+gM, g=4 pi theta dt,
// s=theta c dt and L=C†C. Apply beta L H to each Krylov vector using
// successive compact halo stencils. No inverse or wider matrix row is
// stored. Only this opt-in mode allocates the additional field vectors.
struct MidpointPlan {
  Builder& mesh;
  struct Point {
    Block* block;
    Index index;
    Vector inverseWidth;
    const double* electric;
    Values* site;
  };
  std::vector<Point> points; // indexed exactly like the solver's corner triples
  std::unordered_map<Center*,Vector> trial;
  double kappa=0;

  explicit MidpointPlan(Builder& geometry):mesh(geometry) {
    for (const auto& item:mesh.sites) trial.try_emplace(item.first);
    points.resize(Solver->MatrixRowTableLength/3);
    std::size_t owners=0;
    double least=std::numeric_limits<double>::infinity(),greatest=0.;
    mesh.Owners([&](Block* n,const Index& x,const Vector& h,Values& v) {
      auto* corner=n->block->GetCornerNode(_getCornerNodeLocalNumber(x[0],x[1],x[2]));
      const int id=corner->LinearSolverUnknownVectorIndex;
      if (id<0 || std::size_t(id)>=points.size() || points[id].site)
        Fail("ECSIM midpoint EMF: missing or duplicate periodic solver owner");
      for (int d=0;d<3;++d) {
        auto* row=Solver->MatrixRowTable[3*id+d];
        if (row->CornerNode!=corner || row->iVar!=d)
          Fail("ECSIM midpoint EMF: solver component ordering mismatch");
      }
      // A scalar kappa is essential to commute C† past I+s*kappa*C*C†.
      // Geometry is uniform by the centre halo contract. Test all axes
      // using relative roundoff, including the exactly-zero control.
      for (int d=0;d<3;++d) {
        const double other=speed[d]*h[d]/2;
        if (!std::isfinite(other)) Fail("ECSIM midpoint EMF: nonfinite diffusivity");
        least=std::min(least,other);
        greatest=std::max(greatest,other);
      }
      auto* base=corner->GetAssociatedDataBufferPointer()+CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      points[id]={n,x,{1/h[0],1/h[1],1/h[2]},reinterpret_cast<const double*>(base),&v};
      ++owners;
    });
    // Set one bit-identical scalar on all ranks, including empty ranks.
    // Independently rounded block widths can differ in their last bit.
    MPI_Allreduce(MPI_IN_PLACE,&least,1,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&greatest,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (!std::isfinite(least) || greatest-least>64*std::numeric_limits<double>::epsilon()*greatest)
      Fail("ECSIM midpoint EMF: require equal a_d*h_d on all axes and owners");
    kappa=greatest;
    if (3*owners!=std::size_t(Solver->MatrixRowTableLength))
      Fail("ECSIM midpoint EMF: row count differs from physical ownership");
  }

  // Scatter a solver vector into co-indexed centre scratch, publish only its
  // three physical components and apply the *deposited* 27-block mass row.
  // Offsets {0,-1,+1} are the native mass table order on each axis. The
  // tensor can be nonsymmetric in a magnetized plasma; keep its row/column
  // ordering and use the full consistent shape, including cross-rank donors.
  template<class Read,class Store> void MassProduct(Read read,Store store) {
    for (std::size_t i=0;i<points.size();++i) {
      const auto& p=points[i];
      trial.at(At(p.block,p.index))=read(i,p);
    }
    mesh.halo.ExchangeValues(3,false,[&](Center* c){return trial.at(c).data();});
    constexpr int offset[]={0,-1,1};
    for (const auto& p:points) {
      const double* mass=p.electric+CurrentEOffset/sizeof(double)+MassMatrixOffsetIndex;
      Vector mv{};
      for (int k=0;k<3;++k) for (int j=0;j<3;++j) for (int i=0;i<3;++i) {
        Index x{p.index[0]+offset[i],p.index[1]+offset[j],p.index[2]+offset[k]};
        const auto& value=trial.at(At(p.block,x));
        for (int d=0;d<3;++d) for (int q=0;q<3;++q)
          mv[d]+=mass[MassMatrixOffsetTable[d][27*q+i+3*j+9*k]]*value[q];
      }
      store(p,trial.at(At(p.block,p.index)),mv);
    }
  }

  void Curl(Vector Values::*source,Vector Values::*dest,bool toCenter) {
    mesh.Forward(source);
    for (const auto& p:points) {
      p.site->*dest=ComovingCurrent::ScaledStaggeredCurl(p.inverseWidth,toCenter,[&](const Index& off)->const Vector& {
        Index x{p.index[0]+off[0],p.index[1]+off[1],p.index[2]+off[2]};
        return mesh.sites.at(At(p.block,x)).*source;
      });
    }
  }
  // E_u and dB_u buffers serve as curl scratch until Recover. Each pass
  // finishes on all local owners before its output is published to peers.
  void CurlCurl() {
    Curl(&Values::emf,&Values::increment,true);
    Curl(&Values::increment,&Values::emf,false);
  }
  Vector Electric(const Point& p,int byteOffset) const {
    const auto* e=p.electric+byteOffset/sizeof(double);
    return {E_conv*e[0],E_conv*e[1],E_conv*e[2]};
  }
  void Source(bool recover) {
    const double g=4*Pi*theta*dtTotal,s=theta*LightSpeed*dtTotal;
    MassProduct([&](std::size_t,const Point& p){return Electric(p,recover ? OffsetE_HalfTimeStep : CurrentEOffset);},
      [&](const Point& p,const Vector& e,const Vector& me) {
        const auto old=Electric(p,CurrentEOffset);
        const double* j=p.electric+CurrentEOffset/sizeof(double)+JxOffsetIndex;
        for (int d=0;d<3;++d) {
          // In Gaussian solver units f=E^n-g Jhat. The extra increment
          // RHS is beta L (f-H E^n). After solving, Ampere yields
          // E_u=(kappa/s)(H E_theta-f). The physical mover uses E_theta.
          const double current=g*(j[d]+me[d]);
          p.site->emf[d]=recover ? kappa/s*((e[d]-old[d])+current) : -current;
        }
      });
    if (recover) {
      Curl(&Values::emf,&Values::increment,true);
      for (auto& p:points) for (double& value:p.site->increment) {
        value*=-LightSpeed*dtTotal;
        if (!std::isfinite(value)) Fail("ECSIM midpoint EMF: nonfinite recovered Faraday increment");
      }
      mesh.Forward(&Values::increment);
    }
    else {
      CurlCurl();
      for (std::size_t i=0;i<points.size();++i) for (int d=0;d<3;++d)
        Solver->MatrixRowTable[3*i+d]->Rhs+=s*kappa*points[i].site->emf[d];
    }
  }
  void Action(const double* in,double* out,int length) {
    if (length!=Solver->MatrixRowTableLength) Fail("ECSIM midpoint EMF: Krylov length mismatch");
    const double g=4*Pi*theta*dtTotal,beta=theta*LightSpeed*dtTotal*kappa;
    MassProduct([&](std::size_t i,const Point&){return Vector{in[3*i],in[3*i+1],in[3*i+2]};},
      [&](const Point& p,const Vector& x,const Vector& mx) {
        for (int d=0;d<3;++d) p.site->emf[d]=x[d]+g*mx[d];
      });
    CurlCurl();
    for (std::size_t i=0;i<points.size();++i) for (int d=0;d<3;++d)
      out[3*i+d]+=beta*points[i].site->emf[d];
  }
};
std::unique_ptr<MidpointPlan> midpoint;

#endif
}

static void Install(const Settings& requested,const Vector& rawSpeed) {
  // Direction-dependent branches perform halo collectives. Verify agreement
  // of every discrete and continuous selection before entering those loops.
  if (started) Fail("ECSIM magnetic diffusion: configure before first solve");
  if (const char* error=Validate(requested)) Fail(error);
  const auto& a=rawSpeed;
  double wire[]={double(requested.time),double(requested.space),a[0],a[1],a[2]},lo[5],hi[5];
  MPI_Allreduce(wire,lo,5,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(wire,hi,5,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (!std::equal(lo,lo+5,hi)) Fail("ECSIM magnetic diffusion: inconsistent settings across ranks");
  active=requested;
}

void Configure(const Settings& requested) { Install(requested,requested.speedOverC); }

void Configure(Reconstruction method,const Vector& fraction) {
  // Older callers pass unused speeds even when selecting Off. Preserve
  // their collective agreement and finite/range checks before discarding
  // those speeds; new configurations specify the actual zero/off values.
  Settings s;
  s.speedOverC=fraction;
  switch (method) {
    case Reconstruction::Off: break;
    case Reconstruction::PiecewiseConstant: s.time=TimeTreatment::Lagged; break;
    case Reconstruction::Minmod: s.time=TimeTreatment::Lagged; s.space=Spatial::Minmod; break;
    case Reconstruction::MidpointConstant: s.time=TimeTreatment::Midpoint; break;
    default: Fail("ECSIM magnetic diffusion: invalid legacy reconstruction");
  }
  // Use the same collectives on all ranks even when their requested legacy
  // selections disagree. Validate the ignored Off inputs before normalization.
  for (auto a:fraction) if (!std::isfinite(a) || a<0) Fail("ECSIM magnetic diffusion: invalid speed");
  if (method==Reconstruction::Off) s.speedOverC={};
  Install(s,fraction);
}

void ConfigureFromFile(const std::string& path) {
  namespace In=AMPS::Input;
  Settings s;
  int enums[2]{},failed=0;
  if (ThisThread==0) {
    In::Document doc;
    auto status=In::ParseFile(path,&doc);
    if (status.ok() && doc.root.blocks.size()!=1)
      status=In::Status::Error(path+": expected one magnetic_diffusion block");
    if (status.ok()) status=ParseBlock(doc.root.blocks.front(),s);
    if (!status.ok()) { std::fprintf(stderr,"%s\n",status.message.c_str()); failed=1; }
    enums[0]=static_cast<int>(s.time);
    enums[1]=static_cast<int>(s.space);
  }
  MPI_Bcast(&failed,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (failed) Fail("ECSIM magnetic diffusion: invalid runtime input");
  MPI_Bcast(enums,2,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Bcast(s.speedOverC.data(),3,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  s.time=static_cast<TimeTreatment>(enums[0]);
  s.space=static_cast<Spatial>(enums[1]);
  Configure(s);
}
bool Enabled() {return active.time!=TimeTreatment::Off;}
bool IsMidpoint() {return active.time==TimeTreatment::Midpoint;}
const char* Name() {
  if (IsMidpoint()) return "midpoint-constant";
  if (!Enabled()) return "off";
  return active.space==Spatial::Minmod ? "lagged-minmod" : "lagged-constant";
}
void Prepare() {
  started=true;
  if (!Enabled()) return;
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  if (_PIC_ECSIM_MODE_!=_PIC_ECSIM_MODE_NEW_ || theta!=0.5 || _PIC_STENCIL_NUMBER_!=81 ||
      _PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_ || corrCoeff!=0 || DoDivECorrection ||
      ComovingCurrent::Enabled() || _PIC_FIELD_SOLVER_B_MODE_!=_PIC_FIELD_SOLVER_B_CENTER_BASED_ ||
      _SIMULATION_TIME_STEP_MODE_!=_SINGLE_GLOBAL_TIME_STEP_ ||
      _PIC_PARTICLE_MOVER__RELATIVITY_MODE_!=_PIC_MODE_OFF_ || !(dtTotal>0) || !std::isfinite(dtTotal))
    Fail("ECSIM magnetic diffusion: require host standalone NEW midpoint laboratory full orbit, compact curl and no Gauss correction");
  Mover::RequireECSIMFullOrbitMover();
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  for (int s=0;s<nTotalSpecies;++s) if (GYROKINETIC::IsGuidingCenterSpecies(s))
    Fail("ECSIM magnetic diffusion: guiding-centre species unsupported");
  if (SpatialFilter::IsEnabled()) Fail("ECSIM magnetic diffusion: matched field filter unsupported");
#endif
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  if (!Mesh::mesh->InternalBoundaryList.empty()) Fail("ECSIM magnetic diffusion: internal boundary unsupported");
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  if (CutCell::nBoundaryTriangleFaces) Fail("ECSIM magnetic diffusion: cut cells unsupported");
#endif
  int rebuild=!builder || builder->tree!=Mesh::mesh || builder->generation!=Mesh::mesh->nMeshModificationCounter;
  MPI_Allreduce(MPI_IN_PLACE,&rebuild,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (rebuild) builder=std::make_unique<Builder>();
  builder->slopesTested=builder->slopesChanged=0;
  builder->maxCourant=builder->maxJump=0.;
  if (IsMidpoint()) {
    if (rebuild || !midpoint) midpoint=std::make_unique<MidpointPlan>(*builder);
    builder->Owners([&](Block* n,const Index& x,const Vector& h,Values& v) {
      double courant=0.;
      for (int d=0;d<3;++d) courant+=dtTotal*LightSpeed*speed[d]/h[d];
      builder->maxCourant=std::max(builder->maxCourant,courant);
      const auto* b=Magnetic(At(n,x));
      for (int d=0;d<3;++d) {
        v.oldB[d]=B_conv*b[d];
        if (!std::isfinite(v.oldB[d])) Fail("ECSIM midpoint EMF: nonfinite B on owner");
      }
    });
    frozen=false; // ready for Faraday only after recovery from the solved E_theta
  } else {
    builder->Build();
    frozen=true;
  }
#else
  Fail("ECSIM magnetic diffusion: require a 3-D uniform periodic host ECSIM build");
#endif
}
void TransformMidpointRhs() {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  midpoint->Source(false);
#else
  Fail("ECSIM midpoint EMF: unsupported build");
#endif
}
void AddMidpointAction(const double* input,double* output,int length) {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  midpoint->Action(input,output,length);
#else
  Fail("ECSIM midpoint EMF: unsupported build");
#endif
}
void RecoverMidpointEMF() {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  midpoint->Source(true);
  frozen=true;
#else
  Fail("ECSIM midpoint EMF: unsupported build");
#endif
}
void RequireFrozen() {
  // Direct UpdateB users bypass TimeStep's Prepare. Catch an absent or
  // already consumed increment even when this rank owns no physical cells.
  if (!frozen) Fail("ECSIM magnetic diffusion: Faraday requires a fresh frozen EMF");
}
const Vector& Increment(Mesh::cDataCenterNode* c) {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  if (frozen) return builder->sites.at(c).increment;
#endif
  Fail("ECSIM magnetic diffusion: field increment unavailable");
}
const Vector& LowerCornerEMF(Mesh::cDataCenterNode* c) {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  if (builder) return builder->sites.at(c).emf;
#endif
  Fail("ECSIM magnetic diffusion: EMF unavailable");
}
void RecordWork() {
#if _MESH_DIMENSION_ == 3 && _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_ && _CUDA_MODE_ != _ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  long double sum[4]={0.,0.,builder->slopesTested,builder->slopesChanged};
  builder->Owners([&](Block* n,const Index& x,const Vector& h,const Values& v) {
    const auto* current=Magnetic(At(n,x)); // after UpdateB has rotated its buffers
    const long double scale=static_cast<long double>(h[0])*h[1]*h[2]/(4*Pi);
    for (int d=0;d<3;++d) {
      // Use the actual stored total B change. The half-step pairing is
      // W_u=V[B^n+(B^{n+1}-B^n)/2] dot dB_u/(4*pi), with either sign.
      const long double change=static_cast<long double>(current[d])*B_conv-v.oldB[d];
      sum[0]+=scale*v.oldB[d]*v.increment[d];
      sum[1]+=scale*change*v.increment[d]/2;
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,sum,4,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  double maxima[]={builder->maxCourant,builder->maxJump};
  MPI_Allreduce(MPI_IN_PLACE,maxima,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0)
    std::printf("ECSIM_RECONSTRUCTION_V1 time=%s space=%s speed=fixed sensor=off "
        "courant_max=%.17g slopes_tested=%.0Lf slopes_limited=%.0Lf jump_abs_max=%.17g\n",
        IsMidpoint() ? "midpoint" : "lagged",active.space==Spatial::Minmod ? "minmod" : "constant",
        maxima[0],sum[2],sum[3],maxima[1]);
  work={sum[0],sum[1]};
  frozen=false;
  if (PIC::ThisThread==0) std::printf("ECSIM_MAGNETIC_EMF_V1 %s %.17g %.17g %.17g %.21Le %.21Le\n",
      IsMidpoint() ? "midpoint-constant" : active.space==Spatial::Minmod ? "minmod" : "constant",speed[0],speed[1],speed[2],sum[0],sum[1]);
#endif
}
Work LastWork() {return work;}
}
