#include "magnetic_diffusion.h"
#include "gc_center_halo.h"
#include "comoving_current.h"
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _MESH_DIMENSION_ == 3
#include "spatial_filter.h"
#endif
#include <memory>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
namespace {
Reconstruction selected=Reconstruction::Off;
Vector speed{};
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
// The two one-sided differences are expressed per cell. Multiplication by
// 1/2 below gives the centre-to-face extrapolation on uniform Cartesian h.
double Minmod(double left,double right) {
  if (left>0 && right>0) return std::min(left,right);
  if (left<0 && right<0) return std::max(left,right);
  return 0;
}
struct Builder {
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
      if (!(courant<=1)) Fail("ECSIM magnetic diffusion: sum_d a_d dt/h_d exceeds one");
      v.emf={};
    });
    Forward(&Values::oldB);
    for (int d=0;d<3;++d) {
      if (speed[d]==0) continue;
      const int a=(d+1)%3,b=(d+2)%3;
      if (selected==Reconstruction::Minmod) {
        Owners([&](Block* n,const Index& x,const Vector&,Values& v) {
          const auto& left=sites.at(At(n,Shift(x,d,-1))).oldB;
          const auto& right=sites.at(At(n,Shift(x,d,1))).oldB;
          for (int c=0;c<3;++c) v.slopes[c]=Minmod(v.oldB[c]-left[c],right[c]-v.oldB[c]);
        });
        Forward(&Values::slopes);
      }
      Owners([&](Block* n,const Index& x,const Vector&,Values& right) {
        const auto& left=sites.at(At(n,Shift(x,d,-1)));
        // Face index x separates cells x-d and x. B_R-B_L is the jump of
        // the two face states, not the jump of the reconstructed slopes.
        for (int c=0;c<3;++c)
          right.jump[c]=(right.oldB[c]-left.oldB[c])-0.5*(right.slopes[c]+left.slopes[c]);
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
#endif
}

void Configure(Reconstruction method,const Vector& fraction) {
  // Resolve selection once, collectively; a divergent direction or method
  // would send different halo messages in the per-direction reconstruction.
  int mode=static_cast<int>(method);
  double settings[]={double(mode),fraction[0],fraction[1],fraction[2]},lo[4],hi[4];
  for (double v:settings) if (!std::isfinite(v)) Fail("ECSIM magnetic diffusion: nonfinite configuration");
  MPI_Allreduce(settings,lo,4,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(settings,hi,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (started || mode<0 || mode>int(Reconstruction::Minmod) || !std::equal(lo,lo+4,hi) ||
      *std::min_element(fraction.begin(),fraction.end())<0)
    Fail("ECSIM magnetic diffusion: require a common valid startup configuration");
  selected=method;
  speed=fraction;
}
bool Enabled() {return selected!=Reconstruction::Off;}
const char* Name() {
  if (!Enabled()) return "off";
  return selected==Reconstruction::Minmod ? "lagged-minmod" : "lagged-constant";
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
  builder->Build();
  frozen=true;
#else
  Fail("ECSIM magnetic diffusion: require a 3-D uniform periodic host ECSIM build");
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
  long double sum[2]{};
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
  MPI_Allreduce(MPI_IN_PLACE,sum,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  work={sum[0],sum[1]};
  frozen=false;
  if (PIC::ThisThread==0) std::printf("ECSIM_MAGNETIC_EMF_V1 %s %.17g %.17g %.17g %.21Le %.21Le\n",
      selected==Reconstruction::Minmod ? "minmod" : "constant",speed[0],speed[1],speed[2],sum[0],sum[1]);
#endif
}
Work LastWork() {return work;}
}
