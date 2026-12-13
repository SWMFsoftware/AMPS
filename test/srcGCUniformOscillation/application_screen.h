#pragma once

#include "ecsim/boundary_diagnostics.h"
#include "ecsim/gc_magnetization.h"
#include "ecsim/particle_units.h"
#include "ecsim/spatial_filter.h"
#include "ecsim/comoving_current.h"
#include "ecsim/solver_config.h"
#include "ecsim/standalone_restart.h"
#include "ecsim/bounded_full_orbit_fields.h"
#ifdef AMPS_SW1_PURE_ORBIT
#include "ecsim/insulating_body_charge.h"
#include "ecsim/sphere_particle_boundary.h"
#endif
#include <unistd.h>
#include "filter_case_input.h"
#include <array>
#include <charconv>
#include <complex>
#include <cfenv>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>

// Periodic Stage-0 test adapter. PIC::TimeStep owns current and mass
// deposition, the midpoint Maxwell solve, publication of field halos, the
// GC/FO dispatch and particle exchange. This driver supplies the initial state
// and attaches read-only observers. The loader uses Gaussian code units with
// c_sim = d_i = 1, independently derived in oracle/application_reference.py.
namespace ApplicationScreen {
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Obs=FS::BoundaryDiagnostics;
namespace PB=PIC::ParticleBuffer;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Vec=std::array<double,3>;
using Index=std::array<int,3>;
using Complex=std::complex<double>;
constexpr double pi=3.1415926535897932384626433832795;
constexpr Index blockCells{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
constexpr Index ghostCells{_GHOST_CELLS_X_,_GHOST_CELLS_Y_,_GHOST_CELLS_Z_};
constexpr int defaultMarkersPerCell=16, maxMarkersPerCell=256;
// Two populations, ordered GC electrons then full-orbit protons. The
// geometry and physical scales are initialized on each rank from the same
// packet. History and push accumulators below are rank-local until reduced.
inline Index cells{};
inline double h,dt,n0,b0,omegaI,vt[2],amplitude,frequency,decay;
inline Vec flow{},axis{},electric{};
inline int species[2]{-1,-1}, steps, step, fieldStride;
inline std::uint64_t seed, solveDeposit=0;
inline std::vector<double> previousRho;
inline std::array<long double,8> firstPush{};
inline std::array<long double,3> firstCurrent{};
inline std::mutex pushLock;
inline std::vector<Index> modes;
inline FILE* fieldFile=nullptr;
inline FILE* intrinsicFile=nullptr;
// Extensive impulse and work about the launch mean for the five parallel
// force components. Reduced once per completed push, in particle code units.
inline std::array<long double,10> parallelWork{};
inline int markersPerCell=defaultMarkersPerCell, counterStride=512;
inline bool closure=false, terminalFields=false, antitheticParallel=false, combinedFilter=false;
constexpr bool periodicScreen=_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_;
constexpr int interiorGuard=3;
inline std::string filterArm;
namespace SF=FS::SpatialFilter;
inline SF::Settings filterSelection;
inline bool namedFilterCase=false;
bool PlaneSeam() { return filterSelection.kind==SF::Kind::FlatSeam; }
inline Vec exclusionMin{},exclusionMax{};

bool BoundedBody() { return filterSelection.kind==SF::Kind::BoundedBody; }
// Fixture geometry in NORM lengths. The off-centre sphere intersects the
// decomposition planes; its coordinates and radius are exactly representable.
inline Vec sphereCenter{8.125,7.875,4.125};
constexpr double sphereRadius=1.0625;
inline cInternalSphericalData* absorbingBody=nullptr;
inline long long sphereHits[2]{}, initialPlasmaPairs=0;
bool InteriorFilter() { return BoundedBody() || filterArm=="interior" || filterArm=="interior-box" || PlaneSeam(); }
inline int closurePolarization=0;
inline double seedPhase=0, restElectricFraction=0;
inline Vec seedK{}, seedB{}, seedE{};
inline std::vector<long double> closurePush;

void Check(bool ok,const char* reason) {
  if (!ok) exit(__LINE__,__FILE__,reason);
}

double Dot(const Vec& a,const Vec& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

Vec Cross(const Vec& a,const Vec& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

Vec Unit(Vec v) {
  const double norm=std::sqrt(Dot(v,v));
  Check(norm>0 && std::isfinite(norm),"application screen: invalid seed direction");
  for (double& a:v) a/=norm;
  return v;
}

int OptionalInteger(const char* key,int fallback) {
  const char* value=std::getenv(key);
  if (value==nullptr) return fallback;
  const char* end=value+std::strlen(value);
  int parsed=0;
  const auto result=std::from_chars(value,end,parsed);
  Check(result.ec==std::errc{} && result.ptr==end,"application screen: invalid integer environment option");
  return parsed;
}

// Counter-derived draws make the initial sample independent of rank order.
// Sharing positions between species cancels the unperturbed charge exactly
// in real arithmetic. AC noise is measured from the deposited quantities.
double Uniform(std::uint64_t key) {
  key+=0x9e3779b97f4a7c15ULL;
  key=(key^(key>>30))*0xbf58476d1ce4e5b9ULL;
  key=(key^(key>>27))*0x94d049bb133111ebULL;
  key^=key>>31;
  return (static_cast<double>(key>>12)+0.5)*0x1.0p-52;
}

double Normal(std::uint64_t key) {
  // Box-Muller with two distinct counter slots, both strictly inside (0,1).
  return std::sqrt(-2*std::log(Uniform(key)))*std::cos(2*pi*Uniform(key+1));
}

int Wrap(int x,int n) { return (x%n+n)%n; }

int CellID(const Index& x) {
  // Global periodic cell numbering, x fastest. Canonical lower corners
  // share these IDs, including wrapped neighbours in the mass stencil.
  return Wrap(x[0],cells[0])+cells[0]*(Wrap(x[1],cells[1])+cells[1]*Wrap(x[2],cells[2]));
}

int CellCount() { return cells[0]*cells[1]*cells[2]; }

double Phase(const Index& m,const Index& x,double stagger=0) {
  double phase=0;
  for (int d=0;d<3;++d) phase+=double(m[d])*(x[d]+stagger)/cells[d];
  return 2*pi*phase;
}

void AddMode(long double* coefficients,const double* value,const Vec& background,double phase) {
  const double cosine=std::cos(phase), sine=-std::sin(phase);
  for (int d=0;d<3;++d) {
    const long double fluctuation=static_cast<long double>(value[d])-background[d];
    coefficients[2*d]+=cosine*fluctuation;
    coefficients[2*d+1]+=sine*fluctuation;
  }
}

void PrintModes(const char* prefix,const char* label,const std::vector<long double>& local) {
  std::vector<long double> global(local.size());
  MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) for (std::size_t m=0;m<modes.size();++m) {
    std::printf("%s %d %zu",prefix,step,m);
    if (label) std::printf(" %s",label);
    for (int d=0;d<6;++d) std::printf(" %.21Le",global[6*m+d]/CellCount());
    std::putchar('\n');
  }
}

Index BlockOrigin(Block* node) {
  Index origin;
  for (int d=0;d<3;++d) origin[d]=std::lround(node->xmin[d]/h);
  return origin;
}

Index RowIndex(const FS::SpatialFilter::System::cMatrixRow* row) {
  auto x=BlockOrigin(row->node);
  x[0]+=row->i; x[1]+=row->j; x[2]+=row->k;
  return x;
}

template<class Visitor>
void ForOwnedCells(Visitor visit) {
  // Visit each physical centre and its lower corner once. Periodic image
  // blocks and subdomain ghosts contain replicas of these degrees of freedom.
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block || node->Thread!=PIC::ThisThread || node->IsGhostNodeFlag) continue;
    const auto origin=BlockOrigin(node);
    for (int k=0;k<blockCells[2];++k) for (int j=0;j<blockCells[1];++j) for (int i=0;i<blockCells[0];++i)
      visit(node,i,j,k,Index{origin[0]+i,origin[1]+j,origin[2]+k});
  }
}

double Resolution(double*) { return 1.05*std::sqrt(3.0)*h; }
double TimeStep(int,Block*) { return dt; }

// ECSIM stores multiple time levels in the field data buffer. These two
// adapters return the respective buffer bases so the caller can select a level
// using the solver's published byte offsets.
double* Corner(Block* node,int i,int j,int k) {
  return reinterpret_cast<double*>(node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))
      ->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
}

double* Centre(Block* node,int i,int j,int k) {
  return reinterpret_cast<double*>(node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))
      ->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset);
}

// The magnetic-divergence observer is centred on a corner and uses the four
// centre-to-centre differences normal to each face. Each pair is one cell
// wide. The caller must have full eight-centre support (or an independently
// specified boundary closure) and published the current centre field.
double CornerMagneticDivergence(Block* node,int i,int j,int k) {
  double divB=0;
  for (int d=0;d<3;++d) {
    const int a=(d+1)%3, c=(d+2)%3;
    for (int u=0;u<2;++u) for (int v=0;v<2;++v) {
      Index high{i,j,k};
      high[a]-=u; high[c]-=v;
      auto low=high; --low[d];
      divB+=Centre(node,high[0],high[1],high[2])[FS::CurrentBOffset/sizeof(double)+d]
           -Centre(node,low[0],low[1],low[2])[FS::CurrentBOffset/sizeof(double)+d];
    }
  }
  return divB/(4*h);
}


#include "fo_signed_wind.h"

void AddCircular(double* field,Complex value) {
  // Our helicity has b x (ey + i ez) = -i (ey + i ez), for b = +ex.
  field[1]+=value.real();
  field[2]-=value.imag();
}

void ConfigureClosureSeed() {
  // The staggered face-averaged curl has symbol i D x, where
  // D_d = 2 sin(k_d h/2) cos(k_a h/2) cos(k_b h/2)/h.  A seed tangent
  // to both continuous k and discrete D permits a physical and a grid
  // divergence check on the same launch. For collinear normals there
  // are two independent transverse polarizations. Otherwise there is
  // only one such axis and the input sign controls its polarity.
  Vec derivative{};
  for (int d=0;d<3;++d) seedK[d]=2*pi*modes.front()[d]/(h*cells[d]);
  for (int d=0;d<3;++d)
    derivative[d]=2*std::sin(h*seedK[d]/2)*std::cos(h*seedK[(d+1)%3]/2)*std::cos(h*seedK[(d+2)%3]/2)/h;
  const auto kDirection=Unit(seedK), dDirection=Unit(derivative);
  const auto common=Cross(kDirection,dDirection);
  if (Dot(common,common)>1e-24) {
    Check(closurePolarization==1,"application screen: only one common oblique polarization");
    seedB=Unit(common);
  }
  else {
    // Project +z into the transverse plane. For axial k=+kx this is
    // the B0/flow plane (z); the second axis is k_hat x z = -y.
    Vec plane{0,0,1};
    if (std::abs(kDirection[2])>0.9) plane={0,1,0};
    const double normal=Dot(plane,kDirection);
    for (int d=0;d<3;++d) plane[d]-=normal*kDirection[d];
    seedB=Unit(closurePolarization==1 ? plane : Cross(kDirection,plane));
  }
  // Gaussian NORM c_sim=1. Pair every signed magnetic seed and every
  // secondary rest electric seed through E_m = E_r - U x delta B / c.
  // The cold/thermal ion distribution receives no seed-specific velocity
  // perturbation, so the intrinsic curl forcing in the rest solve is real.
  const auto motional=Cross(flow,seedB);
  for (int d=0;d<3;++d) seedE[d]=restElectricFraction*seedB[d]-motional[d]/FS::LightSpeed;
}

extern int gyrophaseStream;
#include "fo_restart_trace.h"

void SetFields() {
  if (RestartTrace::enabled) ++RestartTrace::freshFieldCalls;
  // The test uses a transverse k || B eigenvector. Its field component
  // parallel to k is identically zero, so the discrete corner-to-centre
  // divergence of the seed is zero. Use exp[i(kx - omega*t)] with ring
  // basis e_y+i*e_z. Faraday gives B = (k/omega) e_x cross E, hence a
  // factor -i*k/omega and a spatial shift h/2 at the magnetic centres.
  // The ECSIM history buffers at startup use t=-dt/2 for E and t=-dt
  // for B, consistent with the analytic launch convention.
  const double kx=2*pi/(cells[0]*h);
  const Complex omega(frequency,decay), I(0,1);
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block) continue;
    const auto origin=BlockOrigin(node);
    // A corner has one more legal upper index than a centre on each
    // axis. Testing the index explicitly also avoids aliasing the next
    // row of the flat centre-node table.
    for (int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
      for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
        for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
        const Index index={Wrap(origin[0]+i,cells[0]),Wrap(origin[1]+j,cells[1]),Wrap(origin[2]+k,cells[2])};
        const double x=h*index[0];
        if (node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) {
          auto* row=Corner(node,i,j,k);
          for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
            auto* value=row+offset/sizeof(double);
            std::copy(electric.begin(),electric.end(),value);
            if (SignedWind::enabled) value[0]+=SignedWind::Electric(index[0]);
            if (closure) {
              // At t=0 write the specified leading-order transformed
              // electric state. History is a rigid translation of the
              // same launch at -dt/2. The production Maxwell solve owns
              // the positive-time response from then onward.
              const double history=(offset==FS::CurrentEOffset ? 0.0 : dt/2);
              const double wave=amplitude*b0*std::cos(Phase(modes.front(),index)+seedPhase+history*Dot(seedK,flow));
              for (int d=0;d<3;++d) value[d]+=wave*seedE[d];
            }
            else if (amplitude!=0)
              AddCircular(value,amplitude*b0*std::exp(I*(kx*x+(offset==FS::CurrentEOffset ? 0.0 : dt/2)*omega)));
          }
        }
        if (i<blockCells[0]+ghostCells[0] && j<blockCells[1]+ghostCells[1] && k<blockCells[2]+ghostCells[2] &&
            node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))) {
          auto* row=Centre(node,i,j,k);
          for (int offset:{FS::CurrentBOffset,FS::PrevBOffset}) {
            auto* value=row+offset/sizeof(double);
            for (int d=0;d<3;++d) value[d]=b0*axis[d];
            if (closure) {
              const double history=(offset==FS::CurrentBOffset ? 0.0 : dt);
              const double wave=amplitude*b0*std::cos(Phase(modes.front(),index,0.5)+seedPhase+history*Dot(seedK,flow));
              for (int d=0;d<3;++d) value[d]+=wave*seedB[d];
            }
            else if (amplitude!=0)
              AddCircular(value,-I*kx/omega*amplitude*b0*
                  std::exp(I*(kx*(x+h/2)+(offset==FS::CurrentBOffset ? 0.0 : dt)*omega)));
          }
        }
      }
  }
  if (periodicScreen) PIC::BC::ExternalBoundary::UpdateData();
  else PIC::Mesh::mesh->ParallelBlockDataExchange(); // initial fixture fields only
}

double DistanceSquared(const double* x) {
  double r2=0;
  for (int d=0;d<3;++d) r2+=(x[d]-sphereCenter[d])*(x[d]-sphereCenter[d]);
  return r2;
}

int CollectAtSphere(int spec,long marker,double* x,double* v,double& dt,void* contactBlock,void* surface) {
  namespace Boundary=FS::SphereParticleBoundary;
  Check(surface==absorbingBody,"application screen: wrong registered sphere");
  if (Boundary::Geometry()==Boundary::GeometryModel::Trajectory)
    Check(std::abs(DistanceSquared(x)-sphereRadius*sphereRadius)<1e-12,
          "application screen: mover reported contact off the registered surface");
  const int s=spec==species[0] ? 0 : 1;
  Check(species[s]==spec,"application screen: unknown collected species");
#ifdef AMPS_SW1_PURE_ORBIT
  // 'x' is the first contact and 'v' is the kicked incident velocity on
  // the launch rank. The policy decides and credits absorbed charge before
  // deletion. Return a reflection code immediately so the mover can finish
  // the remaining drift with those same inputs. sphereHits counts collected
  // markers by species; a reflected encounter contributes zero. To compute
  // a physical collection current one must sum signed represented charges
  // over the observation interval, especially with unequal marker weights.
  const int result=FS::SphereParticleBoundary::Interaction(spec,marker,x,v,dt,contactBlock,surface);
  if(result!=_PARTICLE_DELETED_ON_THE_FACE_) return result;
#endif
  std::lock_guard<std::mutex> lock(pushLock);
  ++sphereHits[s];
  return _PARTICLE_DELETED_ON_THE_FACE_;
}

void RegisterScreenSphere() {
  // Register before mesh->init(). The (8,16) angular subdivision belongs to
  // the surface registry. First contact uses the analytic centre/radius;
  // ambipolar admission is indexed by Cartesian contact cell, and retained
  // charge by Cartesian centre-CIC weights. Neither is binned by the
  // angular subdivision. The full Maxwell cells extend through the body.
  cInternalSphericalData::SetGeneralSurfaceMeshParameters(8,16);
  PIC::BC::InternalBoundary::Sphere::Init();
  const auto descriptor=PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere();
  absorbingBody=static_cast<cInternalSphericalData*>(descriptor.BoundaryElement);
  absorbingBody->SetSphereGeometricalParameters(sphereCenter.data(),sphereRadius);
  absorbingBody->ParticleSphereInteraction=CollectAtSphere;
  absorbingBody->InjectionRate=nullptr;
  absorbingBody->InjectionBoundaryCondition=nullptr;
  absorbingBody->localResolution=nullptr;
}

#include "sw1_heating.h"
#include "sw1_continuity.h"
#include "fo_wind_spectral_work.h"
#include "fo_wind_cell_energy.h"
#include "fo_wind_push.h"

void Load() {
  if (RestartTrace::enabled) ++RestartTrace::freshLoadCalls;
  const Complex I(0,1), omega(frequency,decay);
  const double kx=2*pi/(cells[0]*h);
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& cell) {
    // Give each cell a disjoint counter interval and each marker 24
    // slots. The archived 16-marker stream uses exactly 512 slots/cell.
    // An explicit shared stride permits nested draws in a count scan.
    const auto key=seed*0x9e3779b97f4a7c15ULL+std::uint64_t(counterStride)*CellID(cell);
    std::array<Vec,maxMarkersPerCell> ionVelocity{};
    std::array<double,maxMarkersPerCell> electronVelocity{},muDraw{};
    Vec average{};
    double parallelMean=0,muMean=0;
    for (int p=0;p<markersPerCell;++p) {
      for (int d=0;d<3;++d) {
        ionVelocity[p][d]=Normal(key+24*p+4+2*d);
        average[d]+=ionVelocity[p][d]/markersPerCell;
      }
      electronVelocity[p]=Normal(key+24*p+10);
      // Reproduce the archived antithetic-vpar control: the even draw
      // is kept, the odd draw takes its negative, and both receive the
      // usual mean/variance normalization. The independently drawn
      // positions, ion velocities and mu samples keep their counters.
      if (antitheticParallel && p%2==1) electronVelocity[p]=-electronVelocity[p-1];
      parallelMean+=electronVelocity[p]/markersPerCell;
      muDraw[p]=-std::log(Uniform(key+24*p+12));
      muMean+=muDraw[p]/markersPerCell;
    }
    CornerBasis basis;
    if (quietCIC) {
      BalanceThermalCurrent(key,basis,ionVelocity,electronVelocity);
      // The constant is part of the projected basis. The old sample means
      // were computed before projection and must not be subtracted again.
      parallelMean=0; average={};
    }
    // Gram-Schmidt on centred sample columns whitens the 3x3 pressure
    // tensor in each cell. The GC load has a scalar parallel variance
    // and a perpendicular energy <mu |B|> = m_e v_te^2.
    double pVariance=0;
    for (int p=0;p<markersPerCell;++p) {
      auto& v=electronVelocity[p];
      v-=parallelMean;
      pVariance+=v*v/markersPerCell;
    }
    for (int p=0;p<markersPerCell;++p)
      for (int d=0;d<3;++d) ionVelocity[p][d]-=average[d];
    for (int d=0;d<3;++d) {
      for (int previous=0;previous<d;++previous) {
        double covariance=0;
        for (int p=0;p<markersPerCell;++p) covariance+=ionVelocity[p][d]*ionVelocity[p][previous]/markersPerCell;
        for (int p=0;p<markersPerCell;++p) ionVelocity[p][d]-=covariance*ionVelocity[p][previous];
      }
      double variance=0;
      for (int p=0;p<markersPerCell;++p) variance+=ionVelocity[p][d]*ionVelocity[p][d]/markersPerCell;
      Check(variance>0,"application screen: degenerate ion thermal load");
      for (int p=0;p<markersPerCell;++p) ionVelocity[p][d]/=std::sqrt(variance);
    }
    Check(pVariance>0 && muMean>0,"application screen: degenerate electron thermal load");
    std::array<LoadColumn,2> perpendicular;
    if (fullOrbitElectrons) PerpendicularLoad(key,electronVelocity,pVariance,muDraw,basis,perpendicular);
    if (quietCIC) CheckQuietCell(key,cell,ionVelocity,electronVelocity,pVariance,perpendicular);
    const auto electron=FS::Units::ParticleChargeMass(species[0]);
    for (int p=0;p<markersPerCell;++p) {
      double x[3];
      for (int d=0;d<3;++d) {
        double fraction=SignedWind::enabled ? SignedWind::Subcell(p,d) : Uniform(key+24*p+d);
        // The short Dirichlet wiring probe has no particle reservoir.
        // Leave a half-cell flight margin at the outer face; the thermal
        // draws and the marker load in all other cells stay identical.
        if (!periodicScreen && (cell[d]==0 || cell[d]==cells[d]-1)) fraction=0.5;
        x[d]=h*(cell[d]+fraction);
      }
      if (absorbingBody) {
        if (DistanceSquared(x)<=sphereRadius*sphereRadius) continue;
        ++initialPlasmaPairs;
      }
      Vec v{};
      for (int d=0;d<3;++d) v[d]=flow[d]+vt[1]*ionVelocity[p][d];
      if (!closure && amplitude!=0) {
        // Linear cold proton launch, v_1 = i(q_i/m_i) E_1/(omega+Omega_i).
        // Evaluate its phase at x^0 approximated from the stored x^(1/2)
        // and the unperturbed parallel flight. The wave run measures
        // sensitivity to this approximate launch of a warm population.
        const double xAtIntegerTime=x[0]-0.5*dt*v[0];
        AddCircular(v.data(),I*omegaI/b0/(omega+omegaI)*amplitude*b0*std::exp(I*kx*xAtIntegerTime));
      }
      // Give both species equal-and-opposite fractional density changes.
      // Each cell keeps its original velocity sample and all weights stay
      // positive. The standard wind continues to use the normal unit weight.
      double iw=1,ew=1;
      if (SignedWind::enabled) {
        iw=SignedWind::Weight(cell[0],1); ew=SignedWind::Weight(cell[0],-1);
      }
      RestartTrace::Tag(PB::InitiateParticle(x,v.data(),SignedWind::enabled ? &iw : nullptr,&species[1],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node),CellID(cell),p,1);
      const double vParallel=Dot(flow,axis)+vt[0]*electronVelocity[p]/std::sqrt(pVariance);
      // In uniform fields U = (U dot b)b + E x B/|B|^2. Store the GC
      // invariants v_parallel and mu = m_e*v_perp^2/(2|B|) alongside the
      // initial effective drift vector. The production GC mover reads
      // the invariants and computes its own field response.
      for (int d=0;d<3;++d) v[d]=flow[d]+(vParallel-Dot(flow,axis))*axis[d];
      if (fullOrbitElectrons) {
        // axis lies in x-z. e_y and b cross e_y span the plane normal to B.
        v[1]+=vt[0]*perpendicular[0][p];
        v[0]-=vt[0]*axis[2]*perpendicular[1][p];
        v[2]+=vt[0]*axis[0]*perpendicular[1][p];
        RestartTrace::Tag(PB::InitiateParticle(x,v.data(),SignedWind::enabled ? &ew : nullptr,&species[0],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node),CellID(cell),p,0);
        continue;
      }
      const long ptr=PB::InitiateParticle(x,v.data(),nullptr,&species[0],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
      auto* data=PB::GetParticleDataPointer(ptr);
      const double mu=electron.mCode*vt[0]*vt[0]/b0*muDraw[p]/muMean;
      PB::SetVParallel(vParallel,data);
      PB::SetVNormal(std::sqrt(2*mu*b0/electron.mCode),data);
      PB::SetMagneticMoment(mu,data);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
      // D34 needs the previous GC transport velocity for its moving
      // magnetization. At startup evaluate the polarization-free response
      // on the two analytically prescribed magnetic levels and E^0, as in
      // the GCV-10 direction-history fixture. For the unperturbed SW-1
      // smoke this reduces to v_parallel b + E x B/|B|², with db/dt=0.
      namespace GI=PIC::GYROKINETIC::Implicit;
      FS::Magnetization::Stencil stencil;
      FS::Magnetization::BuildStencil(x,node,stencil,species[0]);
      double b[3],prior[3],gradient[3][3],e[3],rate[3],midParallel,transport[3];
      FS::Magnetization::Gather(stencil,FS::CurrentBOffset,b,gradient);
      FS::Magnetization::Gather(stencil,FS::PrevBOffset,prior,nullptr);
      FS::GetGCElectricField(e,x,node,FS::CurrentEOffset);
      GI::cResponse response;
      Check(GI::ComputeTangentDirectionRate(b,prior,dt,rate)==GI::Status::Success &&
          GI::ComputeImplicitResponse(b,gradient,vParallel,mu,electron.qCode,electron.mCode,
            dt,FS::theta,nullptr,false,response,rate)==GI::Status::Success,
          "application screen: invalid initial lagged GC response");
      GI::Evaluate(response,e,midParallel,transport);
      PIC::GYROKINETIC::Dbdt::CommitGCVelocity(data,transport);
#endif
    }
  });
}

#ifndef AMPS_SW1_PURE_ORBIT
void MeasureParallelWork(long ptr,const double* position,const double* mid,const Block* block,
                         double weight,double q,double mass) {
  // At RecordPush the old invariants still reside in the marker, B^n is the
  // previous buffer, and mid is the actual velocity used by the field solve.
  // The GC response gives b·mid = v_parallel,mid and
  //   m Delta v_parallel / dt = q H·E_theta - mu H·grad|B| - m v_old H·sdot,
  //   H = B*/B*par. Split the electric force into the uniform initial E,
  //   the fluctuating E along b, and the remaining (H-b) contribution.
  // Re-gather fields through the same particle-facing operator (raw or F).
  // Compare with the measured stored velocity at the next state offline.
  namespace GI=PIC::GYROKINETIC::Implicit;
  Vec x{position[0],position[1],position[2]},b{},e{},rate{};
  double grad[3][3];
  auto* node=const_cast<Block*>(block); // AMPS gather API takes a mutable block handle.
  FS::GetGCMagneticFieldAndGradient(b.data(),grad,x.data(),node,FS::PrevBOffset);
  FS::GetGCElectricField(e.data(),x.data(),node,FS::OffsetE_HalfTimeStep);
  GI::cLocalGeometry g;
  Check(GI::ComputeLocalGeometry(b.data(),grad,g)==GI::Status::Success,"application screen: invalid push work geometry");
  auto* marker=PB::GetParticleDataPointer(ptr);
  const double v=PB::GetVParallel(marker),mu=PB::GetMagneticMoment(marker);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  PIC::GYROKINETIC::Dbdt::ReadPreparedDirectionRate(marker,rate.data());
#endif
  Vec star{};
  double denominator=0,midParallel=0;
  for (int d=0;d<3;++d) {
    star[d]=b[d]+mass*v/q*g.curl_b[d];
    denominator+=g.b[d]*star[d];
    midParallel+=g.b[d]*mid[d];
  }
  Check(denominator>0,"application screen: push work sampled a different GC state");
  std::array<long double,5> force{};
  for (int d=0;d<3;++d) {
    const double H=star[d]/denominator;
    force[0]+=q*g.b[d]*electric[d];
    force[1]+=q*g.b[d]*(e[d]-electric[d]);
    force[2]+=q*(H-g.b[d])*e[d];
    force[3]-=mu*H*g.grad_absB[d];
    force[4]-=mass*v*H*rate[d];
  }
  const double peculiar=midParallel-Dot(flow,axis);
  std::lock_guard<std::mutex> lock(pushLock);
  if (!workGrid.empty()) ScatterParallelForce(position,g.b,weight*q,midParallel);
  for (int j=0;j<5;++j) {
    const long double impulse=dt*weight*force[j];
    parallelWork[j]+=impulse;
    parallelWork[5+j]+=impulse*peculiar;
  }
}

void FirstPush(std::uint64_t deposit,Obs::PushKind kind,long ptr,int spec,const double* x,const double* mid,const Block* node) {
  // The solve and the push must refer to the same deposit generation.
  // The first step also scores the integrated current. In the periodic
  // integral curl(M) drops out, whereas the modal comparison below
  // records only the velocity current and needs the separate J_M.
  if (step!=1 && !closure && !intrinsicFile && !fullOrbitElectrons) return;
  Check(deposit==solveDeposit && deposit!=0,"application screen: push/solve deposit mismatch");
  const int s=(spec==species[0] ? 0 : 1);
  Check(spec==species[s] && (kind==Obs::PushKind::GuidingCenter)==(s==0 && !fullOrbitElectrons),"application screen: mover dispatch mismatch");
  const auto unit=FS::Units::ParticleChargeMass(spec);
  const double weight=node->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(ptr));
  if (SignedWind::enabled) SignedWind::SamplePush(s,x[0],weight*unit.qCode,mid);
  if (SpectralWork::enabled) SpectralWork::Push(x,s,weight*unit.qCode,mid);
  if (fullOrbitElectrons && s==0) {
    Vec position{x[0],x[1],x[2]},e{};
    FS::GetGCElectricField(e.data(),position.data(),const_cast<Block*>(node),FS::OffsetE_HalfTimeStep);
    std::lock_guard<std::mutex> lock(pushLock);
    orbitWork+=weight*unit.qCode*dt*(mid[0]*e[0]+mid[1]*e[1]+mid[2]*e[2]);
  }
  if (!Continuity::grid.empty()) {
    std::lock_guard<std::mutex> lock(pushLock);
    Continuity::Scatter(x,s,weight*unit.qCode,mid);
  }
  if (intrinsicFile && s==0) MeasureParallelWork(ptr,x,mid,node,weight,unit.qCode,unit.mCode);
  if (step==1) {
    std::lock_guard<std::mutex> lock(pushLock);
    for (int d=0;d<3;++d) firstPush[3*s+d]+=static_cast<long double>(unit.qCode*weight)*mid[d];
    ++firstPush[6+s];
  }
  if (!closure) return;

  // Modal witness from the production midpoint velocity and its original
  // position X^{n+1/2}. Project the CIC scatter on corners directly:
  //   sum_g W_g(X) exp(-ik.x_g) = exp(-ik.x_lo) prod_d (1-f_d+f_d exp(-ik_d h)).
  // This measures J_v per species. It excludes the independent J_M scatter
  // and does not separately identify Jhat_v and M Etheta.
  Index lower{};
  Vec fraction{};
  for (int d=0;d<3;++d) {
    lower[d]=std::floor(x[d]/h);
    fraction[d]=x[d]/h-lower[d];
  }
  const double chargeDensity=unit.qCode*weight/(h*h*h);
  for (std::size_t m=0;m<modes.size();++m) {
    Complex coefficient=std::polar(1.0,-Phase(modes[m],lower));
    for (int d=0;d<3;++d)
      coefficient*=1-fraction[d]+fraction[d]*std::polar(1.0,-2*pi*modes[m][d]/cells[d]);
    std::lock_guard<std::mutex> lock(pushLock);
    for (int d=0;d<3;++d) {
      closurePush[12*m+6*s+2*d]+=static_cast<long double>(chargeDensity)*mid[d]*coefficient.real();
      closurePush[12*m+6*s+2*d+1]+=static_cast<long double>(chargeDensity)*mid[d]*coefficient.imag();
    }
  }
}

// A separate direct-convolution audit of the filtered response. Each value
// carries a magnitude majorant obtained by propagating absolute input and
// coefficient values through the same arithmetic graph. For y=F M F x,
// this is |F| |M| |F| |x|, which also bounds cancellation inside any pass.
struct AuditedGrid {
  std::vector<long double> value,majorant;
  explicit AuditedGrid(std::size_t size):value(size),majorant(size) {}
};

long double AuditCompactTap(const Index& offset) {
  constexpr double once[]={0,0.25,0.5,0.25,0};
  constexpr double twice[]={0.0625,0.25,0.375,0.25,0.0625};
  long double one=1,two=1;
  for (int d=0;d<3;++d) {
    const int wrapped=Wrap(offset[d]+2,cells[d]);
    if (wrapped>=5) return 0;
    one*=once[wrapped];
    two*=twice[wrapped];
  }
  return 2*one-two;
}

AuditedGrid AuditCompactFilter(const AuditedGrid& input) {
  // Tensor products of [1/4,1/2,1/4] and its self-convolution have
  // exact dyadic coefficients. The direct 125-tap evaluation is distinct
  // from the production separable two-pass difference implementation.
  std::array<long double,125> taps{};
  for (int dz=0;dz<5;++dz) for (int dy=0;dy<5;++dy) for (int dx=0;dx<5;++dx)
    taps[dx+5*dy+25*dz]=AuditCompactTap({dx-2,dy-2,dz-2});
  AuditedGrid output(input.value.size());
  ForOwnedCells([&](Block*,int,int,int,const Index& x) {
    const int target=3*CellID(x);
    for (int dz=0;dz<5;++dz) for (int dy=0;dy<5;++dy) for (int dx=0;dx<5;++dx) {
      const long double tap=taps[dx+5*dy+25*dz];
      const int from=3*CellID({x[0]+dx-2,x[1]+dy-2,x[2]+dz-2});
      for (int d=0;d<3;++d) {
        output.value[target+d]+=tap*input.value[from+d];
        output.majorant[target+d]+=std::abs(tap)*input.majorant[from+d];
      }
    }
  });
  // Exactly one rank supplies each physical row. A sum with the other
  // ranks' zero entries adds no rounding to that row.
  MPI_Allreduce(MPI_IN_PLACE,output.value.data(),output.value.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,output.majorant.data(),output.majorant.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return output;
}

bool AuditSiteActive(const Index& x,bool magnetic) {
  if (PlaneSeam()) return true;
  if (BoundedBody()) {
    Vec point;
    for (int d=0;d<3;++d) {
      const double lattice=x[d]+0.5*magnetic;
      if (lattice<=1 || lattice>=cells[d]-1) return false;
      point[d]=h*lattice;
    }
    return !absorbingBody || DistanceSquared(point.data())>sphereRadius*sphereRadius;
  }
  bool protectedBox=filterArm=="interior-box";
  for (int d=0;d<3;++d) {
    const int position=2*x[d]+int(magnetic);
    if (position<=2*interiorGuard || position>=2*(cells[d]-interiorGuard)) return false;
    const double physical=0.5*h*position;
    protectedBox=protectedBox && physical>=exclusionMin[d]-interiorGuard*h && physical<=exclusionMax[d]+interiorGuard*h;
  }
  return !protectedBox;
}

// Independent row construction for the non-periodic coupling oracle. Enumerate
// the cubes incident on the destination. Detect intersection by the roots of
// |a+t(b-a)-c|²=R². The production builder instead visits each cube once
// and clips each undirected link by its closest approach to the sphere.
using BodyAuditRow=std::array<long double,27>;
const std::vector<BodyAuditRow>& BodyAuditRows(bool magnetic) {
  static std::vector<BodyAuditRow> cache[2];
  auto& rows=cache[int(magnetic)];
  if (!rows.empty()) return rows;
  rows.resize(CellCount());
  for (int k=0;k<cells[2];++k) for (int j=0;j<cells[1];++j) for (int i=0;i<cells[0];++i) {
    const Index x{i,j,k};
    if (!AuditSiteActive(x,magnetic)) continue;
    auto& row=rows[CellID(x)];
    for (int cube=0;cube<8;++cube) {
      const Index lo{i-(cube&1),j-((cube>>1)&1),k-(cube>>2)};
      Index corner[8];
      int free=0;
      for (int v=0;v<8;++v) {
        corner[v]={lo[0]+(v&1),lo[1]+((v>>1)&1),lo[2]+(v>>2)};
        free+=AuditSiteActive(corner[v],magnetic);
      }
      for (const auto& y:corner) {
        if (y==x || !AuditSiteActive(y,magnetic)) continue;
        long double a=0,b=0,c=-sphereRadius*sphereRadius;
        for (int d=0;d<3;++d) {
          const long double p=h*(x[d]+0.5*magnetic)-sphereCenter[d], v=h*(y[d]-x[d]);
          a+=v*v; b+=p*v; c+=p*p;
        }
        const long double disc=b*b-a*c;
        if (absorbingBody && disc>=0 && -b+std::sqrt(disc)>=0 && -b-std::sqrt(disc)<=a) continue;
        const int slot=13+y[0]-i+3*(y[1]-j)+9*(y[2]-k);
        row[slot]+=1.0L/(8*free);
      }
    }
  }
  return rows;
}

AuditedGrid AuditInteriorBinomial(const AuditedGrid& input,bool magnetic) {
  // Independent row-sum form in extended precision. Clipped taps increase
  // the central coefficient. No production graph or scratch buffer is read.
  AuditedGrid output(input.value.size());
  ForOwnedCells([&](Block*,int,int,int,const Index& x) {
    const int to=3*CellID(x);
    if (PlaneSeam()) {
      const int normal=static_cast<int>(filterSelection.axis);
      // Independently enumerate the eight cubes incident on x. Each
      // receives 1/8 of x's site volume. Divide its share equally among
      // its surviving vertices (4 at the seam, 8 elsewhere). CellID
      // wraps tangential indices. Cut normal links before the lookup.
      // This evaluates the proposed cube construction directly, without
      // sharing the production axis sweeps or their boundary coefficients.
      for (int q=0;q<8;++q) {
        const Index base{x[0]-(q&1),x[1]-((q>>1)&1),x[2]-((q>>2)&1)};
        const int count=(base[normal]<0 || base[normal]+1==cells[normal]) ? 4 : 8;
        const long double tap=1.0L/(8*count);
        for (int v=0;v<8;++v) {
          const Index y{base[0]+(v&1),base[1]+((v>>1)&1),base[2]+((v>>2)&1)};
          if (y[normal]<0 || y[normal]>=cells[normal]) continue;
          const int from=3*CellID(y);
          for (int d=0;d<3;++d) {
            output.value[to+d]+=tap*input.value[from+d];
            output.majorant[to+d]+=tap*input.majorant[from+d];
          }
        }
      }
      return;
    }
    long double diagonal=1;
    if (AuditSiteActive(x,magnetic)) {
      for (int k=-1;k<=1;++k) for (int j=-1;j<=1;++j) for (int i=-1;i<=1;++i) {
        if (!(i||j||k)) continue;
        const Index y{x[0]+i,x[1]+j,x[2]+k};
        if (!AuditSiteActive(y,magnetic)) continue;
        const long double tap=BoundedBody() ? BodyAuditRows(magnetic)[CellID(x)][13+i+3*j+9*k]
              : std::ldexp(1.0L,-3-int(i!=0)-int(j!=0)-int(k!=0));
        diagonal-=tap;
        const int from=3*CellID(y);
        for (int d=0;d<3;++d) {
          output.value[to+d]+=tap*input.value[from+d];
          output.majorant[to+d]+=tap*input.majorant[from+d];
        }
      }
    }
    for (int d=0;d<3;++d) {
      output.value[to+d]+=diagonal*input.value[to+d];
      output.majorant[to+d]+=diagonal*input.majorant[to+d];
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,output.value.data(),output.value.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,output.majorant.data(),output.majorant.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return output;
}

AuditedGrid AuditFilter(const AuditedGrid& input,bool magnetic=false) {
  if (!InteriorFilter()) return AuditCompactFilter(input);
  auto once=AuditInteriorBinomial(input,magnetic);
  const auto twice=AuditInteriorBinomial(once,magnetic);
  for (std::size_t i=0;i<once.value.size();++i) {
    once.value[i]=2*once.value[i]-twice.value[i];
    once.majorant[i]=2*once.majorant[i]+twice.majorant[i];
  }
  return once;
}

AuditedGrid AuditMass(const AuditedGrid& input,bool includeExplicitCurrent,int highFaceOffset=-1) {
  AuditedGrid mass(3*CellCount());
  constexpr int shift[]={0,-1,1};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* data=Corner(node,i,j,k);
    const auto* coefficients=data+FS::MassMatrixOffsetIndex;
    const int target=3*CellID(x);
    if (includeExplicitCurrent) for (int p=0;p<3;++p) {
      mass.value[target+p]=data[FS::JxOffsetIndex+p];
      mass.majorant[target+p]=std::abs(mass.value[target+p]);
    }
    for (int dz=0;dz<3;++dz) for (int dy=0;dy<3;++dy) for (int dx=0;dx<3;++dx) {
      const int n=dx+3*dy+9*dz;
      const Index y{x[0]+shift[dx],x[1]+shift[dy],x[2]+shift[dz]};
      const bool highFace=!periodicScreen && (y[0]>=cells[0] || y[1]>=cells[1] || y[2]>=cells[2]);
      if (!periodicScreen && (std::min({y[0],y[1],y[2]})<0 || (highFace && highFaceOffset<0))) continue;
      const int from=3*CellID(y);
      const double* prescribed=highFace ? Corner(node,i+shift[dx],j+shift[dy],k+shift[dz])+highFaceOffset/sizeof(double) : nullptr;
      for (int p=0;p<3;++p) for (int q=0;q<3;++q) {
        const long double m=coefficients[FS::MassMatrixOffsetTable[p][27*q+n]];
        const long double e=prescribed ? static_cast<long double>(FS::E_conv)*prescribed[q] : input.value[from+q];
        const long double scale=prescribed ? std::abs(e) : input.majorant[from+q];
        mass.value[target+p]+=m*e;
        mass.majorant[target+p]+=std::abs(m)*scale;
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,mass.value.data(),mass.value.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,mass.majorant.data(),mass.majorant.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return mass;
}

void AuditCollectInput(AuditedGrid& input) {
  MPI_Allreduce(MPI_IN_PLACE,input.value.data(),input.value.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (std::size_t i=0;i<input.value.size();++i) input.majorant[i]=std::abs(input.value[i]);
}

AuditedGrid AuditCentreMoment() {
  AuditedGrid moment(3*CellCount());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* m=FS::Magnetization::MomentSlot(node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k)));
    for (int d=0;d<3;++d) {
      moment.value[3*CellID(x)+d]=m[d];
      if constexpr (FS::Magnetization::MomentComponents==6) moment.value[3*CellID(x)+d]+=m[3+d];
    }
  });
  AuditCollectInput(moment);
  return moment;
}

AuditedGrid AuditMomentCurrent(const AuditedGrid& moment) {
  // Gather incident cell moments at each vertex with the signed
  // face-averaged difference. This is independent of AddCellCurrent and
  // the production traversal that scatters each centre to eight corners.
  AuditedGrid current(3*CellCount());
  const long double scale=FS::LightSpeed/(4*static_cast<long double>(h)*FS::length_conv);
  ForOwnedCells([&](Block*,int,int,int,const Index& x) {
    const int to=3*CellID(x);
    for (int z=0;z<2;++z) for (int y=0;y<2;++y) for (int i=0;i<2;++i) {
      const Index q{x[0]-i,x[1]-y,x[2]-z};
      if (!periodicScreen && std::min({q[0],q[1],q[2]})<0) continue;
      const int from=3*CellID(q);
      const int sign[3]={2*i-1,2*y-1,2*z-1};
      for (int d=0;d<3;++d) {
        const int a=(d+1)%3,b=(d+2)%3;
        current.value[to+d]+=scale*(sign[b]*moment.value[from+a]-sign[a]*moment.value[from+b]);
        current.majorant[to+d]+=scale*(moment.majorant[from+a]+moment.majorant[from+b]);
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,current.value.data(),current.value.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,current.majorant.data(),current.majorant.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return current;
}

void CheckInteriorCoupling() {
  AuditedGrid oldElectric(3*CellCount()),midElectric(3*CellCount());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* e=Corner(node,i,j,k);
    for (int d=0;d<3;++d) {
      oldElectric.value[3*CellID(x)+d]=static_cast<long double>(FS::E_conv)*e[FS::CurrentEOffset/sizeof(double)+d];
      midElectric.value[3*CellID(x)+d]=static_cast<long double>(FS::E_conv)*e[FS::OffsetE_HalfTimeStep/sizeof(double)+d];
    }
  });
  AuditCollectInput(oldElectric);
  AuditCollectInput(midElectric);
  const auto moment=AuditCentreMoment();
  const auto rawMag=AuditMomentCurrent(moment);
  const auto matchedMag=AuditMomentCurrent(AuditFilter(moment,true));
  const auto commutedMag=AuditFilter(rawMag);
  const auto native=AuditMass(oldElectric,true);
  auto velocity=AuditMass(AuditFilter(oldElectric),true);
  for (std::size_t n=0;n<velocity.value.size();++n) {
    velocity.value[n]-=rawMag.value[n];
    velocity.majorant[n]+=rawMag.majorant[n];
  }
  const auto matched=AuditFilter(velocity);
  const auto filteredMid=AuditFilter(midElectric);
  const auto rawMid=AuditMass(filteredMid,true,FS::OffsetE_HalfTimeStep);
  const long double beta=4*static_cast<long double>(Pi)*FS::theta*FS::dtTotal;
  const auto* system=FS::Solver;
  std::array<long double,3> localRhs{},globalRhs{};
  for (int i=0;i<system->MatrixRowTableLength;++i) {
    const auto* row=system->MatrixRowTable[i];
    const int n=3*CellID(RowIndex(row))+row->iVar;
    long double base=0,scale=0;
    const auto accumulate=[&](const FS::RhsEntry& support) {
      const long double term=static_cast<long double>(support.coeff)*FS::SampleRhsScalar(support);
      base+=term;
      scale+=std::abs(term);
    };
    for (const auto& support:row->support_center_vector) accumulate(support);
    for (const auto& support:row->support_corner_vector) accumulate(support);
    const bool particleRow=std::any_of(row->support_corner_vector.begin(),row->support_corner_vector.end(),
        [](const FS::RhsEntry& support) { return support.quantity==FS::RhsEntry::Quantity::J; });
    const long double change=particleRow ? beta*(matched.value[n]+matchedMag.value[n]-native.value[n]) : 0;
    const long double stored=system->SubdomainPartialRHS[i];
    localRhs[0]=std::max(localRhs[0],std::abs(stored-(base-change)));
    localRhs[1]=std::max(localRhs[1],scale+std::abs(stored)+beta*(matched.majorant[n]+matchedMag.majorant[n]+native.majorant[n]));
    // Plant the periodic commutation at the mask. The reference must see
    // the wrong magnetization current even when its full-volume sum is zero.
    if (particleRow) localRhs[2]=std::max(localRhs[2],std::abs(beta*(commutedMag.value[n]-matchedMag.value[n])));
  }
  MPI_Allreduce(localRhs.data(),globalRhs.data(),3,MPI_LONG_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  const long double rhsBound=4096*std::numeric_limits<double>::epsilon()*globalRhs[1];
  Check(globalRhs[0]<=rhsBound && globalRhs[2]>100*rhsBound,
      "application screen: interior RHS or wrong-order magnetic scatter control failed");

  std::array<long double,5> local{},global{};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    const auto* f=FS::SpatialFilter::Electric(corner->GetAssociatedDataBufferPointer(),FS::OffsetE_HalfTimeStep);
    double raw[3],visible[3];
    Check(FS::SpatialFilter::RawMidpointCurrent(corner,raw) && FS::SpatialFilter::FieldVisibleCurrent(corner,visible),
        "application screen: missing interior midpoint currents");
    for (int d=0;d<3;++d) {
      const int n=3*CellID(x)+d;
      const long double e=midElectric.value[n],ef=static_cast<long double>(FS::E_conv)*f[d];
      Check(std::abs(ef-filteredMid.value[n])<=128*std::numeric_limits<double>::epsilon()*filteredMid.majorant[n],
          "application screen: wrong interior electric gather");
      Check(std::abs(raw[d]-rawMid.value[n])<=256*std::numeric_limits<double>::epsilon()*rawMid.majorant[n],
          "application screen: interior midpoint current omitted a native column");
      if (!AuditSiteActive(x,false)) Check(e==ef,"application screen: protected electric gather changed");
      // Score the additional work relative to native ECSIM. The full
      // magnetic transpose correction has compact support, so high-face
      // degrees of freedom add zero to this difference in the bounded arm.
      const long double v=raw[d]-rawMag.value[n];
      const long double deltaM=matchedMag.value[n]-rawMag.value[n];
      local[0]+=e*(static_cast<long double>(visible[d])-raw[d]);
      local[1]+=(ef-e)*v+e*deltaM;
      local[2]+=e*(commutedMag.value[n]-matchedMag.value[n]);
      local[3]+=e*e;
      local[4]+=v*v+static_cast<long double>(raw[d])*raw[d]+matchedMag.majorant[n]*matchedMag.majorant[n];
    }
  });
  MPI_Allreduce(local.data(),global.data(),5,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  const long double volume=static_cast<long double>(h)*h*h;
  const long double defect=volume*std::abs(global[0]-global[1]);
  const long double workBound=1024*std::numeric_limits<double>::epsilon()*volume*std::sqrt(global[3]*global[4]);
  Check(defect<=workBound,"application screen: interior coupling work mismatch");
  if (PIC::ThisThread==0) {
    std::printf("APP_FILTER_RHS %d %.21Le %.21Le %.21Le\n",step,globalRhs[0],rhsBound,globalRhs[2]);
    std::printf("APP_FILTER_WORK %d %.21Le %.21Le %.21Le\n",step,defect,workBound,volume*std::abs(global[2]));
  }
}

AuditedGrid AuditFilteredMass(const double* solution) {
  AuditedGrid unknown(3*CellCount());
  auto* solver=FS::Solver;
  for (int r=0;r<solver->MatrixRowTableLength;++r) {
    const auto* row=solver->MatrixRowTable[r];
    const int d=row->iVar;
    const double value=solution[3*row->CornerNode->LinearSolverUnknownVectorIndex+d];
    unknown.value[3*CellID(RowIndex(row))+d]=value;
  }
  AuditCollectInput(unknown);
  auto result=AuditFilter(AuditMass(AuditFilter(unknown),false));
  if (InteriorFilter()) {
    const auto native=AuditMass(unknown,false);
    for (std::size_t i=0;i<result.value.size();++i) {
      result.value[i]-=native.value[i];
      result.majorant[i]+=native.majorant[i];
    }
  }
  return result;
}

void CheckFilteredRhs() {
  // The residual alone could certify the wrong source b. At AfterSolve,
  // the raw integer E and B still belong to the step's assembly. Replay
  // the particle term from the canonical E^n, Jhat and deposited M:
  // b = b_vac - beta F^T [Jhat + M F E^n_G], beta = 4*pi*theta*dt.
  // Use the native vacuum supports for b_vac and an independent direct
  // 125-tap periodic filter on both sides of the raw particle response.
  AuditedGrid oldElectric(3*CellCount());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* e=Corner(node,i,j,k)+FS::CurrentEOffset/sizeof(double);
    for (int d=0;d<3;++d) oldElectric.value[3*CellID(x)+d]=static_cast<long double>(FS::E_conv)*e[d];
  });
  AuditCollectInput(oldElectric);
  const auto reference=AuditCompactFilter(AuditMass(AuditCompactFilter(oldElectric),true));
  const auto unfiltered=AuditMass(oldElectric,true);
  const long double beta=4*static_cast<long double>(Pi)*FS::theta*FS::dtTotal;
  using Quantity=FS::RhsEntry::Quantity;
  const auto* system=FS::Solver;
  std::array<long double,3> local{},global{};
  for (int i=0;i<system->MatrixRowTableLength;++i) {
    const auto* row=system->MatrixRowTable[i];
    long double vacuum=0,scale=0;
    const auto addVacuum=[&](const FS::RhsEntry& support) {
      const long double term=static_cast<long double>(support.coeff)*FS::SampleRhsScalar(support);
      vacuum+=term;
      scale+=std::abs(term);
    };
    for (const auto& support:row->support_center_vector) addVacuum(support);
    for (const auto& support:row->support_corner_vector)
      if (support.quantity==Quantity::E) addVacuum(support);
    const int index=3*CellID(RowIndex(row))+row->iVar;
    const long double stored=system->SubdomainPartialRHS[i];
    const long double error=std::abs(stored-(vacuum-beta*reference.value[index]));
    Check(std::isfinite(error),"application screen: nonfinite filtered RHS audit");
    local[0]=std::max(local[0],error);
    local[1]=std::max(local[1],scale+std::abs(beta)*reference.majorant[index]+std::abs(stored));
    local[2]=std::max(local[2],std::abs(stored-(vacuum-beta*unfiltered.value[index])));
  }
  MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  // Budget products, sums and intermediate roundoff in the two F passes,
  // the 81-term response and the vacuum sum. The omitted-filter control
  // must be separated from arithmetic by at least two orders of magnitude.
  const long double bound=2048*std::numeric_limits<double>::epsilon()*global[1];
  if (PIC::ThisThread==0) std::printf("APP_FILTER_RHS %d %.21Le %.21Le %.21Le\n",step,global[0],bound,global[2]);
  Check(global[0]<=bound && global[2]>100*bound,"application screen: filtered RHS or planted control failed");
}

void CheckFilteredWork() {
  // Periodic transpose identity for the actual midpoint field and current:
  // <E_theta, J_field> = <F E_theta, J_raw>, J_field = F^T J_raw.
  // J_raw includes the already-assembled magnetization curl. The identity
  // tests the total work rate in the field solve; the GC particle-energy
  // ledger must separately check its kinetic and magnetization channels.
  std::array<long double,5> local{},global{};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index&) {
    auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    const auto* e=Corner(node,i,j,k)+FS::OffsetE_HalfTimeStep/sizeof(double);
    const auto* f=FS::SpatialFilter::Electric(corner->GetAssociatedDataBufferPointer(),FS::OffsetE_HalfTimeStep);
    double raw[3],visible[3];
    Check(f && FS::SpatialFilter::RawMidpointCurrent(corner,raw) &&
        FS::SpatialFilter::FieldVisibleCurrent(corner,visible),
        "application screen: missing midpoint coupling work data");
    for (int d=0;d<3;++d) {
      const long double gridField=static_cast<long double>(FS::E_conv)*e[d];
      const long double filteredField=static_cast<long double>(FS::E_conv)*f[d];
      local[0]+=gridField*visible[d];
      local[1]+=filteredField*raw[d];
      local[2]+=gridField*raw[d];
      local[3]+=gridField*gridField;
      local[4]+=static_cast<long double>(raw[d])*raw[d];
    }
  });
  MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // Cauchy-Schwarz provides the absolute dot-product scale even when
  // the net work cancels. F and both S passes have spectral norm at
  // most one. Allow for the rounded separable passes and the global sum.
  const long double volume=static_cast<long double>(h)*h*h;
  const long double epsilon=std::numeric_limits<double>::epsilon();
  const long double sumPad=8*(3*static_cast<long double>(CellCount())+PIC::nTotalThreads+1)
      *std::numeric_limits<long double>::epsilon();
  const long double bound=(256*epsilon+sumPad)*volume*std::sqrt(global[3]*global[4]);
  const long double defect=volume*std::abs(global[0]-global[1]);
  const long double omittedTranspose=volume*std::abs(global[2]-global[1]);
  if (PIC::ThisThread==0)
    std::printf("APP_FILTER_WORK %d %.21Le %.21Le %.21Le\n",step,defect,bound,omittedTranspose);
  Check(std::isfinite(defect) && defect<=bound,"application screen: filtered coupling work mismatch");
}

void CheckFilteredDiagonal() {
  // Independent diagonal witness at the periodic seam g=(0,0,0).
  // Compute the 3x3 block sum_{q,r} F(q-g) M_{q,r} F(r-g) from all
  // deposited rows that touch it. This checks the actual preconditioner
  // diagonal against the wrapped, nonsymmetrized ECSIM mass response.
  std::array<long double,27> local{},global{};
  unsigned terms=0,globalTerms=0;
  int owner=0,globalOwner=0;
  constexpr int shift[]={0,-1,1};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const long double left=AuditCompactTap(x);
    if (left==0) return;
    const auto* coefficients=Corner(node,i,j,k)+FS::MassMatrixOffsetIndex;
    if (x==Index{}) {
      double actual[9];
      Check(FS::SpatialFilter::MassDiagonal(node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k)),actual),
          "application screen: missing preconditioner diagonal");
      std::copy_n(actual,9,local.data()+18);
      ++owner;
    }
    for (int dz=0;dz<3;++dz) for (int dy=0;dy<3;++dy) for (int dx=0;dx<3;++dx) {
      const long double tap=left*AuditCompactTap({x[0]+shift[dx],x[1]+shift[dy],x[2]+shift[dz]});
      if (tap==0) continue;
      const int n=dx+3*dy+9*dz;
      for (int p=0;p<3;++p) for (int q=0;q<3;++q) {
        const long double term=tap*coefficients[FS::MassMatrixOffsetTable[p][27*q+n]];
        local[3*p+q]+=term;
        local[9+3*p+q]+=std::abs(term);
      }
      ++terms;
    }
  });
  MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&terms,&globalTerms,1,MPI_UNSIGNED,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&owner,&globalOwner,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(globalOwner==1 && globalTerms>0,"application screen: missing periodic seam diagonal terms");
  // A sum of n coefficient products incurs at most gamma_{2n} times
  // the absolute sum in the production double implementation. Include
  // its rank reduction and the independent extended-precision check.
  const long double gamma=8*(globalTerms+PIC::nTotalThreads+1)*std::numeric_limits<double>::epsilon();
  long double maxError=0, maxRatio=0;
  for (int i=0;i<9;++i) {
    const long double error=std::abs(global[18+i]-global[i]);
    const long double limit=gamma*global[9+i];
    Check(std::isfinite(error) && error<=limit,"application screen: combined preconditioner diagonal mismatch");
    maxError=std::max(maxError,error);
    if (limit>0) maxRatio=std::max(maxRatio,error/limit);
  }
  if (PIC::ThisThread==0) std::printf("APP_FILTER_DIAGONAL %d %.21Le %.21Le %u\n",step,maxError,maxRatio,globalTerms);
}

void CheckReturnedSolve() {
  static_assert(std::numeric_limits<long double>::digits>=64,
      "application residual audit requires extended precision");
  Check(std::fegetround()==FE_TONEAREST,"application screen: unsupported residual arithmetic");
  const char* rhsAudit=std::getenv("AMPS_SCREEN_FILTER_AUDIT_RHS");
  if (rhsAudit) Check(combinedFilter && std::strcmp(rhsAudit,"1")==0,
      "application screen: RHS audit requires an active filter");
  if (rhsAudit || (namedFilterCase && combinedFilter)) {
    if (InteriorFilter()) CheckInteriorCoupling();
    else {
      CheckFilteredRhs();
      CheckFilteredWork();
    }
  }
  auto* solver=FS::Solver;
  double* solution=solver->SubdomainPartialUnknownsVector;
  const double* rhs=solver->SubdomainPartialRHS;
  double** neighbours=nullptr;
  // Replay b-A*x on the original assembled equations and returned
  // unknown. Do not reconstruct x from rounded stored E or use the
  // Krylov solver's preconditioned residual. The halo columns here
  // are those of the unknown vector, separate from the field buffers.
  solver->ExchangeIntermediateUnknownsData(solution,neighbours);
  const auto filtered=combinedFilter ? AuditFilteredMass(solution) : AuditedGrid(0);
  const long double beta=4*Pi*FS::dtTotal*FS::theta;
  constexpr long double epsilon=std::numeric_limits<long double>::epsilon();
  long double local[2]{},global[2]{};
  for (int i=0;i<solver->MatrixRowTableLength;++i) {
    const auto* row=solver->MatrixRowTable[i];
    long double residual=rhs[i], scale=std::abs(residual);
    for (int j=0;j<row->nNonZeroElements;++j) {
      const auto& e=row->ElementDataTable[j];
      const auto* x=e.Thread==PIC::ThisThread ? solution : neighbours[e.Thread];
      const long double product=static_cast<long double>(e.MatrixElementValue)*x[3*e.UnknownVectorIndex+e.iVar];
      residual-=product;
      scale+=std::abs(product);
    }
    // A row's product/sum rounding is bounded by gamma_{2m+1} times
    // the absolute sum. The factor below also covers rounding in scale
    // and in computing the row endpoint, in the supported SW-1 range.
    long double bound=(2*row->nNonZeroElements+10)*epsilon*scale;
    if (combinedFilter) {
      // Native assembled rows omit the matrix-free mass in this arm.
      // Replay b - (A_vac + beta F M F) x against the original RHS.
      // The absolute dot-product majorant covers two 125-term FIRs
      // and one 81-term mass row. The 1024-epsilon allowance exceeds
      // gamma_{2(125+81+125)+1}, including the positive majorant's
      // roundoff and the final multiply/subtraction below.
      const int index=3*CellID(RowIndex(row))+row->iVar;
      const long double mass=beta*filtered.value[index];
      residual-=mass;
      bound+=1024*epsilon*std::abs(beta)*filtered.majorant[index]+2*epsilon*(scale+std::abs(mass));
    }
    if (!Continuity::grid.empty()) {
      // x is the returned physical linear-solver unknown, before storage
      // as E_(n+theta). Save b-Ax with its sign in the same NORM units.
      double* values=Continuity::Row(RowIndex(row));
      values[Continuity::Unknown+row->iVar]=solution[i];
      values[Continuity::Residual+row->iVar]=static_cast<double>(residual);
    }
    const long double upper=std::abs(residual)+bound;
    local[0]+=upper*upper;
    local[1]+=static_cast<long double>(rhs[i])*rhs[i];
  }
  for (int r=0;r<PIC::nTotalThreads;++r) delete[] neighbours[r];
  amps_free_managed(neighbours);
  MPI_Allreduce(local,global,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // Pad the numerator upward and the RHS norm downward for the local
  // dot products and MPI reduction. The bound applies to this small
  // fixture in long-double round-to-nearest arithmetic.
  const long double normPad=8*epsilon*(3*CellCount()+PIC::nTotalThreads+1);
  const long double upper=(global[1]==0 ? (global[0]==0 ? 0 : std::numeric_limits<long double>::infinity()) :
      std::nextafter(std::sqrt(global[0]*(1+normPad)/(global[1]*(1-normPad))),
                    std::numeric_limits<long double>::infinity()));
  if (PIC::ThisThread==0) std::printf("APP_RESIDUAL %d %.21Le\n",step,upper);
}

void RecordClosureField(const char* label,bool magnetic,int offset,bool gather=false) {
  std::vector<long double> local(6*modes.size());
  const Vec background=magnetic ? Vec{b0*axis[0],b0*axis[1],b0*axis[2]} : electric;
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const double* value=nullptr;
    if (gather) {
      const auto* associated=magnetic
          ? node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))->GetAssociatedDataBufferPointer()
          : node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))->GetAssociatedDataBufferPointer();
      value=magnetic ? FS::SpatialFilter::Magnetic(associated,offset) : FS::SpatialFilter::Electric(associated,offset);
      Check(value!=nullptr,"application screen: absent filtered gather field");
    }
    else value=(magnetic ? Centre(node,i,j,k) : Corner(node,i,j,k))+offset/sizeof(double);
    for (std::size_t m=0;m<modes.size();++m)
      AddMode(local.data()+6*m,value,background,Phase(modes[m],x,magnetic ? 0.5 : 0));
  });
  PrintModes("APP_CLOSURE_FIELD",label,local);
}

void RecordReconstructedE() {
  // ECSIM solves for x = E_conv (E^{n+theta} - E^n). Reconstruct from
  // the actual returned, unpreconditioned unknown in extended precision
  // before the B update. Solver row ownership can differ from physical
  // lower-corner traversal; each periodic unknown still occurs once.
  std::vector<long double> local(6*modes.size());
  const auto* solver=FS::Solver;
  const double* solution=solver->SubdomainPartialUnknownsVector;
  int rows=0, globalRows=0;
  for (int r=0;r<solver->MatrixRowTableLength;++r) {
    const auto* row=solver->MatrixRowTable[r];
    const int d=row->iVar;
    Check(row->CornerNode!=nullptr && row->node!=nullptr && d>=0 && d<3,
        "application screen: invalid periodic solver row");
    const auto x=RowIndex(row);
    const auto* old=reinterpret_cast<const double*>(row->CornerNode->GetAssociatedDataBufferPointer()+
        PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+FS::CurrentEOffset);
    const int group=row->CornerNode->LinearSolverUnknownVectorIndex;
    const long double value=static_cast<long double>(old[d])-electric[d]+
        static_cast<long double>(solution[3*group+d])/FS::E_conv;
    for (std::size_t m=0;m<modes.size();++m) {
      const double angle=Phase(modes[m],x);
      local[6*m+2*d]+=std::cos(angle)*value;
      local[6*m+2*d+1]-=std::sin(angle)*value;
    }
    ++rows;
  }
  MPI_Allreduce(&rows,&globalRows,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(globalRows==3*CellCount(),"application screen: wrong periodic unknown count");
  PrintModes("APP_CLOSURE_FIELD","E_RECON",local);
}

void RecordMagnetization() {
  // Read the same stencil transpose used by Maxwell, from the optional
  // production corner-current storage. The S2 paired path stores a total
  // and, in lagged builds, separately stores intrinsic and moving terms.
  Check(FS::Magnetization::CornerCurrentOffset>=0,"application screen: missing magnetization witness");
  std::vector<long double> total(6*modes.size()),intrinsic(total.size()),moving(total.size());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* data=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))->GetAssociatedDataBufferPointer();
    const auto* jm=reinterpret_cast<const double*>(data+FS::Magnetization::CornerCurrentOffset);
    for (std::size_t m=0;m<modes.size();++m) {
      const double angle=Phase(modes[m],x);
      AddMode(total.data()+6*m,jm,Vec{},angle);
      if constexpr (FS::Magnetization::CornerCurrentComponents==9) {
        AddMode(intrinsic.data()+6*m,jm+3,Vec{},angle);
        AddMode(moving.data()+6*m,jm+6,Vec{},angle);
      }
    }
  });
  PrintModes("APP_CLOSURE_JM",nullptr,total);
  if constexpr (FS::Magnetization::CornerCurrentComponents==9) {
    PrintModes("APP_CLOSURE_FIELD","JM_INTRINSIC",intrinsic);
    PrintModes("APP_CLOSURE_FIELD","JM_MOVING",moving);
  }
  else PrintModes("APP_CLOSURE_FIELD","JM_INTRINSIC",total);
}

void RecordFilteredCurrent() {
  std::vector<long double> raw(6*modes.size()), visible(raw.size());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    Vec jRaw{},jVisible{};
    Check(FS::SpatialFilter::RawMidpointCurrent(corner,jRaw.data()) &&
        FS::SpatialFilter::FieldVisibleCurrent(corner,jVisible.data()),
        "application screen: missing raw or field-visible midpoint current");
    for (std::size_t m=0;m<modes.size();++m) {
      const double angle=Phase(modes[m],x);
      AddMode(raw.data()+6*m,jRaw.data(),Vec{},angle);
      AddMode(visible.data()+6*m,jVisible.data(),Vec{},angle);
    }
  });
  // J_theta_raw = Jhat + M F E_theta; the field receives F^T J_theta_raw.
  // Both include intrinsic magnetization, which is also captured separately.
  PrintModes("APP_CLOSURE_FIELD","J_THETA_RAW",raw);
  PrintModes("APP_CLOSURE_FIELD","J_THETA_VISIBLE",visible);
}

void RecordTerminalField() {
  // The next deposit can fail before State() runs. Keep a canonical,
  // full-precision field witness of the exact levels available to it.
  // Replace the previous witness only after the new file closes, so an
  // incomplete write cannot be mistaken for the most recent field state.
  const std::string name="application-terminal-"+std::to_string(PIC::ThisThread)+".dat";
  const std::string temporary=name+".tmp";
  FILE* output=std::fopen(temporary.c_str(),"w");
  Check(output!=nullptr,"application screen: cannot open terminal field witness");
  std::fprintf(output,"APP_TERMINAL %d %d %d %d %d %d %d\n",step,PIC::ThisThread,
      FS::CurrentEOffset,FS::OffsetE_HalfTimeStep,FS::CurrentBOffset,FS::PrevBOffset,FS::OffsetE_DepositSnapshot);
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* e=Corner(node,i,j,k);
    const auto* b=Centre(node,i,j,k);
    std::fprintf(output,"%d %d %d",x[0],x[1],x[2]);
    for (const auto* level:{e+FS::CurrentEOffset/sizeof(double),e+FS::OffsetE_HalfTimeStep/sizeof(double),
                           b+FS::CurrentBOffset/sizeof(double),b+FS::PrevBOffset/sizeof(double),
                           e+FS::OffsetE_DepositSnapshot/sizeof(double)})
      for (int d=0;d<3;++d) std::fprintf(output," %a",level[d]);
    std::fputc('\n',output);
  });
  const bool written=!std::ferror(output);
  Check(std::fclose(output)==0 && written,"application screen: cannot write terminal field witness");
  Check(std::rename(temporary.c_str(),name.c_str())==0,"application screen: cannot publish terminal field witness");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
}

struct MarginMinimum {
  double ratio=std::numeric_limits<double>::infinity();
  Vec location{};
  Vec factors{};   // stored v_parallel at this gather, |B|, b dot curl b
  long long calls=0;
};
inline std::array<MarginMinimum,2> minima;

void ObserveMarginDetail(Obs::MarginSite site,const double* x,double ratio,double vpar,double absB,double tau) {
  std::lock_guard<std::mutex> lock(pushLock);
  if (ratio<=0 && intrinsicFile) {
    // The mover/deposit exits immediately after a nonpositive response.
    // Emit on this rank, before any collective or end-of-step diagnostics.
    std::fprintf(stderr,"SW1_GUARD_FAILURE %d %s %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
        step,site==Obs::MarginSite::Deposit ? "deposit" : "predictor",PIC::ThisThread,
        ratio,vpar,absB,tau,x[0],x[1],x[2]);
    std::fflush(stderr);
  }
  auto& minimum=minima[static_cast<int>(site)];
  ++minimum.calls;
  if (ratio<minimum.ratio) {
    minimum.ratio=ratio;
    std::copy_n(x,3,minimum.location.begin());
    minimum.factors={vpar,absB,tau};
  }
}

void ObserveMargin(Obs::MarginSite site,const double* x,double ratio) {
  ObserveMarginDetail(site,x,ratio,0,0,0);
}

void ReportMargin(Obs::MarginSite site,std::uint64_t generation) {
  // Called after the particle loops join. Each deposit generation has its
  // own minimum, including the extra initialization deposit in step one.
  auto& sample=minima[static_cast<int>(site)];
  struct { double ratio; int rank; } local{sample.ratio,PIC::ThisThread}, winner{};
  long long calls=0;
  MPI_Allreduce(&sample.calls,&calls,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&local,&winner,1,MPI_DOUBLE_INT,MPI_MINLOC,MPI_GLOBAL_COMMUNICATOR);
  Check(calls>0 && std::isfinite(winner.ratio),"application screen: missing GC margin samples");
  MPI_Bcast(sample.location.data(),3,MPI_DOUBLE,winner.rank,MPI_GLOBAL_COMMUNICATOR);
  const double y=std::remainder(sample.location[1],h*cells[1]);
  if (intrinsicFile) {
    MPI_Bcast(sample.factors.data(),3,MPI_DOUBLE,winner.rank,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("SW1_GUARD_MIN %d %s %llu %lld %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
        step,site==Obs::MarginSite::Deposit ? "deposit" : "predictor",static_cast<unsigned long long>(generation),
        calls,winner.ratio,sample.factors[0],sample.factors[1],sample.factors[2],
        sample.location[0],sample.location[1],sample.location[2]);
  }
  if (filterArm=="seam-y" && !PIC::ThisThread) std::printf("SW1_SEAM_MARGIN %d %s %llu %lld %.17g %.17g %.17g %.17g %.17g\n",
      step,site==Obs::MarginSite::Deposit ? "deposit" : "predictor",static_cast<unsigned long long>(generation),
      calls,winner.ratio,sample.location[0],sample.location[1],sample.location[2],std::abs(y)/h);
  sample=MarginMinimum{};
}

} // namespace ApplicationScreen
#include "fo_wind_source.h"
namespace ApplicationScreen {

void ObserveSolve(Obs::Stage stage,std::uint64_t deposit) {
  if ((Obs::ObserveMargin || intrinsicFile) && stage==Obs::Stage::DepositComplete) ReportMargin(Obs::MarginSite::Deposit,deposit);
  if (closure) {
    if (stage==Obs::Stage::BeforeAssembly) {
      const double tn=(step-1)*dt;
      if (PIC::ThisThread==0) std::printf("APP_CLOSURE_TIME %d %.17g %.17g %.17g\n",step,tn,tn+FS::theta*dt,tn+dt);
      RecordClosureField("E_OLD",false,FS::CurrentEOffset);
      RecordClosureField("B_OLD",true,FS::CurrentBOffset);
      if (combinedFilter) {
        RecordClosureField("E_OLD_GATHER",false,FS::CurrentEOffset,true);
        RecordClosureField("B_OLD_GATHER",true,FS::CurrentBOffset,true);
      }
    }
    if (stage==Obs::Stage::AfterSolve) {
      RecordReconstructedE();
      RecordMagnetization();
      RecordClosureField("E_STORED",false,FS::OffsetE_HalfTimeStep);
      if (combinedFilter) RecordFilteredCurrent();
    }
    if (stage==Obs::Stage::AfterSolveHalfE) {
      RecordClosureField("E_SOLVED",false,FS::OffsetE_HalfTimeStep);
      if (combinedFilter) RecordClosureField("E_SOLVED_GATHER",false,FS::OffsetE_HalfTimeStep,true);
    }
    if (stage==Obs::Stage::AfterNewCenterB) RecordClosureField("B_NEW",true,FS::CurrentBOffset);
    if (combinedFilter && stage==Obs::Stage::AfterNewE)
      RecordClosureField("B_NEW_GATHER",true,FS::CurrentBOffset,true);
  }
  if (terminalFields && stage==Obs::Stage::AfterNewE) RecordTerminalField();
  if (stage!=Obs::Stage::AfterSolve) return;
  CheckReturnedSolve();
  if (windSourceCapture && step==2) CaptureWindSource();
  if (closure && combinedFilter && step==1) CheckFilteredDiagonal();
  if (step==1 || closure || intrinsicFile || fullOrbitElectrons) solveDeposit=deposit;
  const std::size_t bins=modes.size();
  constexpr int modalTerms=24;
  std::vector<long double> local(modalTerms*bins+3),global(local.size());
  std::vector<double> localE(3*CellCount()),solvedE(localE.size());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* corner=Corner(node,i,j,k);
    std::copy_n(corner+FS::OffsetE_HalfTimeStep/sizeof(double),3,localE.data()+3*CellID(x));
  });
  // Replicate the canonical half-step corner field for this initial
  // diagnostic. This leaves production halos untouched. Replace with
  // sparse neighbour exchange for substantially larger diagnostic meshes.
  MPI_Allreduce(localE.data(),solvedE.data(),solvedE.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  constexpr int shift[3]={0,-1,1};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* corner=Corner(node,i,j,k);
    const auto* mass=corner+FS::MassMatrixOffsetIndex;
    if (SignedWind::enabled) SignedWind::SampleSource(corner,x[0]);
    const double explicitJ[]={corner[FS::JxOffsetIndex],corner[FS::JyOffsetIndex],corner[FS::JzOffsetIndex]};
    long double current[]={explicitJ[0],explicitJ[1],explicitJ[2]};
    // J_theta[g] = J_hat[g] + sum_{g'} M[g,g'] E_theta[g'].
    // The explicit current contains the GC magnetization curl as well.
    // In the combined arm, the raw species sum consumes F E_theta.
    if (combinedFilter) {
      Vec raw{};
      Check(FS::SpatialFilter::RawMidpointCurrent(node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k)),raw.data()),
          "application screen: absent combined midpoint current");
      std::copy(raw.begin(),raw.end(),current);
    }
    else for (int dz=0;dz<3;++dz) for (int dy=0;dy<3;++dy) for (int dx=0;dx<3;++dx) {
        const int offset=dx+3*dy+9*dz;
        const auto* e=solvedE.data()+3*CellID({x[0]+shift[dx],x[1]+shift[dy],x[2]+shift[dz]});
        for (int a=0;a<3;++a) for (int d=0;d<3;++d) current[a]+=static_cast<long double>(mass[9*offset+3*a+d])*e[d];
    }
    if (!Continuity::grid.empty()) {
      double* row=Continuity::Row(x);
      const auto* data=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))->GetAssociatedDataBufferPointer();
      Check(FS::Magnetization::CornerCurrentOffset>=0,"SW-1: absent magnetization ledger");
      const auto* jm=reinterpret_cast<const double*>(data+FS::Magnetization::CornerCurrentOffset);
      for (int d=0;d<3;++d) {
        row[Continuity::Magnetization+d]=jm[d];
        row[Continuity::Assembled+d]=static_cast<double>(current[d]);
      }
    }
    for (int d=0;d<3;++d) local[modalTerms*bins+d]+=current[d];
    const auto* e=solvedE.data()+3*CellID(x);
    if (SpectralWork::enabled) SpectralWork::Solve(x,e,current,corner);
    const auto* b=Centre(node,i,j,k)+FS::CurrentBOffset/sizeof(double);
    for (std::size_t m=0;m<bins;++m) {
      // Use the signed complex projection exp(-ik.x) and each field's
      // own staggered coordinate. Output order is E_theta, J_hat,
      // J_theta, B^n, with a real/imaginary pair for each vector component.
      const double angle=Phase(modes[m],x), cosine=std::cos(angle), sine=-std::sin(angle);
      const double centreAngle=Phase(modes[m],x,0.5);
      for (int d=0;d<3;++d) {
        const long double value[3]={e[d]-electric[d],explicitJ[d],current[d]};
        for (int q=0;q<3;++q) {
          local[modalTerms*m+6*q+2*d]+=cosine*value[q];
          local[modalTerms*m+6*q+2*d+1]+=sine*value[q];
        }
        local[modalTerms*m+18+2*d]+=std::cos(centreAngle)*(b[d]-b0*axis[d]);
        local[modalTerms*m+19+2*d]-=std::sin(centreAngle)*(b[d]-b0*axis[d]);
      }
    }
  });
  MPI_Allreduce(local.data(),global.data(),global.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (step==1) for (int d=0;d<3;++d) firstCurrent[d]=global[modalTerms*bins+d]*h*h*h;
  if (PIC::ThisThread==0) for (std::size_t m=0;m<bins;++m) {
    std::printf("APP_MODE %d %zu",step,m);
    for (int d=0;d<modalTerms;++d) std::printf(" %.17Le",global[modalTerms*m+d]/CellCount());
    std::printf("\n");
  }
}

void State() {
  // Gauss at the integer field level uses the average of the bracketing
  // half-level charge deposits. Step zero reports the initial half-level
  // charge as a startup diagnostic. No particle displacement is applied.
  FS::ComputeNetCharge(false);
  FS::ComputeDivE();
  if (SignedWind::enabled) SignedWind::Report();
  constexpr int count=15;
  // Output contract for APP_MOMENTS: count, represented weight/charge,
  // first vector moment, diagonal second moments, parallel square,
  // intrinsic GC perpendicular energy, diagnostic particle energy and
  // the three off-diagonal second moments. All sums are extensive.
  long double local[2*count]{},total[2*count]{};
  // Independent first and second moments of the scalar stored by the GC
  // mover. Subtract the known launch mean before squaring to keep the
  // reduction well scaled. The offline scorer cross-checks this total
  // against the within-cell and cell-bulk variances on all ranks.
  const long double vref=Dot(flow,axis);
  std::array<long double,3> intrinsic{};
  std::array<long double,2> orbitMoments{};
  double maxima[4]{},globalMax[4]{};
  const auto* populationOption=std::getenv("AMPS_SCREEN_GC_POPULATION");
  const bool population=populationOption && std::strcmp(populationOption,"1")==0;
  // Post-deposit marker samples: use the same particle-facing B and
  // analytic gradient as the GC response, including F in the combined arm.
  // This counts the sampled population at new integer fields. It provides
  // neither a volume-weighted extremum nor the separate predictor sample.
  long long marginCounts[8]{};
  double minMargin=std::numeric_limits<double>::infinity();
  double minSample[6]{};
  std::vector<double> rho;
  // Raw plane sums preserve every axial Fourier mode (and phase) of each
  // integer-level field. Electric planes use corner coordinates and magnetic
  // planes use cell centres. Ion layer sums use the cells holding particles.
  const bool seam=filterArm=="seam-y";
  std::vector<long double> planes(seam ? 6*(cells[0]+cells[1]) : 0);
  std::vector<long double> ionLayers(seam ? 5*cells[1] : 0);
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* row=Centre(node,i,j,k);
    const auto* b=row+FS::CurrentBOffset/sizeof(double);
    const auto* e=Corner(node,i,j,k)+FS::CurrentEOffset/sizeof(double);
    if (seam) for (int plane:{x[0],cells[0]+x[1]}) for (int d=0;d<3;++d) {
      planes[6*plane+d]+=e[d]-electric[d];
      planes[6*plane+3+d]+=b[d]-b0*axis[d];
    }
    const double charge=row[FS::netChargeNewIndex];
    const double midpoint=step==0 ? charge : 0.5*(charge+previousRho.at(rho.size()));
    rho.push_back(charge);
    if (!workGrid.empty()) {
      double* record=workGrid.data()+workColumns*CellID(x);
      const auto* mid=Corner(node,i,j,k)+FS::OffsetE_HalfTimeStep/sizeof(double);
      for (int d=0;d<3;++d) {
        record[6+d]=mid[d]-electric[d];
        record[9+d]=e[d]-electric[d];
      }
      record[12]=midpoint;
      if (!Continuity::grid.empty()) {
        auto* ledger=Continuity::Row(x);
        std::copy_n(e,3,ledger+Continuity::IntegerE);
        ledger[Continuity::DepositedCharge]=charge;
      }
    }
    maxima[0]=std::max(maxima[0],std::abs(row[FS::divEIndex]-4*pi*midpoint));
    maxima[1]=std::max(maxima[1],std::abs(charge));
    // The centre-to-corner divergence uses the same four-point face
    // average as the centre-to-corner discrete curl. A Dirichlet lower
    // corner lacks a full set of incident physical centres. Its flux
    // needs a boundary oracle, so this bulk diagnostic skips that row.
    const bool fullDivergenceSupport=periodicScreen || std::min({x[0],x[1],x[2]})>0;
    const double divB=fullDivergenceSupport ? CornerMagneticDivergence(node,i,j,k) : 0.;
    for (int d=0;d<3;++d) {
      maxima[3]=std::max(maxima[3],std::abs(b[d]-b0*axis[d]));
      maxima[3]=std::max(maxima[3],std::abs(e[d]-electric[d]));
    }
    maxima[2]=std::max(maxima[2],std::abs(divB));
    if (fieldFile && (step%fieldStride==0 || step==steps))
      std::fprintf(fieldFile,"%d %d %d %d %a %a %a %a %a %a\n",step,x[0],x[1],x[2],
          e[0]-electric[0],e[1]-electric[1],e[2]-electric[2],b[0]-b0*axis[0],b[1]-b0*axis[1],b[2]-b0*axis[2]);

    const int cell=i+blockCells[0]*(j+blockCells[1]*k);
    long double cellWeight=0,cellMean=0,cellM2=0;
    // Reduce the extensive raw moments first within a cell, then over the
    // rank, then across MPI. In the 256-marker wind load a rank can own over
    // a million markers per species. Adding w to one running W that many
    // times biases W by several parts in 10^15 even in extended precision.
    // The directional thermal variance <v_x²>−<v_x>² subtracts the much
    // larger bulk drift energy, amplifying that effect in cold ions. The
    // two-level sum retains the actual weights, including after migration,
    // and preserves the raw moment definition used by the existing scorer.
    long double cellMoments[2*count]{};
    CellEnergy::Moments cellEnergy[2];
    long long cellElectrons=0;
    for (long ptr=node->block->FirstCellParticleTable[cell];ptr!=-1;ptr=PB::GetNext(ptr)) {
      auto* particle=PB::GetParticleDataPointer(ptr);
      const int spec=PB::GetI(particle), s=(spec==species[0] ? 0 : 1);
      const auto unit=FS::Units::ParticleChargeMass(spec);
      const double weight=node->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(particle);
      if (!Continuity::grid.empty()) Continuity::Scatter(PB::GetX(particle),s,weight*unit.qCode,nullptr);
      // In the staircase model a point inside the analytic radius can
      // belong to an exterior cell. The exact-radius invariant applies
      // to the trajectory model, whose surface has no cell mask.
      if (absorbingBody && FS::SphereParticleBoundary::Geometry()==
              FS::SphereParticleBoundary::GeometryModel::Trajectory)
        Check(DistanceSquared(PB::GetX(particle))>=sphereRadius*sphereRadius,
              "application screen: surviving marker inside the absorbing sphere");
      Vec velocity{};
      double perpendicular=0;
      if (s==0 && !fullOrbitElectrons) {
        // Monitor intrinsic GC moments along the local B. The effective
        // mean here is parallel streaming plus the electric drift. The
        // first-solve current audit uses the complete mover response.
        double xParticle[3],gradient[3][3];
        Vec field,efield;
        PB::GetX(xParticle,particle);
        FS::GetGCMagneticFieldAndGradient(field.data(),gradient,xParticle,node,FS::CurrentBOffset);
        FS::GetGCElectricField(efield.data(),xParticle,node,FS::CurrentEOffset);
        const double magnitude=std::sqrt(Dot(field,field));
        Check(magnitude>0 && std::isfinite(magnitude),"application screen: invalid GC magnetic sample");
        const auto drift=Cross(efield,field);
        const double vParallel=PB::GetVParallel(particle);
        if (intrinsicFile) {
          // Weighted Welford update for M2_c=sum w(v_parallel-u_c)^2.
          // Using marker weights gives the population variance even when
          // migration changes the number of markers in a cell. Empty cells
          // carry zero weight and have no velocity contribution.
          const long double w=weight,dv=static_cast<long double>(vParallel)-vref;
          const long double delta=dv-cellMean;
          cellWeight+=w;
          cellMean+=w/cellWeight*delta;
          cellM2+=w*delta*(dv-cellMean);
          ++cellElectrons;
          intrinsic[0]+=w;
          intrinsic[1]+=w*dv;
          intrinsic[2]+=w*dv*dv;
        }
        if (population) {
          const Vec curlB{gradient[1][2]-gradient[2][1],gradient[2][0]-gradient[0][2],gradient[0][1]-gradient[1][0]};
          const double tau=Dot(field,curlB)/(magnitude*magnitude);
          // B*_parallel/|B| = 1 + m v_parallel tau/(q |B|).
          // v_crit = infinity for tau=0. For electrons, the signed
          // hard tail is v_parallel*sign(tau) >= v_crit. The ratio
          // uses the actual marker velocity without a Gaussian-tail model.
          const double ratio=1+unit.mCode*vParallel*tau/(unit.qCode*magnitude);
          const double criticalOverThermal=std::abs(unit.qCode)*magnitude/(unit.mCode*std::abs(tau)*vt[0]);
          Check(std::isfinite(ratio),"application screen: nonfinite sampled GC margin");
          ++marginCounts[0];
          for (int limit=0;limit<3;++limit) marginCounts[limit+1]+=criticalOverThermal<4+limit;
          for (int limit=0;limit<4;++limit) {
            constexpr double levels[]{0.0,0.1,0.5,0.9};
            marginCounts[limit+4]+=ratio<=levels[limit];
          }
          if (ratio<minMargin) {
            minMargin=ratio;
            for (int d=0;d<3;++d) minSample[d]=xParticle[d];
            minSample[3]=vParallel;
            minSample[4]=magnitude;
            minSample[5]=tau;
          }
        }
        for (int d=0;d<3;++d) velocity[d]=vParallel*field[d]/magnitude+drift[d]/(magnitude*magnitude);
        perpendicular=PB::GetMagneticMoment(particle)*magnitude;
      }
      else {
        PB::GetV(velocity.data(),particle);
        if (s==0) {
          double position[3];
          PB::GetX(position,particle);
          const long double v=OrbitParallel(velocity,position,node)-vref;
          orbitMoments[0]+=weight*v;
          orbitMoments[1]+=weight*v*v;
        }
      }
      if (seam && s==1) {
        // sum(w), sum(w v), sum(w |v|^2). Subtract the local barycentric
        // speed squared offline to distinguish thermal spread from drag.
        auto* layer=ionLayers.data()+5*x[1];
        layer[0]+=weight;
        for (int d=0;d<3;++d) layer[1+d]+=weight*velocity[d];
        layer[4]+=weight*Dot(velocity,velocity);
      }
      if (CellEnergy::enabled) cellEnergy[s].Add(static_cast<long double>(weight)*unit.mCode,velocity);
      auto* a=cellMoments+s*count;
      ++a[0]; a[1]+=weight;
      // Accumulate represented charge separately from count and weight.
      a[2]+=weight*unit.qCode;
      for (int d=0;d<3;++d) a[3+d]+=weight*velocity[d];
      for (int d=0;d<3;++d) a[6+d]+=weight*velocity[d]*velocity[d];
      const double parallel=Dot(velocity,axis);
      a[9]+=weight*parallel*parallel;
      a[10]+=weight*perpendicular;
      a[11]+=weight*(0.5*unit.mCode*Dot(velocity,velocity)+perpendicular);
      a[12]+=weight*velocity[0]*velocity[1];
      a[13]+=weight*velocity[0]*velocity[2];
      a[14]+=weight*velocity[1]*velocity[2];
    }
    if (CellEnergy::enabled) CellEnergy::StoreCell(x,cellEnergy);
    for (int n=0;n<2*count;++n) local[n]+=cellMoments[n];
    if (intrinsicFile) std::fprintf(intrinsicFile,"%d %d %lld %.17Le %.17Le %.17Le\n",step,CellID(x),
        cellElectrons,cellWeight,cellWeight>0 ? cellMean+vref : 0.L,cellM2);
  });
  if (intrinsicFile) {
    Check(!std::ferror(intrinsicFile) && std::fflush(intrinsicFile)==0,"application screen: cannot flush GC cell moments");
    MPI_Allreduce(MPI_IN_PLACE,intrinsic.data(),3,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("SW1_INTRINSIC %d %.17Le %.17Le %.17Le %.17Le\n",
        step,vref,intrinsic[0],intrinsic[1],intrinsic[2]);
  }
  if (CellEnergy::enabled) CellEnergy::FinishState();
  if (!workGrid.empty()) WriteWorkGrid();
  if (!Continuity::grid.empty()) Continuity::FinishFrame();
  if (fullOrbitElectrons) {
    MPI_Allreduce(MPI_IN_PLACE,orbitMoments.data(),2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&orbitWork,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("SW1_ORBIT %d %.17Le %.17Le %.17Le\n",step,orbitMoments[0],orbitMoments[1],orbitWork);
    orbitWork=0;
  }
  if (population) {
    long long totals[8]{};
    MPI_Allreduce(marginCounts,totals,8,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    struct { double value; int rank; } localMinimum{minMargin,PIC::ThisThread}, minimum{};
    MPI_Allreduce(&localMinimum,&minimum,1,MPI_DOUBLE_INT,MPI_MINLOC,MPI_GLOBAL_COMMUNICATOR);
    Check(totals[0]>0 && std::isfinite(minimum.value),"application screen: no sampled GC margin");
    MPI_Bcast(minSample,6,MPI_DOUBLE,minimum.rank,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      std::printf("SW1_POPULATION %d %d %.17g",step,minimum.rank,minimum.value);
      for (double value:minSample) std::printf(" %.17g",value);
      for (long long count:totals) std::printf(" %lld",count);
      std::putchar('\n');
    }
  }
  previousRho.swap(rho);
  if (seam) {
    MPI_Allreduce(MPI_IN_PLACE,planes.data(),planes.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,ionLayers.data(),ionLayers.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      for (int n=0;n<cells[0]+cells[1];++n) {
        const int d=int(n>=cells[0]);
        std::printf("SW1_SEAM_PLANE %d %d %d",step,d,n-d*cells[0]);
        for (int l=0;l<6;++l) std::printf(" %.17Le",planes[6*n+l]/(CellCount()/cells[d]));
        std::putchar('\n');
      }
      for (int n=0;n<cells[1];++n) {
        std::printf("SW1_SEAM_IONS %d %d",step,n);
        for (int l=0;l<5;++l) std::printf(" %.17Le",ionLayers[5*n+l]);
        std::putchar('\n');
      }
    }
  }
  MPI_Allreduce(local,total,2*count,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (absorbingBody) {
    long long hits[2];
    MPI_Allreduce(sphereHits,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for (int s=0;s<2;++s) {
      Check(total[s*count]+hits[s]==initialPlasmaPairs,
          "application screen: surviving markers plus registered contacts differ from initial load");
      if (step==steps) Check(hits[s]>0,"application screen: expected real sphere absorption for each mover");
    }
    if (PIC::ThisThread==0) std::printf("APP_SPHERE %d %lld %lld %lld\n",step,initialPlasmaPairs,hits[0],hits[1]);
  }
  MPI_Allreduce(maxima,globalMax,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) {
    std::printf("APP_STATE %d %.17g %.17g %.17g %.17g %.17g %.17g\n",step,globalMax[0],globalMax[1],
        globalMax[2],globalMax[3],TotalParticleEnergy,TotalWaveEnergy);
    for (int s=0;s<2;++s) {
      std::printf("APP_MOMENTS %d %d",step,s);
      for (int n=0;n<count;++n) std::printf(" %.17Le",total[s*count+n]);
      std::printf("\n");
    }
  }
}

#if !defined(AMPS_SW1_PURE_ORBIT) && __has_include("sw1_induction.h")
int RunSW1PrescribedInduction(const char* induced);
#endif

#endif // GC-capable observers

// Both the thermal screen and the prescribed sparse-current fixture use the
// same distributed physical mesh, allocation and ownership initialization.
// Rank zero writes the leaf geometry before any rank assigns owners. The
// optional load measure changes which rank owns each leaf, keeping all
// physical positions, CIC weights and volumes fixed. This lets the taper
// put an occupied scoring plane next to a real MPI seam. InitCellMeasure
// supplies the volume V_g used in the current-density normalization.
// Optional fixture geometry callback. It runs on rank zero before the
// physical leaf topology is saved and distributed to the other ranks.
inline void (*BeforeScreenOwnership)()=nullptr;
void BuildScreenMesh(double* lo,double* hi,double (*partitionWeight)(Block*)=nullptr,
                     int uniformPeriodicBlocks=0) {
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  if (uniformPeriodicBlocks) {
    Check(periodicScreen,"application screen: uniform periodic layout requires periodic boundaries");
    Periodic::InitUniformBox(lo,hi,uniformPeriodicBlocks);
  }
  else if (periodicScreen) Periodic::Init(lo,hi,Resolution);
  else PIC::Mesh::mesh->init(lo,hi,Resolution);
  if (PIC::ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    if (BeforeScreenOwnership) BeforeScreenOwnership();
    PIC::Mesh::mesh->saveMeshFile("application-screen.mesh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("application-screen.mesh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  if (partitionWeight) PIC::Mesh::mesh->SetParallelLoadMeasure(partitionWeight);
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
}

// Reserve the complete AMPS_SCREEN_ namespace for this driver. A spelling
// error must be detected even when the intended variable is never queried.
// A misspelled current selector leaves the compiled estimator active and
// can yield a numerically identical candidate and reference. Scan the names
// in the process environment before resolving the estimator. Values remain
// the responsibility of the option that reads them. Maintain this list when
// adding a driver option so the same deck and launcher work on every rank.
void CheckScreenOptions() {
  static constexpr const char* known[]={
    "AMPS_SCREEN_ABSORBING_SPHERE","AMPS_SCREEN_ANTITHETIC_PARALLEL",
    "AMPS_SCREEN_COMOVING_CURRENT","AMPS_SCREEN_COUNTER_STRIDE",
    "AMPS_SCREEN_CURRENT_ESTIMATOR","AMPS_SCREEN_FILTER_AUDIT_RHS",
    "AMPS_SCREEN_FLOW_COMPONENT","AMPS_SCREEN_FULL_ORBIT","AMPS_SCREEN_GC_POPULATION",
    "AMPS_SCREEN_GYROPHASE","AMPS_SCREEN_INTRINSIC_MOMENTS","AMPS_SCREEN_MARKERS_PER_SPECIES","AMPS_SCREEN_PROFILE_STEP",
    "AMPS_SCREEN_QUIET_CIC","AMPS_SCREEN_SPATIAL_FILTER","AMPS_SCREEN_TERMINAL_FIELDS",
    "AMPS_SCREEN_WORK_GRID","AMPS_SCREEN_WIND_SOURCE"};
  for (char** env=::environ;*env;++env) {
    const std::string entry(*env);
    if (entry.compare(0,12,"AMPS_SCREEN_")!=0) continue;
    const auto key=entry.substr(0,entry.find('='));
    if (std::find(std::begin(known),std::end(known),key)==std::end(known))
      exit(__LINE__,__FILE__,("unknown AMPS_SCREEN option "+key).c_str());
  }
}

// Choose the explicit source in J_Maxwell(E_theta)=Jhat_used+M E_theta.
// A driver setting must be present on all ranks or on none: selecting
// different sources would assemble one Maxwell system from incompatible
// rows and could put peers into different halo collectives. Configure()
// checks agreement on the actual enum after parsing. With no override
// the input deck controls the source; a strict study still emits a receipt.
void ConfigureCurrentEstimator() {
  CheckScreenOptions();
  using Mode=FS::ComovingCurrent::Mode;
  const char* name=std::getenv("AMPS_SCREEN_CURRENT_ESTIMATOR");
  const char* old=std::getenv("AMPS_SCREEN_COMOVING_CURRENT");
  int count=name || old ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(count==0 || count==PIC::nTotalThreads,"application screen: current selector missing on some ranks");
#ifdef AMPS_ECSIM_STUDY_STRICT_DEFINES
  FS::SolverConfig::Enable();
#else
  if (count) FS::SolverConfig::Enable();
#endif
  if (!count) return;
  const int legacy=OptionalInteger("AMPS_SCREEN_COMOVING_CURRENT",0);
  Check(legacy==0 || legacy==1,"application screen: invalid comoving selection");
  // Legacy zero supplied alone preserves the configured deck/API estimator.
  // A peer may request that same estimator by name. Every rank which passed
  // the presence check must enter Configure's mode-agreement reductions;
  // returning on just the legacy-zero ranks deadlocks that mixed launch.
  Mode selection=legacy ? Mode::LocalSmoothed : FS::ComovingCurrent::Selection();
  if (name) {
    const std::string value(name);
    if (value=="laboratory") selection=Mode::Laboratory;
    else if (value=="local-smoothed") selection=Mode::LocalSmoothed;
    else if (value=="zero-filled") selection=Mode::ZeroFilled;
    else if (value=="support-normalized") selection=Mode::SupportNormalized;
    else if (value=="advective") selection=Mode::Advective;
    else if (value=="solenoidal") selection=Mode::Solenoidal;
    else Check(false,"application screen: unknown current estimator");
    Check(!old || selection==(legacy ? Mode::LocalSmoothed : Mode::Laboratory),
        "application screen: conflicting current estimators");
  }
  FS::ComovingCurrent::Configure(selection);
}

int Run(int argc,char** argv) {
#ifndef AMPS_SW1_PURE_ORBIT
  static_assert(_PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
      _PIC_GC_BM_PAIR_MODE_==_PIC_GC_BM_PAIR_MODE__S2_CENTRE_,"application screen requires S2 NORM");
#else
  static_assert(_PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_OFF_,"pure orbit control requires GC disabled");
#endif
  PIC::InitMPI();
  const double setupStart=MPI_Wtime();
  int profileStep=PIC::ThisThread==0 ? OptionalInteger("AMPS_SCREEN_PROFILE_STEP",0) : 0;
  MPI_Bcast(&profileStep,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Check(profileStep==0 || profileStep==1,"application screen: expected profile-step switch 0 or 1");
  std::ifstream input("application-screen.params");
  std::string schema,frame;
  // The opted-in linked diagnostic retains the intrinsic/moving J_M
  // production scatter before AMPS allocates its field buffers. The
  // ordinary fixture has no extra corner fields or output records.
  Check(bool(input>>schema) && (schema=="AS_RESTART_1" || schema=="AS_PERIODIC_1" || schema=="AS_PERIODIC_2" || schema=="AS_SIGNED_WIND_1" || schema=="AS_WIND_WORK_1" || schema=="AS_WIND_CELL_1" || schema=="AS_WIND_PUSH_1"),
      "application screen: invalid packet schema");
  RestartTrace::enabled=schema=="AS_RESTART_1";
  closure=schema=="AS_PERIODIC_2";
  PushEnergy::enabled=schema=="AS_WIND_PUSH_1";
  CellEnergy::enabled=schema=="AS_WIND_CELL_1" || PushEnergy::enabled;
  SpectralWork::enabled=schema=="AS_WIND_WORK_1" || CellEnergy::enabled;
  SignedWind::enabled=schema=="AS_SIGNED_WIND_1" || SpectralWork::enabled;
#ifdef AMPS_SW1_PURE_ORBIT
  Check(!SignedWind::enabled,"signed wind: build needs the full-orbit push/field observers");
#endif
#ifndef AMPS_SW1_PURE_ORBIT
  if (closure || OptionalInteger("AMPS_SCREEN_WORK_GRID",0)==1) FS::Magnetization::KeepMagnetizationCurrent=true;
#endif
  markersPerCell=OptionalInteger("AMPS_SCREEN_MARKERS_PER_SPECIES",defaultMarkersPerCell);
  Check(markersPerCell==16 || markersPerCell==64 || markersPerCell==256,"application screen: unsupported marker count");
  counterStride=OptionalInteger("AMPS_SCREEN_COUNTER_STRIDE",markersPerCell==16 ? 512 : 8192);
  Check(counterStride>=24*markersPerCell,"application screen: overlapping cell counter intervals");
  const int terminal=OptionalInteger("AMPS_SCREEN_TERMINAL_FIELDS",0);
  Check(terminal==0 || terminal==1,"application screen: expected terminal witness switch 0 or 1");
  terminalFields=terminal==1;
  const int antithetic=OptionalInteger("AMPS_SCREEN_ANTITHETIC_PARALLEL",0);
  Check(antithetic==0 || antithetic==1,"application screen: expected antithetic switch 0 or 1");
  antitheticParallel=antithetic==1;
  // Positional phase-space data remain in the original hashed case packet.
  // -input selects a generic AMPS runtime document for the field solver.
  // Determine the choice now for the independent audits. Install it only
  // after the initial fields exist, just before the first production deposit.
  std::string path,caseName;
  for (int i=1;i<argc;++i) {
    const std::string option=argv[i];
    if (option=="--k1-rearm") {
      Check(RestartTrace::enabled,"rearm control requires the K1 fixture");
      RestartTrace::rearm=true;
      continue;
    }
    if (option=="--legacy-bounded-exchange") {
      Check(RestartTrace::enabled && !periodicScreen,"legacy exchange control requires the bounded K1 fixture");
      RestartTrace::legacyExchange=true;
      continue;
    }
    if (option=="--ecsim-resume" || option=="--ecsim-checkpoint") {
#ifdef AMPS_SW1_PURE_ORBIT
      Check(i+1<argc && argv[i+1][0] && argv[i+1][0]!='-' &&
            RestartTrace::writeDirectory.empty() && RestartTrace::readDirectory.empty(),
            "SW-1 restart: choose one generation directory");
      (option=="--ecsim-resume" ? RestartTrace::readDirectory : RestartTrace::writeDirectory)=argv[++i];
      continue;
#else
      Check(false,"SW-1 restart requires the standalone full-orbit build");
#endif
    }
    const bool file=option=="-i" || option=="-input";
    Check((file || option=="-case") && i+1<argc && argv[i+1][0]!='-' && argv[i+1][0]!='\0',
        "application screen: usage: amps [-i FILE [-case NAME]]");
    auto& value=file ? path : caseName;
    Check(value.empty(),"application screen: repeated input or case selector");
    value=argv[++i];
  }
  const bool hasInput=!path.empty();
  namedFilterCase=!caseName.empty();
  Check(!namedFilterCase || hasInput,"application screen: -case requires -i FILE");
  // Set the fixture's restart allowance before the runtime input can override
  // it. A cap-only file retains three restarts, while an explicit zero is valid.
  FS::LinearSolverSettings.MaxRestarts=3;
  bool caseSphere=false,hasFilter=false,hasMaterial=false;
  const char* arm=std::getenv("AMPS_SCREEN_SPATIAL_FILTER");
  if (hasInput) {
    if (namedFilterCase) {
      Check(!std::getenv("AMPS_SCREEN_ABSORBING_SPHERE"),"application screen: named case owns the sphere selection");
    }
    caseSphere=ReadScreenInput(path,caseName,filterSelection,hasFilter,hasMaterial);
  }
  if (hasFilter) {
    Check(!arm,"application screen: choose one of field_solver input and AMPS_SCREEN_SPATIAL_FILTER");
    if (filterSelection.kind==SF::Kind::FullPeriodic) filterArm="combined";
    else if (BoundedBody()) filterArm="bounded-body";
    else if (PlaneSeam()) filterArm=std::string("seam-")+SF::Library::AxisName(filterSelection.axis);
    else Check(filterSelection.kind==SF::Kind::Off,"application screen: missing filter verification oracle");
  }
  else if (arm) {
    filterArm=arm;
    if (filterArm=="combined") filterSelection={SF::Kind::FullPeriodic};
    else if (filterArm=="seam-x") filterSelection={SF::Kind::FlatSeam,SF::Axis::X};
    else if (filterArm=="seam-y") filterSelection={SF::Kind::FlatSeam,SF::Axis::Y};
    else if (filterArm=="seam-z") filterSelection={SF::Kind::FlatSeam,SF::Axis::Z};
    else Check(filterArm=="interior" || filterArm=="interior-box","application screen: unsupported filter arm");
  }
  combinedFilter=!filterArm.empty();
  Check(filterSelection.kind==SF::Kind::Off || BoundedBody()!=periodicScreen,
      "application screen: filter does not support this physical boundary topology");
  Check(!closure || (periodicScreen && !InteriorFilter()),"application screen: modal closure requires a translation-invariant arm");
  PIC::Init_BeforeParser();
  // AS_PERIODIC_1 is a frozen, hashed case packet. Read it before
  // allocation so an incompatible executable/mesh pair fails before
  // loading particles. The fine case halves h at fixed physical extent.
  int gridFactor=0,angle=-1,bins=0;
  double dtOmega=0,alfvenOverC=0,windOverC=0;
  Check(bool(input>>frame>>angle>>gridFactor>>steps>>seed>>dtOmega>>alfvenOverC>>windOverC
      >>vt[0]>>vt[1]>>amplitude>>frequency>>decay>>fieldStride>>bins) &&
      (frame=="moving" || frame=="rest") && (angle==0 || angle==45 || angle==90) &&
      (gridFactor==1 || gridFactor==2) && steps>0 && seed>0 && dtOmega>0 && alfvenOverC>0 &&
      windOverC>0 && vt[0]>0 && vt[1]>0 && std::isfinite(amplitude) && std::isfinite(frequency) &&
      std::isfinite(decay) && (closure ? (frequency==0 && decay==0 && std::abs(amplitude)<1) :
        (amplitude==0 || (frequency>0 && frame=="rest" && angle==0))) &&
      fieldStride>=0 && bins>0 && bins<=64,"application screen: invalid input");
  cells={32*gridFactor,32*gridFactor,16*gridFactor};
  if (RestartTrace::enabled) {
#ifdef AMPS_SW1_PURE_ORBIT
    Check(gridFactor==1 && blockCells==Index{4,4,4},"K1 requires an 8-cubed mesh with 4-cubed blocks");
    cells={8,8,8};
    PB::RequestDataStorage(RestartTrace::idOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
#else
    Check(false,"K1 requires the full-orbit build");
#endif
  }
  h=RestartTrace::enabled ? 1.0 : 0.5/gridFactor;
  double lo[3]{},hi[3];
  for (int d=0;d<3;++d) hi[d]=h*cells[d];
  for (int i=0;i<bins;++i) {
    Index mode;
    Check(bool(input>>mode[0]>>mode[1]>>mode[2]) && mode!=Index{},"application screen: invalid mode");
    for (int d=0;d<3;++d) Check(-cells[d]/2<mode[d] && mode[d]<=cells[d]/2,"application screen: aliased mode index");
    Check(std::find(modes.begin(),modes.end(),mode)==modes.end(),"application screen: duplicate mode");
    modes.push_back(mode);
  }
  if (closure) {
    std::string directive;
    Check(bool(input>>directive>>closurePolarization>>seedPhase>>restElectricFraction) && directive=="CLOSURE" &&
        (closurePolarization==1 || closurePolarization==2) && std::isfinite(seedPhase) &&
        std::isfinite(restElectricFraction),"application screen: invalid closure seed");
    for (int d=0;d<3;++d)
      Check(modes.front()[d]!=cells[d]/2,"application screen: closure seed must be below Nyquist");
    closurePush.resize(12*modes.size());
  }
  if (SignedWind::enabled)
    Check(bool(input>>SignedWind::level) && angle==45 && !hasFilter && !hasMaterial && !combinedFilter,
          "signed wind: expected signed level and unfiltered 45-degree packet");
  input>>std::ws;
  Check(input.eof(),"application screen: extra input");
  const double a=angle*pi/180;
  axis={angle==90 ? 0.0 : std::cos(a),0.0,std::sin(a)};
  flow={frame=="moving" ? windOverC : 0.0,0.0,0.0};
  // Replay the original projected-flow diagnostics with B0 unchanged.
  // The packet supplies the pre-projection speed and the installed state
  // uses E0=-U x B0 for the resulting vector, including its z component.
  if (const char* selected=std::getenv("AMPS_SCREEN_FLOW_COMPONENT")) {
    const std::string component(selected);
    Check(frame=="moving" && (component=="parallel" || component=="perpendicular"),
        "application screen: invalid flow projection");
    const double along=Dot(flow,axis);
    for (int d=0;d<3;++d) {
      const double parallel=along*axis[d];
      flow[d]=(component=="parallel") ? parallel : flow[d]-parallel;
    }
    if (PIC::ThisThread==0) std::printf("APP_FLOW_COMPONENT %s %.17g %.17g %.17g\n",
        selected,flow[0],flow[1],flow[2]);
  }
  srand(100); rnd_seed(100);
  const int sphereFixture=namedFilterCase ? int(caseSphere) : OptionalInteger("AMPS_SCREEN_ABSORBING_SPHERE",int(hasMaterial));
  Check(sphereFixture==0 || (sphereFixture==1 && !periodicScreen &&
      (BoundedBody() || ((namedFilterCase || hasMaterial) && filterSelection.kind==SF::Kind::Off))),
      "application screen: a sphere requires the bounded build and bounded-body or a native control");
  Check(!hasMaterial || (sphereFixture && !periodicScreen),"sphere material requires an active bounded sphere");
#ifdef AMPS_SW1_PURE_ORBIT
  if (hasMaterial && !RestartTrace::enabled) FS::BoundedFullOrbitFields::Enable();
#endif
  if (RestartTrace::enabled && !periodicScreen) {
    if (!RestartTrace::legacyExchange) FS::BoundedFullOrbitFields::Enable();
    FS::BoundedFullOrbitFields::observeAdvanceExchange=RestartTrace::ObserveAdvance;
    sphereCenter={4.125,3.875,4.125};
    RegisterScreenSphere();
  }
  else if (sphereFixture) RegisterScreenSphere();
  BuildScreenMesh(lo,hi);
  for (int s=0;s<PIC::nTotalSpecies;++s) species[PIC::MolecularData::GetElectricCharge(s)<0 ? 0 : 1]=s;
  Check(PIC::nTotalSpecies==2 && species[0]>=0 && species[1]>=0,"application screen: expected electrons and protons");
  PIC::MolecularData::SetMass(PIC::MolecularData::GetMass(species[1])/100,species[0]);
  PIC::Mover::Init();
  const int orbit=OptionalInteger("AMPS_SCREEN_FULL_ORBIT",0);
  gyrophaseStream=OptionalInteger("AMPS_SCREEN_GYROPHASE",0);
  Check((orbit==0 || orbit==1) && gyrophaseStream>=0,"SW-1: invalid electron model or gyrophase stream");
  fullOrbitElectrons=orbit==1;
  // Exercise the production startup API in either the mixed-capability or
  // compiled-out binary. The solver itself checks the actual species flags.
  ConfigureCurrentEstimator();
#ifndef AMPS_SW1_PURE_ORBIT
  SelectWindSourceCapture();
#else
  Check(OptionalInteger("AMPS_SCREEN_WIND_SOURCE",0)==0,
      "wind source: snapshot requires the instrumented application-screen deck");
#endif
  if (fullOrbitElectrons) Check((RestartTrace::enabled || (hasMaterial && absorbingBody) || (periodicScreen && !absorbingBody)) && !closure && !combinedFilter && amplitude==0 &&
      !std::getenv("AMPS_SCREEN_GC_POPULATION") && !std::getenv("AMPS_SCREEN_INTRINSIC_MOMENTS"),
      "SW-1: full-orbit control requires an unfiltered periodic unseeded deck");
  const int quiet=OptionalInteger("AMPS_SCREEN_QUIET_CIC",0);
  Check(quiet==0 || (quiet==1 && periodicScreen && amplitude==0 && !antitheticParallel && !closure),
        "SW-1: quiet CIC requires an unseeded periodic uniform plasma");
  quietCIC=quiet==1;
#ifdef AMPS_SW1_PURE_ORBIT
  Check(fullOrbitElectrons && (!hasFilter || (hasMaterial && !combinedFilter)) && !quietCIC,"SW-1: pure build requires native full-orbit control");
#else
  PIC::GYROKINETIC::SetGuidingCenterSpecies(species[0],!fullOrbitElectrons);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(species[1],false);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;
#endif
  const auto proton=FS::Units::ParticleChargeMass(species[1]), electron=FS::Units::ParticleChargeMass(species[0]);
  Check(proton.qCode>0 && electron.qCode==-proton.qCode,"application screen: nonopposite species charges");
  // d_i=1 imposes 4*pi*n*q_i^2/m_i=1 in Gaussian code units.
  // Omega_i=v_A/d_i fixes B. E0=-U x B in units with c=1.
  omegaI=alfvenOverC;
  n0=proton.mCode/(4*pi*proton.qCode*proton.qCode);
  b0=omegaI*proton.mCode/proton.qCode;
  dt=dtOmega/omegaI; frequency*=omegaI; decay*=omegaI;
  electric=Cross(axis,flow);
  for (double& d:electric) d*=b0;
  if (SignedWind::enabled) {
    const auto arm=FS::ComovingCurrent::Selection();
    Check(fullOrbitElectrons && !quietCIC && !std::getenv("AMPS_SCREEN_FLOW_COMPONENT") &&
          (arm==FS::ComovingCurrent::Mode::Advective || arm==FS::ComovingCurrent::Mode::LocalSmoothed ||
           (arm==FS::ComovingCurrent::Mode::Solenoidal && SignedWind::level==0 && SpectralWork::enabled)),
          "signed wind: requires unprojected full orbit with advective or local-smoothed current; solenoidal is supported for zero-charge spectral runs");
    SignedWind::Configure();
    if (SpectralWork::enabled) SpectralWork::Start();
    if (CellEnergy::enabled) CellEnergy::Start();
    if (PushEnergy::enabled) PushEnergy::Start();
  }
  if (closure) ConfigureClosureSeed();
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  if (periodicScreen) Periodic::InitBlockPairTable();
  else {
    PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
    PIC::FieldSolver::Electromagnetic::DomainBC.RecomputeBCType();
  }
  for (int d=0;d<3;++d) {
    exclusionMin[d]=0.5*(lo[d]+hi[d])-0.5;
    exclusionMax[d]=0.5*(lo[d]+hi[d])+0.5;
  }
  for (int s:species) {
    const double baseWeight=n0*h*h*h/markersPerCell;
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,baseWeight);
#if _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_
    // The global setter maintains a minimum-weight cache. In local-weight
    // decks the mover and Jhat/M actually read the owner/ghost BLOCK mass.
    // This fixture imposes n0 V / N independently on each allocated block.
    PIC::ParticleWeightTimeStep::AdjustParticleWeight_ConstantWeightOverTimeStep(s,baseWeight/dt);
#endif
  }
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  if (periodicScreen) PIC::BC::ExternalBoundary::UpdateData();

  std::vector<int> occupancy(CellCount()), multiplicity(CellCount());
  ForOwnedCells([&](Block* node,int,int,int,const Index& x) {
    for (int d=0;d<3;++d) Check(x[d]>=0 && x[d]<cells[d] &&
        std::abs((node->xmax[d]-node->xmin[d])/blockCells[d]-h)<1e-12*h,
        "application screen: compiled blocks do not realize the declared physical mesh");
    ++occupancy[CellID(x)];
  });
  MPI_Allreduce(occupancy.data(),multiplicity.data(),CellCount(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(std::all_of(multiplicity.begin(),multiplicity.end(),[](int n){return n==1;}),
      "application screen: mesh cells lack unique ownership");
#ifndef AMPS_SW1_PURE_ORBIT
  FS::AllowExperimentalGuidingCenterCoupling=true;
#endif
  FS::theta=0.5;
  // Keep the raw Gauss residual visible. An existing correction would
  // displace particles and change the experiment being compared.
  FS::DoDivECorrection=false;
  if (!RestartTrace::readDirectory.empty()) FS::StandaloneRestart::BeginResume();
  FS::SetIC=SetFields;
  FS::Init_IC();
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  // SetFields above wrote B^0 AND B^(-1) and exchanged them. The solver
  // invalidates history on initialization; declare the known interval only
  // after both buffers have been installed by this prescribed-state driver.
  PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(dt);
#endif
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  FS::LinearSolverSettings.Tol=1e-12;
  // Inherit the production iteration budget or the runtime linear_solver block.
  // SingleGlobalTimeStep stores the common step in slot zero, which is
  // independent of the compiled order of the electron and proton IDs.
  Check(FS::corrCoeff==0 && FS::LightSpeed==1 && PIC::ParticleWeightTimeStep::GlobalTimeStep[0]==dt,
      "application screen: unexpected solver or timestep configuration");
#if !defined(AMPS_SW1_PURE_ORBIT) && __has_include("sw1_induction.h")
  if (const char* induced=std::getenv("AMPS_SW1_PRESCRIBED_INDUCTION")) {
    Check(!combinedFilter,"application screen: prescribed induction requires raw Maxwell fields only");
    return RunSW1PrescribedInduction(induced);
  }
#endif
  if (fieldStride>0) {
    const auto name="application-fields-"+std::to_string(PIC::ThisThread)+".dat";
    fieldFile=std::fopen(name.c_str(),"w");
    Check(fieldFile!=nullptr,"application screen: cannot open the field trace");
  }
  if (PIC::ThisThread==0) {
    std::printf("APP_SETUP %d %d %d %d %d",cells[0],cells[1],cells[2],steps,PIC::nTotalThreads);
    for (double value:{h,dt,n0,b0,omegaI,electron.qCode,proton.qCode,electron.mCode,proton.mCode,flow[0],vt[0],vt[1]})
      std::printf(" %.17g",value);
    std::putchar('\n');
    if (closure || markersPerCell!=defaultMarkersPerCell || counterStride!=512 ||
        std::getenv("AMPS_SCREEN_MARKERS_PER_SPECIES") || std::getenv("AMPS_SCREEN_COUNTER_STRIDE"))
      std::printf("APP_LOAD %d %d\n",markersPerCell,counterStride);
    if (antitheticParallel) std::printf("APP_PARALLEL_LOAD antithetic-vpar\n");
    if (namedFilterCase) std::printf("APP_FILTER_CASE %s %s %s %s %d\n",caseName.c_str(),
        SF::Library::Find(filterSelection.kind)->name,SF::Library::AxisName(filterSelection.axis),
        absorbingBody ? "sphere" : "none",PIC::nTotalThreads);
    if (combinedFilter) std::printf("APP_CLOSURE_FILTER %s\n",filterArm.c_str());
    if (closure) {
      std::printf("APP_CLOSURE_SETUP %d %.17g %.17g %.17g %.17g %.17g",closurePolarization,
          amplitude,seedPhase,restElectricFraction,FS::theta,FS::LightSpeed);
      for (double u:flow) std::printf(" %.17g",u);
      for (double b:axis) std::printf(" %.17g",b0*b);
      for (int m:modes.front()) std::printf(" %d",m);
      for (double b:seedB) std::printf(" %.17g",b);
      std::putchar('\n');
    }
  }
  if (!PIC::ThisThread && fullOrbitElectrons)
    std::printf("SW1_ORBIT_MODEL Lapenta2017 %d\n",gyrophaseStream);
  const bool withRestart=RestartTrace::enabled || !RestartTrace::readDirectory.empty() || !RestartTrace::writeDirectory.empty();
  if (withRestart) RestartTrace::RegisterCounters();
  Check(!RestartTrace::rearm || !RestartTrace::readDirectory.empty(),"rearm control requires a resume");
  int firstStep=0;
  if (!RestartTrace::readDirectory.empty()) {
    const long completed=FS::StandaloneRestart::Restore(RestartTrace::readDirectory,RestartTrace::Configuration());
    Check(completed<steps,"SW-1 restart: final step must exceed saved step");
    firstStep=static_cast<int>(completed);
  }
  else Load();
  if (quietCIC) {
    MPI_Allreduce(MPI_IN_PLACE,&worstQuietMoment,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Check(worstQuietMoment<1e-13,"SW-1: quiet thermal current exceeds the corner budget");
    if (!PIC::ThisThread) std::printf("SW1_QUIET_CIC %.17g\n",worstQuietMoment);
  }
  // Keep the timing reduction outside the time loop. A barrier or reduction
  // at every step would add synchronization to the communication pattern
  // under study. Each duration brackets only the production PIC::TimeStep:
  // field solve, deposition, particle push and ordinary particle/field MPI.
  // Startup and the first call that assembles the matrix are separate samples.
  Check(!profileStep || (firstStep==0 && steps<std::numeric_limits<int>::max()),
      "application screen: profile requires a fresh step sequence fitting one MPI count");
  std::vector<double> profile(profileStep ? steps+1 : 0);
#ifdef AMPS_SW1_PURE_ORBIT
  // The GC-disabled build has no GC field/particle observers. Compare the
  // complete common physical state to the independently instrumented build.
  if (!PIC::ThisThread) std::printf("SW1_COMPILED_GC 0\n");
  if (RestartTrace::enabled) {
    if (RestartTrace::readDirectory.empty()) {
      FS::ComputeNetCharge(false);
      FS::UpdateOldNetCharge();
    }
    FS::StandaloneRestart::observeReconstructedDeposit=[](){ RestartTrace::Write(true); };
  }
  if (profileStep) profile[0]=MPI_Wtime()-setupStart;
  for (step=firstStep;step<=steps;++step) {
    if (step>firstStep) {
      const double start=profileStep ? MPI_Wtime() : 0.;
      PIC::TimeStep();
      if (profileStep) profile[step]=MPI_Wtime()-start;
      if (RestartTrace::enabled) FS::ComputeNetCharge(true);
      // Negative control injects a stale one-shot state only AFTER the
      // real first resumed step. The next call must refuse before rebuild.
      if (RestartTrace::rearm && step==firstStep+1) FS::StandaloneRestart::phase=FS::StandaloneRestart::Phase::NeedsRebuild;
    }
    if (RestartTrace::enabled) {
      FS::ComputeDivE();
      RestartTrace::Write();
    }
    WriteOrbitDigest();
  }
  if (!RestartTrace::writeDirectory.empty()) {
    MPI_Allreduce(sphereHits,RestartTrace::savedHits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    FS::StandaloneRestart::Save(RestartTrace::writeDirectory,RestartTrace::Configuration());
  }
  if (fieldFile) Check(std::fclose(fieldFile)==0,"SW-1: pure control file close");
#else
  if (absorbingBody) MPI_Allreduce(MPI_IN_PLACE,&initialPlasmaPairs,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Obs::ObserveField=ObserveSolve;
  Obs::ObservePush=FirstPush;
  const int observeIntrinsic=OptionalInteger("AMPS_SCREEN_INTRINSIC_MOMENTS",0);
  Check(observeIntrinsic==0 || observeIntrinsic==1,"application screen: intrinsic moment switch must be 0 or 1");
  if (OptionalInteger("AMPS_SCREEN_WORK_GRID",0)==1) {
    Check(observeIntrinsic && periodicScreen && (!combinedFilter || filterSelection.kind==SF::Kind::FullPeriodic),
          "SW-1: grid work requires periodic GC moments and an isotropic periodic filter or off");
    workGrid.resize(workColumns*CellCount());
    Continuity::Start();
    if (!PIC::ThisThread) {
      workStream=std::fopen("sw1-work-grid.bin","wbx");
      Check(workStream!=nullptr,"SW-1: cannot create grid work file");
      const std::uint32_t byteOrder=0x01020304;
      Check(std::fwrite(&byteOrder,sizeof(byteOrder),1,workStream)==1,"SW-1: grid work header");
    }
  }
  if (observeIntrinsic) {
    const auto name="application-intrinsic-"+std::to_string(PIC::ThisThread)+".dat";
    intrinsicFile=std::fopen(name.c_str(),"wx");
    Check(intrinsicFile!=nullptr,"application screen: cannot create GC cell moment file");
    Obs::ObserveMarginDetail=ObserveMarginDetail;
  }
  else if (filterArm=="seam-y") Obs::ObserveMargin=ObserveMargin;
  // The samples at step 0 describe the initial half-level particle
  // population and integer fields. Each subsequent step samples the
  // completed transition. APP_COMPLETE is emitted only after the
  // expected last diagnostic and a successful close of the field trace.
  if (profileStep) profile[0]=MPI_Wtime()-setupStart;
  for (step=0;step<=steps;++step) {
    if (step>0) {
      // The step-zero diagnostic samples the prescribed raw fields. The
      // first production deposit initializes both filtered B levels and
      // E^n before any enabled gather or affine response can use them.
      if ((combinedFilter || hasFilter) && step==1) {
        if (filterArm=="interior-box")
          FS::SpatialFilter::EnableInteriorMatched(interiorGuard,exclusionMin.data(),exclusionMax.data());
        else if (filterArm=="interior") FS::SpatialFilter::EnableInteriorMatched(interiorGuard);
        else SF::Configure(filterSelection);
      }
      if (closure) std::fill(closurePush.begin(),closurePush.end(),0.0L);
      const double start=MPI_Wtime();
      PIC::TimeStep();
      if (profileStep) profile[step]=MPI_Wtime()-start;
      if (intrinsicFile) {
        MPI_Allreduce(MPI_IN_PLACE,parallelWork.data(),parallelWork.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        if (PIC::ThisThread==0) {
          std::printf("SW1_PARALLEL_WORK %d",step);
          for (long double value:parallelWork) std::printf(" %.17Le",value);
          std::putchar('\n');
        }
        parallelWork.fill(0);
      }
      if (Obs::ObserveMargin || intrinsicFile) ReportMargin(Obs::MarginSite::Predictor,Obs::SolveDeposit);
      // Use the production-published field halos for the constraint and
      // moment diagnostics. An extra full exchange would hide halo defects.
      const auto& report=FS::LinearSolverReport;
      if (PIC::ThisThread==0) std::printf("APP_SOLVE %d %d %d %.17g %.17g %.17g %.17g\n",step,
          report.nGmresIterations,report.nGmresCalls,report.RelativeResidual,report.RhsNorm,report.ResidualNorm,MPI_Wtime()-start);
      if (PIC::ThisThread==0 && (closure || combinedFilter))
        std::printf("APP_SOLVE_TARGET %d %.17g\n",step,report.Tol);
      if (step==1) {
        std::array<long double,8> sum{};
        MPI_Allreduce(firstPush.data(),sum.data(),sum.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        const auto loaded=absorbingBody ? initialPlasmaPairs : markersPerCell*CellCount();
        Check(sum[6]==loaded && sum[7]==loaded,
              "application screen: missing or duplicate first pushes");
        if (PIC::ThisThread==0) {
          std::printf("APP_FIRST %llu",static_cast<unsigned long long>(solveDeposit));
          for (long double x:firstCurrent) std::printf(" %.17Le",x);
          for (long double x:sum) std::printf(" %.17Le",x);
          std::printf("\n");
        }
        if (!closure && !intrinsicFile && !fullOrbitElectrons) Obs::ObservePush=nullptr;
      }
      if (closure) {
        std::vector<long double> local(6*modes.size());
        for (int s=0;s<2;++s) {
          for (std::size_t m=0;m<modes.size();++m)
            std::copy_n(closurePush.data()+12*m+6*s,6,local.data()+6*m);
          PrintModes("APP_CLOSURE_PUSH",s==0 ? "0" : "1",local);
        }
      }
    }
    State();
    if (PushEnergy::enabled && step>0) PushEnergy::Finish();
    if (SpectralWork::enabled && step>0) SpectralWork::FinishStep();
    if (fullOrbitElectrons) WriteOrbitDigest();
  }
  if (fieldFile) Check(std::fclose(fieldFile)==0,"application screen: could not close the field trace");
  if (PushEnergy::file) Check(std::fclose(PushEnergy::file)==0,"cannot close push energy file");
  if (CellEnergy::file) Check(std::fclose(CellEnergy::file)==0,"SW-1: cannot close cell energy grid");
  if (SpectralWork::file) Check(std::fclose(SpectralWork::file)==0,"SW-1: cannot close spectral work grid");
  if (Continuity::stream) Check(!std::fclose(Continuity::stream),"SW-1: continuity file close");
  if (workStream) Check(std::fclose(workStream)==0,"SW-1: grid work close");
  if (intrinsicFile) Check(std::fclose(intrinsicFile)==0,"application screen: could not close GC cell moments");
#endif
  if (profileStep) {
    std::vector<double> maximum(profile.size());
    MPI_Reduce(profile.data(),maximum.data(),profile.size(),MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      std::printf("APP_PROFILE_SETUP_V1 %.17g\n",maximum[0]);
      for (int s=1;s<=steps;++s) std::printf("APP_PROFILE_STEP_V1 %d %.17g\n",s,maximum[s]);
    }
  }
  if (PIC::ThisThread==0) std::printf("APP_COMPLETE %d\n",steps);
  MPI_Finalize();
  return EXIT_SUCCESS;
}
}

#if !defined(AMPS_SW1_PURE_ORBIT) && __has_include("sw1_induction.h")
#include "sw1_induction.h"
#endif
