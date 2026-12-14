#include "pic.h"
#include "gauss_correction.h"
#include "centre_charge_shape.h"
#include "comoving_current.h"
#include "gauss_admission.h"
#if _MESH_DIMENSION_ == 3
#include "gauss_relocation.h"
#include "gauss_box_direction.h"
#include "bounded_full_orbit_fields.h"
#include "insulating_body_charge.h"
#endif
#include <climits>
#include <cstdio>
#include <cstdint>
#include <iterator>
#include <cfenv>
#include <set>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection {
namespace {
using namespace PeriodicGauss;
using GaussTrial::Interval;
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
Settings cfg;
bool enabled=false,initialized=false;
std::uint64_t steps=0,stride=0;
Field oldError,newError;
void Require(bool ok,const char* message) {
  if (!ok) exit(__LINE__,__FILE__,message);
}
#if _MESH_DIMENSION_ == 3
GaussRelocation::Layout layout;
GaussRelocation::Sphere sphere{};
bool hasSphere=false;
std::vector<int> active;
std::vector<Region> regions;
constexpr Index nb{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
constexpr bool periodic=_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_;
const double fourPi=4*std::acos(-1.);
using PBByte=ParticleBuffer::byte;
struct Grid {
  Vec lo{},h{};
  Index n{};
  int size=0;
  double volume=0;
  long generation=0;
  struct Site {Block* block; Index ijk; int cell,id; double* data;};
  std::vector<Site> sites;
  int ID(Block* b,int i,int j,int k) const {
    Index m{i,j,k};
    for(int d=0;d<3;++d){
      m[d]+=static_cast<int>(std::llround((b->xmin[d]-lo[d])/h[d]));
      if(periodic) m[d]=(m[d]%n[d]+n[d])%n[d];
      if(m[d]<0 || m[d]>=n[d]) return -1;
    }
    return m[0]+n[0]*(m[1]+n[1]*m[2]);
  }
  void Build() {
    sites.clear();
    Vec high,widthMin,widthMax{};
    for(int d=0;d<3;++d){lo[d]=INFINITY;high[d]=-INFINITY;widthMin[d]=INFINITY;}
    for(int ib=0;ib<DomainBlockDecomposition::nLocalBlocks;++ib){
      auto* b=DomainBlockDecomposition::BlockTable[ib];
      if(!b->block || b->Thread!=ThisThread || b->IsGhostNodeFlag) continue;
      for(int d=0;d<3;++d){
        lo[d]=std::min(lo[d],b->xmin[d]); high[d]=std::max(high[d],b->xmax[d]);
        const double w=(b->xmax[d]-b->xmin[d])/nb[d];
        widthMin[d]=std::min(widthMin[d],w); widthMax[d]=std::max(widthMax[d],w);
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,lo.data(),3,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,high.data(),3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,widthMin.data(),3,MPI_DOUBLE,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,widthMax.data(),3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    size=1;volume=1;
    for(int d=0;d<3;++d){
      h[d]=widthMin[d];
      Require(h[d]>0 && std::isfinite(h[d]) && h[d]==widthMax[d],"Gauss: uniform cell widths required");
      const double extent=(high[d]-lo[d])/h[d];
      Require(extent>=2 && extent<=INT_MAX/size && extent==std::round(extent),"Gauss: invalid uniform extent");
      n[d]=static_cast<int>(extent);size*=n[d];volume*=h[d];
    }
    Require(volume>0 && std::isfinite(volume),"Gauss: invalid cell volume");
    std::vector<int> owners(size);
    for(int ib=0;ib<DomainBlockDecomposition::nLocalBlocks;++ib){
      auto* b=DomainBlockDecomposition::BlockTable[ib];
      if(!b->block || b->Thread!=ThisThread || b->IsGhostNodeFlag) continue;
      for(int k=0;k<nb[2];++k) for(int j=0;j<nb[1];++j) for(int i=0;i<nb[0];++i){
        const int id=ID(b,i,j,k);
        Require(id>=0,"Gauss: physical centre outside domain");
        auto* c=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        Require(c,"Gauss: field-through-body mesh requires every physical centre");
        auto* data=reinterpret_cast<double*>(c->GetAssociatedDataBufferPointer()+CPLR::DATAFILE::Offset::MagneticField.RelativeOffset);
        sites.push_back({b,{i,j,k},i+nb[0]*(j+nb[1]*k),id,data});++owners[id];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,owners.data(),size,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Require(std::all_of(owners.begin(),owners.end(),[](int count){return count==1;}),"Gauss: missing or duplicate centre owner");
    generation=Mesh::mesh->nMeshModificationCounter;
  }
  Field Read(int offset) const {
    Field f(size);
    for(const auto& s:sites) f[s.id]=s.data[offset];
    MPI_Allreduce(MPI_IN_PLACE,f.data(),size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return f;
  }
} grid;
struct Marker {
  long ptr; Block* block; int bin; Vec x; double charge; bool active;
};
std::vector<Marker> Markers() {
  std::vector<Marker> result;
  for(const auto& s:grid.sites)
    for(long p=s.block->block->FirstCellParticleTable[s.cell];p!=-1;p=ParticleBuffer::GetNext(p)){
      PBByte* data=ParticleBuffer::GetParticleDataPointer(p);
      const int species=ParticleBuffer::GetI(data);
      const double weight=s.block->block->GetLocalParticleWeight(species)*ParticleBuffer::GetIndividualStatWeightCorrection(data);
      const double q=Units::ParticleChargeMass(species).qGaussian*weight;
      Vec x; ParticleBuffer::GetX(x.data(),data);
      Require(std::isfinite(q) && weight>0,"Gauss: invalid represented weight or charge");
      const bool selected=species==cfg.movableSpecies || species==cfg.additionalMovableSpecies;
      result.push_back({p,s.block,s.cell,x,q,selected && (!cfg.protectSphere || !layout.ProtectedMarker(x,sphere))});
    }
  return result;
}
struct Endpoint {Block* block;Vec x;};
struct Density {Field value,error;};

// Deposit using the destination's production shape (including frozen species).
// Local cell IDs also address allocated ghost centres. Map these to global
// physical IDs and MPI-sum the contributions from owner particles once.
// No scratch operation rotates a charge level or writes to a particle list.
Density Deposit(const std::vector<Marker>& markers,const std::vector<Endpoint>& ends) {
  Require(markers.size()==ends.size(),"Gauss: endpoint count differs from marker count");
  Field raw(grid.size),weightBound(grid.size);
  std::vector<long long> terms(grid.size);
  for(size_t p=0;p<markers.size();++p){
    auto endpoint=ends[p]; const double q=markers[p].charge;
    CentreChargeShape::Deposit(endpoint.x.data(),endpoint.block,q,[&](int local,Mesh::cDataCenterNode*,double value){
      int i,j,k;Mesh::mesh->convertCenterNodeLocalNumber2LocalCoordinates(local,i,j,k);
      const int id=grid.ID(endpoint.block,i,j,k);
      Require(id>=0 && std::isfinite(value),"Gauss: damaged endpoint stencil");
      raw[id]+=value;
    });
    // Include neighbouring zero-weight or marginal support. On a uniform
    // mesh the centre hat is 1-Lipschitz per grid coordinate. Bounding
    // using |Q| (including almost-zero hats) avoids a relative-error claim
    // at a CIC knot. Translation to local coordinates is block-relative.
    Index bin;
    for(int d=0;d<3;++d)
      bin[d]=static_cast<int>(std::floor((endpoint.x[d]-endpoint.block->xmin[d])/grid.h[d]));
    for(int k=-1;k<=1;++k) for(int j=-1;j<=1;++j) for(int i=-1;i<=1;++i){
      const int id=grid.ID(endpoint.block,bin[0]+i,bin[1]+j,bin[2]+k);
      if(id>=0){weightBound[id]+=std::abs(q);++terms[id];}
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,raw.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,weightBound.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,terms.data(),grid.size,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Density out{std::move(raw),Field(grid.size)};
  const double u=std::numeric_limits<double>::epsilon()/2;
  const int maxBlock=*std::max_element(nb.begin(),nb.end());
  for(int i=0;i<grid.size;++i){
    // The block-local fractional coordinate uses a subtraction, division
    // and rescaling up to nb[d]. Three factors and the bounded surviving-
    // weight normalization (retained weight >= 1/8) amplify these errors.
    // 1024*(nb_max+2) is a conservative operation-equivalent allowance
    // for these shape, weight and volume evaluations. Up to 27 neighbouring
    // blocks feed a centre; add one addition per contribution and allow a
    // full-rank reduction chain. The extra gamma factor covers rounding in
    // weightBound itself. Use an absolute enclosure also at neutral cells.
    const long double m=1024.L*(maxBlock+2)+terms[i]+27.L*(nTotalThreads+1);
    const long double mu=m*u;
    Require(mu<.5L,"Gauss: summation error bound is unresolved");
    const long double g=mu/(1-mu);
    out.value[i]/=grid.volume;
    out.error[i]=std::nextafter(static_cast<double>(g/(1-g)*weightBound[i]/grid.volume+
        m*std::numeric_limits<double>::denorm_min()*(1+1.L/grid.volume)),INFINITY);
    Require(std::isfinite(out.value[i]) && std::isfinite(out.error[i]),"Gauss: nonfinite charge or error bound");
  }
  return out;
}
std::vector<Endpoint> Starts(const std::vector<Marker>& ms) {
  std::vector<Endpoint> endpoints;
  for(const auto& m:ms) endpoints.push_back({m.block,m.x});
  return endpoints;
}
double Compare(const Field& live,const Density& trial,const Field& liveRadius) {
  double maximum=0;
  for(int i=0;i<grid.size;++i){
    double err=std::abs(live[i]-trial.value[i]);
    Require(std::isfinite(err) && err<=trial.error[i]+liveRadius[i],"Gauss: post-deposit density bound exceeded");
    maximum=std::max(maximum,err);
  }
  return maximum;
}
Interval Around(double x,double radius) {return Interval(x)+Interval(-radius,radius);}
void Validate() {
  Require(!DoDivECorrection,"Gauss: legacy and constrained corrections cannot run together");
  Require(_PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_OFF_ &&
      _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
      _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_ && !ComovingCurrent::Enabled() &&
      _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_OFF_ &&
      _SIMULATION_TIME_STEP_MODE_==_SINGLE_GLOBAL_TIME_STEP_,
      "Gauss: standalone nonrelativistic full-orbit laboratory current and global NORM steps required");
  Require(std::fegetround()==FE_TONEAREST,"Gauss: charge error bounds require round-to-nearest");
#ifdef __FAST_MATH__
  Require(false,"Gauss: error enclosures require a build without fast math");
#endif
  Mover::RequireECSIMFullOrbitMover();
  Require(grid.generation==Mesh::mesh->nMeshModificationCounter,"Gauss: mesh changed during fixed-mesh work package");
}
#endif
} // namespace
bool Enabled(){return enabled;}
ChargeLevel ReadChargeLevel(bool previous) {
#if _MESH_DIMENSION_ == 3
  Require(initialized,"Gauss: cannot read uninitialized charge history");
  Validate();
  ChargeLevel level{grid.Read(previous ? netChargeOldIndex : netChargeNewIndex),Field(grid.size)};
  if(InsulatingBodyCharge::Enabled()){
    for(const auto& site:grid.sites){
      const auto& i=site.ijk;
      auto* centre=site.block->block->GetCenterNode(_getCenterNodeLocalNumber(i[0],i[1],i[2]));
      level.retained[site.id]=InsulatingBodyCharge::Density(centre,previous);
    }
    MPI_Allreduce(MPI_IN_PLACE,level.retained.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }
  return level;
#else
  Require(false,"Gauss: three space dimensions required");
  return {};
#endif
}
void Configure(const Settings& s) {
#if _MESH_DIMENSION_ == 3
  // All ranks enter the solver collectives in the order selected by this
  // receipt. Check effective values at startup, before even the first field
  // read. Broadcasting explicit numeric fields avoids C++ struct padding.
  const double local[] = {double(s.movableSpecies),s.cadence,s.eta,s.gamma,s.maxCellFraction,
      s.normalTolerance,s.compatibilityTolerance,double(s.maxIterations),s.minDecreaseRatio,
      double(s.maxHalvings),double(s.protectSphere),s.sphereCentre[0],s.sphereCentre[1],s.sphereCentre[2],
      s.sphereRadius,double(s.calibratedPilot),s.absoluteUnsupported,dtTotal,double(proposeDirection!=nullptr),
      double(s.sphereBoxDirection),double(s.additionalMovableSpecies),double(observeHistory!=nullptr),double(s.passes),
      double(s.lastCorrectionEvent)};
  std::vector<double> root(std::begin(local),std::end(local));
  MPI_Bcast(root.data(),int(root.size()),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
  int mismatch=!std::equal(root.begin(),root.end(),std::begin(local));
  MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Require(!mismatch,"Gauss: inconsistent settings across MPI ranks");
  Require(!enabled && s.movableSpecies>=0 && s.movableSpecies<nTotalSpecies &&
          Units::ParticleChargeMass(s.movableSpecies).qGaussian!=0 &&
          s.eta>0 && s.eta<=1 && s.gamma>0 && s.gamma<=1 &&
          s.maxCellFraction>0 && s.maxCellFraction<=1./64 &&
          s.normalTolerance>0 && std::isfinite(s.normalTolerance) &&
          s.compatibilityTolerance>0 && std::isfinite(s.compatibilityTolerance) &&
          s.maxIterations>0 && s.minDecreaseRatio>0 && s.minDecreaseRatio<=1 &&
          s.maxHalvings>=0 && s.maxHalvings<=std::numeric_limits<double>::digits,
          "Gauss: invalid or repeated configuration");
  Require(s.additionalMovableSpecies==-1 ||
          (s.sphereBoxDirection && s.additionalMovableSpecies>=0 && s.additionalMovableSpecies<nTotalSpecies &&
           s.additionalMovableSpecies!=s.movableSpecies &&
           Units::ParticleChargeMass(s.additionalMovableSpecies).qGaussian!=0),
          "Gauss: additional species requires a distinct charged species in the bounded box pilot");
  Require(s.passes==1 || (s.passes==3 && s.sphereBoxDirection),
          "Gauss: three passes require the bounded box pilot");
  Require(s.lastCorrectionEvent>=0 &&
          (s.lastCorrectionEvent==0 || (s.sphereBoxDirection && s.calibratedPilot)),
          "Gauss: cutoff requires the calibrated bounded box pilot");
  Require(s.strata.size()<=INT_MAX,"Gauss: too many regions");
  int regionCount=static_cast<int>(s.strata.size());
  MPI_Bcast(&regionCount,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Require(s.strata.size()==size_t(regionCount),"Gauss: inconsistent region count");
  std::set<std::string> names;
  for(const auto& region:s.strata){
    Require(s.calibratedPilot && !region.name.empty() && region.name.size()<=INT_MAX &&
            region.name.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-")==std::string::npos &&
            names.insert(region.name).second && region.name!="domain" &&
            std::isfinite(region.absoluteUnsupported) && region.absoluteUnsupported>0,
            "Gauss: invalid or duplicate calibrated region");
    int length=static_cast<int>(region.name.size());
    MPI_Bcast(&length,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
    std::string label=region.name;label.resize(length);
    MPI_Bcast(label.data(),length,MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
    const double values[]={double(region.first[0]),double(region.first[1]),double(region.first[2]),
        double(region.end[0]),double(region.end[1]),double(region.end[2]),region.absoluteUnsupported};
    std::vector<double> declared(std::begin(values),std::end(values));
    MPI_Bcast(declared.data(),int(declared.size()),MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
    Require(label==region.name && std::equal(declared.begin(),declared.end(),std::begin(values)),
            "Gauss: inconsistent regional budget or geometry");
  }
  const double count=s.cadence/dtTotal;
  Require(std::isfinite(count) && count>=1 && count<std::ldexp(1.,53) && count==std::floor(count),
          "Gauss: cadence must be a positive integral number of global timesteps");
  stride=static_cast<std::uint64_t>(count);
  cfg=s;grid.Build();Validate();layout.Initialize(nTotalSpecies);
  Require(!proposeDirection || (periodic && s.calibratedPilot),
          "Gauss: pilot direction requires periodic geometry and calibrated admission");
  // The physical mover below the target-independent path supports one
  // registered sphere. Other inner surfaces need their own segment test.
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  Require(Mesh::mesh->InternalBoundaryList.size()<=1,"Gauss: multiple internal surfaces require separate geometry");
#endif
  if(auto* body=Mover::GetRegisteredInternalSphere()){
    hasSphere=true;
    std::copy_n(body->OriginPosition,3,sphere.centre.begin());
    sphere.radius=body->Radius;
    Require(!periodic && GaussRelocation::ValidSphere(sphere),"Gauss: invalid registered sphere");
    Require(!s.protectSphere || (sphere.centre==s.sphereCentre && sphere.radius==s.sphereRadius),
            "Gauss: protection geometry disagrees with registered mover geometry");
  }
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  Require(Mesh::mesh->InternalBoundaryList.empty() || hasSphere,"Gauss: unhandled internal boundary");
#endif
  Require(!s.protectSphere || hasSphere,"Gauss: protected sphere missing from physical mover");
  if(s.sphereBoxDirection){
    Require(!periodic && hasSphere && s.protectSphere && s.calibratedPilot && s.strata.empty() &&
            proposeDirection==nullptr,
            "Gauss: bounded direction requires the protected sphere, calibrated domain and exclusive direction");
    if(!ThisThread) std::printf("FO_GAUSS_DIRECTION_V1 sphere-box-admm beta_maxdiag=0.001 relaxation=1.6 "
        "max_iterations=%d interval=8 requested_fraction=0.70 support=retain-sparse work_limit=error\n",s.maxIterations);
  }
  // Physical loss of a marker at fixed contact removes q*S_i/V from plasma
  // density. At fixed E and old history this alone increases R_gamma by
  // 4*pi*gamma*q*S_i/V. In retained-charge mode the signed deposit on the
  // body cancels that bookkeeping jump. In impact-exclusion mode remove
  // affected rows and freeze markers with intersecting charge support so
  // this artificial displacement cannot try to supply missing wall charge.
  // In either mode Preflight rejects a displacement through the solid:
  // only a physical timestep can generate a collection or reflection event.
  Require(!hasSphere || s.protectSphere || InsulatingBodyCharge::Enabled(),
          "Gauss: absorbing sphere requires impact exclusion or retained charge");
  Require(!s.calibratedPilot || (s.absoluteUnsupported>0 && std::isfinite(s.absoluteUnsupported)),
          "Gauss: pilot requires calibrated absolute density budget");
  active.assign(grid.size,0);
  for(const auto& site:grid.sites){
    Vec centre;
    for(int d=0;d<3;++d) centre[d]=site.block->xmin[d]+(site.ijk[d]+.5)*grid.h[d];
    const bool pinned=!periodic && isBoundaryCell(centre.data(),grid.h.data(),site.block);
    active[site.id]=!pinned && (!s.protectSphere || !GaussRelocation::ProtectedCentre(centre,grid.h,sphere));
  }
  MPI_Allreduce(MPI_IN_PLACE,active.data(),grid.size,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(s.calibratedPilot){
    auto addRegion=[&](const Stratum& r){
      Region region{{},r.absoluteUnsupported,r.name};
      for(int d=0;d<3;++d) Require(r.first[d]>=0 && r.first[d]<r.end[d] && r.end[d]<=grid.n[d],
                                  "Gauss: regional indices outside mesh");
      for(int k=r.first[2];k<r.end[2];++k) for(int j=r.first[1];j<r.end[1];++j)
        for(int i=r.first[0];i<r.end[0];++i) region.centres.push_back(i+grid.n[0]*(j+grid.n[1]*k));
      regions.push_back(std::move(region));
      if(!ThisThread) std::printf("FO_GAUSS_REGION name=%s first=%d,%d,%d end=%d,%d,%d relative=0.05 absolute=%.17g\n",
          r.name.c_str(),r.first[0],r.first[1],r.first[2],r.end[0],r.end[1],r.end[2],r.absoluteUnsupported);
    };
    addRegion({"domain",{0,0,0},grid.n,s.absoluteUnsupported});
    for(const auto& r:s.strata) addRegion(r);
  }
  enabled=true;
  if(ThisThread==0) std::printf("FO_GAUSS_CONFIG_V1 mode=constrained species=%d cadence=%.17g eta=%.17g gamma=%.17g cap=%.17g normal=%.17g compatible=%.17g iterations=%d ratio=%.17g halvings=%d units=NORM legacy=off active=%s compatibility=%s bound=absolute-shape-sum-v1 abs_budget=%.17g body=%s sphere_x=%.17g sphere_y=%.17g sphere_z=%.17g sphere_R=%.17g\n",
      cfg.movableSpecies,cfg.cadence,cfg.eta,cfg.gamma,cfg.maxCellFraction,cfg.normalTolerance,
      cfg.compatibilityTolerance,cfg.maxIterations,cfg.minDecreaseRatio,cfg.maxHalvings,periodic?"periodic":"unpinned",
      s.calibratedPilot?"calibrated":"strict",s.absoluteUnsupported,s.protectSphere?"impact-exclusion":(hasSphere?"insulating-retained":"none"),
      sphere.centre[0],sphere.centre[1],sphere.centre[2],sphere.radius);
  if(!ThisThread && (s.additionalMovableSpecies>=0 || observeHistory))
    std::printf("FO_GAUSS_PILOT_SETTINGS primary=%d additional=%d dt=%.17g stride=%llu retained=%d\n",
        s.movableSpecies,s.additionalMovableSpecies,dtTotal,static_cast<unsigned long long>(stride),
        int(InsulatingBodyCharge::Enabled()));
#else
  Require(false,"Gauss: three space dimensions required");
#endif
}
void InitializeHistory() {
#if _MESH_DIMENSION_ == 3
  Require(enabled && !initialized,"Gauss: fresh history must be initialized exactly once");
  Validate(); ComputeNetCharge(false);
  auto ms=Markers();auto scratch=Deposit(ms,Starts(ms));
  Compare(grid.Read(netChargeNewIndex),scratch,scratch.error);
  newError=scratch.error;oldError=newError;
  UpdateOldNetCharge();initialized=true;
#endif
}
void AdvanceHistory() {
#if _MESH_DIMENSION_ == 3
  Require(initialized,"Gauss: missing initial charge history");Validate();
  oldError=newError;ComputeNetCharge(true);
  auto ms=Markers();auto scratch=Deposit(ms,Starts(ms));
  Compare(grid.Read(netChargeNewIndex),scratch,scratch.error);newError=std::move(scratch.error);
#endif
}
static Event EvaluateSnapshot(bool suppressRelocation) {
  Event event;
#if _MESH_DIMENSION_ == 3
  Require(initialized,"Gauss: missing history before correction");Validate();
  ComputeDivE();const Field div=grid.Read(divEIndex),old=grid.Read(netChargeOldIndex),now=grid.Read(netChargeNewIndex);
  const auto markers=Markers();
  auto base=Starts(markers);
  auto check=Deposit(markers,base);
  Compare(now,check,newError);
  std::vector<PeriodicGauss::Row> rows;
  std::vector<size_t> eligible;
  std::vector<int> scoreRow=active;
  Field tangentPower(grid.size),divError(grid.size);
  int knot=0;
  for(size_t p=0;p<markers.size();++p) if(markers[p].active){
    PeriodicGauss::Row row{};
    const auto status=PeriodicGauss::BuildRow(markers[p].x,grid.lo,grid.h,grid.n,markers[p].charge,row,!periodic);
    Require(status!=PeriodicGauss::RowStatus::InvalidInput,"Gauss: invalid launch state");
    if(status==PeriodicGauss::RowStatus::InitialKnot){knot=1;continue;}
    for(int j=0;j<8;++j){
      if(!active[row.centre[j]]) row.gradient[j]={};
      for(double g:row.gradient[j]) tangentPower[row.centre[j]]+=std::abs(g);
    }
    eligible.push_back(p);rows.push_back(row);
  }
  MPI_Allreduce(MPI_IN_PLACE,&knot,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

  MPI_Allreduce(MPI_IN_PLACE,tangentPower.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(cfg.calibratedPilot) for(int i=0;i<grid.size;++i) scoreRow[i]&=tangentPower[i]>0;
  // The production divergence forms twelve differences of E at corners,
  // divides by the cell width and averages the four edges of each face.
  // Bound absolute error using the sum of the magnitudes of the input
  // corners. A zero or nearly cancelling divergence still has an enclosure.
  for(const auto& site:grid.sites){
    auto ijk=site.ijk;
    long double magnitude=0;
    for(int j=0;j<8;++j){
      auto* c=site.block->block->GetCornerNode(_getCornerNodeLocalNumber(
          ijk[0]+(j&1),ijk[1]+((j>>1)&1),ijk[2]+((j>>2)&1)));
      auto* e=reinterpret_cast<double*>(c->GetAssociatedDataBufferPointer()+CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);
      for(int d=0;d<3;++d) magnitude+=std::abs(static_cast<long double>(e[d]))/grid.h[d];
    }
    divError[site.id]=std::nextafter(static_cast<double>(32*std::numeric_limits<double>::epsilon()*magnitude+
        64*std::numeric_limits<double>::denorm_min()),INFINITY);
  }
  MPI_Allreduce(MPI_IN_PLACE,divError.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  std::vector<Interval> r0(grid.size),target(grid.size);
  const Interval fourPiI(std::nextafter(fourPi,-INFINITY),std::nextafter(fourPi,INFINITY));
  const Interval gamma(cfg.gamma);
  Field b(grid.size),requestErrors(grid.size),requestsAll(grid.size);
  bool zero=true;
  long double fullNorm2=0,fullError2=0;
  Field bodyOld(grid.size),bodyNow(grid.size);
  if(InsulatingBodyCharge::Enabled()){
    for(const auto& site:grid.sites){
      auto ijk=site.ijk;
      auto* c=site.block->block->GetCenterNode(_getCenterNodeLocalNumber(ijk[0],ijk[1],ijk[2]));
      bodyOld[site.id]=InsulatingBodyCharge::Density(c,true);
      bodyNow[site.id]=InsulatingBodyCharge::Density(c,false);
    }
    for(auto* f:{&bodyOld,&bodyNow}) MPI_Allreduce(MPI_IN_PLACE,f->data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }
  for(int i=0;i<grid.size;++i){
    r0[i]=Around(div[i],divError[i])-fourPiI*((Interval(1)-gamma)*(Around(old[i],oldError[i])+Interval(bodyOld[i]))+gamma*(Around(now[i],newError[i])+Interval(bodyNow[i])));
    target[i]=(Interval(1)-Interval(cfg.eta))*r0[i];
    const double request=cfg.eta*(div[i]/fourPi-(1-cfg.gamma)*(old[i]+bodyOld[i])-cfg.gamma*(now[i]+bodyNow[i]))/cfg.gamma;
    const Interval fullUncertainty=Interval(cfg.eta)*r0[i]/(fourPiI*gamma)-Interval(request);
    fullNorm2+=static_cast<long double>(request)*request*grid.volume;
    fullError2+=std::pow(std::max(std::abs(fullUncertainty.lo),std::abs(fullUncertainty.hi)),2)*grid.volume;
    Require(std::isfinite(request) && fullUncertainty.valid(),"Gauss: nonfinite full-domain request");
    requestsAll[i]=request;
    requestErrors[i]=std::nextafter(static_cast<double>(std::max(std::abs(fullUncertainty.lo),std::abs(fullUncertainty.hi))),INFINITY);
    if(!scoreRow[i]) continue;
    b[i]=request;
    Require(std::isfinite(b[i]) && r0[i].valid(),"Gauss: nonfinite residual");
    zero&=b[i]==0;
  }
  event.fullRequestNorm=std::sqrt(fullNorm2);
  event.fullRequestError=std::nextafter(static_cast<double>(std::sqrt(fullError2)),INFINITY);
  if(observeRequest) observeRequest(steps,{div,old,now,requestsAll,scoreRow});
  // A cutoff changes a single intervention decision. At scheduled push k
  // both arms report the same kind of request
  //   b_k = (eta/gamma) [div_h E_k/(4*pi)
  //                 - (1-gamma)*rho_(k-1)^+ - gamma*rho_k^-].
  // Charge densities include the retained body charge, and the minus and
  // plus superscripts refer to positions before and after relocation.
  // Skipping here sets delta_k = rho_k^+ - rho_k^- = 0 without disturbing
  // the freshly rotated histories or evaluating any trial direction. The
  // subsequent physical response to earlier accepted moves remains in E,
  // in the plasma positions and in the deposit at the next physical push.
  if(suppressRelocation){event.status="cutoff-suppressed";return event;}
  if(knot && !zero){event.status="initial-knot";return event;}
  if(zero){
    event.status=cfg.calibratedPilot && event.fullRequestNorm>event.fullRequestError ?
        "no-active-request" : "no-request";
    return event;
  }
  PeriodicGauss::Solution sol;
  std::vector<GaussBox::Bounds> originalBoxes;
  Vec boxCap{};
  if(cfg.sphereBoxDirection){
    // The default direction minimizes charge-weighted motion over the
    // unconstrained tangent fit. This branch fits the actual bounded
    // request first. It therefore has its own primal/dual certificate.
    // The independent full residual and charge-deposition tests below
    // apply to both. No normal-equation certificate is fabricated.
    for(int d=0;d<3;++d) boxCap[d]=cfg.maxCellFraction*grid.h[d];
    std::vector<int> support(grid.size);
    for(size_t p=0;p<eligible.size();++p){
      const auto& x=markers[eligible[p]].x;
      const auto& row=rows[p];
      for(int j=0;j<8;++j){
        if(row.gradient[j]==Vec{}) continue;
        bool counted=false;
        for(int k=0;k<j;++k) counted|=row.centre[k]==row.centre[j] && row.gradient[k]!=Vec{};
        if(!counted) ++support[row.centre[j]];
      }
      originalBoxes.push_back(GaussBox::SupportBox(x,grid.lo,grid.h,grid.n,boxCap,scoreRow));
    }
    MPI_Allreduce(MPI_IN_PLACE,support.data(),grid.size,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    int sparseRows=0;long double sparseSum=0,sparseNorm2=0;
    for(int i=0;i<grid.size;++i) if(scoreRow[i] && support[i]<=2){
      ++sparseRows;sparseSum+=b[i]*grid.volume;sparseNorm2+=b[i]*b[i]*grid.volume;
    }
    const auto box=GaussBox::Solve(rows,b,scoreRow,originalBoxes,boxCap,grid.volume,cfg.absoluteUnsupported,
                                   event.fullRequestError,cfg.maxIterations,MPI_GLOBAL_COMMUNICATOR);
    using BS=GaussBox::Status;
    const char* disposition=box.status==BS::Feasible ? "feasible" : box.status==BS::FullBoxExcluded ?
        "full-cap-linear-refusal" : box.status==BS::RestrictedBoxExcluded ? "inner-box-linear-refusal" :
        box.status==BS::Exhausted ? "work-limit" : "invalid";
    if(!ThisThread) std::printf("FO_GAUSS_BOX step=%llu status=%s rows=%d bandwidth=%d iterations=%d "
      "checks=%d reductions=%d upper=%.17g full_lower=%.17g inner_lower=%.17g sparse_rows=%d "
      "sparse_signed=%.17Lg sparse_norm=%.17Lg weighted_shift=%.17g moved=%lld\n",
      static_cast<unsigned long long>(steps),disposition,box.rows,box.bandwidth,box.iterations,box.evaluations,
      box.reductions,box.upper*std::sqrt(grid.volume),box.fullLower*std::sqrt(grid.volume),
      box.restrictedLower*std::sqrt(grid.volume),sparseRows,sparseSum,std::sqrt(sparseNorm2),box.weightedShift,box.moved);
    Require(box.status!=BS::Invalid && box.status!=BS::Exhausted,
            "Gauss: uncertified bounded direction or exhausted row-space solve");
    event.iterations=box.iterations;
    if(box.status!=BS::Feasible){
      event.status=disposition;
      event.unsupported=box.upper/std::sqrt(PeriodicGauss::SquaredNorm(b));
      return event;
    }
    sol.iterations=box.iterations;sol.displacement=box.displacement;
    sol.linearChange.resize(grid.size);sol.compatible=true;
  }else{
    sol=PeriodicGauss::Solve(rows,b,MPI_GLOBAL_COMMUNICATOR,cfg.normalTolerance,cfg.compatibilityTolerance,cfg.maxIterations);
    Require(sol.converged,"Gauss: least-squares solve failed normal residual test");
  }
  if(proposeDirection){
    // Admission must see the image of the returned displacement, including
    // its represented-charge sign, computed from the actual production
    // rows on each owner. A trial routine cannot supply its own image or
    // overwrite the convergence diagnostics of the CGLS warm start.
    const bool proposed=proposeDirection(rows,b,regions,grid.h,cfg.maxCellFraction,sol.displacement);
    int votes=proposed;
    MPI_Allreduce(MPI_IN_PLACE,&votes,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Require(votes==0 || votes==nTotalThreads,"Gauss: direction ranks disagree on request support");
    if(!votes){event.status="unsupported-direction";return event;}
  }
  auto computeOriginalImage=[&](){
    Require(sol.displacement.size()==rows.size(),"Gauss: proposed direction size mismatch");
    std::fill(sol.linearChange.begin(),sol.linearChange.end(),0.);
    for(size_t a=0;a<rows.size();++a) for(int d=0;d<3;++d){
      const double dx=sol.displacement[a][d];
      Require(std::isfinite(dx) && std::abs(dx)<=cfg.maxCellFraction*grid.h[d],
              "Gauss: invalid or unbounded displacement proposal");
      for(int j=0;j<8;++j) sol.linearChange[rows[a].centre[j]]+=
          (rows[a].signedCharge/grid.volume)*rows[a].gradient[j][d]*dx;
    }
    MPI_Allreduce(MPI_IN_PLACE,sol.linearChange.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    double unresolved2=0.;
    for(int i=0;i<grid.size;++i){
      Require(std::isfinite(sol.linearChange[i]),"Gauss: nonfinite proposed density change");
      unresolved2+=std::pow(b[i]-sol.linearChange[i],2);
    }
    sol.relativeUnresolved=std::sqrt(unresolved2/PeriodicGauss::SquaredNorm(b));
  };
  if(proposeDirection || cfg.sphereBoxDirection) computeOriginalImage();
  if(observeLinearAudit){
    // Record actual pre-displacement positions plus signed represented
    // charges. An independent replay can differentiate the centre tents or
    // re-deposit at hypothetical endpoints without reusing BuildRow or
    // inferring the pre-correction state from already relocated particles.
    // In particular this hook sees refused directions before the 5% gate.
    std::vector<LinearMarker> auditMarkers;
    auditMarkers.reserve(eligible.size());
    for(size_t p:eligible) auditMarkers.push_back({markers[p].x,markers[p].charge});
    observeLinearAudit({requestsAll,scoreRow,auditMarkers,sol});
  }
  event.linearChange=sol.linearChange;event.displacement=sol.displacement;
  event.unsupported=sol.relativeUnresolved;event.iterations=sol.iterations;
  event.normalResidual=sol.normalResidual;
  // Use the same volume metric for the projected request and for realized
  // endpoint charge. A cap that leaves too much residual may pass the
  // manufactured A/B test and still fail the calibrated transport budget.
  // Report excluded rows separately so a quiet active set cannot establish
  // a wake-layer or first-layer benefit.
  auto admitted=[&](const Field& change,const Field& changeErrors,const char* phase){
    bool ok=true;
    for(const auto& region:regions){
      long double request2=0,unsupported2=0,requestErr2=0,unsupportedErr2=0,excluded2=0;
      long double signedCharge=0;size_t counted=0;
      for(int i:region.centres){
        if(!scoreRow[i]){
          excluded2+=static_cast<long double>(requestsAll[i])*requestsAll[i]*grid.volume;
          continue;
        }
        ++counted;signedCharge+=static_cast<long double>(requestsAll[i])*grid.volume;
        request2+=static_cast<long double>(b[i])*b[i]*grid.volume;
        const long double remaining=static_cast<long double>(b[i])-change[i];
        unsupported2+=remaining*remaining*grid.volume;
        requestErr2+=static_cast<long double>(requestErrors[i])*requestErrors[i]*grid.volume;
        const long double err=static_cast<long double>(requestErrors[i])+changeErrors[i];
        unsupportedErr2+=err*err*grid.volume;
      }
      const auto decision=GaussAdmission::Review(std::sqrt(request2),std::sqrt(unsupported2),
          std::sqrt(requestErr2),std::sqrt(unsupportedErr2),{.05,region.budget});
      if(!ThisThread) std::printf("FO_GAUSS_BUDGET phase=%s region=%s active=%zu total=%zu request=%.17Lg unsupported=%.17Lg excluded=%.17Lg signed=%.17Lg decision=%d request_error=%.19Lg unsupported_error=%.19Lg\n",
          phase,region.name.c_str(),counted,region.centres.size(),std::sqrt(request2),std::sqrt(unsupported2),
          std::sqrt(excluded2),signedCharge,int(decision),std::sqrt(requestErr2),std::sqrt(unsupportedErr2));
      ok&=decision==GaussAdmission::Decision::Admit || decision==GaussAdmission::Decision::NoRequest;
    }
    return ok;
  };
  auto linearEnclosure=[&](){
    // Each tangible density change is a difference between two deposits.
    // Before trial deposition, bound the rounded model image using the
    // magnitude of its signed gradient products and their reduction depth.
    Field imageError(grid.size);
    for(size_t a=0;a<rows.size();++a) for(int j=0;j<8;++j) for(int d=0;d<3;++d)
      imageError[rows[a].centre[j]]+=std::abs(rows[a].signedCharge/grid.volume*rows[a].gradient[j][d]*sol.displacement[a][d]);
    MPI_Allreduce(MPI_IN_PLACE,imageError.data(),grid.size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long long localRows=static_cast<long long>(rows.size()),totalRows=0;
    MPI_Allreduce(&localRows,&totalRows,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long double mu=(24.L*totalRows+64.L+nTotalThreads)*std::numeric_limits<double>::epsilon();
    Require(mu<.25L,"Gauss: linear image error unresolved");
    for(double& x:imageError) x=std::nextafter(static_cast<double>(x*mu/(1-2*mu)),INFINITY);
    return imageError;
  };
  if(cfg.calibratedPilot){
    if(!admitted(sol.linearChange,linearEnclosure(),"linear")){event.status="pilot-refusal";return event;}
  } else if(!sol.compatible){event.status="incompatible";return event;}
  double maxFraction=0;
  for(const auto& v:sol.displacement) for(int d=0;d<3;++d)
    maxFraction=std::max(maxFraction,std::abs(v[d])/grid.h[d]);
  MPI_Allreduce(MPI_IN_PLACE,&maxFraction,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  const double cap=maxFraction>cfg.maxCellFraction ? cfg.maxCellFraction/maxFraction : 1.;
  GaussRelocation::Transaction prepared;
  Density scratch;
  Density fullEndpoint;
  std::vector<Endpoint> fullPositions;
  Field rescueImageError;
  auto evaluate=[&](double scale){
    std::vector<GaussRelocation::Request> requests;
    for(size_t a=0;a<eligible.size();++a){
      const auto& m=markers[eligible[a]];Vec endpoint=m.x;
      for(int d=0;d<3;++d) endpoint[d]+=scale*sol.displacement[a][d];
      requests.push_back({m.ptr,m.block,m.bin,endpoint});
    }
    prepared=GaussRelocation::Preflight(layout,requests,hasSphere ? &sphere : nullptr,cfg.protectSphere);
    GaussTrial::Decreases work;
    Require(prepared.status!=GaussRelocation::Status::Invalid,"Gauss: invalid particle or changed geometry");
    if(prepared.status!=GaussRelocation::Status::Ready){work.geometry=false;return work;}
    auto endpoints=base;
    for(size_t a=0;a<eligible.size();++a)
      endpoints[eligible[a]]={prepared.routes[a].sendBlock,prepared.routes[a].move.endpoint};
    scratch=Deposit(markers,endpoints);
    if(cfg.passes>1 && scale==1.){
      fullEndpoint=scratch;
      fullPositions=std::move(endpoints);
    }
    if(cfg.calibratedPilot){
      Field change(grid.size),errors(grid.size);
      for(int i=0;i<grid.size;++i){
        change[i]=scratch.value[i]-now[i];
        errors[i]=std::nextafter(scratch.error[i]+newError[i]+std::abs(change[i])*std::numeric_limits<double>::epsilon(),INFINITY);
      }
      work.material=admitted(change,errors,"endpoint");
      if(!rescueImageError.empty()){
        Field trialImage=sol.linearChange,trialError=rescueImageError;
        for(size_t i=0;i<trialImage.size();++i){
          trialImage[i]*=scale;
          trialError[i]=std::nextafter(trialError[i]*scale+
            std::abs(trialImage[i])*std::numeric_limits<double>::epsilon(),INFINITY);
        }
        // A relinearized proposal must still satisfy the *original*
        // tangent gate at the actually tested scale.
        work.material &= admitted(trialImage,trialError,"original-tangent");
      }
    }
    for(int i=0;i<grid.size;++i){
      const Interval rt=Around(div[i],divError[i])-fourPiI*((Interval(1)-gamma)*(Around(old[i],oldError[i])+Interval(bodyOld[i]))+
          gamma*(Around(scratch.value[i],scratch.error[i])+Interval(bodyNow[i])));
      work.full=work.full+GaussTrial::Decrease(r0[i],rt,grid.volume);
      if(!scoreRow[i]) continue;
      const Interval e=r0[i]-target[i];
      // The prediction is the solver's returned, stored linear model. The
      // acceptance decision additionally scores true nonlinear endpoint charge.
      const Interval delta=Interval(scale)*fourPiI*gamma*Interval(sol.linearChange[i]);
      work.predicted=work.predicted+delta*(Interval(2)*e-delta)*Interval(.5)*Interval(grid.volume);
      work.actual=work.actual+GaussTrial::Decrease(e,rt-target[i],grid.volume);
    }
    return work;
  };
  event.trials=GaussTrial::Search(cap,cfg.minDecreaseRatio,cfg.maxHalvings,evaluate);
  // Only a legal, material-limited full-length trial opens a rescue.
  // Every pass is scratch work. The already-completed physical push and
  // the original particle lists, charge slots and owner maps stay fixed
  // through all attempts. A subsequent pass starts from the full trial,
  // including cases where a halved trial would give a smaller displacement.
  const bool canRescue=cfg.passes==3 && !event.trials.accepted() &&
    event.trials.attempts.front().scale==1. &&
    event.trials.attempts.front().verdict==GaussTrial::Verdict::MaterialBudget &&
    event.trials.attempts.front().work.geometry && !fullEndpoint.value.empty();
  const double originalNorm=canRescue ? std::sqrt(GaussBox::Inner(b,b)) : 0.;
  for(int pass=2;canRescue && pass<=cfg.passes && !event.trials.accepted();++pass){
    if(fullEndpoint.value.empty()) break;
    Field remaining=b;
    long double error2=0;
    for(size_t i=0;i<remaining.size();++i) if(scoreRow[i]){
      remaining[i]-=fullEndpoint.value[i]-now[i];
      const long double e=requestErrors[i]+fullEndpoint.error[i]+newError[i]+
        4*std::numeric_limits<double>::epsilon()*(std::abs(fullEndpoint.value[i])+std::abs(now[i])+std::abs(b[i]));
      error2+=e*e*grid.volume;
    }
    auto adjustedBoxes=originalBoxes;
    std::vector<PeriodicGauss::Row> fresh(rows.size());
    int knot=0,bad=0;
    for(size_t p=0;p<fresh.size();++p){
      const size_t index=eligible[p];
      const auto status=PeriodicGauss::BuildRow(fullPositions[index].x,grid.lo,grid.h,grid.n,
                                                markers[index].charge,fresh[p],true);
      knot|=status==PeriodicGauss::RowStatus::InitialKnot;
      bad|=status==PeriodicGauss::RowStatus::InvalidInput;
      for(int d=0;d<3;++d){
        adjustedBoxes[p][0][d]-=sol.displacement[p][d];
        adjustedBoxes[p][1][d]-=sol.displacement[p][d];
      }
    }
    int flags[]={knot,bad};
    MPI_Allreduce(MPI_IN_PLACE,flags,2,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Require(!flags[1],"Gauss: invalid scratch relinearization position");
    if(flags[0]) break;
    // An increment can span from one side of the original box to the
    // other, which gives a conservative 2*cap for its dual outer bound.
    // Actual projected increments have the narrower translated intervals.
    const Vec bound{2*boxCap[0],2*boxCap[1],2*boxCap[2]};
    auto next=GaussBox::Solve(fresh,remaining,scoreRow,adjustedBoxes,bound,grid.volume,cfg.absoluteUnsupported,
      std::nextafter(static_cast<double>(std::sqrt(error2)),INFINITY),cfg.maxIterations,
      MPI_GLOBAL_COMMUNICATOR,nullptr,originalNorm);
    Require(next.status!=GaussBox::Status::Invalid && next.status!=GaussBox::Status::Exhausted,
            "Gauss: uncertified scratch relinearization or exhausted work limit");
    event.iterations+=next.iterations;
    event.passCount=pass;
    if(!ThisThread) std::printf("FO_GAUSS_RELINEARIZE step=%llu pass=%d iterations=%d status=%d certified_upper=%.17g\n",
       static_cast<unsigned long long>(steps),pass,next.iterations,int(next.status),next.upper*std::sqrt(grid.volume));
    if(!std::isfinite(next.upper)) break;
    for(size_t p=0;p<fresh.size();++p)
      for(int d=0;d<3;++d)
        sol.displacement[p][d]=std::clamp(sol.displacement[p][d]+next.displacement[p][d],
                                        originalBoxes[p][0][d],originalBoxes[p][1][d]);
    computeOriginalImage();
    rescueImageError=linearEnclosure();
    event.linearChange=sol.linearChange;
    event.displacement=sol.displacement;
    event.unsupported=sol.relativeUnresolved;
    fullEndpoint={};
    fullPositions.clear();
    const auto trial=GaussTrial::Search(1.,cfg.minDecreaseRatio,cfg.maxHalvings,evaluate);
    event.trials.attempts.insert(event.trials.attempts.end(),trial.attempts.begin(),trial.attempts.end());
  }
  if(!event.trials.accepted()){event.status="line-search-refusal";return event;}
  // Count a marker once even if it crosses several coordinate planes. Use
  // the unwrapped segment to distinguish a physical bin face (integer cell
  // coordinate) from a change of centre-CIC polynomial (half integer).
  // An endpoint mapped to the other periodic image would give a false knot.
  long long crossings[2]{};
  for(size_t a=0;a<eligible.size();++a){
    bool bin=false,knot=false;
    for(int d=0;d<3;++d){
      const double start=markers[eligible[a]].x[d];
      const double end=start+event.trials.attempts.back().scale*sol.displacement[a][d];
      const double u=(start-grid.lo[d])/grid.h[d],v=(end-grid.lo[d])/grid.h[d];
      bin|=std::floor(u)!=std::floor(v);
      knot|=std::floor(u-.5)!=std::floor(v-.5);
    }
    crossings[0]+=bin;crossings[1]+=knot;
  }
  MPI_Allreduce(MPI_IN_PLACE,crossings,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  event.binChanges=crossings[0];event.knotChanges=crossings[1];
  GaussRelocation::Commit(prepared);
  ComputeNetCharge(false);
  const auto moved=Markers();
  auto liveScratch=Deposit(moved,Starts(moved));
  const auto live=grid.Read(netChargeNewIndex);
  event.postDepositError=Compare(live,scratch,liveScratch.error);
  Compare(live,liveScratch,liveScratch.error);
  newError=std::move(liveScratch.error);
  Require(grid.Read(netChargeOldIndex)==old,"Gauss: numerical displacement rotated old charge");
  event.scratch=std::move(scratch.value);event.scale=event.trials.attempts.back().scale;event.status="applied";
#endif
  return event;
}
Event CorrectSnapshot() { return EvaluateSnapshot(false); }

void AfterExchange() {
  if(!enabled) return;
#if _MESH_DIMENSION_ == 3
  // Evolving a bounded trajectory requires owner-published physical high
  // faces. A stale copy affects div_h E before the correction sees it and
  // can change the impact sequence. Paired OFF runs use the same field option.
  Require(periodic || BoundedFullOrbitFields::enabled,"Gauss: bounded evolution requires the owner-published electric fields");
#endif
  AdvanceHistory();
  const bool scheduled=++steps%stride==0;
  // Test drivers compare this old level with the last completed push,
  // including when a stride skips correction and when the fit is refused.
  // No diagnostic MPI collectives are incurred when the observer is unset.
  if(observeHistory) observeHistory(steps,scheduled,ReadChargeLevel(true));
  if(!scheduled) return;
  // The branch pair T_m and T_(m-1) has the same incoming state at event m.
  // This comparison requires a count of opportunities, not successful fits.
  const bool suppress=cfg.lastCorrectionEvent>0 &&
      steps/stride>static_cast<std::uint64_t>(cfg.lastCorrectionEvent);
  auto e=EvaluateSnapshot(suppress);
  if(observeEvent) observeEvent(e);
  if(ThisThread==0){
    std::printf("FO_GAUSS_EVENT step=%llu status=%s iterations=%d unsupported=%.17g scale=%.17g post=%.17g\n",
        static_cast<unsigned long long>(steps),e.status.c_str(),e.iterations,e.unsupported,e.scale,e.postDepositError);
    for(const auto& a:e.trials.attempts) std::printf("FO_GAUSS_TRIAL s=%.17g ratio=%.19Lg predicted=[%.19Lg,%.19Lg] actual=[%.19Lg,%.19Lg] full=[%.19Lg,%.19Lg] decision=%d\n",
        a.scale,a.ratio,a.work.predicted.lo,a.work.predicted.hi,a.work.actual.lo,a.work.actual.hi,
        a.work.full.lo,a.work.full.hi,int(a.verdict));
  }
}
}
