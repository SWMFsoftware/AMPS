#pragma once

// Numerical wind fixture. FullOrbitSparse supplies the ordinary AMPS
// mesh, units, field initialization and mover. This fixture owns only
// the sample distribution, open reservoir and field/census receipts.
#include "ecsim/amr_policy_input.h"
#include "ecsim/linear_solver_input.h"
#include <random>
#include "ecsim/bounded_composite_nodal.h"
#include "ecsim/bounded_magnetic_input.h"
#include "ecsim/bounded_openmp.h"
#include "ecsim/bounded_full_orbit_fields.h"
#include "ecsim/comoving_current.h"
#include "ecsim/insulating_body_charge.h"
#include "ecsim/gauss_correction.h"
#include "ecsim/linked_particle_fields.h"
#include "ecsim/rectangular_reservoir.h"
#include "ecsim/sphere_material_input.h"
#include "p3_wind_null.h"
#include "../../srcMoonPlasma/lunar_wind_parameters.h"
#include "../../srcMoonPlasma/lunar_wind_sampling.h"
#include "../../srcMoonPlasma/population_observer.h"
#include "particle_population/population_response.h"
#include "particle_population/population_wind.h"
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace BoundedWindComparison {
using namespace ApplicationScreen;
namespace Sphere=FS::SphereParticleBoundary;
namespace Hybrid=FS::BoundedOpenMP;
namespace Recorder=MoonPlasma::PopulationObserver;

// Gaussian solver units. Scale length by 3,396 km and speed by 3,000 km/s.
// q_i/m_i = 1, B_y = 1.5 nT, E_z = -u_x B_y/c in code units. The numeric
// unit factors and thermal standard deviations are read back from the stock
// input receipt. Code density is n_s times the proton mass density factor,
// with the code moment convention m_i=1. The mass ratio is 16.
double lengthSI=3396000., speedSI=3000000.;
constexpr double wind=.1;
double stepSI=.1;
double n0=35.3987853357466;
constexpr double guide=1.5e-9*108432391.293784;
Vec backgroundB{0.,guide,0.};
std::array<double,2> sigma{.0296727031,.007418175775};
int ppc=8;
MoonPlasma::Parameters pilotParameters;
const MoonPlasma::Parameters* pilotConfig=nullptr;
int cycle=0;
bool cold=false;
bool mixed=false;
bool finePopulation=false;
bool body=false;
// Lunar volumetric mean radius and the benchmark's fixed length unit.
double lunarRadiusSI=1737400.;
Vec patchLower{1.,1.,1.},patchUpper{3.,3.,3.};
// The optional WK comparison doubles the outer box at unchanged cell
// widths. Keep the patch and sample coordinates fixed relative to the
// centre, and keep the random inputs in the common volume paired.
int boxScale=1;
bool boundaryComparison=false;
unsigned long long seed=8054;
int baseCells=32;
int signedCharge=0;
long long inserted[2]{},rimExits[2]{};
enum class S0Mode { Absent, Off, Launch, Continual };
inline S0Mode s0Mode=S0Mode::Absent;
inline constexpr std::uint64_t cohortBit=std::uint64_t{1}<<62;
inline std::ofstream s0Tuples;
inline unsigned binsWithPerturbation=0;

// This is a separate opt-in numerical experiment, not a change of the
// scientific defaults.  Baseline instruments M0, continuous tries a sweep
// every push, and impulse stops after the first *global* nonempty sweep.
// The latter measures transmission through the plasma with no subsequent
// edits. A failed tuple is not an impulse. The field solver, transport,
// inlet, post-step sampling and the normalization stay common to all arms.
enum class PopulationStudy { Absent, Baseline, Continuous, Impulse, UniformControl };
inline PopulationStudy populationStudy=PopulationStudy::Absent;
// This control changes only the order of floating point additions in
// the uniform inlet. There is no adaptive transaction on a uniform grid.
inline bool matchCoarseInlet=false;
inline PIC::ParticlePopulation::Policy populationPolicy;
inline std::vector<long> windBirthSlots;
inline bool impulseDelivered=false;
inline double deliverySeconds=0.;

// Both the setup-time stencil audit and the post-exchange transaction
// must see the same fixed geometry for the entire experiment.
PIC::ParticlePopulation::Wind::Controller& WindController() {
  static PIC::ParticlePopulation::Wind::Controller controller;
  return controller;
}

void FinishWindPopulation(std::uint64_t push) {
  Check(push==static_cast<std::uint64_t>(cycle) && push>0,
        "population wind: missing or duplicate post-exchange generation");
  const bool edit=populationStudy==PopulationStudy::Continuous ||
                  (populationStudy==PopulationStudy::Impulse && !impulseDelivered);
  const double start=MPI_Wtime();
  // The census uses final owners. No rescaling by a second block weight
  // is allowed. Injected markers contribute to physical inventory and the
  // next response, but are ineligible for editing until the next push.
  const auto r=WindController().Run(populationPolicy,seed,push,species[1],species[0],windBirthSlots,edit);
  if(populationStudy==PopulationStudy::Impulse && r.global.removed) impulseDelivered=true;
  windBirthSlots.clear();
  double times[]{deliverySeconds,MPI_Wtime()-start};
  MPI_Allreduce(MPI_IN_PLACE,times,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread)
    std::printf("WIND_POPULATION_COST step=%llu delivery_s=%.9g transaction_s=%.9g\n",
                static_cast<unsigned long long>(push),times[0],times[1]);
  deliverySeconds=0.;
}

const char* S0ModeName() {
  switch(s0Mode) {
    case S0Mode::Absent: return "absent";
    case S0Mode::Off: return "off";
    case S0Mode::Launch: return "launch";
    case S0Mode::Continual: return "continual";
  }
  return "invalid";
}
std::array<long double,2> collectedCharge{};
inline MoonPlasma::Sampling::Surface pilotSurface{};
inline bool sampleSurface=false;

// The shape is evaluated after the join, but at the exact contact and
// on the leaf selected by the mover. Capturing charge here preserves
// the pre-impact represented number even if a contact is on a peer leaf.
struct Hit {
  std::size_t ordinal;
  long marker;
  int speciesIndex;
  double charge, weight;
  Vec contact;
  Block* contactBlock;
};
struct alignas(64) WorkerHits {
  std::vector<Hit> records;
  bool invalid=false;
};
std::vector<WorkerHits> hitBuffers;
std::vector<Hit> orderedHits;

void ReplayHits() {
  namespace Store=FS::InsulatingBodyCharge;
  orderedHits.clear();
  int invalid=0;
  for(auto& worker:hitBuffers) {
    invalid|=worker.invalid;
    orderedHits.insert(orderedHits.end(),worker.records.begin(),worker.records.end());
    worker.records.clear();
    worker.invalid=false;
  }
  std::sort(orderedHits.begin(),orderedHits.end(),
      [](const Hit& a,const Hit& b){return a.ordinal<b.ordinal;});
  for(std::size_t i=0;i<orderedHits.size();++i) {
    const auto& hit=orderedHits[i];
    invalid|=(i>0 && hit.ordinal==orderedHits[i-1].ordinal) || PB::IsParticleAllocated(hit.marker);
  }
  MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!invalid,"wind sphere: invalid deferred absorption event");
  for(auto& hit:orderedHits) {
    if(Store::Enabled())
      Store::DepositRepresentedCharge(hit.charge*hit.weight,hit.contact.data(),hit.contactBlock);
    ++sphereHits[hit.speciesIndex];
    collectedCharge[hit.speciesIndex]+=static_cast<long double>(hit.charge)*hit.weight;
    if(sampleSurface) pilotSurface.Add(hit.speciesIndex,hit.weight,hit.contact.data(),sphereCenter);
  }
}
using Counts=std::array<unsigned long long,3>;
Counts placed{}, received{}, delivered{};

double FineWidth() {return 2.*boxScale/baseCells;}
double FineWeight() {return n0*std::pow(FineWidth(),3)/ppc;}

uint64_t CentredCellKey(const Vec& lower) {
  // The finest supported origin is on the h/2 lattice. Use signed
  // coordinates about the common box centre, even on coarse leaves.
  uint64_t key=0;
  for(int d=0;d<3;++d)
    key=key*257+static_cast<uint64_t>(128+std::llround((lower[d]-2.*boxScale)/(h/2.)));
  return key;
}

// A tuple checksum independent of MPI ownership and list order. Combine a
// count, sum and xor of 64-bit tuple hashes. Keep launch and accepted inlet
// receipts separate and check receipt after the actual buffer insertion.
uint64_t Mix(uint64_t x) {
  x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x=(x^(x>>27))*0x94d049bb133111ebULL;
  return x^(x>>31);
}
uint64_t Key(uint64_t stream,uint64_t item,uint64_t time=0,uint64_t species=0) {
  return Mix(Mix(seed)^Mix(stream)^Mix(item+0x5328c027ULL)^
             Mix(time+0x97661a9bULL)^Mix(species+0x10076113ULL));
}
void CountTuple(Counts& count,int s,const Vec& x,const Vec& v,double weight) {
  uint64_t hash=Mix(s+761u);
  const auto add=[&](double a) {
    uint64_t bits=0;
    std::memcpy(&bits,&a,sizeof(bits));
    hash=Mix(hash^bits);
  };
  for(double a:x) add(a);
  for(double a:v) add(a);
  add(weight);
  ++count[0]; count[1]+=hash; count[2]^=hash;
}
Counts GlobalCounts(Counts count) {
  MPI_Allreduce(MPI_IN_PLACE,count.data(),2,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,count.data()+2,1,MPI_UNSIGNED_LONG_LONG,MPI_BXOR,MPI_GLOBAL_COMMUNICATOR);
  return count;
}
void PrintCounts(const char* stage,Counts count) {
  if(!PIC::ThisThread)
    std::printf("WIND_TUPLES %s %d %llu %016llx %016llx\n",stage,cycle,count[0],count[1],count[2]);
}
// Hash the ordered binary64 phase-space stream inside a rank. The tuple
// hash above is order-independent for cross-rank launch/inlet checks.
// Here list order matters because it fixes the order of all later moments.
void ObserveMarkerBits(std::array<std::uint64_t,2>& digest,std::uint64_t word) {
  digest[0]=Mix(digest[0]^word);
  digest[1]=Mix(digest[1]+word);
}

std::uint64_t Bits(double value) {
  std::uint64_t bits=0;
  std::memcpy(&bits,&value,sizeof(bits));
  return bits;
}

double Width(const Block* block) {return (block->xmax[0]-block->xmin[0])/blockCells[0];}

bool EndpointAbsorption() {return Sphere::Geometry()==Sphere::GeometryModel::Endpoint;}

// The launch is generation zero. Each later generation is seen once,
// at Task 8 after removal, MPI handoff and reservoir replenishment, while
// the list order and block-local corrections for the next solve are final.
// No sampling operation here consumes random draws or asks AMPS to gather
// particle lists onto a single rank.
void WritePopulationSnapshot() {
  Recorder::Snapshot snapshot(cycle);
  namespace Store=FS::InsulatingBodyCharge;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&) {
    const double width=Width(block);
    const Vec low{block->xmin[0]+i*width,block->xmin[1]+j*width,block->xmin[2]+k*width};
    const double base[]{block->block->GetLocalParticleWeight(species[0]),
                        block->block->GetLocalParticleWeight(species[1])};
    double retained=0.;
    if(Store::Enabled() && Store::OverlapsRegion(block))
      retained=Store::Density(block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k)),false);
    snapshot.Leaf(low,width,Centre(block,i,j,k)+FS::CurrentBOffset/sizeof(double),
        backgroundB,base[0],base[1],body ? sphereRadius : 0.,
        mixed ? patchUpper[0]-2. : 0.,4./pilotConfig->baseCells,retained);
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long slot=block->block->FirstCellParticleTable[bin];slot!=-1;slot=PB::GetNext(slot)) {
      const int sp=PB::GetI(slot);
      Check(sp==species[0] || sp==species[1],"observer: unexpected particle species");
      const int index=sp==species[1];
      snapshot.Marker(slot,index,base[index]);
    }
  });
  snapshot.Finish();
  // Bound storage and callback lifetimes by the declared observation
  // window. The remainder of a longer run must not record partial pushes.
  if(cycle==Recorder::last) Store::observeTap=nullptr;
}

void RecordPopulation() {
  if(Recorder::Recording(cycle)) WritePopulationSnapshot();
}

bool InSphere(const double* x) {return DistanceSquared(x)<=sphereRadius*sphereRadius;}

bool MaskedCell(const double* centre) {
  // Independently evaluate the analytic centre predicate used to define
  // the staircase solid. The production mover tests this on its own
  // endpoint block, which can belong to a different rank.
  return DistanceSquared(centre)<sphereRadius*sphereRadius;
}

bool ExcludeLaunch(const Vec& x,const Vec& centre) {
  return body && (EndpointAbsorption() ? MaskedCell(centre.data()) : InSphere(x.data()));
}

int Collect(int sp,long slot,double* x,double* v,double& duration,void* block,void* surface) {
  // Independently sum each absorbed marker's represented charge. Use
  // its launch block for the weight, even if contact is in a neighbour.
  // The existing callback performs collection and records the contact
  // shape when the trajectory store is enabled. Endpoint mode delivers
  // only the end of the drift, so its tally has no local charge deposit.
  auto* launch=PIC::Mesh::mesh->findTreeNode(PB::GetX(slot),static_cast<Block*>(block));
  if(Hybrid::pushing) {
    int worker=0;
#if defined(_OPENMP)
    worker=omp_get_thread_num();
#endif
    auto& queue=hitBuffers[worker];
    const bool valid=launch && launch->block && launch->Thread==PIC::ThisThread &&
        (sp==species[0] || sp==species[1]) && surface==absorbingBody && block &&
        (EndpointAbsorption() || std::abs(DistanceSquared(x)-sphereRadius*sphereRadius)<1e-12);
    if(!valid) {
      queue.invalid=true;
      return _PARTICLE_DELETED_ON_THE_FACE_;
    }
    const double q=FS::Units::ParticleChargeMass(sp).qGaussian;
    const double w=launch->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(slot);
    if(!(std::isfinite(w) && w>0. && std::isfinite(q) && q!=0.)) queue.invalid=true;
    else queue.records.push_back({Hybrid::launchOrdinal(slot),slot,sp==species[1],q,w,
                                 {x[0],x[1],x[2]},static_cast<Block*>(block)});
    // Configure has certified the pure absorber on this bounded path.
    // The mover deletes the marker now. Replaying the record cannot
    // change its disposition or inspect recycled particle data.
    return _PARTICLE_DELETED_ON_THE_FACE_;
  }
  Check(launch && launch->block && (sp==species[0] || sp==species[1]),"wind sphere: bad launch weight");
  const auto q=FS::Units::ParticleChargeMass(sp).qGaussian;
  const auto w=launch->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(slot);
  if(Recorder::Recording(cycle)) {
    Recorder::currentHit=Recorder::Retire(slot);
    Recorder::Event(cycle,"hit",sp==species[1],x,v,w,Recorder::currentHit,-1,
        Recorder::ContactFraction(PB::GetX(slot),x,v,duration),PIC::ThisThread,-1);
  }
  const int result=CollectAtSphere(sp,slot,x,v,duration,block,surface);
  if(Recorder::Recording(cycle)) Recorder::currentHit=0;
  Check(result==_PARTICLE_DELETED_ON_THE_FACE_,"wind sphere: absorption policy did not absorb");
  collectedCharge[sp==species[1]]+=static_cast<long double>(q)*w;
  if(sampleSurface) pilotSurface.Add(sp==species[1],w,x,sphereCenter);
  if(Hybrid::settings.diagnostics==Hybrid::Diagnostics::Witness)
    std::printf("WIND_HIT_BITS rank=%d step=%d sp=%d weight=%a point=%a,%a,%a\n",
                PIC::ThisThread,cycle,sp,w,x[0],x[1],x[2]);
  return result;
}

void ObserveSphere() {
  namespace Store=FS::InsulatingBodyCharge;
  long double retained=0.;
  const bool store=Store::Enabled();
  if(store)
    Store::ForCentres(true,[&](Store::Centre* cell,std::size_t) {
      retained+=static_cast<long double>(Store::Density(cell,false))*Store::volume;
    });
  long double ledger[]{collectedCharge[0],collectedCharge[1],retained};
  long long hits[]{sphereHits[0],sphereHits[1]};
  MPI_Allreduce(MPI_IN_PLACE,ledger,3,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // Integrating the scattered surface charge over full Cartesian cell
  // volumes must recover the signed marker sum. Scale convergence of
  // the addition by the gross charge, since the net can cancel.
  const long double gross=std::abs(ledger[0])+std::abs(ledger[1]);
  if(store)
    Check(std::abs(ledger[2]-(ledger[0]+ledger[1]))<=128*std::numeric_limits<double>::epsilon()*gross,
          "wind sphere: deposited body charge differs from the impact ledger");
  if(!PIC::ThisThread) {
    std::printf("WIND_SPHERE_STEP %d %lld %lld %.18Lg %.18Lg ",
                cycle,hits[0],hits[1],ledger[0],ledger[1]);
    if(store) std::printf("%.18Lg\n",ledger[2]);
    else std::puts("unavailable");
  }
}

void RefineCentralPatch() {
  // Refine the central physical cube before allocating fields and
  // particles. Varying the exterior clearance translates the patch
  // in mesh coordinates while preserving its physical size.
  const double width=h*blockCells[0];
  const int perSide=static_cast<int>((patchUpper[0]-patchLower[0])/width);
  for(int k=0;k<perSide;++k) for(int j=0;j<perSide;++j) for(int i=0;i<perSide;++i) {
    double x[]{patchLower[0]+(i+.5)*width,patchLower[1]+(j+.5)*width,patchLower[2]+(k+.5)*width};
    auto* block=PIC::Mesh::mesh->findTreeNode(x);
    Check(block && Width(block)==h && PIC::Mesh::mesh->splitTreeNode(block),
          "wind fixture: unable to refine the central patch");
  }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}

double Uniform(std::mt19937_64& rng) {
  return std::ldexp(static_cast<double>(rng()>>11)+.25,-53);
}

// Keep the physical birth location, arrival age and final destination
// together through the source-side owner exchange. These records are
// diagnostics for the enriched field's two-half-step charge clock.
struct Entry { Vec x,v,face; double weight,age; int species,owner; };
inline long enrichedIdOffset=-1;
inline std::uint64_t nextEnrichedId=0;

void Put(int s,Vec x,Vec v,double weight,bool inlet=false,const Entry* event=nullptr,int source=-1) {
  auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
  Check(node && node->Thread==PIC::ThisThread,"wind fixture: incorrect marker owner");
  const double blockWeight=node->block->GetLocalParticleWeight(species[s]);
  double correction=weight/blockWeight;
  int sp=species[s];
  const long slot=PB::InitiateParticle(x.data(),v.data(),&correction,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
  const double stored=blockWeight*PB::GetIndividualStatWeightCorrection(slot);
  Check(std::abs(stored-weight)<=4*std::numeric_limits<double>::epsilon()*weight,
        "wind fixture: incorrect represented particle weight");
  Vec actualX{},actualV{};
  PB::GetX(actualX.data(),slot);
  PB::GetV(actualV.data(),slot);
  Check(PB::GetI(slot)==sp && actualX==x && actualV==v,"wind fixture: incorrect inserted tuple");
  // Only successful reservoir insertions acquire a birth tag. In
  // particular a rim-to-rim transit that misses all lists has no slot.
  if(inlet && populationStudy!=PopulationStudy::Absent) windBirthSlots.push_back(slot);
  if(Recorder::Recording(cycle)) {
    const auto id=Recorder::Insert(slot,inlet);
    if(inlet) {
      Check(event && source>=0,"population observer: missing source-side arrival");
      Recorder::Event(cycle,"in",s,event->face.data(),v.data(),weight,id,
          Recorder::InletFace(event->face,v),1.-event->age/dt,source,PIC::ThisThread);
    }
  }
  if(enrichedIdOffset>=0) {
    // The enriched marker ID migrates unchanged with the particle. Reserve
    // one high bit for the launch/injected cohort in S0 diagnostics only.
    const std::uint64_t id=((static_cast<std::uint64_t>(PIC::ThisThread)<<48)+ ++nextEnrichedId) |
        ((inlet && s0Mode!=S0Mode::Absent) ? cohortBit : 0);
    std::memcpy(PB::GetParticleDataPointer(slot)+enrichedIdOffset,&id,sizeof id);
    if(event) FS::BoundedCompositeNodal::RecordLoadedArrival(
        true,id,(s==0 ? -1. : 1.)*weight,event->face,x,v,event->age);
  }
  CountTuple(inlet ? delivered : placed,s,actualX,actualV,weight);
}

using LaunchGroups=std::array<std::array<P3WindNulls::LaunchDraw,8>,2>;

void PublishS0Launch(const LaunchGroups& raw,const Vec& lower,double width) {
  LaunchGroups applied=raw;
  // Validate complete equal-weight groups in every active S0 mode. The
  // untouched run retains original tuple order and floating-point values.
  for (auto& speciesGroup:applied) P3WindNulls::PermuteLaunch(speciesGroup);
  if (s0Mode==S0Mode::Off) applied=raw;
  for (int octant=0;octant<8;++octant) for (int s=0;s<2;++s) {
    const auto& before=raw[s][octant];
    const auto& after=applied[s][octant];
    s0Tuples<<"LAUNCH "<<s<<' '<<octant<<' '<<before.weight;
    for (double x:lower) s0Tuples<<' '<<x;
    s0Tuples<<' '<<width;
    for (double x:before.position) s0Tuples<<' '<<x;
    for (double v:before.velocity) s0Tuples<<' '<<v;
    for (double v:after.velocity) s0Tuples<<' '<<v;
    s0Tuples<<'\n';
    Put(s,after.position,after.velocity,after.weight);
  }
}

void Load() {
  ForOwnedCells([](Block* block,int i,int j,int k,const Index& c) {
    const double size=Width(block);
    const Vec lower{block->xmin[0]+i*size,block->xmin[1]+j*size,block->xmin[2]+k*size};
    const Vec centre{lower[0]+.5*size,lower[1]+.5*size,lower[2]+.5*size};
    if(finePopulation) {
      const double hf=FineWidth();
      const int n=int(size/hf), fineN=int(4./hf);
      for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
        const Index fine{int(lower[0]/hf)+i,int(lower[1]/hf)+j,int(lower[2]/hf)+k};
        const auto cell=uint64_t(fine[0])+uint64_t(fineN)*(fine[1]+uint64_t(fineN)*fine[2]);
        LaunchGroups group{};
        for(int o=0;o<(pilotConfig ? ppc : 8);++o) {
          std::mt19937_64 position(Key(1,cell,o));
          Vec x{};
          // Each group of eight fills the eight octants. If the user
          // chooses a count that cannot fill complete groups, sample the
          // whole fine tile so no octant receives a preferred phase.
          for(int d=0;d<3;++d) {
            const double draw=Uniform(position);
            x[d]=hf*(fine[d]+(ppc%8 ? draw : .5*((o>>d&1)+draw)));
          }
          if(ExcludeLaunch(x,centre)) continue;
          for(int s=0;s<2;++s) {
            Vec v=pilotConfig ? flow : Vec{-wind,0.,0.};
            if(!cold) {
              std::mt19937_64 velocity(Key(2,cell,o,s));
              std::normal_distribution<double> normal;
              for(int d=0;d<3;++d) v[d]+=sigma[s]*normal(velocity);
            }
            const bool witness=s==1 && fine==Index{fineN/2,fineN/2,fineN/2};
            const double weight=FineWeight()*(1.+(witness ? signedCharge/32. : 0.));
            if (s0Mode!=S0Mode::Absent) group[s][o]={o,s,x,v,weight};
            else Put(s,x,v,weight);
          }
        }
        if (s0Mode!=S0Mode::Absent) {
          const Vec tileLower{hf*fine[0],hf*fine[1],hf*fine[2]};
          PublishS0Launch(group,tileLower,hf);
        }
      }
      return;
    }
    // Keep the original seeds on all base leaves. Fine cells use a
    // disjoint stream keyed by their physical coordinate, even when
    // the stock patch changes MPI ownership.
    const std::uint64_t fineKey=std::uint64_t(2*lower[0]/h)
      +2*cells[0]*(std::uint64_t(2*lower[1]/h)+2*cells[1]*std::uint64_t(2*lower[2]/h));
    const uint64_t ordinaryKey=size==h ? CellID(c) : CellCount()+fineKey;
    std::mt19937_64 rng(boundaryComparison ?
        Key(7,CentredCellKey(lower)) : seed+ordinaryKey);
    std::normal_distribution<double> normal;
    // Stratify one site per cell octant. Co-locate species to cancel the
    // initial charge. A paired initial seed across body/no-body runs keeps
    // every unmasked cell's particle draw identical.
    LaunchGroups group{};
    for (int o=0;o<ppc;++o) {
      Vec x{};
      for(int d=0;d<3;++d) x[d]=lower[d]+size*.5*((o>>d&1)+Uniform(rng));
      for (int s=0;s<2;++s) {
        Vec v{-wind,0.,0.};
        if(!cold) for (int d=0;d<3;++d) v[d]+=sigma[s]*normal(rng);
        // Unequal charge is an intentionally manufactured source check.
        // Both species still have identical cold velocities and shapes.
        const bool witness=s==1 && (mixed ? lower==Vec{2.,2.,2.} :
          c==Index{cells[0]/2,cells[1]/2,cells[2]/2});
        if(!ExcludeLaunch(x,centre)) {
          const double weight=n0*size*size*size/ppc*((witness && signedCharge) ? 1.+signedCharge/32. : 1.);
          if (s0Mode!=S0Mode::Absent) group[s][o]={o,s,x,v,weight};
          else Put(s,x,v,weight);
        }
      }
    }
    if (s0Mode!=S0Mode::Absent) PublishS0Launch(group,lower,size);
  });
  PrintCounts("launch",GlobalCounts(placed));
}

double Pdf(double z) {return std::exp(-z*z/2)/std::sqrt(2*pi);}
double Cdf(double z) {return .5*std::erfc(-z/std::sqrt(2.));}

// A short fixture routes injected records on the PIC communicator. Reuse the
// ordinary particle buffer insert at the destination after tagged exchange.
// A launch has far fewer source records than live particles, and no field or
// whole particle state is communicated by this adapter.
std::vector<Entry> pending;
void Deliver() {
  const double start=populationStudy==PopulationStudy::Absent ? 0. : MPI_Wtime();
  static_assert(std::is_trivially_copyable_v<Entry>);
  Check(pending.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max())/sizeof(Entry),
        "wind reservoir: local arrival messages exceed MPI count limit");
  const int n=static_cast<int>(pending.size()*sizeof(Entry));
  std::vector<int> sizes(PIC::nTotalThreads), offsets(PIC::nTotalThreads);
  MPI_Allgather(&n,1,MPI_INT,sizes.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  int end=0;
  for(int r=0;r<PIC::nTotalThreads;++r) {
    Check(sizes[r]<=std::numeric_limits<int>::max()-end,
          "wind reservoir: aggregated arrival messages exceed MPI count limit");
    offsets[r]=end;
    end+=sizes[r];
  }
  std::vector<Entry> entries(end/sizeof(Entry));
  MPI_Allgatherv(pending.data(),n,MPI_BYTE,entries.data(),sizes.data(),offsets.data(),MPI_BYTE,MPI_GLOBAL_COMMUNICATOR);
  received={};
  delivered={};
  for(const auto& e:pending) CountTuple(received,e.species,e.x,e.v,e.weight);
  const auto expected=GlobalCounts(received);
  const auto count=std::count_if(entries.begin(),entries.end(),
      [](const auto& e){return e.owner==PIC::ThisThread;});
  Check(count<=PB::GetMaxNPart()-PB::GetAllPartNum(),"wind fixture: inlet capacity exceeded");
  // MPI_Allgatherv returns sender-major order. Preserve it exactly, even
  // on a zero-inlet rank, and identify the face owner of each arrival.
  for(int sender=0;sender<PIC::nTotalThreads;++sender)
    for(std::size_t i=offsets[sender]/sizeof(Entry);i<(offsets[sender]+sizes[sender])/sizeof(Entry);++i) {
      const auto& e=entries[i];
      if(e.owner==PIC::ThisThread) Put(e.species,e.x,e.v,e.weight,true,&e,sender);
    }
  Check(GlobalCounts(delivered)==expected,"wind fixture: lost or duplicate inlet tuple");
  PrintCounts("inlet",expected);
  pending.clear();
  if(populationStudy!=PopulationStudy::Absent) deliverySeconds+=MPI_Wtime()-start;
}

namespace Reservoir=FS::RectangularReservoir;
constexpr unsigned fluxColumns=7;
using FaceFlux=std::array<long double,6*2*2*fluxColumns>;

// The two directions are independent positive inventories. Only charge
// and momentum components carry signs. Movers call the observer from
// worker threads, so each slot has a private ledger reduced after join.
struct alignas(64) WorkerFlux {
  FaceFlux values{};
  bool invalid=false;
};
std::vector<WorkerFlux> workerFlux;
std::ofstream faceFluxOutput,fieldBoundaryOutput;
constexpr const char* boundaryFaces[]{"x-min","x-max","y-min","y-max","z-min","z-max"};

void AccumulateFlux(WorkerFlux& queue,int face,int s,bool exit,double weight,const double* v) {
  if(face<0 || face>=6 || s<0 || s>=2 || !std::isfinite(weight) || weight<=0. ||
      !std::all_of(v,v+3,[](double x){return std::isfinite(x);})) {
    queue.invalid=true;
    return;
  }
  auto* flux=queue.values.data()+fluxColumns*(2*(2*face+s)+exit);
  const auto units=FS::Units::ParticleChargeMass(species[s]);
  flux[0]+=1.;
  flux[1]+=weight;
  flux[2]+=static_cast<long double>(weight)*units.qGaussian;
  for(int d=0;d<3;++d) {
    const long double momentum=static_cast<long double>(weight)*units.mGaussian*v[d];
    flux[3+d]+=momentum;
    flux[6]+=.5L*momentum*v[d];
  }
}

// Wall-treatment library, periodic_axes (added 2026-12-28): markers whose end
// point lies beyond a periodic face. The Lapenta mover deletes every marker
// whose end point has no tree node and calls the observer below first. For a
// periodic exit the observer records the marker with its end point moved by
// one box width (velocity and represented weight unchanged) instead of booking
// an exit; DeliverWrapped re-inserts it on the rank owning that point at the
// start of the next reservoir call (after the particle exchange, before the
// deposit), through the same tagged all-gather as reservoir arrivals, so a
// wrap can reach any rank. The mover itself is not changed.
std::vector<std::vector<Entry>> wrapPending;   // one list per mover worker

// Shift the coordinates of the periodic axes into [min, max); returns whether
// any moved. A step is far shorter than the box, so one period suffices.
bool WrapPeriodicAxes(double* y) {
  const auto* mesh=PIC::Mesh::mesh;
  bool moved=false;
  for(int d=0;d<3;++d) if(pilotConfig->periodicAxes&(1u<<d)) {
    const double lo=mesh->xGlobalMin[d], hi=mesh->xGlobalMax[d];
    if(y[d]<lo) {y[d]+=hi-lo; moved=true;}
    else if(y[d]>=hi) {y[d]-=hi-lo; moved=true;}
    if(y[d]>=hi) y[d]=std::nextafter(hi,lo);   // rounding guard
    if(y[d]<lo) y[d]=lo;
  }
  return moved;
}

void ObservePilotDomainLoss(long slot,const double* start,const double* end,
                            const double* velocity,double weight) {
  int worker=0;
#if defined(_OPENMP)
  if(Hybrid::pushing) worker=omp_get_thread_num();
#endif
  const int sp=PB::GetI(slot);
  const int s=sp==species[0] ? 0 : (sp==species[1] ? 1 : -1);
  const auto* mesh=PIC::Mesh::mesh;
  int face=Reservoir::ExitFace(start,end,mesh->xGlobalMin,mesh->xGlobalMax);
  if(pilotConfig && pilotConfig->periodicAxes) {
    Vec y{end[0],end[1],end[2]};
    if(WrapPeriodicAxes(y.data())) {
      int beyond=-1;
      for(int d=0;d<3;++d) if(!(pilotConfig->periodicAxes&(1u<<d))) {
        if(y[d]<mesh->xGlobalMin[d]) beyond=2*d;
        else if(y[d]>=mesh->xGlobalMax[d]) beyond=2*d+1;
      }
      if(beyond<0) {
        auto* node=PIC::Mesh::mesh->findTreeNode(y.data());
        Check(node && s>=0,"periodic wrap: a wrapped marker has no destination");
        wrapPending.at(worker).push_back({y,Vec{velocity[0],velocity[1],velocity[2]},y,weight,0.,s,node->Thread});
        return;
      }
      face=beyond;   // also beyond a bounded face: it leaves there
    }
  }
  // Only a marker that leaves the box is a recorded exit; a wrapped marker
  // returned above. ReadWindPolicy refuses the population observer with
  // periodic_axes, so no wrapped marker carries an observer identity.
  if(Recorder::Recording(cycle))
    Recorder::Exit(cycle,s,face,start,end,velocity,weight,Recorder::Retire(slot));
  AccumulateFlux(workerFlux.at(worker),face,s,true,weight,velocity);
}

// Re-insert the wrapped markers of the last push on their owner ranks. Every
// rank sees all records; the global count before and after insertion must
// agree. Prints WALL_PERIODIC_STEP step electrons protons (wrapped markers).
void DeliverWrapped() {
  std::vector<Entry> local;
  for(auto& list:wrapPending) {local.insert(local.end(),list.begin(),list.end()); list.clear();}
  Check(local.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max())/sizeof(Entry),
        "periodic wrap: local messages exceed MPI count limit");
  const int n=static_cast<int>(local.size()*sizeof(Entry));
  std::vector<int> sizes(PIC::nTotalThreads), offsets(PIC::nTotalThreads);
  MPI_Allgather(&n,1,MPI_INT,sizes.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  int total=0;
  for(int r=0;r<PIC::nTotalThreads;++r) {
    Check(sizes[r]<=std::numeric_limits<int>::max()-total,"periodic wrap: aggregated messages exceed MPI count limit");
    offsets[r]=total; total+=sizes[r];
  }
  std::vector<Entry> entries(total/sizeof(Entry));
  MPI_Allgatherv(local.data(),n,MPI_BYTE,entries.data(),sizes.data(),offsets.data(),MPI_BYTE,MPI_GLOBAL_COMMUNICATOR);
  long long counts[3]{};   // electrons, protons, inserted here
  for(const auto& e:entries) ++counts[e.species];
  const auto mine=std::count_if(entries.begin(),entries.end(),[](const Entry& e){return e.owner==PIC::ThisThread;});
  Check(mine<=PB::GetMaxNPart()-PB::GetAllPartNum(),"periodic wrap: particle capacity exceeded");
  for(const auto& e:entries) if(e.owner==PIC::ThisThread) {Put(e.species,e.x,e.v,e.weight); ++counts[2];}
  long long inserted=counts[2];
  MPI_Allreduce(MPI_IN_PLACE,&inserted,1,MPI_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(inserted==static_cast<long long>(entries.size()),"periodic wrap: lost or duplicate wrapped marker");
  if(!PIC::ThisThread) std::printf("WALL_PERIODIC_STEP %d %lld %lld\n",cycle,counts[0],counts[1]);
}

void PreparePilotBoundaryBudget() {
  Check(_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ ==
        _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_,
        "lunar plasma requires deleting particles that leave the outer box");
  workerFlux.resize(Hybrid::Hybrid() ? PIC::nTotalThreadsOpenMP : 1);
  wrapPending.resize(workerFlux.size());
  PIC::Mover::LinkedParticleFields::observeDomainLoss=ObservePilotDomainLoss;
  if(!PIC::ThisThread) {
    faceFluxOutput.open("boundary-flux.tsv");
    fieldBoundaryOutput.open("field-boundary-work.tsv");
    Check(bool(faceFluxOutput) && bool(fieldBoundaryOutput),"lunar plasma: cannot open boundary output");
    faceFluxOutput<<std::setprecision(std::numeric_limits<long double>::max_digits10)
      <<"step\ttime_s\tface\tspecies\tdirection\tmacro_count\trepresented_number"
        "\tcharge_norm\tpx_norm\tpy_norm\tpz_norm\tkinetic_norm\n";
    fieldBoundaryOutput<<std::setprecision(std::numeric_limits<long double>::max_digits10)
        <<"step\ttime_s\tface\toutgoing_perturbation_work_norm\n";
  }
}

void PublishPilotBoundaryBudget(const FS::BoundedCompositeNodal::StepReport& stepReport) {
  FaceFlux total{};
  int invalid=0;
  for(auto& queue:workerFlux) {
    invalid|=queue.invalid;
    for(std::size_t i=0;i<total.size();++i) total[i]+=queue.values[i];
    queue.values.fill(0.);
    queue.invalid=false;
  }
  MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!invalid,"lunar plasma: invalid outer particle-boundary event");
  MPI_Reduce(PIC::ThisThread ? total.data() : MPI_IN_PLACE,total.data(),total.size(),
             MPI_LONG_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if(PIC::ThisThread) return;
  Check(stepReport.step==static_cast<unsigned long long>(cycle),"lunar plasma: stale field boundary receipt");
  for(int face=0;face<6;++face) for(int s=0;s<2;++s) for(int exit=0;exit<2;++exit) {
    faceFluxOutput<<cycle<<'\t'<<cycle*stepSI<<'\t'<<boundaryFaces[face]<<'\t'
                  <<(s==0 ? "electron" : "proton")<<'\t'<<(exit ? "out" : "in");
    const auto begin=fluxColumns*(2*(2*face+s)+exit);
    for(unsigned column=0;column<fluxColumns;++column) faceFluxOutput<<'\t'<<total[begin+column];
    faceFluxOutput<<'\n';
  }
  for(int face=0;face<6;++face)
    fieldBoundaryOutput<<cycle<<'\t'<<cycle*stepSI<<'\t'<<boundaryFaces[face]<<'\t'
                       <<stepReport.outgoingFieldWork[face]<<'\n';
  Check(bool(faceFluxOutput) && bool(fieldBoundaryOutput),"lunar plasma: boundary output write failed");
}

// ---------------------------------------------------------------------------
// Wall-treatment library (experimental, added 2026-12-28; srcMoonPlasma/BOUNDARIES.md,
// production_20261223/MOON_WALL_FIX_TESTS.md). Every part is inactive unless its
// lunar_wind: setup key is given.

// periodic_axes: move a point that left through a periodic face by one box
// width. Returns false, leaving the point unchanged, when nothing needed a wrap
// or when the point is outside the box along a bounded axis (that marker
// leaves as before). Installed as the Lapenta mover's wrapDomainExit hook and
// used for reservoir flights. A step is far shorter than the box.
bool WrapPeriodicExit(double* x) {
  const auto* mesh=PIC::Mesh::mesh;
  double y[3]={x[0],x[1],x[2]};
  bool moved=false;
  for(int d=0;d<3;++d) {
    const double lo=mesh->xGlobalMin[d], hi=mesh->xGlobalMax[d];
    if(!(pilotConfig->periodicAxes&(1u<<d))) {
      if(y[d]<lo || y[d]>=hi) return false;
      continue;
    }
    if(y[d]<lo) {y[d]+=hi-lo; moved=true;}
    else if(y[d]>=hi) {y[d]-=hi-lo; moved=true;}
    if(y[d]>=hi) y[d]=std::nextafter(hi,lo);   // rounding guard
    if(y[d]<lo) y[d]=lo;
  }
  if(!moved) return false;
  std::copy_n(y,3,x);
  return true;
}

long PilotInflow() {
  // Use the common fine-weight reservoir for every selected face. Physical
  // face tiles seed independent draws regardless of the rank owning them.
  // If a new marker reaches a different face before its insertion time,
  // record both actual crossings and leave it out of the particle buffer.
  if(pilotConfig->periodicAxes) DeliverWrapped();
  const double side=FineWidth(), weight=FineWeight();
  auto* mesh=PIC::Mesh::mesh;
  long total=0;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&) {
    const double width=Width(block);
    const Vec lower{block->xmin[0]+i*width,block->xmin[1]+j*width,block->xmin[2]+k*width};
    const auto sub=std::lround(width/side);
    for(int face=0;face<6;++face) {
      if(!(pilotConfig->reservoirFaces&(1u<<face))) continue;
      const int d=face/2, a=(d+1)%3, b=(d+2)%3;
      const bool high=face%2;
      const double sign=high ? -1. : 1.;
      const double boundary=high ? mesh->xGlobalMax[d] : mesh->xGlobalMin[d];
      if(lower[d]+(high ? width : 0.)!=boundary) continue;
      const auto tileCount=std::llround((mesh->xGlobalMax[a]-mesh->xGlobalMin[a])/side);
      for(int j=0;j<sub;++j) for(int k=0;k<sub;++k) {
        const auto tileA=std::llround((lower[a]-mesh->xGlobalMin[a])/side)+j;
        const auto tileB=std::llround((lower[b]-mesh->xGlobalMin[b])/side)+k;
        const auto tile=static_cast<std::uint64_t>(tileA+tileCount*tileB);
        for(int s=0;s<2;++s) {
          std::mt19937_64 rng(Key(20+face,tile,cycle,s));
          const Reservoir::IncomingNormal normalFlux(sign*flow[d],sigma[s]);
          const long double mean=n0*normalFlux.FluxSpeed()*side*side*dt/weight;
          Check(std::isfinite(mean) && mean>=0. && mean<std::numeric_limits<int>::max()/4.,
                "lunar plasma: invalid mean reservoir arrival count");
          if(mean==0.) continue;
          std::poisson_distribution<int> distribution(static_cast<double>(mean));
          std::normal_distribution<double> thermal;
          const int count=distribution(rng);
          for(int sample=0;sample<count;++sample) {
            Vec v=flow;
            v[d]=sign*normalFlux.Sample(Uniform(rng));
            v[a]+=sigma[s]*thermal(rng);
            v[b]+=sigma[s]*thermal(rng);
            Vec contact=lower;
            contact[d]=boundary;
            // A coarse exterior leaf consists of 2 by 2 source tiles.
            // Computing the uniform coordinate from its own tile origin
            // and the same random fraction is mathematically equivalent,
            // but can round differently. The U32 comparison alone uses
            // exactly the C16 parent origin and offset. The tile number,
            // count, normal flux, tangential velocities, age and draw
            // order are independent of this grouping. Never snap x to a
            // lattice or round a stored trajectory to make hashes match.
            if(matchCoarseInlet) {
              contact[a]=mesh->xGlobalMin[a]+side*(tileA-tileA%2);
              contact[b]=mesh->xGlobalMin[b]+side*(tileB-tileB%2);
              contact[a]+=side*(tileA%2+Uniform(rng));
              contact[b]+=side*(tileB%2+Uniform(rng));
            } else {
              contact[a]+=side*(j+Uniform(rng));
              contact[b]+=side*(k+Uniform(rng));
            }
            const double age=dt*Uniform(rng);
            Vec x{};
            for(int coord=0;coord<3;++coord) x[coord]=contact[coord]+age*v[coord];
            if(body) {
              // Reservoir placement has no implicit force or surface
              // callback during its substep flight. For a flight that
              // reaches the body, require a smaller timestep so every
              // real impact goes through the production sphere mover.
              Vec sphereTest=x;
              Check(!PIC::Mover::SphereContactPoint(contact.data(),sphereTest.data(),
                    sphereCenter.data(),sphereRadius),
                    "lunar plasma: inlet substep reaches the sphere; reduce timestep");
            }
            int beyond=Reservoir::ExitFace(contact.data(),x.data(),
                                            mesh->xGlobalMin,mesh->xGlobalMax);
            // Wall-treatment library: a free flight through a periodic face
            // re-enters at the opposite face instead of leaving the box.
            if(beyond>=0 && pilotConfig->periodicAxes && WrapPeriodicExit(x.data())) beyond=-1;
            AccumulateFlux(workerFlux.front(),face,s,false,weight,v.data());
            if(beyond>=0) {
              if(Recorder::Recording(cycle)) {
                // Two signed face impulses, but no stored marker and no
                // extra injection. A shared key pairs them in replay.
                const auto id=Recorder::NewId();
                Recorder::Event(cycle,"in",s,contact.data(),v.data(),weight,id,face,
                                1.-age/dt,PIC::ThisThread,-1);
                Recorder::Exit(cycle,s,beyond,contact.data(),x.data(),v.data(),weight,id,1.-age/dt);
              }
              AccumulateFlux(workerFlux.front(),beyond,s,true,weight,v.data());
              ++rimExits[s];
              continue;
            }
            // A zero or sub-ulp flight launched at the high face rounds
            // back to the contact coordinate. Place that arrival inside.
            if(high && x[d]==boundary)
              x[d]=std::nextafter(boundary,mesh->xGlobalMin[d]);
            auto* node=mesh->findTreeNode(x.data());
            Check(node,"lunar plasma: reservoir arrival missing a destination");
            pending.push_back({x,v,contact,weight,age,s,node->Thread});
            ++inserted[s];
            ++total;
          }
        }
      }
    }
  });
  Deliver();
  return total;
}

// refill_faces / refill_layers: delete every marker in the cells within
// refill_layers base cells of a listed face, then re-create the upstream state
// exactly as the initial load does (fine branch of Load): in each fine tile,
// markers_per_fine_cell sites stratified by octant, electron and proton
// co-located, v = flow + sigma N(0,1), fine weight. Fields are not changed.
// Called after the reservoir injection and before the next deposit, so the
// deposit samples the new markers. New random streams 40 (sites) and 41
// (velocities) are keyed by fine tile, step and marker. Removed and added
// sums per species (count, represented weight, weight*v, weight*|v|^2, in
// mover units) are printed every step as WALL_REFILL_STEP.
bool RefillCell(const Index& c) {
  for(int face=0;face<6;++face) if((pilotConfig->refillFaces>>face)&1u) {
    const int d=face/2;
    const int distance=(face&1) ? cells[d]-1-c[d] : c[d];
    if(distance<pilotConfig->refillLayers) return true;
  }
  return false;
}

void RefillWallLayers() {
  const double hf=FineWidth(), weight=FineWeight();
  const int fineN=int(4./hf);
  // [removed=0/added=1][species][count, weight, w vx, w vy, w vz, w |v|^2]
  long double ledger[2][2][6]{};
  const auto book=[&](int which,int s,double w,const double* v) {
    auto* row=ledger[which][s];
    row[0]+=1.L; row[1]+=w;
    long double v2=0.L;
    for(int d=0;d<3;++d) {row[2+d]+=static_cast<long double>(w)*v[d]; v2+=static_cast<long double>(v[d])*v[d];}
    row[5]+=w*v2;
  };
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& c) {
    if(!RefillCell(c)) return;
    const double size=Width(block);
    const Vec lower{block->xmin[0]+i*size,block->xmin[1]+j*size,block->xmin[2]+k*size};
    const Vec centre{lower[0]+.5*size,lower[1]+.5*size,lower[2]+.5*size};
    long& first=block->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];
    for(long p=first;p!=-1;) {
      const long next=PB::GetNext(p);
      const int sp=PB::GetI(p);
      Check(sp==species[0] || sp==species[1],"wall refill: unknown species in a refill cell");
      const int s=sp==species[1];
      book(0,s,block->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(p),PB::GetV(p));
      PB::DeleteParticle(p,first);
      p=next;
    }
    const int n=int(std::lround(size/hf));
    for(int kk=0;kk<n;++kk) for(int jj=0;jj<n;++jj) for(int ii=0;ii<n;++ii) {
      const Index fine{int(lower[0]/hf)+ii,int(lower[1]/hf)+jj,int(lower[2]/hf)+kk};
      const auto tile=uint64_t(fine[0])+uint64_t(fineN)*(fine[1]+uint64_t(fineN)*fine[2]);
      for(int o=0;o<ppc;++o) {
        std::mt19937_64 position(Key(40,tile,cycle,o));
        Vec x{};
        for(int d=0;d<3;++d) {
          const double draw=Uniform(position);
          x[d]=hf*(fine[d]+(ppc%8 ? draw : .5*((o>>d&1)+draw)));
        }
        if(ExcludeLaunch(x,centre)) continue;
        for(int s=0;s<2;++s) {
          Vec v=flow;
          if(!cold) {
            std::mt19937_64 velocity(Key(41,tile*uint64_t(ppc)+uint64_t(o),cycle,s));
            std::normal_distribution<double> normal;
            for(int d=0;d<3;++d) v[d]+=sigma[s]*normal(velocity);
          }
          Put(s,x,v,weight);
          book(1,s,weight,v.data());
        }
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&ledger[0][0][0],24,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread) {
    std::printf("WALL_REFILL_STEP %d",cycle);
    for(int which=0;which<2;++which) for(int s=0;s<2;++s) for(int q=0;q<6;++q)
      std::printf(" %.17Lg",ledger[which][s][q]);
    std::printf("\n");
  }
}

long PilotInflowAndRefill() {
  const long total=PilotInflow();
  RefillWallLayers();
  return total;
}

long Inflow() {
  // For inward normal speed a>0, the flux density is proportional to
  // a times a Gaussian of mean U and width sigma. Its integral is
  // U Phi(U/sigma)+sigma phi(U/sigma). Draw Poisson arrivals at that
  // rate per face area and per step. Invert the flux CDF; tangential
  // velocities stay Maxwellian. Insert at the free-flight endpoint for
  // the fraction of the current step since entry. The next ordinary
  // Lapenta push supplies the first self-consistent acceleration.
  // This reservoir model is a measured comparison limitation.
  long total=0;
  std::vector<P3WindNulls::InletDraw> draws;
  auto bookArrival=[&](const P3WindNulls::InletDraw& draw,const Vec& x,int owner) {
    const int s=draw.species;
    if(owner<0) {
      ++rimExits[s];
      if(enrichedIdOffset>=0) {
        // Rim draws live in a separate ID range and never become particles.
        const std::uint64_t id=(std::uint64_t{1}<<63)+
            (static_cast<std::uint64_t>(PIC::ThisThread)<<48)+ ++nextEnrichedId;
        FS::BoundedCompositeNodal::RecordLoadedArrival(
            false,id,(s==0 ? -1. : 1.)*draw.weight,draw.position,x,draw.velocity,draw.age);
      }
      return;
    }
    pending.push_back({x,draw.velocity,draw.position,draw.weight,draw.age,s,owner});
    ++inserted[s];++total;
  };
  ForOwnedCells([&](Block*,int,int,int,const Index& c) {
    if(c[0]!=cells[0]-1)return;
    const bool fine=finePopulation;
    const double side=fine ? FineWidth() : h;
    const int subdivisions=int(h/side);
    const int tiles=int(4.*boxScale/side);
    const double weight=n0*side*side*side/ppc;
    for(int j=0;j<subdivisions;++j) for(int k=0;k<subdivisions;++k) for(int s=0;s<2;++s) {
      const int tileY=subdivisions*c[1]+j,tileZ=subdivisions*c[2]+k;
      const uint64_t physicalTile=uint64_t(tileY)+tiles*tileZ;
      const uint64_t original=0x83f653a9UL+(seed-8054)+2*(CellID(c)+CellCount()*static_cast<std::uint64_t>(cycle))+s;
      const std::uint64_t centredTile=boundaryComparison ?
          CentredCellKey({2.*boxScale,tileY*side,tileZ*side}) : 0;
      std::mt19937_64 rng(boundaryComparison ? Key(8,centredTile,cycle,s) :
          fine ? Key(4,physicalTile,cycle,s) : original);
      std::normal_distribution<double> normal;
      const double sd=sigma[s], z0=-wind/sd;
      const double incoming=wind*Cdf(-z0)+sd*Pdf(z0);
      std::poisson_distribution<int> arrivals(n0*incoming*side*side*dt/weight);
      const int count=arrivals(rng);
      for (int sample=0;sample<count;++sample) {
        const double goal=incoming*Uniform(rng);
        double lower=0,upper=wind+12*sd;
        for (int k=0;k<56;++k) {
          const double mid=.5*(lower+upper),z=(mid-wind)/sd;
          const double cumulative=wind*(Cdf(z)-Cdf(z0))+sd*(Pdf(z0)-Pdf(z));
          if(cumulative<goal)lower=mid; else upper=mid;
        }
        Vec v{-.5*(lower+upper),sd*normal(rng),sd*normal(rng)};
        const double age=dt*Uniform(rng);
        const Vec face{4.*boxScale,side*(tileY+Uniform(rng)),side*(tileZ+Uniform(rng))};
        P3WindNulls::InletDraw draw{physicalTile,static_cast<std::uint64_t>(sample),
                                   s,face,v,age,weight};
        if (s0Mode!=S0Mode::Absent) {
          draws.push_back(draw);
          continue;
        }
        // Preserve the ordinary bounded wind calculation and source ordering
        // when no S0 diagnostics are selected.
        Vec x{face[0]+age*v[0],face[1]+age*v[1],face[2]+age*v[2]};
        if(x[1]<0 || x[1]>=cells[1]*h || x[2]<0 || x[2]>=cells[2]*h) {
          bookArrival(draw,x,-1);
          continue;
        }
        auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
        Check(node,"wind fixture: failed finding arrival destination");
        bookArrival(draw,x,node->Thread);
      }
    }
  });
  if (s0Mode!=S0Mode::Absent) {
    const auto raw=draws;
    const bool continual=s0Mode==S0Mode::Continual;
    const std::size_t paired=continual ? P3WindNulls::PermuteInlet(MPI_GLOBAL_COMMUNICATOR,draws) : 0;
    unsigned changed=0;
    for (std::size_t i=0;i<draws.size();++i) {
      const auto& draw=draws[i];
      const auto arrival=P3WindNulls::InletFlight(draw,Vec{0.,0.,0.},
          Vec{4.,cells[1]*h,cells[2]*h},[](Vec endpoint){
            auto* node=PIC::Mesh::mesh->findTreeNode(endpoint.data());
            return node ? node->Thread : -1;
          });
      Check(arrival.disposition!=P3WindNulls::Disposition::Invalid,
            "S0a: invalid endpoint after inlet pairing");
      changed+=draw.velocity!=raw[i].velocity;
      s0Tuples<<"INLET "<<cycle<<' '<<draw.species<<' '<<draw.tile<<' '<<draw.sample
              <<' '<<draw.weight<<' '<<draw.age;
      for (double x:draw.position) s0Tuples<<' '<<x;
      for (double v:raw[i].velocity) s0Tuples<<' '<<v;
      for (double v:draw.velocity) s0Tuples<<' '<<v;
      for (double x:arrival.endpoint) s0Tuples<<' '<<x;
      s0Tuples<<' '<<arrival.owner<<'\n';
      bookArrival(draw,arrival.endpoint,arrival.owner);
    }
    MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_UNSIGNED,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    binsWithPerturbation+=changed>0;
    if (continual && cycle%10==0) {
      if(!PIC::ThisThread) std::printf("S0A_PERTURBED_CYCLES %d %u\n",cycle,binsWithPerturbation);
      binsWithPerturbation=0; // Ten physical pushes are one second.
    }
    if(!PIC::ThisThread) std::printf("S0A_DRAW_PAIRS %d %zu %u\n",cycle,paired,changed);
  }
  Deliver();
  return total;
}

// Preserve each cohort's raw moment sums through the MPI reduction. The
// independent S0 scorer reads these sums in NORM, removes the mean kinetic
// energy of the same regional population, and converts to SI. Combined and
// cohort series share the physical region volume. A cohort without markers
// has no defined velocity or temperature. Include absolute momentum sums so
// an independent arithmetic bound does not underestimate cancellation.
void ObserveS0() {
  if (s0Mode==S0Mode::Absent) return;
  constexpr int regions=3, cohorts=2, ns=2, columns=9;
  std::array<long double,regions> volume{};
  std::array<long double,regions*cohorts*ns*columns> moment{};
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&) {
    const double width=Width(block);
    const Vec center{block->xmin[0]+(i+.5)*width-2.,
                     block->xmin[1]+(j+.5)*width-2.,
                     block->xmin[2]+(k+.5)*width-2.};
    const double radius=std::max({std::abs(center[0]),std::abs(center[1]),std::abs(center[2])});
    const bool collar=radius>=.75 && radius<1. && center[0]==radius;
    const bool core=radius<.75;
    const std::array<bool,regions> membership{true,collar,core};
    for (int r=0;r<regions;++r)
      if (membership[r]) volume[r]+=static_cast<long double>(width)*width*width;
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for (long p=block->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      const int s=PB::GetI(p)==species[1];
      const long double weight=static_cast<long double>(block->block->GetLocalParticleWeight(species[s]))*
          PB::GetIndividualStatWeightCorrection(p);
      const auto* v=PB::GetV(p);
      std::uint64_t id{};
      std::memcpy(&id,PB::GetParticleDataPointer(p)+enrichedIdOffset,sizeof(id));
      const int cohort=(id & cohortBit) ? 1 : 0;
      for (int r=0;r<regions;++r) if (membership[r]) {
        long double* values=moment.data()+((r*cohorts+cohort)*ns+s)*columns;
        values[0]+=1.L;
        values[1]+=weight;
        for (int d=0;d<3;++d) {
          const long double x=v[d];
          values[2+d]+=weight*x;
          values[5]+=weight*x*x;
          values[6+d]+=std::abs(weight*x);
        }
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,volume.data(),regions,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,moment.data(),moment.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread)
    for(int r=0;r<regions;++r) for(int cohort=0;cohort<cohorts;++cohort) for(int s=0;s<ns;++s) {
      std::printf("S0A_MOMENTS %d %d %d %d %.21Lg",cycle,r,cohort,s,volume[r]);
      const long double* values=moment.data()+((r*cohorts+cohort)*ns+s)*columns;
      for (int j=0;j<columns;++j) std::printf(" %.21Lg",values[j]);
      std::puts("");
    }
}

void Observe(bool snapshot) {
  // Use owned physical cells and actual represented weight. Archive cell
  // counts, density, first/second velocity moments, centre B, cell-mean E,
  // and the solver's actual direct-centre charge and div E. Cell-binned
  // particle density is a separate measurement from centre-CIC charge.
  if(!snapshot) return;
  std::ofstream cellsFile("cells-"+std::to_string(cycle)+"-r"+std::to_string(PIC::ThisThread)+".tsv");
  cellsFile << std::setprecision(17);
  std::ofstream witnessFile;
  if(Hybrid::settings.diagnostics==Hybrid::Diagnostics::Witness)
    witnessFile.open("field-witness-"+std::to_string(cycle)+"-r"+
                     std::to_string(PIC::ThisThread)+".bin",std::ios::binary);
  Check(Hybrid::settings.diagnostics!=Hybrid::Diagnostics::Witness || bool(witnessFile),
        "wind fixture: opening field witness failed");
  long long counts[2]{};
  long long analyticInterior[2]{};
  std::array<std::uint64_t,2> particleDigest{};
  double sums[2][5]{};
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&) {
    double moments[2][8]{};
    const double size=Width(b);
    const Vec cellCentre{b->xmin[0]+(i+.5)*size,b->xmin[1]+(j+.5)*size,b->xmin[2]+(k+.5)*size};
    const bool masked=body && EndpointAbsorption() && MaskedCell(cellCentre.data());
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    if(witnessFile.is_open()) {
      for(double coordinate:cellCentre) ObserveMarkerBits(particleDigest,Bits(coordinate));
      ObserveMarkerBits(particleDigest,Bits(size));
    }
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      const int s=PB::GetI(p)==species[1];
      const double w=b->block->GetLocalParticleWeight(species[s])*PB::GetIndividualStatWeightCorrection(p);
      const auto* v=PB::GetV(p);
      if(body) {
        const bool interior=InSphere(PB::GetX(p));
        Check(!(EndpointAbsorption() ? masked : interior),"wind sphere: mobile marker found in the selected solid");
        analyticInterior[s]+=interior;
      }
      if(witnessFile.is_open()) {
        ObserveMarkerBits(particleDigest,static_cast<std::uint64_t>(s));
        const auto* x=PB::GetX(p);
        for(int d=0;d<3;++d) {
          ObserveMarkerBits(particleDigest,Bits(x[d]));
          ObserveMarkerBits(particleDigest,Bits(v[d]));
        }
        ObserveMarkerBits(particleDigest,Bits(w));
      }
      ++counts[s]; ++moments[s][7];
      sums[s][0]+=w; moments[s][0]+=w;
      for (int d=0;d<3;++d) {
        moments[s][1+d]+=w*v[d]; moments[s][4+d]+=w*v[d]*v[d];
        sums[s][1+d]+=w*v[d]; sums[s][4]+=w*v[d]*v[d];
      }
    }
    const auto* centre=Centre(b,i,j,k);
    Vec e{},magnetic{};
    if(enrichedIdOffset>=0) {
      const Vec lower{b->xmin[0]+i*size,b->xmin[1]+j*size,b->xmin[2]+k*size};
      FS::BoundedCompositeNodal::LoadedCellMean(lower,e,magnetic);
    } else {
      for(int a=0;a<8;++a) {
        const auto* corner=Corner(b,i+(a&1),j+(a>>1&1),k+(a>>2&1))+FS::CurrentEOffset/sizeof(double);
        for(int d=0;d<3;++d) e[d]+=corner[d]/8;
      }
      std::copy_n(centre+FS::CurrentBOffset/sizeof(double),3,magnetic.begin());
    }
    for(double x:cellCentre) cellsFile << x-2.*boxScale << ' ';
    for(const auto& row:moments) for(double value:row) cellsFile << value << ' ';
    for(double value:magnetic) cellsFile << value << ' ';
    for(double value:e) cellsFile << value << ' ';
    cellsFile << size << '\n';
    if(witnessFile.is_open()) {
      // Write exactly 60 native binary64 values per physical cell. The
      // key is (centre x,y,z, width). Logical time levels follow the
      // key and have the same meaning for the rotating native B slots
      // and the copying composite slots. No object padding is written.
      std::array<double,60> row{};
      std::copy(cellCentre.begin(),cellCentre.end(),row.begin());
      row[3]=size;
      std::copy_n(centre+FS::PrevBOffset/sizeof(double),3,row.begin()+4);
      std::copy_n(centre+FS::CurrentBOffset/sizeof(double),3,row.begin()+7);
      for(int a=0;a<8;++a) {
        const auto* corner=Corner(b,i+(a&1),j+(a>>1&1),k+(a>>2&1));
        std::copy_n(corner+FS::OffsetE_HalfTimeStep/sizeof(double),3,row.begin()+10+6*a);
        std::copy_n(corner+FS::CurrentEOffset/sizeof(double),3,row.begin()+13+6*a);
      }
      namespace Store=FS::InsulatingBodyCharge;
      if(Store::Enabled()) {
        auto* node=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        row[58]=Store::Density(node,true);
        row[59]=Store::Density(node,false);
      }
      witnessFile.write(reinterpret_cast<const char*>(row.data()),sizeof(double)*row.size());
    }
  });
  cellsFile.close();
  Check(bool(cellsFile),"wind fixture: slice record write failed");
  if(witnessFile.is_open()) {
    witnessFile.close();
    Check(bool(witnessFile),"wind fixture: field witness write failed");
    std::printf("WIND_PARTICLE_BITS rank=%d step=%d counts=%lld,%lld digest=%016llx,%016llx\n",
                PIC::ThisThread,cycle,counts[0],counts[1],
                static_cast<unsigned long long>(particleDigest[0]),static_cast<unsigned long long>(particleDigest[1]));
  }
  long long totals[]{counts[0],counts[1],inserted[0],inserted[1],rimExits[0],rimExits[1]};
  MPI_Allreduce(MPI_IN_PLACE,totals,6,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,sums,10,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(body) MPI_Allreduce(MPI_IN_PLACE,analyticInterior,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread) {
    if(body) std::printf("WIND_SPHERE_ANALYTIC_INTERIOR %d %lld %lld\n",
                         cycle,analyticInterior[0],analyticInterior[1]);
    std::printf("LUNAR_MOMENTS %d %.15g",cycle,cycle*stepSI);
    for(auto i:totals)std::printf(" %lld",i);
    for(const auto& row:sums) for(double i:row)std::printf(" %.17g",i);
    std::puts("");
  }
}

// Scientific sampling shares the owned-cell traversal and the solver's
// published E and B time levels. It consumes the state after communication
// and the mover have finished. In particular, the particle lists already
// belong to the receiving blocks, so use their local weights here.
void ObservePilot(const MoonPlasma::Sampling::Scales& scales,bool plane,double histogramLimit,
                  const std::vector<MoonPlasma::Sampling::TrackPoint>& track) {
  using namespace MoonPlasma::Sampling;
  namespace Store=FS::InsulatingBodyCharge;
  const std::string suffix=std::to_string(cycle)+"-r"+std::to_string(PIC::ThisThread);
  std::ofstream volume("plasma-"+suffix+".csv");
  std::ofstream slice;
  if(plane) slice.open("plane-z0-"+suffix+".csv");
  Check(bool(volume) && (!plane || bool(slice)),"pilot sampling: cannot open cell outputs");
  volume << std::setprecision(17);
  Header(volume);
  if(plane) {
    slice << std::setprecision(17);
    Header(slice);
  }
  Vector probe{};
  const double seconds=cycle*stepSI;
  const bool sampleProbe=Position(track,seconds,probe);
  bool probeOwned=false;
  Spectrum spectrum;
  const auto windDirection=Direction(flow);
  std::array<long double,4> energy{};
  const double halfExtent=2.*boxScale;
  bool valid=true;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&) {
    Cell row;
    row.width=Width(block);
    const int index[]{i,j,k};
    for(int d=0;d<3;++d)
      row.centre[d]=block->xmin[d]+(index[d]+.5)*row.width-halfExtent;
    const auto* centre=Centre(block,i,j,k);
    std::copy_n(centre+FS::CurrentBOffset/sizeof(double),3,row.magnetic.begin());
    const auto direction=Direction(row.magnetic);
    long double electric2=0., magnetic2=0.;
    for(double value:row.magnetic) magnetic2+=static_cast<long double>(value)*value;
    for(int a=0;a<8;++a) {
      const auto* corner=Corner(block,i+(a&1),j+(a>>1&1),k+(a>>2&1))+FS::CurrentEOffset/sizeof(double);
      for(int d=0;d<3;++d) {
        row.electric[d]+=corner[d]/8.;
        row.divElectric+=((a>>d&1) ? 1. : -1.)*corner[d]/(4.*row.width);
        electric2+=static_cast<long double>(corner[d])*corner[d]/8.;
      }
    }
    row.storedCharge=Store::Enabled();
    if(row.storedCharge && Store::OverlapsRegion(block)) {
      auto* node=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      row.retained=Store::Density(node,false);
    }
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=block->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      const int s=PB::GetI(p)==species[1];
      const double weight=block->block->GetLocalParticleWeight(species[s])*PB::GetIndividualStatWeightCorrection(p);
      const auto* v=PB::GetV(p);
      if(!(weight>0. && std::isfinite(weight) && std::isfinite(v[0]) &&
           std::isfinite(v[1]) && std::isfinite(v[2]))) {
        valid=false;
        continue;
      }
      row.moments[s].Add(weight,v,direction);
      if(histogramLimit>0.)
        spectrum.Add(s,weight,scales.speedMS*(v[0]*windDirection[0]+v[1]*windDirection[1]+v[2]*windDirection[2]),
                     histogramLimit);
      if(body && !EndpointAbsorption() && InSphere(PB::GetX(p))) valid=false;
    }
    // The diagnostic integrates centre B and corner-lumped E. In the
    // reduced-c equations the field energy coefficient multiplying B²
    // is epsilon0*c_sim², with c_sim the NORM velocity unit.
    const long double widthM=row.width*scales.lengthM;
    const long double volumeM3=widthM*widthM*widthM;
    energy[0]+=row.moments[0].KineticEnergy(scales,0);
    energy[1]+=row.moments[1].KineticEnergy(scales,1);
    energy[2]+=volumeM3*epsilon0/2.*electric2*scales.electricVM*scales.electricVM;
    energy[3]+=volumeM3*epsilon0/2.*magnetic2*scales.magneticT*scales.magneticT*
               scales.speedMS*scales.speedMS;
    row.Write(volume,scales);
    if(plane && row.centre[2]-row.width/2.<=0. && row.centre[2]+row.width/2.>0.)
      row.Write(slice,scales);
    if(sampleProbe) {
      bool inside=true;
      for(int d=0;d<3;++d) {
        const double x=probe[d]/scales.lengthM;
        inside&=(x>=row.centre[d]-.5*row.width && x<row.centre[d]+.5*row.width);
      }
      if(inside) {
        valid&=!probeOwned;
        probeOwned=true;
        std::ofstream point("probe-"+suffix+".csv");
        point << std::setprecision(17) << "t_s,x_probe_m,y_probe_m,z_probe_m,";
        Header(point);
        point << seconds << ',' << probe[0] << ',' << probe[1] << ',' << probe[2] << ',';
        row.Write(point,scales);
        point.close();
        valid&=bool(point);
      }
    }
  });
  volume.close();
  if(plane) slice.close();
  int bad=!(valid && volume && (!plane || slice));
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!bad,"pilot sampling: invalid particle, ownership or output");
  int owners=probeOwned;
  MPI_Allreduce(MPI_IN_PLACE,&owners,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(owners<=1,"pilot sampling: virtual probe resolved to multiple cells");
  MPI_Allreduce(MPI_IN_PLACE,energy.data(),energy.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  auto surface=pilotSurface.weights;
  if(sampleSurface)
    MPI_Allreduce(MPI_IN_PLACE,surface.data(),surface.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(histogramLimit>0.)
    MPI_Allreduce(MPI_IN_PLACE,spectrum.weights.data(),spectrum.weights.size(),
                  MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  bool written=true;
  if(!PIC::ThisThread) {
    std::ofstream summary("science-history.csv",cycle ? std::ios::app : std::ios::out);
    if(!cycle) summary << "step,t_s,kinetic_e_J,kinetic_i_J,electric_J,magnetic_J,probe_inside\n";
    summary << std::setprecision(17) << cycle << ',' << seconds;
    for(auto value:energy) summary << ',' << value;
    summary << ',' << (sampleProbe ? (owners ? "yes" : "no") : "unavailable") << '\n';
    summary.close();
    written&=bool(summary);
    if(sampleSurface) {
      std::ofstream file("surface-"+std::to_string(cycle)+".csv");
      file << std::setprecision(17)
           << "species,longitude_deg,z_over_r,area_m2,fluence_m2_inverse,signed_charge_C_m2\n";
      const long double radius=sphereRadius*scales.lengthM;
      const long double area=4.*MoonPlasma::Sampling::pi*radius*radius/Surface::bins;
      for(int s=0;s<2;++s) for(int j=0;j<Surface::verticalBins;++j)
        for(int i=0;i<Surface::longitudeBins;++i) {
          const auto fluence=scales.PhysicalNumber(surface[(s*Surface::verticalBins+j)*Surface::longitudeBins+i])/area;
          file << (s==0 ? "electron" : "proton") << ',' << -180.+(i+.5)*360./Surface::longitudeBins
               << ',' << -1.+(j+.5)*2./Surface::verticalBins << ',' << area << ',' << fluence
               << ',' << (s==0 ? -1. : 1.)*elementaryCharge*fluence << '\n';
        }
      file.close();
      written&=bool(file);
    }
    if(histogramLimit>0.) {
      std::ofstream file("spectrum-"+std::to_string(cycle)+".csv");
      file << std::setprecision(17) << "species,v_low_m_s,v_high_m_s,represented_particles\n";
      for(int s=0;s<2;++s) for(int i=0;i<Spectrum::bins+2;++i) {
        const double edge=histogramLimit*(2.*i/Spectrum::bins-1.);
        file << (s==0 ? "electron" : "proton") << ',';
        if(i==0) file << "-inf";
        else file << edge-2.*histogramLimit/Spectrum::bins;
        file << ',';
        if(i==Spectrum::bins+1) file << "inf";
        else file << edge;
        file << ',' << scales.PhysicalNumber(spectrum.weights[s*(Spectrum::bins+2)+i]) << '\n';
      }
      file.close();
      written&=bool(file);
    }
  }
  bad=!written;
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!bad,"pilot sampling: cannot write global diagnostic");
}
}

namespace BoundedWindComparison {

// Read the wind policy through the normal runtime parser on rank zero.
// The driver owns the prescribed fields and inlet. This file selects the
// numerical method/current, its iteration budget, marker weight policy
// and absorbing geometry. Both methods use the shared sphere parser.
struct WindPolicy {
  PopulationStudy study=PopulationStudy::Absent;
  bool relative=false,shadow=false;
  bool constrainedNative=true,materialSpecified=false;
  enum class Enriched { Absent, Relative, Laboratory, Split } enriched=Enriched::Absent;
  S0Mode s0=S0Mode::Absent;
  FS::AMRPolicies::Settings amr;
  FS::SolverConfig::LinearSolverInput solver;
  FS::SphereMaterial::Settings material;
  FS::BoundedMagnetic::Settings magnetic;
  Hybrid::Settings execution;
};

WindPolicy ReadWindPolicy(const char* path) {
  namespace In=AMPS::Input;
  int wire[12]{};
  WindPolicy config;
  std::string pilotBlockText;
  config.amr.weight=FS::AMRPolicies::Weight::Conservative;
  if(!PIC::ThisThread) {
    In::Document document;
    auto status=In::ParseFile(path,&document);
    bool method=false,source=false,amr=false,solver=false,relocation=false,magnetic=false;
    bool sphereStudy=false,explicitBody=false,explicitGeometry=false;
    if(status.ok() && !document.root.assignments.empty())
      status=In::Status::Error("bounded wind: unexpected root assignment");
    if(status.ok()) for(const auto& block:document.root.blocks) {
      if(block.Label()=="lunar_wind: setup" && pilotConfig && pilotBlockText.empty()) {
        explicitBody=block.Find("body")!=nullptr;
        status=MoonPlasma::ParseParameters(block,pilotParameters);
        if(status.ok()) {
          In::Block root;
          root.blocks.push_back(block);
          pilotBlockText=In::ToCanonicalText(root);
        }
      } else if(block.Label()=="ecsim_method: full_orbit" && !method) {
        method=true;
        const auto* field=block.Find("method");
        if(!field || (field->value!="native-constrained-amr" && field->value!="composite-nodal") ||
           block.assignments.size()!=1 || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"expected native-constrained-amr or composite-nodal method");
        else config.constrainedNative=field->value=="native-constrained-amr";
      } else if(block.Label()=="native_source: ecsim" && !source) {
        source=true;
        const auto* field=block.Find("current");
        const auto* shadow=block.Find("compare_reference");
        if(!field || (field->value!="laboratory" && field->value!="bounded-relative") ||
           (shadow && shadow->value!="on" && shadow->value!="off") ||
           block.assignments.size()!=std::size_t(shadow ? 2 : 1) || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"unsupported native source settings");
        else {
          config.relative=field->value=="bounded-relative";
          config.shadow=shadow && shadow->value=="on";
        }
      } else if(block.Label()=="amr: ecsim" && !amr) {
        amr=true;
        status=FS::AMRPolicies::ParseBlock(block,config.amr);
      } else if(block.Label()=="population_experiment: ecsim" && pilotConfig &&
                config.study==PopulationStudy::Absent) {
        const auto* mode=block.Find("mode");
        if(!mode || block.assignments.size()!=1 || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"population_experiment requires exactly one mode");
        else {
          // An ordinary or Phase 5 mode must never acquire a body by
          // implication. After rank-zero admission the existing mode and
          // broadcast application geometry fully specify the experiment.
          const auto& value=mode->value;
          sphereStudy=value=="sphere-baseline" || value=="sphere-continuous" || value=="sphere-impulse";
          if(value=="baseline" || value=="sphere-baseline") config.study=PopulationStudy::Baseline;
          else if(value=="continuous" || value=="sphere-continuous") config.study=PopulationStudy::Continuous;
          else if(value=="impulse" || value=="sphere-impulse") config.study=PopulationStudy::Impulse;
          else if(value=="uniform-control") config.study=PopulationStudy::UniformControl;
          else status=In::ErrorAt(block.begin,"unknown population_experiment mode");
        }
      } else if(block.Label()=="bounded_magnetic: ecsim" && !magnetic) {
        magnetic=true;
        status=FS::BoundedMagnetic::ParseBlock(block,config.magnetic);
      } else if(block.Label()=="linear_solver: ecsim" && !solver) {
        solver=true;
        status=FS::SolverConfig::ParseLinearSolverBlock(block,config.solver);
      } else if(block.Label()=="gauss_relocation: ecsim" && !relocation) {
        // The stock wind is a correction-OFF control. Accept the explicit
        // declaration without changing dispatch, the charge clock or any
        // particle list. Active correction needs the enriched provider
        // and its separately verified post-exchange transaction.
        relocation=true;
        const auto* field=block.Find("method");
        if(!field || field->value!="off" || block.assignments.size()!=1 || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"stock bounded wind requires gauss_relocation method = off");
      } else if(block.Label()=="bounded_field_space: ecsim" && config.enriched==WindPolicy::Enriched::Absent) {
        const auto* field=block.Find("representation");
        const auto* wall=block.Find("wall");
        const auto* law=block.Find("source");
        if(!field || field->value!="enriched-divergence" || !wall || wall->value!="scalar-lift" ||
           !law || block.assignments.size()!=3 || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"enriched field needs the divergence space, scalar lift and source");
        else if(law->value=="bounded-relative") config.enriched=WindPolicy::Enriched::Relative;
        else if(law->value=="laboratory") config.enriched=WindPolicy::Enriched::Laboratory;
        else if(law->value=="split") config.enriched=WindPolicy::Enriched::Split;
        else status=In::ErrorAt(block.begin,"invalid enriched body-free source");
      } else if(block.Label()=="p3_s0a: ecsim" && config.s0==S0Mode::Absent) {
        const auto* mode=block.Find("mode");
        if(!mode || block.assignments.size()!=1 || !block.blocks.empty())
          status=In::ErrorAt(block.begin,"p3_s0a requires exactly one mode");
        else if(mode->value=="off") config.s0=S0Mode::Off;
        else if(mode->value=="launch") config.s0=S0Mode::Launch;
        else if(mode->value=="continual") config.s0=S0Mode::Continual;
        else status=In::ErrorAt(block.begin,"p3_s0a mode must be off, launch, or continual");
      } else if(block.Label()=="material: sphere" && !config.materialSpecified) {
        config.materialSpecified=true;
        explicitGeometry=block.Find("particle_geometry")!=nullptr;
        status=FS::SphereMaterial::ParseBlock(block,config.material);
        if(status.ok() && (config.material.particleBoundary!=Sphere::Policy::Absorb ||
                          config.material.relativePermittivity!=1.))
          status=In::ErrorAt(block.begin,"bounded wind sphere requires absorb with relative_permittivity = 1");
      } else if(block.Label()=="bounded_openmp: ecsim" && config.execution.mode==Hybrid::Mode::Absent)
        status=Hybrid::ParseBlock(block,config.execution);
      else status=In::ErrorAt(block.begin,"unknown or duplicate bounded wind block");
      if(!status.ok()) break;
    }
    const bool experiment=config.study!=PopulationStudy::Absent;
    const bool uniformControl=config.study==PopulationStudy::UniformControl;
    const bool edit=config.study==PopulationStudy::Continuous || config.study==PopulationStudy::Impulse;
    if(status.ok() && !edit && config.amr.population==FS::AMRPolicies::Population::Adaptive)
      status=In::Status::Error("ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER "+
                               FS::AMRPolicies::PopulationReceipt(config.amr));
    if(status.ok() && (!method || (config.constrainedNative ? !source : source) ||
       config.amr.weight!=FS::AMRPolicies::Weight::Conservative ||
       config.amr.population!=(edit ? FS::AMRPolicies::Population::Adaptive :
                                       FS::AMRPolicies::Population::None)))
      status=In::Status::Error("bounded wind: inconsistent method, conservative transport or population mode");
    // Check parsed execution settings here. The global OpenMP policy is
    // installed only AFTER this collective input check. The sphere's
    // contact store is defined for a trajectory absorber, never an
    // endpoint mask. Require an explicit choice even when defaults agree.
    const bool geometryOK=sphereStudy ?
        explicitBody && pilotParameters.body && pilotParameters.radiusKm==1737.4 &&
        config.materialSpecified && explicitGeometry &&
        config.material.particleGeometry==Sphere::GeometryModel::Trajectory :
        !pilotParameters.body && !config.materialSpecified;
    if(status.ok() && experiment &&
       (!amr || !geometryOK || config.execution.mode==Hybrid::Mode::Hybrid ||
        pilotParameters.populationObserverSteps || config.shadow ||
        (config.constrainedNative && !config.relative) ||
        pilotParameters.baseCells!=(uniformControl ? 32 : 16) ||
        pilotParameters.refinedWidthKm!=(uniformControl ? 0. : 6792.) ||
        pilotParameters.boxWidthKm!=13584. || pilotParameters.markersPerFineCell!=8 ||
        pilotParameters.reservoirFaces!=63 || !pilotParameters.openFields ||
        pilotParameters.windKmS!=MoonPlasma::Vector{-300.,0.,0.} || pilotParameters.stepS!=.1))
      status=In::Status::Error(sphereStudy ?
          "population_experiment requires MPI-only trajectory sphere C16 relative wind, body = on, radius_km = 1737.4, all reservoirs, no recorder" :
          "population_experiment requires MPI-only body-free C16 relative wind (U32 for uniform-control), all reservoirs, no recorder");
    if(status.ok() && !config.constrainedNative &&
       (config.execution.threadedAssembly ||
        (config.execution.threadedOperator && !config.execution.packedCurl)))
      status=In::Status::Error("bounded wind: composite threaded operator requires packed curl and has no assembly");
    if(status.ok() && magnetic && config.enriched!=WindPolicy::Enriched::Absent)
      status=In::Status::Error("bounded_magnetic requires the ordinary bounded nodal field space");
    if(status.ok() && config.enriched!=WindPolicy::Enriched::Absent &&
       (config.shadow || config.execution.diagnostics==Hybrid::Diagnostics::Witness ||
        (config.constrainedNative &&
                          config.relative!=(config.enriched!=WindPolicy::Enriched::Laboratory))))
      status=In::Status::Error("bounded wind: conflicting source or reference in enriched comparison");
    if(status.ok() && config.s0!=S0Mode::Absent &&
       (config.enriched==WindPolicy::Enriched::Absent || config.enriched==WindPolicy::Enriched::Laboratory ||
        (config.enriched==WindPolicy::Enriched::Split && config.s0!=S0Mode::Off)))
      status=In::Status::Error("p3_s0a requires enriched relative wind, with off only for split source");
    if(status.ok() && pilotConfig && pilotBlockText.empty())
      status=In::Status::Error("lunar wind pilot deck requires #begin lunar_wind: setup");
    if(status.ok() && pilotConfig && (config.enriched!=WindPolicy::Enriched::Absent ||
                                     config.s0!=S0Mode::Absent))
      status=In::Status::Error("lunar wind pilot does not enable the enriched verification controls");
    // Wall-treatment library: refill and periodic wrap delete and re-create
    // markers outside the identity hooks of the population observer and
    // the birth tags of a population experiment. Refuse the combination.
    if(status.ok() && pilotConfig && (pilotParameters.refillFaces || pilotParameters.periodicAxes) &&
       (pilotParameters.populationObserverSteps || config.study!=PopulationStudy::Absent))
      status=In::Status::Error("lunar wind: refill_faces and periodic_axes cannot be combined with "
                               "the population observer or population_experiment");
    if(!status.ok()) std::fprintf(stderr,"%s\n",status.message.c_str());
    wire[0]=status.ok();
    wire[1]=config.relative;
    wire[2]=config.shadow;
    wire[3]=config.constrainedNative;
    wire[4]=config.materialSpecified;
    wire[5]=static_cast<int>(config.material.particleGeometry);
    wire[6]=static_cast<int>(config.enriched);
    wire[7]=static_cast<int>(config.s0);
    // Send resolved face bits and interpolation policy, never a string
    // or compiler-specific struct layout. Both field backends recheck
    // these values collectively for callers using the typed API too.
    wire[8]=static_cast<int>(config.magnetic.prescribedFaces);
    wire[9]=static_cast<int>(config.magnetic.reconstruction);
    wire[10]=static_cast<int>(config.study);
    // The ghost-face mask travels with the other two magnetic settings.
    // Without it only rank zero would hold the mask and the collective
    // settings check of the bounded advance would stop the run.
    wire[11]=static_cast<int>(config.magnetic.ghostFaces);
  }
  MPI_Bcast(wire,12,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Check(wire[0],wire[3] ? "ECSIM_NATIVE_AMR_INVALID_INPUT" : "ECSIM_BOUNDED_WIND_INVALID_INPUT");
  if(pilotConfig) {
    // Rank zero reads all includes exactly once. Broadcast canonical
    // configuration text and reconstruct the typed parameters locally.
    // No ABI-dependent struct layouts or pointers cross MPI.
    unsigned long long length=pilotBlockText.size();
    MPI_Bcast(&length,1,MPI_UNSIGNED_LONG_LONG,0,MPI_GLOBAL_COMMUNICATOR);
    Check(length<=std::numeric_limits<int>::max(),"lunar wind: parameter block too large");
    pilotBlockText.resize(length);
    MPI_Bcast(pilotBlockText.data(),static_cast<int>(length),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
    In::Document pilotDocument;
    const auto status=In::ParseText(pilotBlockText,path,".",&pilotDocument);
    Check(status.ok() && pilotDocument.root.blocks.size()==1 &&
          MoonPlasma::ParseParameters(pilotDocument.root.blocks.front(),pilotParameters).ok(),
          "lunar wind: inconsistent rank-zero configuration");
  }
  FS::AMRPolicies::BroadcastSettings(config.amr);
  FS::SolverConfig::BroadcastLinearSolverInput(config.solver);
  Hybrid::BroadcastSettings(config.execution);
  config.relative=wire[1];
  config.shadow=wire[2];
  config.constrainedNative=wire[3];
  config.materialSpecified=wire[4];
  // Only the geometry can vary after the material validator fixes the
  // absorption policy and permittivity. Send that choice to every rank.
  config.material.particleGeometry=static_cast<Sphere::GeometryModel>(wire[5]);
  config.enriched=static_cast<WindPolicy::Enriched>(wire[6]);
  config.s0=static_cast<S0Mode>(wire[7]);
  config.magnetic.prescribedFaces=static_cast<unsigned>(wire[8]);
  config.magnetic.reconstruction=static_cast<FS::BoundedMagnetic::Reconstruction>(wire[9]);
  config.study=static_cast<PopulationStudy>(wire[10]);
  config.magnetic.ghostFaces=static_cast<unsigned>(wire[11]);
  return config;
}

int Run(int argc,char** argv,bool standalone=false) {
  if(!standalone) PIC::InitMPI();
  else pilotConfig=&pilotParameters;
  const bool readDeck=(standalone ? argc==3 : argc==9 || argc==10) && std::string(argv[1])=="-i";
  if(standalone) Check(readDeck,"usage: amps -i lunar-wind.in");
  Check(argc==8 || readDeck,"usage: --bounded-wind -i FILE|native|native-lab|composite-nodal|composite-nodal-lab "
        "[mixed-]wind|body|cold|charge-plus|charge-minus|bad-route|bad-peer|bad-id "
        "cells steps timestep_s original|fine seed [box-scale]");
  const int shift=readDeck ? 1 : 0;
  WindPolicy policy;
  policy.amr.weight=FS::AMRPolicies::Weight::Conservative;
  if(readDeck) policy=ReadWindPolicy(argv[2]);
  s0Mode=policy.s0;
  Hybrid::Configure(policy.execution);
  const bool constrainedNative=readDeck && policy.constrainedNative;
  stepSI=pilotConfig ? pilotConfig->stepS : std::stod(argv[5+shift]);
  const std::string selection=pilotConfig ? "fine" : argv[6+shift];
  Check(selection=="original" || selection=="fine","wind fixture: unknown particle population");
  finePopulation=selection=="fine";
  seed=pilotConfig ? pilotConfig->seed : std::stoull(argv[7+shift]);
  Check(pilotConfig || stepSI==.1 || stepSI==.05,"wind fixture: illegal step");
  const std::string method=readDeck ?
    (constrainedNative ? "native-constrained-amr" : "composite-nodal") : argv[1];
  const std::string requested=pilotConfig ?
      std::string(pilotConfig->refinedWidthKm>0. ? "mixed-" : "")+(pilotConfig->body ? "body" : "wind") :
      argv[2+shift];
  mixed=requested.rfind("mixed-",0)==0;
  const std::string which=mixed ? requested.substr(6) : requested;
  body=which=="body";
  const bool enriched=policy.enriched!=WindPolicy::Enriched::Absent;
  Check(!enriched || (!body && which=="wind" && !Hybrid::Hybrid()),
        "enriched wind supports body-free MPI verification only");
  if(enriched) PB::RequestDataStorage(enrichedIdOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
  Check(!policy.materialSpecified || body,"wind fixture: material: sphere requires the body scenario");
  const int n=pilotConfig ? pilotConfig->baseCells : std::stoi(argv[3+shift]);
  const int steps=pilotConfig ? pilotConfig->steps : std::stoi(argv[4+shift]);
  if(pilotConfig && pilotConfig->populationObserverSteps) {
    // This observer writes serial rank-local files. Refuse concurrent
    // callbacks and endpoint absorption, which has no physical contact.
    Check(!Hybrid::Hybrid() && (!body || policy.material.particleGeometry==
          Sphere::GeometryModel::Trajectory),"population observer requires MPI and trajectory contacts");
    Check(!pilotConfig->populationObserverStart ||
          policy.amr.population==FS::AMRPolicies::Population::None,
          "late population observer requires population control off");
    Recorder::Reserve(pilotConfig->populationObserverStart,pilotConfig->populationObserverSteps);
  }
  boundaryComparison=argc==10;
  if(boundaryComparison) {
    const std::string scale=argv[9];
    Check((scale=="1" || scale=="2") && which=="wind" && mixed &&
          !finePopulation && !enriched && s0Mode==S0Mode::Absent &&
          !Hybrid::Hybrid() && (n==(scale=="1" ? 16 : 32)),
          "WK box-scale requires a matched MPI-only original-population mixed wind");
    boxScale=scale=="1" ? 1 : 2;
    patchLower.fill(2.*boxScale-1.);
    patchUpper.fill(2.*boxScale+1.);
    if(!PIC::ThisThread)
      std::printf("WIND_BOX_SCALE %d width_norm=%.17g fixed_patch_width_norm=2\n",
                  boxScale,4.*boxScale);
  }
  Check(s0Mode==S0Mode::Absent || (stepSI==.1 && PIC::nTotalThreads<16384),
        "p3_s0a requires 0.1 second pushes and a valid cohort ID range");
  if (s0Mode!=S0Mode::Absent) {
    s0Tuples.open("s0a-tuples-r"+std::to_string(PIC::ThisThread)+".tsv");
    Check(bool(s0Tuples),"S0a: opening tuple witness failed");
    s0Tuples<<std::setprecision(std::numeric_limits<double>::max_digits10);
    if (!PIC::ThisThread) std::printf("S0A_OPTIONS mode=%s wind_seed=%llu\n",S0ModeName(),seed);
  }
  signedCharge=which=="charge-plus" ? 1 : which=="charge-minus" ? -1 : 0;
  cold=which=="cold" || signedCharge!=0;
  const bool nativeRelative=method=="native";
  const bool nativeLab=method=="native-lab";
  const bool native=nativeRelative || nativeLab;
  const bool nodalLab=method=="composite-nodal-lab";
  Check(!(policy.execution.compactShape || policy.execution.packedCurl) ||
        constrainedNative || method=="composite-nodal",
        "wind fixture: storage options require a bounded AMR field method");
  const bool badRoute=which=="bad-route" || which=="bad-peer" || which=="bad-id";
  Check(readDeck || native || nodalLab || method=="composite-nodal","wind fixture: unknown solver method");
  Check(!nodalLab || signedCharge==0,"wind fixture: signed-current witness requires comoving source");
  Check(!badRoute || (nativeLab && !mixed && steps==1 && PIC::nTotalThreads>1),
        "wind fixture: bad-route needs uniform native lab on multiple ranks");
  Check(!body || constrainedNative || method=="composite-nodal",
        "wind fixture: the sphere requires constrained native or composite nodal");
  Check(pilotConfig || ((which=="wind" || body || ((cold || badRoute) && steps==1)) &&
        (n==16 || n==32 || n==64) && steps>0 && steps*stepSI<=120. && (!mixed || n==16 || n==32)),
        "wind fixture: invalid run arguments");
  if(pilotConfig) {
    const auto scales=pilotConfig->scales();
    lengthSI=scales.lengthM;
    speedSI=scales.speedMps;
    lunarRadiusSI=1000.*pilotConfig->radiusKm;
    n0=pilotConfig->protonDensityM3()/scales.densityM3;
    ppc=pilotConfig->markersPerFineCell;
    for(int s=0;s<2;++s) sigma[s]=pilotConfig->thermalSpeedMps(s)/speedSI;
    for(int d=0;d<3;++d) backgroundB[d]=(1.e-9*pilotConfig->imfNt[d])/scales.magneticTesla;
    const double patchHalfWidth=2.*pilotConfig->patchBlocks()/(n/4);
    patchLower.fill(2.-patchHalfWidth);
    patchUpper.fill(2.+patchHalfWidth);
  }
  if(mixed) {
    Check(_AMR_MESH_TYPE_==_AMR_MESH_TYPE__NON_UNIFORM_,
          "wind fixture: fixed AMR needs the non-uniform mesh build");
    BeforeScreenOwnership=RefineCentralPatch;
  }
  // With constant physical weight the injection and initialized density
  // agree even when a coarse leaf receives eight times more samples.
  baseCells=(finePopulation && !mixed) ? n/2 : n;
  matchCoarseInlet=policy.study==PopulationStudy::UniformControl;
  populationStudy=matchCoarseInlet ? PopulationStudy::Absent : policy.study;
  if(populationStudy!=PopulationStudy::Absent) {
    if(populationStudy==PopulationStudy::Baseline) {
      // Count on the identical geometric masks without enabling an edit
      // or accidentally exposing adaptive settings in an ordinary deck.
      namespace PP=PIC::ParticlePopulation;
      populationPolicy.backend=PP::Backend::PhaseSpace;
      populationPolicy.mergeMethod=PP::MergeMethod::ChargeDiagonal;
      populationPolicy.mergeOld=16;
      populationPolicy.mergeNew=15;
      populationPolicy.mergeTries=3;
      populationPolicy.mergeRatioMax=4.;
      populationPolicy.baseParticlesPerCell=27;
    } else populationPolicy=policy.amr.adaptive;
    FS::AMRPolicies::ConfigureWindExperiment(policy.amr,FinishWindPopulation);
  } else FS::AMRPolicies::Configure(policy.amr);
  const auto partition=+[](Block* block){
    return finePopulation && mixed && Width(block)==h ? 8. : 1.;
  };
  using Domain=FullOrbitSparse::DiagnosticDomain;
  if(body) {
    FS::SphereMaterial::Configure(policy.material);
    if(!EndpointAbsorption()) {
      // AMR changes the transport cells outside the patch. The surface
      // contacts and their centre-CIC support remain on a uniform fine
      // lattice, which the production charge store verifies at setup.
      if(mixed) FS::InsulatingBodyCharge::RegisterUniformRegion(patchLower,patchUpper);
      else FS::InsulatingBodyCharge::Register();
    }
    sphereCenter={2.,2.,2.};
    sphereRadius=lunarRadiusSI/lengthSI;
  }
  const double spacing=4.*boxScale/n;
  FullOrbitSparse::Initialize("rest",{n,n,n},spacing,stepSI*speedSI/lengthSI,
      body ? Domain::PinnedFaceAndSphere : Domain::PinnedFace,
      +[](){
        if(pilotConfig) {
          // Set both magnetic history slots and both electric slots from
          // the same upstream state. The co-moving Maxwellian has zero
          // mean Lorentz force in these ambient fields.
          for(int d=0;d<3;++d) flow[d]=(1000.*pilotConfig->windKmS[d])/speedSI;
          const auto motional=Cross(flow,backgroundB);
          for(int d=0;d<3;++d) electric[d]=-motional[d];
          b0=1.;
          axis=backgroundB;
        } else {
          axis={0,1,0}; b0=guide; flow={-wind,0,0}; electric={0,0,wind*guide};
        }
        SetFields();
      },
      n0*std::pow(spacing,3)/ppc,0,partition);
  const auto& factors=PIC::Units::Factors;
  for(int s=0;s<2;++s) {
    const double mass=s==0 ? (pilotConfig ? 1./pilotConfig->massRatio : .0625) : 1.;
    PIC::MolecularData::SetMass(mass/factors.Si2NoM,species[s]);
    const auto unit=FS::Units::ParticleChargeMass(species[s]);
    Check(std::abs(unit.mGaussian/mass-1.)<2e-15 &&
          std::abs(unit.qGaussian-(s==0 ? -1. : 1.))<2e-15,"wind fixture: species normalization mismatch");
  }
  if(body) {
    Check(absorbingBody && absorbingBody->Radius==sphereRadius &&
          std::equal(sphereCenter.begin(),sphereCenter.end(),absorbingBody->OriginPosition),
          "wind sphere: registered sphere differs from the lunar fixture");
    absorbingBody->ParticleSphereInteraction=Collect;
    if(Hybrid::Hybrid()) {
      hitBuffers.resize(PIC::nTotalThreadsOpenMP);
      Hybrid::afterMove=ReplayHits;
    }
    if(!EndpointAbsorption()) FS::InsulatingBodyCharge::InitializeFresh();
    if(populationStudy!=PopulationStudy::Absent) WindController().BindSphere(sphereRadius);
    if(!PIC::ThisThread)
      std::printf("WIND_SPHERE centre=2,2,2 radius=%.17g radius_m=%.17g "
                  "geometry=%s relative_permittivity=1 field_charge_feedback=off contact_store=%s\n",
                  sphereRadius,lunarRadiusSI,EndpointAbsorption() ? "endpoint" : "trajectory",
                  EndpointAbsorption() ? "off" : "on");
  }
  if(pilotConfig) PreparePilotBoundaryBudget();
  FS::setParticle_BC=pilotConfig ? (pilotConfig->refillFaces ? PilotInflowAndRefill : PilotInflow) :
                                   (cold ? nullptr : Inflow);
  if (badRoute) {
    // Plant each fault on one rank after mesh initialization. The
    // check must reach one collective decision before either callback.
    if (PIC::ThisThread==0 && which=="bad-peer") {
      // Hide the remote receivers from rank zero. The other ranks still
      // expect their original reciprocal traffic with rank zero.
      for (auto* leaf=PIC::Mesh::mesh->BranchBottomNodeList;leaf;leaf=leaf->nextBranchBottomNode)
        if (leaf->Thread!=0) leaf->IsUsedInCalculationFlag=false;
    }
    if (PIC::ThisThread==0 && which=="bad-id") {
      // Keep the geometry and byte count and redirect one face record
      // to a valid ID for the wrong physical block.
      bool planted=false;
      for (int i=0;i<PIC::DomainBlockDecomposition::nLocalBlocks && !planted;++i) {
        auto* leaf=PIC::DomainBlockDecomposition::BlockTable[i];
        if (leaf->Thread!=0 || !leaf->block) continue;
        for (int face=0;face<6 && !planted;++face) {
          auto* neighbour=leaf->GetNeibFace(face,0,0,PIC::Mesh::mesh);
          if (neighbour && neighbour->Thread!=0 && neighbour->IsUsedInCalculationFlag) {
            neighbour->AMRnodeID=leaf->AMRnodeID;
            planted=true;
          }
        }
      }
      Check(planted,"wind fixture: no remote face for wrong-ID control");
    }
    PIC::Parallel::BoundaryProcessManager incompatible{};
    incompatible.isCorner=true;
    incompatible.pointBufferSize=(which=="bad-route" && PIC::ThisThread==0 ? 2 : 1)*sizeof(double);
    incompatible.copy_node_to_buffer=+[](Block*,int,int,int,char*) {
      Check(false,"wind fixture: incompatible payload reached pack");
    };
    incompatible.add_buffer_to_node=+[](Block*,int,int,int,char*,double) {
      Check(false,"wind fixture: incompatible payload reached scatter");
    };
    PIC::Parallel::ProcessBlockBoundaryNodes(incompatible,true);
    Check(false,"wind fixture: incompatible route was accepted");
  }
  if(nativeRelative) {
    // The relative-current implementation needs the uniform publication.
    // Its setup has its own guard. The laboratory arm also exercises
    // the native deposit guard independently of this setup.
    FS::BoundedFullOrbitFields::Enable();
#if _AMR_MESH_TYPE_ == _AMR_MESH_TYPE__UNIFORM_
    FS::ComovingCurrent::ConfigureBoundedRelative(flow.data());
#endif
  }
  // The diagnostic also admits an equal-level mesh in a non-uniform
  // build to test the legacy matrix and moment-route guard. The optional
  // bounded full-orbit publication has a uniform-build contract.
#if _AMR_MESH_TYPE_ == _AMR_MESH_TYPE__UNIFORM_
  if(nativeLab && !mixed) FS::BoundedFullOrbitFields::Enable();
#endif
  FS::LinearSolverSettings.Tol=1e-10;
  FS::LinearSolverSettings.MaxIterPerCall=250;
  FS::LinearSolverSettings.MaxRestarts=0;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  PIC::Mover::RequireECSIMFullOrbitMover();
  Check(blockCells==Index{4,4,4} && !periodicScreen,"wind fixture: wrong bounded build");
  if(Recorder::last) {
    Check(!FS::DoDivECorrection && !FS::GaussCorrection::Enabled(),
          "population observer requires relocation off");
    if(!Recorder::first) Recorder::Start(*pilotConfig,method,dt,species[0],species[1]);
    // Native prepares the following push at the previous Task 8. Activate
    // the field audit by physical clock before starting any particle tape.
    PIC::ParticlePopulation::Response::Enable(Recorder::last,Recorder::first);
    FS::AMRPolicies::observeBeforeControl=RecordPopulation;
    if(body && !Recorder::first) FS::InsulatingBodyCharge::observeTap=Recorder::Contact;
  }
  if(!constrainedNative) FS::SolverConfig::ApplyLinearSolverInput(policy.solver);
  // Wall-treatment library: the solver half exists only in the constrained native advance.
  Check(!pilotConfig || (!pilotConfig->periodicAxes && !pilotConfig->relaxFaces) || (constrainedNative && !enriched),
        "wall treatment: periodic_axes and relax_faces require ecsim_method: full_orbit "
        "method = native-constrained-amr");
  if(enriched) {
    using Current=FS::BoundedCompositeNodal::Current;
    const bool lab=policy.enriched==WindPolicy::Enriched::Laboratory;
    FS::LinearSolverSettings.MaxIterPerCall=60;
    FS::LinearSolverSettings.MaxRestarts=4;
    FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
    const char* law=lab ? "laboratory" :
        (policy.enriched==WindPolicy::Enriched::Split ? "split" : "relative");
    FS::BoundedCompositeNodal::EnableLoadedField(
        {electric,Vec{0.,guide,0.},flow,lab ? Current::Laboratory : Current::Comoving,false},
        constrainedNative,{n,law,"none",enrichedIdOffset});
  } else if(constrainedNative) {
    // Verification settings are local to this driver. The library uses
    // the existing ECSIM settings object and a physical residual.
    FS::LinearSolverSettings.MaxIterPerCall=60;
    FS::LinearSolverSettings.MaxRestarts=4;
    FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
    FS::SolverConfig::ApplyLinearSolverInput(policy.solver);
    using Source=FS::BoundedCompositeNodal::Current;
    FS::BoundedCompositeNodal::Settings nativeSettings{electric,backgroundB,flow,
        policy.relative ? Source::Comoving : Source::Laboratory,body,policy.magnetic,
        pilotConfig && pilotConfig->openFields,pilotConfig ? pilotConfig->openFaces : 63u};
    // Wall-treatment library: the solver half (periodic axes, relaxation layer).
    if(pilotConfig) {
      nativeSettings.periodicAxes=pilotConfig->periodicAxes;
      nativeSettings.relaxFaces=pilotConfig->relaxFaces;
      nativeSettings.relaxLayers=pilotConfig->relaxLayers;
      nativeSettings.relaxElectric=pilotConfig->relaxElectric;
      nativeSettings.relaxMagnetic=pilotConfig->relaxMagnetic;
    }
    FS::NativeAMR::Enable(nativeSettings,policy.shadow);
  } else if(!native) {
    // The lab source isolates the current law within the nodal advance
    // and allows comparisons with the native laboratory arm on equal
    // spacing. Both use the same injected tuples when loaded identically.
    using Source=FS::BoundedCompositeNodal::Current;
    FS::BoundedCompositeNodal::Enable({
        electric,backgroundB,flow,nodalLab ? Source::Laboratory : Source::Comoving,body,policy.magnetic,
        pilotConfig && pilotConfig->openFields,pilotConfig ? pilotConfig->openFaces : 63u});
  }
  if(!PIC::ThisThread && !pilotConfig)
    std::printf("LUNAR_SETUP mesh=%d h=%.17g dt_norm=%.17g dt_s=%.17g c_si=%.17g n0=%.17g q=1 mass_e=.0625 bx=0 by=%.17g ez=%.17g ppc=%d ranks=%d body=%s method=%s\n",
      n,h,dt,stepSI,speedSI,n0,guide,electric[2],ppc,PIC::nTotalThreads,requested.c_str(),method.c_str());
  if(!PIC::ThisThread && pilotConfig) {
    MoonPlasma::PrintParameters(*pilotConfig);
    std::printf("LUNAR_PILOT_NUMERICS method=%s dt_code=%.17g density_code=%.17g "
                "mass_e_code=%.17g ranks=%d b_code=%.17g,%.17g,%.17g e_code=%.17g,%.17g,%.17g\n",
                method.c_str(),dt,n0,1./pilotConfig->massRatio,PIC::nTotalThreads,
                backgroundB[0],backgroundB[1],backgroundB[2],electric[0],electric[1],electric[2]);
  }
  long long localCells=0,planned=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index&){
    ++localCells;
    const int sub=finePopulation ? int(Width(block)/FineWidth()) : 1;
    planned+=2LL*ppc*sub*sub*sub;
  });
  std::printf("LUNAR_PARTITION rank=%d cells=%lld planned_slots=%lld capacity=%ld\n",
              PIC::ThisThread,localCells,planned,PB::GetMaxNPart());
  Check(1.25*planned<PB::GetMaxNPart(),"wind fixture: insufficient local particle headroom");
  if(!PIC::ThisThread)
    std::printf("WIND_CONFIGURATION %s seed=%llu weight_f=%.17g\n",
                selection.c_str(),seed,FineWeight());
  MoonPlasma::Sampling::Scales sampleScales{};
  std::vector<MoonPlasma::Sampling::TrackPoint> virtualTrack;
  if(pilotConfig) {
    const auto scales=pilotConfig->scales();
    sampleScales={scales.lengthM,scales.speedMps,scales.magneticTesla,
                  scales.electricVPerM,scales.densityM3,{pilotConfig->massKg(0),pilotConfig->massKg(1)}};
    sampleSurface=body && !EndpointAbsorption();
    try {
      virtualTrack=MoonPlasma::Sampling::ReadTrack(pilotConfig->probeFile);
    } catch(const std::exception& error) {
      Check(false,error.what());
    }
  }
  const auto sample=[&](bool legacySnapshot) {
    if(pilotConfig) {
      if(cycle==0 || cycle==steps || cycle%pilotConfig->sampleEvery==0)
        ObservePilot(sampleScales,pilotConfig->samplePlanes,1000.*pilotConfig->histogramMaxKmS,virtualTrack);
    } else {
      Observe(legacySnapshot);
    }
  };
  Load();
  RecordPopulation();
  ObserveS0();
  sample(true);
  if(body) ObserveSphere();
  for(cycle=1;cycle<=steps;++cycle) {
    PIC::TimeStep();
    if(Recorder::first>0 && cycle==Recorder::first) {
      Recorder::Start(*pilotConfig,method,dt,species[0],species[1]);
      WritePopulationSnapshot();
      // The first saved state includes all earlier retained charge. Its
      // markers now have IDs, so only subsequent pushes emit contact taps.
      if(body) FS::InsulatingBodyCharge::observeTap=Recorder::Contact;
    }
    if(populationStudy!=PopulationStudy::Absent)
      Check(FS::AMRPolicies::PopulationGeneration()==static_cast<std::uint64_t>(cycle),
            "population wind: missing owner transaction before sampling");
    if(pilotConfig)
      PublishPilotBoundaryBudget(constrainedNative ? FS::NativeAMR::LastStep() :
                                                     FS::BoundedCompositeNodal::LastStep());
    if(body) ObserveSphere();
    if(!PIC::ThisThread) {
      if(native) {
        std::printf("WIND_NATIVE_SOLVE %d %.17g %d\n",cycle,
          FS::LinearSolverReport.RelativeResidual,FS::LinearSolverReport.nGmresIterations);
      } else {
        const auto& r=constrainedNative ? FS::NativeAMR::LastStep() : FS::BoundedCompositeNodal::LastStep();
        if(constrainedNative)
          std::printf("WIND_NATIVE_AMR_SOLVE %llu %.17g %d %.17g %.17g %lld %d %d %.17g %.17g %.17g\n",
                      r.step,r.relativeResidual,r.iterations,r.fieldDefect,r.sourceDefect,r.pushed,
                      r.restarts,r.actions,r.shadowMatrixError,r.shadowResidual,r.shadowFieldNorm);
        else std::printf("WIND_NODAL_SOLVE %llu %.17g %d %.17g %.17g %lld\n",
          r.step,r.relativeResidual,r.iterations,r.fieldDefect,r.sourceDefect,r.pushed);
        if(cold && (!constrainedNative || policy.relative)) {
          Check(std::abs(r.omittedCurrent[0]+wind*r.representedCharge)<=2e-13L,
                "wind fixture: signed relative-current witness");
          Check(r.maxElectricPerturbation<1e-14 && r.maxMagneticPerturbation<1e-14,
                "wind fixture: cold manufactured equilibrium moved");
        }
      }
    }
    ObserveS0();
    sample(cycle==steps || (boundaryComparison && cycle%10==0) ||
           Hybrid::settings.diagnostics==Hybrid::Diagnostics::Witness);
  }
  if(Hybrid::settings.diagnostics!=Hybrid::Diagnostics::Summary)
    for(std::size_t i=0;i<Hybrid::totals.size();++i)
      std::printf("BOUNDED_OPENMP_PHASE rank=%d phase=%s calls=%llu seconds=%.9f\n",
                  PIC::ThisThread,Hybrid::phaseNames[i],Hybrid::totals[i].calls,Hybrid::totals[i].seconds);
  if (s0Mode!=S0Mode::Absent) {
    s0Tuples.close();
    Check(bool(s0Tuples),"S0a: tuple witness write failed");
  }
  MPI_Finalize();
  return 0;
}
}
