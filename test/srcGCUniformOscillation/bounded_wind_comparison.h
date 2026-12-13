#pragma once

// Numerical wind fixture. FullOrbitSparse supplies the ordinary AMPS
// mesh, units, field initialization and mover. This fixture owns only
// the sample distribution, open reservoir and field/census receipts.
#include "ecsim/amr_policy_input.h"
#include "ecsim/linear_solver_input.h"
#include <random>
#include "ecsim/bounded_composite_nodal.h"
#include "ecsim/bounded_openmp.h"
#include "ecsim/bounded_full_orbit_fields.h"
#include "ecsim/comoving_current.h"
#include "ecsim/insulating_body_charge.h"
#include "ecsim/sphere_material_input.h"
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace BoundedWindComparison {
using namespace ApplicationScreen;
namespace Sphere=FS::SphereParticleBoundary;
namespace Hybrid=FS::BoundedOpenMP;

// Gaussian solver units. Scale length by 3,396 km and speed by 3,000 km/s.
// q_i/m_i = 1, B_y = 1.5 nT, E_z = -u_x B_y/c in code units. The numeric
// unit factors and thermal standard deviations are read back from the stock
// input receipt. Code density is n_s times the proton mass density factor,
// with the code moment convention m_i=1. The mass ratio is 16.
constexpr double lengthSI=3396000., speedSI=3000000.;
constexpr double wind=.1;
double stepSI=.1;
constexpr double n0=35.3987853357466;
constexpr double guide=1.5e-9*108432391.293784;
constexpr std::array<double,2> sigma{.0296727031,.007418175775};
constexpr int ppc=8;
int cycle=0;
bool cold=false;
bool mixed=false;
bool finePopulation=false;
bool body=false;
// Lunar volumetric mean radius and the benchmark's fixed length unit.
constexpr double lunarRadiusSI=1737400.;
constexpr Vec patchLower{1.,1.,1.},patchUpper{3.,3.,3.};
unsigned long long seed=8054;
int baseCells=32;
int signedCharge=0;
long long inserted[2]{},rimExits[2]{};
std::array<long double,2> collectedCharge{};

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
  }
}
using Counts=std::array<unsigned long long,3>;
Counts placed{}, received{}, delivered{};

double FineWidth() {return 2./baseCells;}
double FineWeight() {return n0*std::pow(FineWidth(),3)/ppc;}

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
  const int result=CollectAtSphere(sp,slot,x,v,duration,block,surface);
  Check(result==_PARTICLE_DELETED_ON_THE_FACE_,"wind sphere: absorption policy did not absorb");
  collectedCharge[sp==species[1]]+=static_cast<long double>(q)*w;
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
  // AMPS uses [0,4]^3. Refine the blocks whose cell volumes tile
  // the physical cube [1,3]^3 before allocating fields and particles.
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

void Put(int s,Vec x,Vec v,double weight,bool inlet=false) {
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
  CountTuple(inlet ? delivered : placed,s,actualX,actualV,weight);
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
        const auto cell=uint64_t(fine[0])+fineN*(fine[1]+fineN*fine[2]);
        for(int o=0;o<8;++o) {
          std::mt19937_64 position(Key(1,cell,o));
          Vec x{};
          for(int d=0;d<3;++d) x[d]=hf*(fine[d]+.5*((o>>d&1)+Uniform(position)));
          if(ExcludeLaunch(x,centre)) continue;
          for(int s=0;s<2;++s) {
            Vec v{-wind,0.,0.};
            if(!cold) {
              std::mt19937_64 velocity(Key(2,cell,o,s));
              std::normal_distribution<double> normal;
              for(int d=0;d<3;++d) v[d]+=sigma[s]*normal(velocity);
            }
            const bool witness=s==1 && fine==Index{fineN/2,fineN/2,fineN/2};
            Put(s,x,v,FineWeight()*(1.+(witness ? signedCharge/32. : 0.)));
          }
        }
      }
      return;
    }
    // Keep the original seeds on all base leaves. Fine cells use a
    // disjoint stream keyed by their physical coordinate, even when
    // the stock patch changes MPI ownership.
    const std::uint64_t fineKey=std::uint64_t(2*lower[0]/h)
      +2*cells[0]*(std::uint64_t(2*lower[1]/h)+2*cells[1]*std::uint64_t(2*lower[2]/h));
    std::mt19937_64 rng(seed+(size==h ? CellID(c) : CellCount()+fineKey));
    std::normal_distribution<double> normal;
    // Stratify one site per cell octant. Co-locate species to cancel the
    // initial charge. A paired initial seed across body/no-body runs keeps
    // every unmasked cell's particle draw identical.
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
        if(!ExcludeLaunch(x,centre))
          Put(s,x,v,n0*size*size*size/ppc*((witness && signedCharge) ? 1.+signedCharge/32. : 1.));
      }
    }
  });
  PrintCounts("launch",GlobalCounts(placed));
}

double Pdf(double z) {return std::exp(-z*z/2)/std::sqrt(2*pi);}
double Cdf(double z) {return .5*std::erfc(-z/std::sqrt(2.));}

// A short fixture routes injected records on the PIC communicator. Reuse the
// ordinary particle buffer insert at the destination after tagged exchange.
// A launch has far fewer source records than live particles, and no field or
// whole particle state is communicated by this adapter.
struct Entry { Vec x,v; double weight; int species,owner; };
std::vector<Entry> pending;
void Deliver() {
  static_assert(std::is_trivially_copyable_v<Entry>);
  const int n=static_cast<int>(pending.size()*sizeof(Entry));
  std::vector<int> sizes(PIC::nTotalThreads), offsets(PIC::nTotalThreads);
  MPI_Allgather(&n,1,MPI_INT,sizes.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  int end=0;
  for(int r=0;r<PIC::nTotalThreads;++r){offsets[r]=end;end+=sizes[r];}
  std::vector<Entry> entries(end/sizeof(Entry));
  MPI_Allgatherv(pending.data(),n,MPI_BYTE,entries.data(),sizes.data(),offsets.data(),MPI_BYTE,MPI_GLOBAL_COMMUNICATOR);
  received={};
  delivered={};
  for(const auto& e:pending) CountTuple(received,e.species,e.x,e.v,e.weight);
  const auto expected=GlobalCounts(received);
  const auto count=std::count_if(entries.begin(),entries.end(),
      [](const auto& e){return e.owner==PIC::ThisThread;});
  Check(count<=PB::GetMaxNPart()-PB::GetAllPartNum(),"wind fixture: inlet capacity exceeded");
  for(const auto& e:entries) if(e.owner==PIC::ThisThread) Put(e.species,e.x,e.v,e.weight,true);
  Check(GlobalCounts(delivered)==expected,"wind fixture: lost or duplicate inlet tuple");
  PrintCounts("inlet",expected);
  pending.clear();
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
  ForOwnedCells([&](Block*,int,int,int,const Index& c) {
    if(c[0]!=cells[0]-1)return;
    const bool fine=finePopulation;
    const double side=fine ? FineWidth() : h;
    const int subdivisions=int(h/side);
    const int tiles=int(4./side);
    const double weight=n0*side*side*side/ppc;
    for(int j=0;j<subdivisions;++j) for(int k=0;k<subdivisions;++k) for(int s=0;s<2;++s) {
      const int tileY=subdivisions*c[1]+j,tileZ=subdivisions*c[2]+k;
      const uint64_t physicalTile=uint64_t(tileY)+tiles*tileZ;
      const uint64_t original=0x83f653a9UL+(seed-8054)+2*(CellID(c)+CellCount()*static_cast<std::uint64_t>(cycle))+s;
      std::mt19937_64 rng(fine ? Key(4,physicalTile,cycle,s) : original);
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
        Vec x{4.+age*v[0],side*(tileY+Uniform(rng))+age*v[1],side*(tileZ+Uniform(rng))+age*v[2]};
        if(x[1]<0 || x[1]>=cells[1]*h || x[2]<0 || x[2]>=cells[2]*h) {++rimExits[s];continue;}
        auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
        // Only the source-face owner samples arrivals. Route tangential
        // cross-block arrivals to the final owner before the next deposit.
        Check(node,"wind fixture: failed finding arrival destination");
        pending.push_back({x,v,weight,s,node->Thread});
        ++inserted[s];++total;
      }
    }
  });
  Deliver();
  return total;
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
    Vec e{};
    for(int a=0;a<8;++a) {
      const auto* corner=Corner(b,i+(a&1),j+(a>>1&1),k+(a>>2&1))+FS::CurrentEOffset/sizeof(double);
      for(int d=0;d<3;++d) e[d]+=corner[d]/8;
    }
    for(double x:cellCentre) cellsFile << x-2. << ' ';
    for(const auto& row:moments) for(double value:row) cellsFile << value << ' ';
    for(int d=0;d<3;++d)cellsFile << centre[FS::CurrentBOffset/sizeof(double)+d] << ' ';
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
}

namespace BoundedWindComparison {

// Read the wind policy through the normal runtime parser on rank zero.
// The driver owns the prescribed fields and inlet. This file selects the
// numerical method/current, its iteration budget, marker weight policy
// and absorbing geometry. Both methods use the shared sphere parser.
struct WindPolicy {
  bool relative=false,shadow=false;
  bool constrainedNative=true,materialSpecified=false;
  FS::AMRPolicies::Settings amr;
  FS::SolverConfig::LinearSolverInput solver;
  FS::SphereMaterial::Settings material;
  Hybrid::Settings execution;
  bool sortedParticles=false;
};

AMPS::Input::Status ParseExecution(const AMPS::Input::Block& block,Hybrid::Settings& settings,bool& sortedParticles) {
  namespace In=AMPS::Input;
  const auto* mode=block.Find("mode");
  const auto* field=block.Find("operator");
  const auto* deposit=block.Find("deposit");
  const auto* mover=block.Find("mover");
  const auto* diagnostics=block.Find("diagnostics");
  const auto* chunks=block.Find("krylov_vectors");
  const auto* shape=block.Find("shape");
  const auto* curl=block.Find("curl");
  const auto* order=block.Find("particle_order");
  if(!mode || !field || !deposit || !mover || !diagnostics || !block.blocks.empty() ||
     block.assignments.size()!=std::size_t(5+bool(chunks)+bool(shape)+bool(curl)+bool(order)) ||
     (mode->value!="reference" && mode->value!="hybrid") ||
     (field->value!="serial" && field->value!="threaded") ||
     (deposit->value!="serial" && deposit->value!="cells") ||
     (mover->value!="blocks" && mover->value!="cells") ||
     (diagnostics->value!="summary" && diagnostics->value!="trace" && diagnostics->value!="witness") ||
     (chunks && chunks->value!="serial" && chunks->value!="fixed_chunks") ||
     (shape && shape->value!="ordered-map" && shape->value!="compact") ||
     (curl && curl->value!="ordered-map" && curl->value!="packed") ||
     (order && order->value!="exchange" && order->value!="sorted"))
    return In::ErrorAt(block.begin,"unsupported bounded_openmp: ecsim settings");
  settings={mode->value=="hybrid" ? Hybrid::Mode::Hybrid : Hybrid::Mode::Reference,
      field->value=="threaded",deposit->value=="cells",mover->value=="cells",
      diagnostics->value=="summary" ? Hybrid::Diagnostics::Summary :
      diagnostics->value=="trace" ? Hybrid::Diagnostics::Trace : Hybrid::Diagnostics::Witness,
      chunks && chunks->value=="fixed_chunks",
      shape && shape->value=="compact",curl && curl->value=="packed"};
  sortedParticles=order && order->value=="sorted";
  return {};
}

void SelectExecution(const Hybrid::Settings& selection) {
  if(selection.mode==Hybrid::Mode::Absent) return;
  int provided=0,mainThread=0;
  MPI_Query_thread(&provided);
  MPI_Is_thread_main(&mainThread);
  const int threads=PIC::nTotalThreadsOpenMP;
  int minimum=threads,maximum=threads;
  MPI_Allreduce(MPI_IN_PLACE,&minimum,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  bool valid=minimum==maximum && mainThread && !selection.threadedOperator &&
      !selection.cellDeposit && !selection.fixedChunks;
  if(selection.mode==Hybrid::Mode::Reference)
    valid=valid && threads==1 && !selection.cellMover;
  else {
    valid=valid && provided>=MPI_THREAD_FUNNELED &&
      _COMPILATION_MODE_==_COMPILATION_MODE__HYBRID_ &&
      _PIC__OPENMP_THREAD_SPLIT_MODE_==_PIC__OPENMP_THREAD_SPLIT_MODE__BLOCKS_ &&
      _PIC_TEMP_PARTICLE_LIST_MODE_==_PIC_TEMP_PARTICLE_LIST_MODE__UNIQUE_ &&
      _PIC_DYNAMIC_LOAD_BALANCING_MODE_!=_PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_ &&
      _PIC_PARTICLE_TRACKER_MODE_==_PIC_MODE_OFF_;
#if defined(_OPENMP)
    valid=valid && !omp_get_dynamic() && omp_get_max_active_levels()==1;
#endif
  }
  int bad=!valid;
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(!bad,"ECSIM_BOUNDED_OPENMP_UNQUALIFIED_CONFIGURATION");
  Hybrid::settings=selection;
  char library[MPI_MAX_LIBRARY_VERSION_STRING]{};
  int length=0;
  MPI_Get_library_version(library,&length);
  std::printf("BOUNDED_OPENMP rank=%d world=%d workers=%d mode=%s mover=%s "
              "operator=serial deposit=serial krylov_vectors=serial shape=%s curl=%s mpi=%.*s\n",
              PIC::ThisThread,PIC::nTotalThreads,threads,Hybrid::Hybrid() ? "hybrid" : "reference",
              selection.cellMover ? "cells" : "blocks",selection.compactShape ? "compact" : "ordered-map",
              selection.packedCurl ? "packed" : "ordered-map",length,library);
}

WindPolicy ReadWindPolicy(const char* path) {
  namespace In=AMPS::Input;
  int wire[17]{};
  WindPolicy config;
  config.amr.weight=FS::AMRPolicies::Weight::Conservative;
  if(!PIC::ThisThread) {
    In::Document document;
    auto status=In::ParseFile(path,&document);
    bool method=false,source=false,amr=false,solver=false;
    if(status.ok() && !document.root.assignments.empty())
      status=In::Status::Error("bounded wind: unexpected root assignment");
    if(status.ok()) for(const auto& block:document.root.blocks) {
      if(block.Label()=="ecsim_method: full_orbit" && !method) {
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
      } else if(block.Label()=="linear_solver: ecsim" && !solver) {
        solver=true;
        status=FS::SolverConfig::ParseLinearSolverBlock(block,config.solver);
      } else if(block.Label()=="material: sphere" && !config.materialSpecified) {
        config.materialSpecified=true;
        status=FS::SphereMaterial::ParseBlock(block,config.material);
        if(status.ok() && (config.material.particleBoundary!=Sphere::Policy::Absorb ||
                          config.material.relativePermittivity!=1.))
          status=In::ErrorAt(block.begin,"bounded wind sphere requires absorb with relative_permittivity = 1");
      } else if(block.Label()=="bounded_openmp: ecsim" && config.execution.mode==Hybrid::Mode::Absent)
        status=ParseExecution(block,config.execution,config.sortedParticles);
      else status=In::ErrorAt(block.begin,"unknown or duplicate bounded wind block");
      if(!status.ok()) break;
    }
    if(status.ok() && (!method || (config.constrainedNative ? !source : source || solver) ||
       config.amr.weight!=FS::AMRPolicies::Weight::Conservative ||
       config.amr.population!=FS::AMRPolicies::Population::None))
      status=In::Status::Error("bounded wind: invalid method or controls, require conservative unsplit markers");
    if(!status.ok()) std::fprintf(stderr,"%s\n",status.message.c_str());
    wire[0]=status.ok();
    wire[1]=config.relative;
    wire[2]=config.shadow;
    wire[3]=config.solver.maxIterPerCall;
    wire[4]=config.solver.maxRestarts;
    wire[5]=config.constrainedNative;
    wire[6]=config.materialSpecified;
    wire[7]=static_cast<int>(config.material.particleGeometry);
    wire[8]=static_cast<int>(config.execution.mode);
    wire[9]=config.execution.threadedOperator;
    wire[10]=config.execution.cellDeposit;
    wire[11]=config.execution.cellMover;
    wire[12]=static_cast<int>(config.execution.diagnostics);
    wire[13]=config.execution.fixedChunks;
    wire[14]=config.execution.compactShape;
    wire[15]=config.execution.packedCurl;
    wire[16]=config.sortedParticles;
  }
  MPI_Bcast(wire,17,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Check(wire[0],wire[5] ? "ECSIM_NATIVE_AMR_INVALID_INPUT" : "ECSIM_BOUNDED_WIND_INVALID_INPUT");
  FS::AMRPolicies::BroadcastSettings(config.amr);
  config.relative=wire[1];
  config.shadow=wire[2];
  config.solver={wire[3],wire[4]};
  config.constrainedNative=wire[5];
  config.materialSpecified=wire[6];
  // Only the geometry can vary after the material validator fixes the
  // absorption policy and permittivity. Send that choice to every rank.
  config.material.particleGeometry=static_cast<Sphere::GeometryModel>(wire[7]);
  config.execution={static_cast<Hybrid::Mode>(wire[8]),bool(wire[9]),bool(wire[10]),bool(wire[11]),
                    static_cast<Hybrid::Diagnostics>(wire[12]),bool(wire[13]),bool(wire[14]),bool(wire[15])};
  config.sortedParticles=wire[16];
  return config;
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  const bool readDeck=argc==9 && std::string(argv[1])=="-i";
  Check(argc==8 || readDeck,"usage: --bounded-wind -i FILE|native|native-lab|composite-nodal|composite-nodal-lab "
        "[mixed-]wind|body|cold|charge-plus|charge-minus|bad-route|bad-peer|bad-id "
        "cells steps timestep_s original|fine seed");
  const int shift=readDeck ? 1 : 0;
  WindPolicy policy;
  policy.amr.weight=FS::AMRPolicies::Weight::Conservative;
  if(readDeck) policy=ReadWindPolicy(argv[2]);
  SelectExecution(policy.execution);
  // A verification pair can use the same production exchange sorter in
  // both arms to remove message-completion order from the next deposit.
  // Regular timing uses ordinary exchange and excludes this sorting cost.
  if(policy.sortedParticles) PIC::Parallel::DeterministicParticleExchangeOrder=true;
  if(!PIC::ThisThread && policy.execution.mode!=Hybrid::Mode::Absent)
    std::printf("ECSIM_BOUNDED_PARTICLE_ORDER sorted=%d\n",
      int(PIC::Parallel::DeterministicParticleExchangeOrder));
  const bool constrainedNative=readDeck && policy.constrainedNative;
  stepSI=std::stod(argv[5+shift]);
  const std::string selection(argv[6+shift]);
  Check(selection=="original" || selection=="fine","wind fixture: unknown particle population");
  finePopulation=selection=="fine";
  seed=std::stoull(argv[7+shift]);
  Check(stepSI==.1 || stepSI==.05,"wind fixture: illegal step");
  const std::string method=readDeck ?
    (constrainedNative ? "native-constrained-amr" : "composite-nodal") : argv[1];
  const std::string requested=argv[2+shift];
  mixed=requested.rfind("mixed-",0)==0;
  const std::string which=mixed ? requested.substr(6) : requested;
  body=which=="body";
  Check(!policy.materialSpecified || body,"wind fixture: material: sphere requires the body scenario");
  const int n=std::stoi(argv[3+shift]), steps=std::stoi(argv[4+shift]);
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
  Check((which=="wind" || body || ((cold || badRoute) && steps==1)) && (n==16 || n==32 || n==64) &&
        steps>0 && steps*stepSI<=120. && (!mixed || n==16 || n==32),
        "wind fixture: invalid run arguments");
  if(mixed) {
    Check(_AMR_MESH_TYPE_==_AMR_MESH_TYPE__NON_UNIFORM_,
          "wind fixture: fixed AMR needs the non-uniform mesh build");
    BeforeScreenOwnership=RefineCentralPatch;
  }
  // With constant physical weight the injection and initialized density
  // agree even when a coarse leaf receives eight times more samples.
  baseCells=(finePopulation && !mixed) ? n/2 : n;
  FS::AMRPolicies::Configure(policy.amr);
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
  FullOrbitSparse::Initialize("rest",{n,n,n},4./n,stepSI*speedSI/lengthSI,
      body ? Domain::PinnedFaceAndSphere : Domain::PinnedFace,
      +[](){axis={0,1,0};b0=guide;flow={-wind,0,0};electric={0,0,wind*guide};SetFields();},
      n0*std::pow(4./n,3)/ppc,0,partition);
  const auto& factors=PIC::Units::Factors;
  for(int s=0;s<2;++s) {
    PIC::MolecularData::SetMass((s==0 ? .0625 : 1.)/factors.Si2NoM,species[s]);
    const auto unit=FS::Units::ParticleChargeMass(species[s]);
    Check(std::abs(unit.mGaussian-(s==0 ? .0625 : 1.))<2e-15 &&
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
    if(!PIC::ThisThread)
      std::printf("WIND_SPHERE centre=2,2,2 radius=%.17g radius_m=%.17g "
                  "geometry=%s relative_permittivity=1 field_charge_feedback=off contact_store=%s\n",
                  sphereRadius,lunarRadiusSI,EndpointAbsorption() ? "endpoint" : "trajectory",
                  EndpointAbsorption() ? "off" : "on");
  }
  FS::setParticle_BC=cold ? nullptr : Inflow;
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
  if(constrainedNative) {
    // Verification settings are local to this driver. The library uses
    // the existing ECSIM settings object and a physical residual.
    FS::LinearSolverSettings.MaxIterPerCall=60;
    FS::LinearSolverSettings.MaxRestarts=4;
    FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
    FS::SolverConfig::ApplyLinearSolverInput(policy.solver);
    using Source=FS::BoundedCompositeNodal::Current;
    FS::NativeAMR::Enable({electric,Vec{0.,guide,0.},flow,
        policy.relative ? Source::Comoving : Source::Laboratory,body},policy.shadow);
  } else if(!native) {
    // The lab source isolates the current law within the nodal advance
    // and allows comparisons with the native laboratory arm on equal
    // spacing. Both use the same injected tuples when loaded identically.
    using Source=FS::BoundedCompositeNodal::Current;
    FS::BoundedCompositeNodal::Enable({
        electric,Vec{0.,guide,0.},flow,nodalLab ? Source::Laboratory : Source::Comoving,body});
  }
  if(!PIC::ThisThread)
    std::printf("LUNAR_SETUP mesh=%d h=%.17g dt_norm=%.17g dt_s=%.17g c_si=%.17g n0=%.17g q=1 mass_e=.0625 bx=0 by=%.17g ez=%.17g ppc=%d ranks=%d body=%s method=%s\n",
      n,h,dt,stepSI,speedSI,n0,guide,electric[2],ppc,PIC::nTotalThreads,requested.c_str(),method.c_str());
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
  Load();
  Observe(true);
  if(body) ObserveSphere();
  for(cycle=1;cycle<=steps;++cycle) {
    PIC::TimeStep();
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
    Observe(cycle==steps || Hybrid::settings.diagnostics==Hybrid::Diagnostics::Witness);
  }
  if(Hybrid::settings.diagnostics!=Hybrid::Diagnostics::Summary)
    for(std::size_t i=0;i<Hybrid::totals.size();++i)
      std::printf("BOUNDED_OPENMP_PHASE rank=%d phase=%s calls=%llu seconds=%.9f\n",
                  PIC::ThisThread,Hybrid::phaseNames[i],Hybrid::totals[i].calls,Hybrid::totals[i].seconds);
  MPI_Finalize();
  return 0;
}
}
