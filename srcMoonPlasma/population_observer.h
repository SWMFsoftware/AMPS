#pragma once

// Development recorder for the full-orbit lunar driver. This header is
// compiled with the same generated AMPS model definitions as main.cpp.
// Do not duplicate the mover, current evaluation or surface interaction.
// Each hook consumes the state the production operation just used.
#include "lunar_wind_parameters.h"
#include "particle_population/population_geometry.h"
#include "particle_population/population_migration.h"
#include <cstring>
#include <fstream>
#include <iomanip>
#include <unordered_set>

namespace MoonPlasma::PopulationObserver {
namespace Population=PIC::ParticlePopulation;
namespace Buffer=PIC::ParticleBuffer;
using Id=std::uint64_t;
inline std::vector<Id> bySlot;
inline std::vector<std::vector<Id>> outbound;
inline std::vector<std::vector<long>> receiving;
inline int first=0,last=0,previous=-1;
inline Id issued=0,events=0,currentHit=0;
inline std::unordered_set<Id> arrivals;
inline std::ofstream transport,contacts,summary;
inline std::string rankTag;

inline void Require(bool ok,const char* reason) {
  // The observer is part of the evidence. A partial write must not be
  // mistaken for an uneventful rank with zero samples.
  if(!ok) exit(__LINE__,__FILE__,reason);
}

// Before a rebased tape's initial snapshot there are no active IDs.
// The solver can already capture its next native preparation, but the
// transport hooks start only after the owner list has been labelled.
inline bool Recording(int k) {return last>0 && k>=first && k<=last && (first==0 || previous>=0);}

inline void Reserve(int begin,int end) {
  if(!end) return;
  // Never put the ID into the particle record. GetParticleSignature hashes
  // every non-link byte when sorting after exchange. Even a passive label
  // would then change summation order, affecting subsequent fields.
  Require(!last && begin>=0 && end>begin,"invalid population observer registration");
  first=begin;
  last=end;
}

inline Id NewId() {
  // Use disjoint arithmetic progressions. Identity is stable through
  // transport within one run. Changing the decomposition changes the keys.
  const Id stride=PIC::nTotalThreads, base=1+PIC::ThisThread;
  Require(issued<=(std::numeric_limits<Id>::max()-base)/stride,
          "population marker identity overflow");
  return base+stride*issued++;
}

inline Id Identity(long slot) {
  const Id id=bySlot.at(slot);
  Require(id!=0,"population observer missing particle identity");
  return id;
}

inline Id Insert(long slot,bool injected) {
  const Id id=NewId();
  Require(!bySlot.at(slot),"unretired slot during injection");
  bySlot[slot]=id;
  if(injected) Require(arrivals.insert(id).second,"duplicate inlet identity");
  return id;
}

inline Id Retire(long slot) {
  const Id id=Identity(slot);
  bySlot[slot]=0;
  return id;
}

inline void Migration(int peer,long slot,bool sending) {
  if(sending) outbound.at(peer).push_back(Retire(slot));
  else receiving.at(peer).push_back(slot);
}

inline void Settle() {
  // Match MPI ordinals while they still identify the newly allocated slot.
  // Particle packing and receive allocation may use different scheduling
  // across peers, but each sender/receiver pair preserves message order.
  // No global inventory or field vector is replicated. Empty participants
  // still exchange the small count vector and take the same collectives.
  const int n=PIC::nTotalThreads;
  std::vector<int> send(n),recv(n),first(n),target(n);
  std::vector<Id> ids;
  const auto cap=std::size_t(std::numeric_limits<int>::max());
  for(int r=0;r<n;++r) {
    Require(outbound[r].size()<=cap-ids.size(),"population migration send overflow");
    first[r]=int(ids.size());
    send[r]=int(outbound[r].size());
    ids.insert(ids.end(),outbound[r].begin(),outbound[r].end());
    outbound[r].clear();
  }
  MPI_Alltoall(send.data(),1,MPI_INT,recv.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  int total=0;
  for(int r=0;r<n;++r) {
    Require(recv[r]>=0 && std::size_t(recv[r])==receiving[r].size() &&
            receiving[r].size()<=cap-total,"population migration count mismatch");
    target[r]=total;
    total+=recv[r];
  }
  std::vector<Id> received(total);
  MPI_Alltoallv(ids.data(),send.data(),first.data(),MPI_UINT64_T,received.data(),
                recv.data(),target.data(),MPI_UINT64_T,MPI_GLOBAL_COMMUNICATOR);
  for(int r=0;r<n;++r) {
    for(long slot:receiving[r]) {
      Require(!bySlot.at(slot),"overlapping population slot generations");
      bySlot[slot]=received[target[r]++];
    }
    receiving[r].clear();
  }
}

inline void Start(const Parameters& p,const std::string& solver,double dt,int electron,int ion) {
  Require(!Population::observeMigration,"duplicate population exchange observer");
  bySlot.resize(Buffer::GetMaxNPart());
  outbound.resize(PIC::nTotalThreads);
  receiving.resize(PIC::nTotalThreads);
  Population::observeMigration=Migration;
  const auto units=p.scales();
  rankTag="-r"+std::to_string(PIC::ThisThread);
  std::ofstream cfg("population_config_v1"+rankTag+".tsv");
  // NORM x in [0,4]^3, Moon at (2,2,2). dt is the solver clock, not
  // seconds. w*n_unit*L_unit^3 gives a number of physical particles.
  cfg<<"rank\tranks\tsteps\tdt\tmarker_weight_unit\tbase_cells\tseed\tmethod\tbody"
       "\tradius\tpatch_half\tlength_m\tspeed_m_s\tstep_s\timf_x\timf_y\timf_z"
       "\tcharge_C\tmass_e_kg\tmass_i_kg\tB_T\trun_steps\tmarker_bytes\tspecies_e\tspecies_i\n"
     <<std::setprecision(17)<<PIC::ThisThread<<'\t'<<PIC::nTotalThreads<<'\t'<<last-first
     <<'\t'<<dt<<'\t'<<units.representedWeight()<<'\t'<<p.baseCells<<'\t'<<p.seed
     <<'\t'<<solver<<'\t'<<p.body<<'\t'<<p.radiusKm*1000./units.lengthM
     <<'\t'<<2.*p.refinedWidthKm/p.boxWidthKm<<'\t'<<units.lengthM<<'\t'<<units.speedMps
     <<'\t'<<p.stepS;
  for(double b:p.imfNt) cfg<<'\t'<<b*1.e-9/units.magneticTesla;
  cfg<<'\t'<<ElectronCharge<<'\t'<<p.massKg(0)<<'\t'<<p.massKg(1)<<'\t'<<units.magneticTesla
     <<'\t'<<p.steps<<"\t80\t"<<electron<<'\t'<<ion<<'\n';
  cfg.close();
  if(first>0) {
    std::ofstream window("population_window_v1"+rankTag+".tsv");
    window<<"rank\tphysical_start_state\tphysical_final_push\n"
          <<PIC::ThisThread<<'\t'<<first<<'\t'<<last<<'\n';
    window.close();
    Require(bool(window),"cannot record physical population window");
  }
  transport.open("population_transport_v1"+rankTag+".tsv");
  transport<<"step\tevent\tkind\tspecies\tx\ty\tz\tvx\tvy\tvz\tweight\tid\tface\tfraction\tfrom_rank\tto_rank\n"
           <<std::setprecision(17);
  contacts.open("population_contact_v1"+rankTag+".tsv");
  contacts<<"step\tid\tx\ty\tz\tsigned_weight\n"<<std::setprecision(17);
  summary.open("population_balance_v1"+rankTag+".tsv");
  summary<<"step\tspecies\tcount\tarrivals\tweight\tarrival_weight\tcells\tmesh_revision\n"
         <<std::setprecision(std::numeric_limits<long double>::max_digits10);
  Require(cfg && transport && contacts && summary,"cannot create population evidence");
}

// A trajectory touches a wall or sphere at a fractional time during the
// final-velocity drift. Use the most resolved component to recover time
// from the solver's actual contact. The implicit midpoint current has its
// own time level and must not be substituted into this calculation.
inline double ContactFraction(const double* start,const double* x,const double* v,double dt) {
  int axis=0;
  for(int d=1;d<3;++d) if(std::abs(v[d])>std::abs(v[axis])) axis=d;
  const double travel=v[axis]*dt;
  if(!travel) return 0.;
  const double theta=(x[axis]-start[axis])/travel;
  Require(std::isfinite(theta) && theta>=-1.e-9 && theta<=1.+1.e-9,
          "invalid marker contact clock");
  return std::clamp(theta,0.,1.);
}

inline void Event(int push,const char* kind,int s,const double* x,const double* v,
                  double w,Id id,int face,double fraction,int from,int to) {
  const int step=push-first;
  Require(step==previous+1 && s>=0 && s<2 && id && w>0. && std::isfinite(w) &&
          fraction>=0. && fraction<=1.,"invalid population event");
  transport<<step<<'\t'<<++events<<'\t'<<kind<<'\t'<<s;
  for(int d=0;d<3;++d) transport<<'\t'<<x[d];
  for(int d=0;d<3;++d) transport<<'\t'<<v[d];
  transport<<'\t'<<w<<'\t'<<id<<'\t'<<face<<'\t'<<fraction<<'\t'<<from<<'\t'<<to<<'\n';
}

inline int InletFace(const Vector& x,const Vector& velocity) {
  // The inlet generator chooses an exact coordinate on one wall.
  for(int d=0;d<3;++d) {
    if(x[d]==0 && velocity[d]>0) return 2*d;
    if(x[d]==4 && velocity[d]<0) return 2*d+1;
  }
  Require(false,"population observer missing incoming face");
  return -1;
}

inline void Exit(int step,int s,int face,const double* x,const double* end,const double* v,
                 double w,Id id,double startFraction=0.) {
  // Use the face selected by the production tie rule. Recording the
  // outside endpoint instead would assign the wrong master-node weights.
  Require(face>=0 && face<6,"missing domain exit face");
  const int a=face/2;
  const double wall=face%2 ? 4. : 0.;
  const double f=(wall-x[a])/(end[a]-x[a]);
  Require(f>=0 && f<=1,"invalid exit fraction");
  Vector point{};
  for(int d=0;d<3;++d) point[d]=x[d]+f*(end[d]-x[d]);
  point[a]=wall;
  Event(step,"out",s,point.data(),v,w,id,face,startFraction+f*(1-startFraction),PIC::ThisThread,-1);
}

// This callback sees the actual positive CIC taps of the insulator. It
// runs synchronously inside collection, while the incident ID is valid.
// No interpolation is repeated and no field or charge buffer is edited.
inline void Contact(const Vector& x,double q) {
  Require(currentHit!=0,"contact without incident marker");
  contacts<<previous+1<<'\t'<<currentHit;
  for(double component:x) contacts<<'\t'<<component;
  contacts<<'\t'<<q<<'\n';
}

struct Record {
  double x[3],v[3],weight;
  Id slot,cell;
  std::uint32_t species,arrival;
};
static_assert(sizeof(Record)==80 && offsetof(Record,slot)==56 && offsetof(Record,species)==72,
              "unexpected binary marker ABI");

class Snapshot {
  std::ofstream markers,ids,cells;
  Id serial=0;
  std::array<Id,2> counts{},incoming{};
  std::array<long double,2> weights{},born{};
  int step;
public:
  explicit Snapshot(int k):step(k-first) {
    std::uint16_t endian=1;
    Require(*reinterpret_cast<unsigned char*>(&endian)==1 && std::numeric_limits<double>::is_iec559,
            "population v1 requires little-endian IEEE binary64");
    Require(k>=first && k<=last && step==previous+1,"missing or duplicate population generation");
    if(step) Settle();
    const std::string tag=rankTag+"-s"+std::to_string(step);
    markers.open("population_particles_v1"+tag+".bin",std::ios::binary);
    ids.open("population_ids_v1"+tag+".bin",std::ios::binary);
    cells.open("population_cells_v1"+tag+".tsv");
    cells<<"cell\tx0\ty0\tz0\th\tbx\tby\tbz\tdownstream\tlateral\tbase_e\tbase_i\tprotected"
           "\tbody_overlap\timposed_veto\tlocal_veto\tretained_density\n"<<std::setprecision(17);
    Require(markers && ids && cells,"cannot open population snapshot");
  }

  void Leaf(Vector lower,double width,const double* field,const Vector& imposed,
            double baseE,double baseI,double radius,double patchHalf,double coarse,double retained) {
    Vector low{},high{},center{};
    for(int d=0;d<3;++d) {
      low[d]=lower[d]-2.;
      high[d]=low[d]+width;
      center[d]=low[d]+.5*width;
    }
    const bool coarseMask=patchHalf>0 && width==coarse;
    const auto region=coarseMask ? Population::CoarseRegions(low,high,patchHalf,coarse)
                                 : Population::RegionMask{};
    const Vector widths{width,width,width},local{field[0],field[1],field[2]};
    // An infinite line can intersect the buffered patch even if it only
    // grazes a corner. The electron diagnostic vetoes the union of both
    // directions, and treats invalid fields as unresolved. It never edits.
    const double buffer=patchHalf+2.*coarse;
    const bool imposedVeto=coarseMask &&
        Population::BufferedLine(center,widths,buffer,imposed)!=Population::LineTest::Clear;
    const bool localVeto=coarseMask &&
        Population::BufferedLine(center,widths,buffer,local)!=Population::LineTest::Clear;
    const bool overlap=radius>0 && Population::ClosedSphereCell(low,high,radius);
    // A centre CIC tap lies at most one grid spacing away on each axis.
    // A shared master of two 2:1 traces can lie on a constrained parent.
    // Enlarge by two coarse spacings on every side as a conservative
    // preliminary exclusion. The independent scorer also traces actual
    // support and must reject a missed contact. This mask alone grants
    // no authority for a body intervention.
    for(int d=0;d<3;++d) { low[d]-=2.*coarse; high[d]+=2.*coarse; }
    const bool protect=radius>0 && Population::ClosedSphereCell(low,high,radius);
    cells<<serial++;
    for(double x:lower) cells<<'\t'<<x;
    cells<<'\t'<<width;
    for(double b:local) cells<<'\t'<<b;
    cells<<'\t'<<region.downstream<<'\t'<<region.lateral<<'\t'<<baseE<<'\t'<<baseI
         <<'\t'<<protect<<'\t'<<overlap<<'\t'<<imposedVeto<<'\t'<<localVeto<<'\t'<<retained<<'\n';
  }

  void Marker(long slot,int s,double base) {
    Record r{};
    // A completed late state supplies the initial owners. Birth labels
    // from earlier pushes have no role in the first scored transport.
    const auto id=first>0 && step==0 ? Insert(slot,false) : Identity(slot);
    r.cell=serial-1;
    r.slot=slot;
    r.species=s;
    r.arrival=arrivals.count(id);
    Buffer::GetX(r.x,slot);
    Buffer::GetV(r.v,slot);
    r.weight=base*Buffer::GetIndividualStatWeightCorrection(slot);
    Require((s==0 || s==1) && std::isfinite(r.weight) && r.weight>0.,"invalid observer marker");
    ++counts[s]; weights[s]+=r.weight;
    if(r.arrival) { ++incoming[s]; born[s]+=r.weight; }
    markers.write(reinterpret_cast<const char*>(&r),sizeof r);
    ids.write(reinterpret_cast<const char*>(&id),sizeof id);
  }

  void Finish() {
    Require(incoming[0]+incoming[1]==arrivals.size(),"arrival did not reach the owner list once");
    arrivals.clear();
    for(int s=0;s<2;++s)
      summary<<step<<'\t'<<s<<'\t'<<counts[s]<<'\t'<<incoming[s]<<'\t'<<weights[s]
             <<'\t'<<born[s]<<'\t'<<serial<<'\t'<<PIC::Mesh::mesh->nMeshModificationCounter<<'\n';
    markers.close(); ids.close(); cells.close();
    transport.flush(); contacts.flush(); summary.flush();
    Require(markers && ids && cells && transport && contacts && summary,"incomplete population snapshot");
    previous=step;
    if(step==last-first) Population::observeMigration=nullptr;
  }
};
} // namespace MoonPlasma::PopulationObserver
