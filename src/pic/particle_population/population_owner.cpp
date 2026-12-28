#include "population_owner.h"
#include "population_weights.h"
#include "pic.h"
#include "ecsim/bounded_openmp.h"
#include "ecsim/gauss_correction.h"
#include "ecsim/particle_weight_transport.h"
#if defined(AMPS_LINKED_COCHAIN_PUSH) && _MESH_DIMENSION_ == 3 && _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
#include "ecsim/amr_policies.h"
#include "ecsim/particle_units.h"
#include "ecsim/insulating_body_charge.h"
#include "ecsim/sphere_material.h"
#include "population_wind_audit.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <set>
#include <tuple>

namespace PIC::ParticlePopulation {
namespace PB=PIC::ParticleBuffer;
namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;

bool LocalCapacity(long& used,long& maximum) noexcept {
  maximum=PB::GetMaxNPart();
  used=0;
  if (maximum<0) return false;
#if _CUDA_MODE_ == _ON_
  return false;
#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  used=PB::GetAllPartNum();
  return used>=0 && used<=maximum;
#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  // GetAllPartNum uses an int reduction on this build. Accumulate by
  // subtracting from the signed bound so neither sum nor cast can wrap.
  if (omp_in_parallel() || PB::Thread::NTotalThreads<=0 ||
      !PB::Thread::AvailableParticleListLength || !PB::Thread::FirstPBufferParticle) return false;
  used=maximum;
  for (int t=0;t<PB::Thread::NTotalThreads;++t) {
    const long n=PB::Thread::AvailableParticleListLength[t];
    if (n<0 || n>used) return false;
    used-=n;
  }
  return true;
#else
  return false;
#endif
}

#if _MESH_DIMENSION_ == 3 && _CUDA_MODE_ == _OFF_
namespace {
using Block=cTreeNodeAMR<Mesh::cDataBlockAMR>;
constexpr int side[]{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
constexpr std::size_t invalid=std::numeric_limits<std::size_t>::max();
constexpr double minimumCorrection=1.e-50;

void Require(bool condition,OwnerError cause) {
  if (!condition) throw cause;
}

bool Positive(double x) { return std::isfinite(x) && x>0; }

bool Supported(const OwnerPlanner& planner) {
  (void)planner;
  if (!Mesh::mesh || !Mesh::mesh->rootTree || !PB::ParticleDataBuffer ||
      _PIC_BC__PERIODIC_MODE_!=_PIC_BC__PERIODIC_MODE_OFF_ ||
      _PIC_PARTICLE_TRACKER_MODE_!=_PIC_MODE_OFF_ ||
      _SIMULATION_TIME_STEP_MODE_!=_SINGLE_GLOBAL_TIME_STEP_ ||
      _INDIVIDUAL_PARTICLE_WEIGHT_MODE_!=_INDIVIDUAL_PARTICLE_WEIGHT_ON_ ||
      _SIMULATION_PARTICLE_WEIGHT_MODE_!=_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ ||
      _PIC_FIELD_SOLVER_MODE_!=_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ ||
      !ECSIM::ParticleWeightTransport::Enabled() || ECSIM::ParticleWeightTransport::trackingBirths ||
      ECSIM::BoundedOpenMP::pushing || ECSIM::DoDivECorrection || ECSIM::GaussCorrection::Enabled() ||
      ParticleSplitting::Mode!=ParticleSplitting::_disactivated ||
      nTotalSpecies<1 || nTotalSpecies>64 || nTotalSpecies>_TOTAL_SPECIES_NUMBER_) return false;
  // Ordinary owner tests and arbitrary callbacks cannot authorize a
  // surface transaction. Only the final C16 planner with the setup-time
  // contact and field mask may propose edits in the registered wind.
#if _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
  const auto& boundaries=Mesh::mesh->InternalBoundaryList;
  if (!boundaries.empty()) {
#ifdef AMPS_LINKED_COCHAIN_PUSH
    namespace Store=ECSIM::InsulatingBodyCharge;
    namespace Sphere=ECSIM::SphereParticleBoundary;
    const auto* wind=dynamic_cast<const Wind::Planner*>(&planner);
    if (!wind || !ECSIM::AMRPolicies::WindExperimentEnabled() || ECSIM::BoundedOpenMP::Hybrid() ||
        boundaries.size()!=1 || boundaries.front().BondaryType!=_INTERNAL_BOUNDARY_TYPE_SPHERE_ ||
        Sphere::Geometry()!=Sphere::GeometryModel::Trajectory || Sphere::Selection()!=Sphere::Policy::Absorb ||
        ECSIM::SphereMaterial::RelativePermittivity()!=1. || !Store::Enabled() ||
        !Store::initialized || !Store::regionRequested || Store::observeTap) return false;
    const auto* body=Mover::GetRegisteredInternalSphere();
    if (!body || !wind->SupportsSphere(body->Radius)) return false;
    for (int d=0;d<3;++d) if (body->OriginPosition[d]!=Wind::centre) return false;
#else
    return false;
#endif
  }
#endif
#if _AMR__CUT_CELL__MODE_ == _AMR__CUT_CELL__MODE__ON_
  if (CutCell::nBoundaryTriangleFaces) return false;
#endif
  // A full-orbit marker may carry unused GC cache bytes. Those are the
  // only permitted extras. Never clone extension identities or history.
  long expected=_PIC_PARTICLE_DATA__BASIC_DATA_LENGTH_+
    _PIC_PARTICLE_DATA__MAGNETIC_MOMENT_LENGTH_+
    _PIC_PARTICLE_DATA__V_PARALLEL_LENGTH_+_PIC_PARTICLE_DATA__V_NORMAL_LENGTH_;
  if (expected!=_PIC_PARTICLE_DATA__FULL_DATA_LENGTH_) return false;
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  for (int s=0;s<nTotalSpecies;++s) if (GYROKINETIC::IsGuidingCenterSpecies(s)) return false;
  const long alignment=alignof(double);
  expected=(expected+alignment-1)/alignment*alignment;
  if (GYROKINETIC::DriftVelocityOffset!=expected || _ALIGN_STATE_VECTORS_BASE_>alignment) return false;
  expected+=3*sizeof(double);
#endif
  return PB::ParticleDataLength==expected;
}

struct Cell {
  CellKey key;
  Vec low,high;
  Block* node;
  long* head;
  long initial;
  double volumeM3;
  std::array<double,_TOTAL_SPECIES_NUMBER_> bases;
};

auto Order(const Cell& c) {
  return std::tie(c.key.level,c.key.i,c.key.j,c.key.k);
}

// AMPS already maintains a replicated tree of block geometry. Only the
// physical owner may read a block's particle lists. Keys are global lattice
// coordinates at relative level l, independent of owner rank and slot order.
std::vector<Cell> OwnedCells(double lengthUnitM) {
  auto* root=Mesh::mesh->rootTree;
  int coarse=std::numeric_limits<int>::max(),fine=-1;
  for (auto* b=Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
    if (!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
    coarse=std::min(coarse,int(b->RefinmentLevel));
    fine=std::max(fine,int(b->RefinmentLevel));
  }
  Require(fine>=coarse && fine-coarse<=1,OwnerError::Geometry);
  std::vector<Cell> cells;
  for (auto* b=Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
    if (!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
    Require(b->Thread>=0 && b->Thread<nTotalThreads,OwnerError::Geometry);
    if (b->Thread!=ThisThread) continue;
    Require(b->block!=nullptr,OwnerError::Geometry);
    Vec h;
    double volume=1;
    for (int d=0;d<3;++d) {
      h[d]=(b->xmax[d]-b->xmin[d])/side[d];
      Require(Positive(h[d]),OwnerError::Geometry);
      volume*=h[d]*lengthUnitM;
    }
    Require(Positive(volume),OwnerError::Geometry);
    for (int i=0;i<side[0];++i) for (int j=0;j<side[1];++j) for (int k=0;k<side[2];++k) {
      Cell c{};
      c.node=b;
      c.head=&b->block->FirstCellParticleTable[i+side[0]*(j+side[1]*k)];
      c.initial=*c.head;
      c.volumeM3=volume;
      const int index[]{i,j,k};
      std::uint32_t coordinate[3];
      for (int d=0;d<3;++d) {
        c.low[d]=b->xmin[d]+index[d]*h[d];
        c.high[d]=b->xmin[d]+(index[d]+1)*h[d];
        const double q=(c.low[d]-root->xmin[d])/h[d],nearest=std::round(q);
        Require(std::isfinite(q) && nearest>=0 && nearest<=std::numeric_limits<std::uint32_t>::max() &&
                std::abs(q-nearest)<=32*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(q)),
                OwnerError::Geometry);
        coordinate[d]=std::uint32_t(nearest);
      }
      c.key={std::uint32_t(b->RefinmentLevel-coarse),coordinate[0],coordinate[1],coordinate[2]};
      for (int s=0;s<nTotalSpecies;++s) {
        double base=b->block->GetLocalParticleWeight(s);
        Require(Positive(base),OwnerError::Record);
        c.bases[s]=base;
      }
      cells.push_back(std::move(c));
    }
  }
  std::sort(cells.begin(),cells.end(),[](const Cell& a,const Cell& b){return Order(a)<Order(b);});
  for (std::size_t i=1;i<cells.size();++i)
    Require(Order(cells[i-1])!=Order(cells[i]),OwnerError::Geometry);
  return cells;
}

bool InCell(const Record& r,const Cell& c) {
  // The Cartesian leaf is convex, so containment of both endpoints also
  // keeps every interpolated displacement in this half-open owner cell.
  for (int d=0;d<3;++d)
    if (!(r.x[d]>=c.low[d] && r.x[d]<c.high[d]) || !std::isfinite(r.v[d])) return false;
  return Positive(r.w);
}

int Pools() {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  return PB::Thread::NTotalThreads;
#else
  return 1;
#endif
}
std::pair<long,long> Pool(int t,long available) {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  return {PB::Thread::FirstPBufferParticle[t],PB::Thread::AvailableParticleListLength[t]};
#else
  return {PB::FirstPBufferParticle,available};
#endif
}

// The virtual handle identifies a lifetime. A free slot reused for another
// marker gets a distinct handle even when its numeric slot is identical.
struct Handle {
  long slot;
  long* head;
  Record expected;
  double correction;
  bool live;
};
enum class Operation { Update,Allocate,Release };
struct Command {
  Operation operation;
  std::size_t handle;
  Record value;
  double correction;
};

class Transaction final : public Detail::PreparedOwner {
  std::vector<Cell> cells;
  std::vector<Handle> handles;
  std::vector<Command> commands;
  std::vector<std::size_t> bySlot;
  std::vector<unsigned char> seen;
  long maximum=0,used=0,finalCount=0;
  std::size_t remaining=0;

  void CheckLists(long count,bool verify) {
    // Every slot is a member of exactly one allocated owner chain or one
    // free chain. The free chains use only next, never stale prev bytes.
    std::fill(seen.begin(),seen.end(),0);
    long freeCount=0,owned=0;
    for (int t=0;t<Pools();++t) {
      const auto [first,length]=Pool(t,maximum-count);
      long n=0;
      for (long p=first;p!=-1;p=PB::GetNext(p)) {
        Require(p>=0 && p<maximum && !seen[p] && !PB::IsParticleAllocated(p),OwnerError::FreeList);
        seen[p]=1;
        ++n;
      }
      Require(n==length,OwnerError::FreeList);
      freeCount+=n;
    }
    Require(freeCount==maximum-count,OwnerError::FreeList);
    for (const auto& c:cells) {
      long previous=-1;
      for (long p=*c.head;p!=-1;p=PB::GetNext(p)) {
        Require(p>=0 && p<maximum && !seen[p] && PB::IsParticleAllocated(p) &&
                PB::GetPrev(p)==previous,OwnerError::Links);
        previous=p;
        seen[p]=2;
        ++owned;
        if (!verify) continue;
        Require(bySlot[p]!=invalid,OwnerError::Links);
        const auto& h=handles[bySlot[p]];
        Vec x,v;
        PB::GetX(x.data(),p);
        PB::GetV(v.data(),p);
        Require(h.head==c.head && h.expected.species==int(PB::GetI(p)) &&
                h.expected.x==x && h.expected.v==v &&
                h.correction==PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(p)),
                OwnerError::Record);
      }
    }
    Require(owned==count,OwnerError::Count);
  }

  void Validate(const Cell& cell,int species,const CellPlan& plan,
                const std::vector<std::size_t>& selected,OwnerReport& report) {
    Require(plan.error.empty(),OwnerError::Plan);
    auto& totals=report.local;
    for (const auto& refusal:plan.refusals) {
      Require(refusal.second<=std::numeric_limits<std::uint64_t>::max()-totals.refused,OwnerError::Count);
      totals.refused+=refusal.second;
      report.localRefusals[refusal.first]+=refusal.second;
    }
    std::map<RecordKey,std::size_t> versions;
    std::size_t count=0;
    for (auto index:selected) {
      const auto& r=handles[index].expected;
      versions.emplace(r.key,index);
      if (!r.arrival) ++count;
    }
    Require(plan.before==count,OwnerError::Count);
    const double base=cell.bases[species];
    auto edit=plan.edits.begin();
    for (auto stage:{Stage::Heavy,Stage::Split,Stage::Merge}) {
      while (edit!=plan.edits.end() && edit->stage==stage) {
        const auto n=edit->inputs.size(),m=edit->outputs.size();
        Require(n && m && (stage==Stage::Merge ? n>m : n<m),OwnerError::Plan);
        Require(n<=remaining && m<=remaining-n,OwnerError::Scratch);
        remaining-=n+m;
        Work before;
        std::vector<std::size_t> inputs;
        for (RecordKey key:edit->inputs) {
          auto it=versions.find(key);
          Require(it!=versions.end() && it->second!=invalid,OwnerError::Key);
          auto& h=handles[it->second];
          Require(!h.expected.arrival,OwnerError::Arrival);
          before.push_back(h.expected);
          inputs.push_back(it->second);
          it->second=invalid; // tombstone also prohibits reissuing an old key
        }
        for (const auto& r:edit->outputs)
          Require(!r.arrival && r.species==species && InCell(r,cell),OwnerError::Record);
        // Five moments, including the original laboratory-frame energy.
        // The independent owner's input to a later edit is the *rounded*
        // represented weight of the previous edit, never its ideal value.
        Require(CheckTuple(before,edit->outputs,base).empty(),OwnerError::Moments);
        for (std::size_t j=0;j<m;++j) {
          auto r=edit->outputs[j];
          const double correction=r.w/base;
          Require(std::isfinite(correction) && correction>=minimumCorrection,OwnerError::Record);
          r.w=base*correction;
          const bool birth=j>=n;
          const auto index=birth ? handles.size() : inputs[j];
          Require(versions.emplace(r.key,index).second,OwnerError::Key);
          if (birth) {
            handles.push_back({-1,cell.head,r,correction,true});
            ++totals.added;
            if (totals.added>totals.removed)
              report.transientSlots=std::max(report.transientSlots,totals.added-totals.removed);
          } else {
            handles[index].expected=r;
            handles[index].correction=correction;
          }
          commands.push_back({birth ? Operation::Allocate : Operation::Update,index,r,correction});
        }
        for (std::size_t j=m;j<n;++j) {
          handles[inputs[j]].live=false;
          commands.push_back({Operation::Release,inputs[j],{},0});
          ++totals.removed;
        }
        Require(n<=count && m<=invalid-(count-n),OwnerError::Count);
        count=count-n+m;
        ++edit;
      }
      const auto expected=stage==Stage::Heavy ? plan.afterHeavy :
                          stage==Stage::Split ? plan.afterSplit : plan.afterMerge;
      Require(count==expected,OwnerError::Count);
    }
    Require(edit==plan.edits.end(),OwnerError::Plan);
  }

public:
  Transaction(const OwnerRequest& request,OwnerPlanner& planner,OwnerReport& report) {
    Require(Supported(planner),OwnerError::Unsupported);
    Require(request.localMeshRevision==Mesh::mesh->nMeshModificationCounter,OwnerError::Stale);
    Require(Positive(request.lengthUnitM) && Positive(request.numberUnit) &&
            Positive(request.referenceVelocityPerUnit),OwnerError::Record);
    Require(LocalCapacity(used,maximum),OwnerError::Capacity);
    report.localMaximum=maximum;
    report.localUsed=used;
    report.local.before=used;
    report.localSpecies.resize(nTotalSpecies);
    report.globalSpecies.resize(nTotalSpecies);
    cells=OwnedCells(request.lengthUnitM);
    report.local.cells=cells.size();
    remaining=request.maxOperands;
    seen.resize(maximum);
    bySlot.assign(maximum,invalid);
    CheckLists(used,false);
    std::set<std::uint64_t> events;
    for (const auto& a:request.arrivals) {
      Require(a.push==request.step.push && a.populationEpoch==request.step.populationEpoch &&
              a.slot>=0 && a.slot<maximum && seen[a.slot]==2 && events.insert(a.event).second,
              OwnerError::Arrival);
      seen[a.slot]=3;
      ++report.local.arrivals;
    }

    // Freeze the actual packed or aligned bytes, including free-list links
    // and protected payloads. This bounded, rank-local guard is discarded
    // before commit. No particle copies survive a transaction.
    const auto* buffer=PB::ParticleDataBuffer;
    const auto stride=PB::ParticleDataLength;
    Require(std::size_t(maximum)<=invalid/std::size_t(stride),OwnerError::Scratch);
    const std::vector<PB::byte> frozen(buffer,buffer+std::size_t(maximum)*stride);
    const auto allocations=PB::nParticleAllocationCounter;
    std::vector<std::pair<long,long>> free;
    for (int t=0;t<Pools();++t) free.push_back(Pool(t,maximum-used));

    for (const auto& c:cells) {
      std::vector<std::vector<std::size_t>> groups(nTotalSpecies);
      for (long p=c.initial;p!=-1;p=PB::GetNext(p)) {
        auto* data=PB::GetParticleDataPointer(p);
        int s=PB::GetI(data);
        Require(s>=0 && s<nTotalSpecies,OwnerError::Record);
        Record r;
        r.key=groups[s].size()+1;
        r.species=s;
        r.arrival=seen[p]==3;
        PB::GetX(r.x.data(),data);
        PB::GetV(r.v.data(),data);
        double correction;
        try { correction=PB::GetIndividualStatWeightCorrection(data); }
        catch (const std::domain_error&) { throw OwnerError::Record; }
        r.w=c.bases[s]*correction;
        Require(InCell(r,c),OwnerError::Record);
        auto& inventory=report.localSpecies[s];
        ++inventory.before;
        inventory.weightBefore+=r.w;
        if (r.arrival) {
          ++inventory.arrivals;
          inventory.arrivalWeight+=r.w;
        }
        groups[s].push_back(handles.size());
        handles.push_back({p,c.head,r,correction,true});
      }
      for (int s=0;s<nTotalSpecies;++s) {
        Work work;
        for (auto index:groups[s]) work.push_back(handles[index].expected);
        CellView view{c.key,c.low,c.high,c.bases[s],c.volumeM3,work.data(),work.size(),
                      request.numberUnit,request.referenceVelocityPerUnit};
        auto plan=planner(view,s);
        Validate(c,s,plan,groups[s],report);
      }
    }
    // Maximum positive prefix A-D is the high-water demand. Reuse a
    // released slot only after the corresponding deletion in serial order.
    Require(report.transientSlots<=std::uint64_t(maximum-used),OwnerError::Capacity);
    const auto& totals=report.local;
    Require(totals.removed<=totals.before+totals.added,OwnerError::Count);
    finalCount=long(totals.before+totals.added-totals.removed);
    // Charge is signed at the species level. Summing directly across
    // species could conceal equal and opposite number errors. The actual
    // post-commit audit checks each physical slot and correction against
    // this schedule, including unchanged and arrival markers.
    for (const auto& h:handles) if (h.live) {
      auto& inventory=report.localSpecies[h.expected.species];
      ++inventory.after;
      inventory.weightAfter+=h.expected.w;
    }

    long now=0,bound=0;
    Require(LocalCapacity(now,bound) && now==used && bound==maximum &&
            PB::ParticleDataBuffer==buffer && PB::ParticleDataLength==stride &&
            PB::nParticleAllocationCounter==allocations && int(free.size())==Pools() &&
            Mesh::mesh->nMeshModificationCounter==request.localMeshRevision &&
            !std::memcmp(buffer,frozen.data(),frozen.size()),OwnerError::Stale);
    for (int t=0;t<Pools();++t) Require(Pool(t,maximum-used)==free[t],OwnerError::Stale);
    for (const auto& c:cells) {
      Require(c.node->Thread==ThisThread && c.node->block && c.node->IsUsedInCalculationFlag &&
              !c.node->IsGhostNodeFlag && c.initial==*c.head,OwnerError::Stale);
      for (int s=0;s<nTotalSpecies;++s)
        Require(c.bases[s]==c.node->block->GetLocalParticleWeight(s),OwnerError::Stale);
    }
  }

  bool ApplyAndVerify() noexcept override {
    try {
      for (auto& command:commands) {
        auto& h=handles[command.handle];
        if (command.operation==Operation::Release) {
          PB::DeleteParticle(h.slot,*h.head);
          continue;
        }
        // Outside an OpenMP region true selects round-robin search across
        // all pools. False may exhaust thread zero despite available slots.
        if (command.operation==Operation::Allocate) h.slot=PB::GetNewParticle(*h.head,true);
        auto* data=PB::GetParticleDataPointer(h.slot);
        // Clear dormant GC state for both reused and newly allocated rows.
        // No other extension is admitted. Keep allocator flags and links.
        std::memset(data+_PIC_PARTICLE_DATA__BASIC_DATA_LENGTH_,0,
                    PB::ParticleDataLength-_PIC_PARTICLE_DATA__BASIC_DATA_LENGTH_);
        PB::SetI(command.value.species,data);
        PB::SetX(command.value.x.data(),data);
        PB::SetV(command.value.v.data(),data);
        PB::SetIndividualStatWeightCorrection(command.correction,data);
      }
      long now=0,bound=0;
      if (!LocalCapacity(now,bound) || bound!=maximum || now!=finalCount) return false;
      long live=0;
      for (std::size_t i=0;i<handles.size();++i) if (handles[i].live) {
        long p=handles[i].slot;
        if (p<0 || p>=maximum || bySlot[p]!=invalid) return false;
        bySlot[p]=i;
        ++live;
      }
      if (live!=now) return false;
      CheckLists(now,true);
      return true;
    }
    catch (...) { return false; }
  }
};
}
#endif

std::unique_ptr<Detail::PreparedOwner> Detail::PrepareOwner(
    const OwnerRequest& request,OwnerPlanner& planner,OwnerReport& report) {
#if _MESH_DIMENSION_ == 3 && _CUDA_MODE_ == _OFF_
  return std::make_unique<Transaction>(request,planner,report);
#else
  throw OwnerError::Unsupported;
#endif
}
}
