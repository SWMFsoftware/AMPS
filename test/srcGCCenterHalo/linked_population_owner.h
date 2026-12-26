#pragma once
#include "particle_population/population_controller.h"
#include "particle_population/population_policy.h"
#include "ecsim/bounded_openmp.h"

// Isolated host fixture with the production allocator, linked lists,
// dispatch and tuple kernels. It never advances fields, simulates a wall
// event, or installs a production population policy.
namespace LinkedPopulationOwner {
namespace P=PIC::ParticlePopulation;
namespace PB=PIC::ParticleBuffer;
using Error=P::OwnerError;
enum class Trial { Split, Merge, Empty, Reverse, Duplicate, Consumed, Arrival,
                   Move, WrongWeight, ZeroWeight, Stages, Throw, Allocation };

// The two sites have identical cold markers with v=(1/4,0,0) in solver
// units. One member of each pair was just inserted. The older member
// alone may split, despite exactly matching all physical arrival data.
struct FixturePlanner final : P::OwnerPlanner {
  Trial trial=Trial::Split;
  P::Step step;
  P::CellPlan operator()(P::CellView cell,int species) override {
    P::CellPlan plan;
    if (species!=0 || !cell.size || trial==Trial::Empty) {
      for (std::size_t i=0;i<cell.size;++i) if (!cell.records[i].arrival) ++plan.before;
      plan.afterHeavy=plan.afterSplit=plan.afterMerge=plan.before;
      return plan;
    }
    P::Policy policy;
    policy.scope=P::Scope::All;
    if (trial==Trial::Merge) {
      policy.backend=P::Backend::Amps;
      policy.action=P::Action::MergeOnly;
      policy.baseParticlesPerCell=1;
    } else {
      policy.backend=P::Backend::PhaseSpace;
      policy.action=P::Action::SplitOnly;
      policy.baseParticlesPerCell=8;
    }
    P::KeyedDraws draws(8054,cell.cell,species,step);
    auto target=P::BuildTarget(policy,cell.cell.level,false);
    plan=P::Plan(policy,target,cell,species,step,draws);
    // Plant exactly one local failure. The other active rank still has
    // an independently valid edit when the collective decision is made.
    if (cell.cell.level!=0 || trial==Trial::Merge || trial==Trial::Split) return plan;
    if (trial==Trial::Throw) throw std::runtime_error("planted planning exception");
    if (trial==Trial::Allocation) throw std::bad_alloc();
    if (plan.edits.size()!=1 || plan.edits[0].outputs.size()!=2) Fail("owner fixture missing split");
    auto& edit=plan.edits[0];
    switch (trial) {
      case Trial::Duplicate: edit.outputs[1].key=edit.outputs[0].key; break;
      case Trial::Arrival:
        for (std::size_t i=0;i<cell.size;++i)
          if (cell.records[i].arrival) edit.inputs[0]=cell.records[i].key;
        break;
      case Trial::Move: edit.outputs[0].x[0]=cell.high[0]; break;
      case Trial::WrongWeight: edit.outputs[0].w*=cell.base; break;
      case Trial::ZeroWeight: edit.outputs[0].w=0; break;
      case Trial::Stages: ++plan.afterHeavy; break;
      case Trial::Consumed:
      case Trial::Reverse: {
        // An artificial inverse edit stresses the *schedule*, never the
        // physics selector. Final coarse delta is zero. The split still
        // needs a slot before that release can be credited. A stale
        // original input is forbidden even though it reuses the same slot.
        auto parent=cell.records[0];
        if (parent.arrival) parent=cell.records[1];
        const auto first=trial==Trial::Consumed ? parent.key : edit.outputs[0].key;
        parent.key=edit.outputs[1].key+1;
        plan.edits.push_back({P::Stage::Merge,{first,edit.outputs[1].key},{parent}});
        --plan.afterMerge;
        break;
      }
      default: break;
    }
    return plan;
  }
};

struct Snapshot {
  std::vector<PB::byte> bytes;
  std::vector<long> heads,free;
  unsigned long allocations=PB::nParticleAllocationCounter;
  unsigned long seed=RandomNumberGenerator::rndLastSeed;
  std::mt19937 generator=RandomNumberGenerator::gen;
  Snapshot() {
    bytes.assign(PB::ParticleDataBuffer,PB::ParticleDataBuffer+PB::ParticleDataLength*PB::GetMaxNPart());
    for (auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
      if (!b->block || b->Thread!=PIC::ThisThread || !b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
      for (int i=0;i<64;++i) heads.push_back(b->block->FirstCellParticleTable[i]);
    }
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    for (int t=0;t<PB::Thread::NTotalThreads;++t) {
      free.push_back(PB::Thread::FirstPBufferParticle[t]);
      free.push_back(PB::Thread::AvailableParticleListLength[t]);
      if (RandomNumberGenerator::rndLastSeedArray)
        free.push_back(RandomNumberGenerator::rndLastSeedArray[t]);
    }
#else
    free={PB::FirstPBufferParticle,PB::GetAllPartNum()};
#endif
  }
  void Unchanged() const {
    Snapshot now;
    if (bytes!=now.bytes || heads!=now.heads || free!=now.free || allocations!=now.allocations ||
        seed!=now.seed || generator!=now.generator)
      Fail("owner refusal, shadow or no-op changed storage, allocator, counts or process RNG");
  }
};

inline long Insert(long& head,P::Vec x,int species) {
  bool search=true;
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  // Exhaust the main worker first. An admitted split then requires the
  // serial search overload to use capacity in a different worker's pool.
  search=PB::Thread::AvailableParticleListLength[0]==0;
#endif
  long slot=PB::GetNewParticle(head,search);
  double v[]{.25,0,0};
  PB::SetX(x.data(),slot);
  PB::SetV(v,slot);
  PB::SetI(species,slot);
  PB::SetIndividualStatWeightCorrection(.5,slot);
  return slot;
}

// Return the capacity-test filler from one worker, as a physical worker
// would during a push. All other workers are idle. The population code
// itself runs serially only after the region has joined. At two workers the
// next split must be able to allocate from a nonzero pool.
inline void ReleaseFiller(long slot,long& head) {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  #pragma omp parallel
  {
    if (omp_get_thread_num()==omp_get_num_threads()-1) PB::DeleteParticle(slot,head);
  }
#else
  PB::DeleteParticle(slot,head);
#endif
}

inline void Run() {
  namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
  if (periodic || si || PIC::nTotalSpecies!=2 || PB::GetMaxNPart()<8)
    Fail("owner fixture requires bounded NORM, two species and at least eight slots");
  PIC::GYROKINETIC::SetGuidingCenterAllSpecies(false);
  E::DoDivECorrection=false;
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  E::BoundedOpenMP::Settings settings;
  settings.mode=E::BoundedOpenMP::Mode::Hybrid;
  settings.cellMover=true;
  E::BoundedOpenMP::Configure(settings);
#endif
  E::ParticleWeightTransport::Enable();
  for (unsigned i=0;i<PIC::DomainBlockDecomposition::nLocalBlocks;++i) {
    auto* b=PIC::DomainBlockDecomposition::BlockTable[i];
    if (!b->block || b->Thread!=PIC::ThisThread || !b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
    b->block->SetLocalParticleWeight(2.5,0);
    b->block->SetLocalParticleWeight(3.5,1);
  }
  P::OwnerController controller;
  P::OwnerRequest request;
  request.step={1,1,1,0};
  request.localMeshRevision=PIC::Mesh::mesh->nMeshModificationCounter;
  request.exchangeComplete=request.claimsComplete=true;
  request.maxOperands=128;
  request.configuration=8054;
  request.mode=P::OwnerMode::IsolatedCommit;
  const std::array<P::Vec,2> points{{{6.375,6.375,6.375},{1.375,1.375,1.375}}};
  std::array<long*,2> head{};
  std::array<long,2> arrival{};
  int owner[2]{};
  long demand=0;
  for (int a=0;a<2;++a) {
    auto x=points[a];
    auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
    owner[a]=b->Thread;
    if (b->Thread!=PIC::ThisThread) continue;
    ++demand;
    int i,j,k;
    if (PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,b,false)<0) Fail("missing owner test cell");
    head[a]=&b->block->FirstCellParticleTable[i+4*(j+4*k)];
    Insert(*head[a],x,0);
    const long recycled=Insert(*head[a],x,1);
    PB::DeleteParticle(recycled,*head[a]);
    arrival[a]=Insert(*head[a],x,0);
    if (arrival[a]!=recycled) Fail("arrival slot was not recycled");
    request.arrivals.push_back({1,0,std::uint64_t(a),arrival[a]});
  }
  if (PIC::nTotalThreads>1 && owner[0]==owner[1]) Fail("owner fixture requires distinct active ranks");
  if (head[0]) {
    // Fill only the coarse owner. At four ranks the fine owner has plenty
    // of capacity and two ranks have zero work. Neither can lend a slot.
    long used=0,maximum=0;
    if (!P::LocalCapacity(used,maximum)) Fail("initial local count");
    for (;used<maximum-demand;++used) Insert(*head[0],points[0],1);
  }
  FixturePlanner planner;
  int checks=0;
  auto run=[&](Trial trial,Error expected,bool mutate=false) {
    Snapshot before;
    planner.step=request.step;
    planner.trial=trial;
    const auto report=controller.Run(request,planner);
    if (report.error!=expected || report.committed!=mutate) {
      std::fprintf(stderr,"owner rank=%d step=%llu check=%d expected=%d actual=%d local=%d mesh=%llu\n",
        PIC::ThisThread,(unsigned long long)request.step.push,checks,int(expected),int(report.error),
        int(report.localError),(unsigned long long)request.step.meshEpoch);
      Fail("unexpected owner decision");
    }
    if (!mutate || trial==Trial::Empty) before.Unchanged();
    ++checks;
    return report;
  };
  if (PIC::nTotalThreads>1) {
    if (head[0]) request.mode=P::OwnerMode::Shadow;
    run(Trial::Split,Error::Disagreement);
    request.mode=P::OwnerMode::IsolatedCommit;
  }
  request.claimsComplete=false;
  run(Trial::Split,Error::UnfinishedPush);
  request.claimsComplete=true;
  ++request.localMeshRevision;
  run(Trial::Split,Error::Stale);
  --request.localMeshRevision;
  if (head[0]) ++request.arrivals[0].push;
  run(Trial::Split,Error::Arrival);
  if (head[0]) --request.arrivals[0].push;
  run(Trial::Throw,Error::Exception);
  run(Trial::Allocation,Error::Allocation);
  run(Trial::Duplicate,Error::Key);
  run(Trial::Consumed,Error::Key);
  run(Trial::Arrival,Error::Arrival);
  run(Trial::Move,Error::Record);
  run(Trial::WrongWeight,Error::Moments);
  run(Trial::ZeroWeight,Error::Record);
  run(Trial::Stages,Error::Count);
  if (head[0]) request.maxOperands=2;
  run(Trial::Split,Error::Scratch);
  request.maxOperands=128;
  // Plant invalid signed accounting *before* the transaction's equality
  // snapshot. Reject both signs without narrowing or dereferencing a slot.
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  auto& accounting=PB::Thread::AvailableParticleListLength[0];
#else
  auto& accounting=PB::NAllPart;
#endif
  const long savedCount=accounting;
  for (long invalid:{-1L,PB::GetMaxNPart()+1}) {
    if (head[0]) accounting=invalid;
    run(Trial::Split,Error::Capacity);
  }
  if (head[0]) accounting=savedCount;
  if (head[0]) PB::SetPrev(*head[0],*head[0]);
  run(Trial::Split,Error::Links);
  if (head[0]) PB::SetPrev(-1,*head[0]);
  long top=-1,saved=-1;
  if (head[0]) {
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    for (int t=0;t<PB::Thread::NTotalThreads;++t)
      if (PB::Thread::AvailableParticleListLength[t]) top=PB::Thread::FirstPBufferParticle[t];
#else
    top=PB::FirstPBufferParticle;
#endif
    saved=PB::GetNext(top);
    PB::SetNext(top,top);
  }
  run(Trial::Split,Error::FreeList);
  if (head[0]) PB::SetNext(saved,top);
  long shortage=-1;
  if (head[0]) shortage=Insert(*head[0],points[0],1);
  auto refused=run(Trial::Split,Error::Capacity);
  if (head[0] && refused.transientSlots!=std::uint64_t(demand)) Fail("owner peak demand");
  if (demand==2) {
    // At one rank the coarse inverse frees the slot before the fine split.
    // Exercise exactly sufficient and one short for that reduced prefix.
    request.mode=P::OwnerMode::Shadow;
    auto prior=run(Trial::Reverse,Error::None);
    if (prior.transientSlots!=1) Fail("incorrect credit for guaranteed prior deletion");
    request.mode=P::OwnerMode::IsolatedCommit;
    auto last=Insert(*head[0],points[0],1);
    run(Trial::Reverse,Error::Capacity);
    ReleaseFiller(last,*head[0]);
  } else run(Trial::Reverse,Error::Capacity);
  if (head[0]) ReleaseFiller(shortage,*head[0]);
#if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  if (head[0] && PB::Thread::NTotalThreads>1 && PB::Thread::AvailableParticleListLength[0]!=0)
    Fail("owner fixture did not exhaust the thread-zero pool");
#endif
  request.mode=P::OwnerMode::Shadow;
  auto reverse=run(Trial::Reverse,Error::None);
  if (reverse.global.added!=2 || reverse.global.removed!=1) Fail("owner intermediate version");
  auto forecast=run(Trial::Split,Error::None);
  if (forecast.global.cells!=960 || forecast.global.arrivals!=2 ||
      forecast.global.added!=2 || forecast.global.removed) Fail("owner shadow census");
  request.mode=P::OwnerMode::IsolatedCommit;
  auto split=run(Trial::Split,Error::None,true);
  if (split.global.added!=2 || split.global.removed || split.global.before!=forecast.global.before)
    Fail("owner committed split census");
  // The selected species begins with four markers at correction 1/2 and
  // block base 5/2. It ends with two protected original markers and four
  // children. The other species consists entirely of unchanged fillers at
  // correction 1/2 and base 7/2. Check each ledger before multiplying by
  // the signed charge (an exact binary fraction in this unit fixture).
  const auto& active=split.globalSpecies.at(0);
  const auto& fillers=split.globalSpecies.at(1);
  if (split.globalMaximum!=std::uint64_t(PIC::nTotalThreads)*PB::GetMaxNPart() ||
      active.before!=4 || active.after!=6 || active.arrivals!=2 || active.arrivalWeight!=2.5L ||
      active.weightBefore!=5 || active.weightAfter!=5 || fillers.before!=fillers.after ||
      fillers.before+active.before!=split.global.before || fillers.arrivals ||
      fillers.weightBefore!=1.75L*fillers.before || fillers.weightAfter!=fillers.weightBefore ||
      forecast.globalSpecies.at(0).weightAfter!=active.weightAfter)
    Fail("owner split species balance");
  run(Trial::Split,Error::Stale);
  for (int a=0;a<2;++a) if (head[a]) {
    std::vector<double> x;
    for (long p=*head[a];p!=-1;p=PB::GetNext(p)) if (PB::GetI(p)==0) {
      P::Vec q,v;
      PB::GetX(q.data(),p);
      PB::GetV(v.data(),p);
      const double c=PB::GetIndividualStatWeightCorrection(p);
      if (q[1]!=points[a][1] || q[2]!=points[a][2] || v!=P::Vec{.25,0,0}) Fail("owner split state");
      if (p==arrival[a]) {
        if (q!=points[a] || c!=.5) Fail("identical excluded arrival changed");
      } else {
        if (c!=.25) Fail("incorrect block weight conversion");
        x.push_back(q[0]);
      }
    }
    std::sort(x.begin(),x.end());
    const double shift=a ? .025 : .05;
    if (x!=std::vector<double>{points[a][0]-shift,points[a][0]+shift}) Fail("split position mismatch");
  }
  request.arrivals.clear();
  ++request.step.push;
  run(Trial::Merge,Error::Stale);
  ++request.step.populationEpoch;
  ++request.step.ownerEpoch;
  run(Trial::Merge,Error::Stale);
  --request.step.ownerEpoch;
  auto merge=run(Trial::Merge,Error::None,true);
  if (merge.global.arrivals || merge.global.removed!=2 || merge.global.added ||
      merge.global.before!=split.global.before+2) Fail("owner committed merge census");
  const auto& merged=merge.globalSpecies.at(0);
  if (merged.before!=6 || merged.after!=4 || merged.arrivals || merged.arrivalWeight!=0 ||
      merged.weightBefore!=5 || merged.weightAfter!=5 ||
      merge.globalSpecies.at(1).weightAfter!=fillers.weightAfter)
    Fail("owner merge species balance");
  for (int a=0;a<2;++a) if (head[a]) {
    int n=0;
    for (long p=*head[a];p!=-1;p=PB::GetNext(p)) if (!PB::GetI(p)) {
      if (PB::GetIndividualStatWeightCorrection(p)!=.5) Fail("incorrect merged weight");
      ++n;
    }
    if (n!=2) Fail("incorrect merged count");
  }
  ++request.step.push;
  ++request.step.populationEpoch;
  auto noOp=run(Trial::Empty,Error::None,true);
  if (noOp.global.before!=split.global.before || noOp.global.added || noOp.global.removed)
    Fail("incorrect no-op census");
  if (!PIC::ThisThread)
    std::printf("POPULATION_OWNER_PASS ranks=%d workers=%d checks=%d capacity=%ld cells=960 added=2 removed=2 arrivals=2 active_weight=5 owners=%d,%d\n",
                PIC::nTotalThreads,PIC::nTotalThreadsOpenMP,checks,PB::GetMaxNPart(),owner[0],owner[1]);
}
}
