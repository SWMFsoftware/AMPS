#pragma once

// Explicit development adapter for fixed C16 wind runs, optionally with
// the trajectory sphere and the protected fine contact store.
// Include after the AMPS configuration headers in the host application.
// This file registers no callbacks and makes no change to the production
// policy. The wind adapter controls admission and invokes Run exactly
// once after delivery, exchange and mover accounting, before either
// solver prepares the next mass response.
#include "pic.h"
#include "ecsim/particle_units.h"
#include "ecsim/insulating_body_charge.h"
#include "population_controller.h"
#include "population_wind_audit.h"
#include <fstream>
#include <iomanip>

namespace PIC::ParticlePopulation::Wind {
namespace PB=PIC::ParticleBuffer;

class Controller {
  OwnerController owners;
  Audit audit;
  std::unique_ptr<const SphereMask> sphere;
  std::ofstream summary,layers,charge,reasons,rank;
  Count lastPush=0,initialSeed=0;
  int initialIon=-1;
  bool initialCombined=false;
  unsigned long revision=0;

  // Abort collectively on invalid receipts or any unexpected inconsistency
  // after committing storage. Never advance the next solve with only some
  // owners applying the edit. Scientific thresholds are recorded separately
  // and scored by the campaign to distinguish a numerical miss from ERROR.
  [[noreturn]] static void Fatal(Count push,const char* why) {
    std::fprintf(stderr,"population wind rank %d push %llu: %s\n",PIC::ThisThread,
                 static_cast<unsigned long long>(push),why);
    std::fflush(stderr);
    MPI_Abort(MPI_GLOBAL_COMMUNICATOR,1);
    std::abort();
  }
  static void Open(std::ofstream& stream,const std::string& path) {
    stream.exceptions(std::ios::badbit|std::ios::failbit);
    stream.open(path);
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(std::numeric_limits<Real>::max_digits10);
  }
  void Begin() {
    const auto suffix="_r"+std::to_string(PIC::ThisThread)+".tsv";
    Open(charge,"population_wind_charge_v1"+suffix);
    charge<<"push\ti\tj\tk\tremoved";
    for(int c=0;c<8;++c) charge<<"\td"<<c<<"\tlo"<<c<<"\thi"<<c;
    charge<<'\n';
    Open(reasons,"population_wind_refusals_v1"+suffix);
    reasons<<"push\treason\tcount\n";
    Open(rank,"population_wind_rank_v1"+suffix);
    rank<<"push\tenabled\tbefore\tarrivals\tremoved\trefused\tdraws\tactive_cells"
          "\tlocal_maximum\ttransient_slots\tseconds\n";
    if(!PIC::ThisThread) {
      Open(summary,"population_wind_v1.tsv");
      summary<<"push\tenabled\tion_before\tion_after\tion_arrivals\telectron_before\telectron_after"
               "\telectron_arrivals\tion_weight_before\tion_weight_after\telectron_weight_before"
               "\telectron_weight_after\tdownstream_before\tdownstream_after\tlateral_before"
               "\tlateral_after\tselected_cells\ttriggered_cells\tidle_cells\tremoved\trefused"
               "\tdraws\tactive_cells\tmax_corner_relative\tmax_diagonal_relative\tmax_corner_abs"
               "\tprefix_peak\tprefix_excess\tlate_peak\tlate_excess\n";
      Open(layers,"population_wind_layers_v1.tsv");
      layers<<"push\tregion\ti\tcells\tbefore\tafter\tarrivals\tselected\ttriggered\tidle\tactive\n";
    }
  }

  // OFF and the post-impulse tail have no prospective mutations. A
  // shadow owner transaction is tied to the very next commit generation
  // and therefore cannot stand in for an arbitrary sequence of OFF
  // pushes. Walk the physical owner chains read-only instead. Memory is
  // one byte per local slot, with 0 for unseen, 1 for a protected
  // insertion and 2 for an observed occupant. The live controller still
  // performs all allocator and pre-commit snapshot checks on ON pushes.
  static OwnerReport Observe(const OwnerRequest& req,Planner& planner,int ion) {
    OwnerReport out;
    out.step=req.step;
    Expect(LocalCapacity(out.localUsed,out.localMaximum),"wind: inconsistent OFF capacity");
    std::vector<unsigned char> seen(out.localMaximum);
    for(const auto& a:req.arrivals) {
      Expect(a.slot>=0 && a.slot<out.localMaximum && !seen[a.slot],"wind: duplicate OFF arrival");
      seen[a.slot]=1;
    }
    out.localSpecies.resize(2);
    out.globalSpecies.resize(2);
    for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
      if(!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag || b->Thread!=PIC::ThisThread) continue;
      Expect(b->block!=nullptr,"wind: missing OFF owner block");
      const double width=(b->xmax[0]-b->xmin[0])/_BLOCK_CELLS_X_;
      Expect(width==h || width==h/2,"wind: invalid OFF leaf width");
      for(int k=0;k<_BLOCK_CELLS_Z_;++k) for(int j=0;j<_BLOCK_CELLS_Y_;++j)
        for(int i=0;i<_BLOCK_CELLS_X_;++i) {
        ++out.local.cells;
        Count ions=0,eligible=0;
        long prev=-1;
        const int index=i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
        for(long p=b->block->FirstCellParticleTable[index];p!=-1;p=PB::GetNext(p)) {
          Expect(p>=0 && p<out.localMaximum && seen[p]<2 && PB::IsParticleAllocated(p) &&
                 PB::GetPrev(p)==prev,"wind: invalid OFF list");
          const bool arrival=seen[p]==1;
          prev=p;
          seen[p]=2;
          const int s=PB::GetI(p);
          Expect(s>=0 && s<2,"wind: unexpected OFF species");
          const double w=b->block->GetLocalParticleWeight(s)*
                         PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(p));
          Expect(w>0 && std::isfinite(w),"wind: invalid OFF weight");
          auto& budget=out.localSpecies[s];
          ++out.local.before;
          ++budget.before;
          budget.weightBefore+=w;
          if(arrival) {
            ++out.local.arrivals;
            ++budget.arrivals;
            budget.arrivalWeight+=w;
          }
          if(s==ion) { ++ions; eligible+=!arrival; }
        }
        if(width==h) {
          const Vec lo{b->xmin[0]+i*h,b->xmin[1]+j*h,b->xmin[2]+k*h};
          const Vec hi{lo[0]+h,lo[1]+h,lo[2]+h};
          planner.Census(unsigned(lo[0]/h),lo,hi,ions,eligible);
        }
      }
    }
    Expect(out.local.arrivals==req.arrivals.size() && out.local.before==Count(out.localUsed),
           "wind: missing OFF arrivals or owner slots");
    Count counts[7]{out.local.cells,Count(out.localMaximum),out.local.before};
    Real weights[4]{};
    for(int s=0;s<2;++s) {
      auto& b=out.localSpecies[s];
      counts[3+2*s]=b.after=b.before;
      counts[4+2*s]=b.arrivals;
      weights[2*s]=b.weightAfter=b.weightBefore;
      weights[2*s+1]=b.arrivalWeight;
    }
    MPI_Allreduce(MPI_IN_PLACE,counts,7,MPI_UINT64_T,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,weights,4,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    out.global.cells=counts[0];
    out.globalMaximum=counts[1];
    out.global.before=counts[2];
    for(int s=0;s<2;++s) {
      const Count n=counts[3+2*s], arrivals=counts[4+2*s];
      out.globalSpecies[s]={n,n,arrivals,weights[2*s],weights[2*s],weights[2*s+1]};
      out.global.arrivals+=arrivals;
    }
    return out;
  }

  // Read back the committed physical owner list. Never use the unrounded
  // planner output as evidence of a successful storage conversion. In a
  // weight-only sweep the surviving ion subsequence and phase points are
  // invariant, while erased slots have returned to the free chain already.
  // OwnerController separately checks every allocated slot, free chain,
  // link, species, correction and untouched arrival, even on idle ranks.
  void Verify(const EditedCell& cell,int ion,Count push) {
    Vec mid=cell.low;
    for(auto& v:mid) v+=h/2;
    auto* node=PIC::Mesh::mesh->findTreeNode(mid.data());
    Expect(node && node->block && node->Thread==PIC::ThisThread &&
           node->block->GetLocalParticleWeight(ion)==cell.base,"wind: stale edited leaf");
    int i,j,k;
    Expect(PIC::Mesh::mesh->FindCellIndex(mid.data(),i,j,k,node,false)>=0,
           "wind: lost edited cell");
    // The return value indexes the centre-node array with halos. The
    // particle-head table instead packs physical i,j,k without ghosts.
    long slot=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
    Charge::Leaf leaf;
    leaf.low=cell.low;
    leaf.width=h;
    Moments moments;
    for(std::size_t j=0;j<cell.original.size();++j) {
      const auto& old=cell.original[j];
      double stored=0;
      if(cell.expected[j]) {
        while(slot!=-1 && int(PB::GetI(slot))!=ion) slot=PB::GetNext(slot);
        Expect(slot!=-1,"wind: missing survivor");
        Vec x{},v{};
        PB::GetX(x.data(),slot);
        PB::GetV(v.data(),slot);
        stored=cell.base*PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(slot));
        Expect(x==old.x && v==old.v && stored==cell.expected[j],"wind: wrong stored ion state");
        slot=PB::GetNext(slot);
      }
      moments.Add(old,stored,leaf);
    }
    for(;slot!=-1;slot=PB::GetNext(slot)) Expect(int(PB::GetI(slot))!=ion,"wind: surplus ion");
    audit.Advance(moments,cell.index,push);
    charge<<push<<'\t'<<cell.index.i<<'\t'<<cell.index.j<<'\t'<<cell.index.k<<'\t'<<cell.removed;
    for(const auto& value:moments.delta) charge<<'\t'<<value.x<<'\t'<<value.lo<<'\t'<<value.hi;
    charge<<'\n';
  }

  void RecordStep(const OwnerReport& report,const Planner& planner,bool enabled,bool combined,
                  int ion,int electron,double seconds) {
    const auto push=report.step.push;
    const auto& local=report.local;
    const auto& global=report.global;
    const auto& i=report.globalSpecies.at(ion);
    const auto& e=report.globalSpecies.at(electron);
    Expect(global.cells==7680 && !global.added && i.after+global.removed==i.before &&
           e.after==e.before && i.arrivals+e.arrivals==global.arrivals &&
           e.before+i.before==global.before,"wind: count or mixed mesh mismatch");
    for(const auto& r:report.localRefusals) reasons<<push<<'\t'<<r.first<<'\t'<<r.second<<'\n';
    rank<<push<<'\t'<<enabled<<'\t'<<local.before<<'\t'<<local.arrivals<<'\t'<<local.removed
        <<'\t'<<local.refused<<'\t'<<planner.draws()<<'\t'<<planner.changed.size()<<'\t'
        <<report.localMaximum<<'\t'<<report.transientSlots<<'\t'<<seconds<<'\n';
    rank.flush();
    reasons.flush();
    charge.flush();

    // Fixed-size reductions, including zero-work owners. Each leaf is
    // represented exactly once by its owner. No particle or field gather.
    Layers aggregate{};
    static_assert(sizeof(Layers)==2*baseCells*NFields*sizeof(Count),"padded layer counters");
    MPI_Allreduce(planner.layers.data(),aggregate.data(),2*baseCells*NFields,
                  MPI_UINT64_T,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Maxima peak{};
    MPI_Allreduce(audit.maxima.data(),peak.data(),NMetrics,MPI_LONG_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Count draws=planner.draws(),totalDraws=0;
    MPI_Allreduce(&draws,&totalDraws,1,MPI_UINT64_T,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if(PIC::ThisThread) return;
    Layer region[2]{},all{};
    for(unsigned row=0;row<aggregate.size();++row) {
      const auto bucket=row/baseCells;
      layers<<push<<'\t'<<(bucket?"lateral":"downstream")<<'\t'<<row%baseCells;
      for(unsigned field=0;field<NFields;++field) {
        const Count n=aggregate[row][field];
        layers<<'\t'<<n;
        region[bucket][field]+=n;
        all[field]+=n;
      }
      layers<<'\n';
    }
    layers.flush();
    // Downstream spans two x layers of 16^2 cells. For the lateral
    // extension there are ten additional layers with 16^2 - 12^2 cells.
    Expect(region[0][Cells]==512 && region[1][Cells]==1120 &&
           all[Selected]==(combined?1632u:512u) && all[Before]==all[After]+global.removed &&
           (combined || region[1][After]==region[1][Before]) &&
           (enabled ? all[Triggered]==all[Active]+all[Idle] :
            !totalDraws && !global.removed && !global.refused && !all[Active] && !all[Idle]),
           "wind: invalid geographic census");
    summary<<push<<'\t'<<enabled<<'\t'<<i.before<<'\t'<<i.after<<'\t'<<i.arrivals
           <<'\t'<<e.before<<'\t'<<e.after<<'\t'<<e.arrivals
           <<'\t'<<i.weightBefore<<'\t'<<i.weightAfter<<'\t'<<e.weightBefore<<'\t'<<e.weightAfter
           <<'\t'<<region[0][Before]<<'\t'<<region[0][After]
           <<'\t'<<region[1][Before]<<'\t'<<region[1][After]
           <<'\t'<<all[Selected]<<'\t'<<all[Triggered]<<'\t'<<all[Idle]
           <<'\t'<<global.removed<<'\t'<<global.refused<<'\t'<<totalDraws<<'\t'<<all[Active];
    for(const auto value:peak) summary<<'\t'<<value;
    summary<<std::endl;
  }

public:
  // Called only after the physical sphere and its uniform centre store
  // have been initialized. Read replicated tree geometry, never a remote
  // block, field or list. The transient trace map dies before launch.
  void BindSphere(double radius) {
    namespace Store=PIC::FieldSolver::Electromagnetic::ECSIM::InsulatingBodyCharge;
    try {
      Expect(!sphere && !lastPush && Store::Enabled() && Store::initialized &&
             Store::regionRequested,"wind: missing or duplicate sphere setup");
      constexpr int cells[]{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
      for(int d=0;d<3;++d)
        Expect(Store::spacing[d]==h/2 && Store::origin[d]==centre-patch &&
               Store::regionUpper[d]==centre+patch,"wind: incompatible contact lattice");
      std::vector<TraceGrid::Leaf> leaves;
      for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
        if(!b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
        const double width=(b->xmax[0]-b->xmin[0])/cells[0];
        Expect(width==h || width==h/2,"wind: invalid sphere grid width");
        const int size=width==h?2:1;
        TraceGrid::Point lower{};
        for(int d=0;d<3;++d) {
          Expect(b->xmin[d]>=0 && b->xmax[d]<=4 && b->xmax[d]-b->xmin[d]==width*cells[d],
                 "wind: invalid sphere grid extent");
          lower[d]=int(b->xmin[d]/(h/2));
          Expect(lower[d]*(h/2)==b->xmin[d],"wind: off-grid sphere block");
        }
        for(int k=0;k<cells[2];++k) for(int j=0;j<cells[1];++j) for(int i=0;i<cells[0];++i)
          leaves.push_back({{lower[0]+i*size,lower[1]+j*size,lower[2]+k*size},size});
      }
      sphere=std::make_unique<SphereMask>(radius,leaves);
      revision=PIC::Mesh::mesh->nMeshModificationCounter;
      if(!PIC::ThisThread)
        std::puts("WIND_POPULATION_SPHERE cells=7680 protected_store_cells=4096 downstream=512 union=1632");
    } catch(const std::exception& error) {Fatal(0,error.what());}
  }

  OwnerReport Run(const Policy& policy,Count seed,Count push,int ion,int electron,
                  const std::vector<long>& arrivals,bool enabled) {
    try {
      const double start=MPI_Wtime();
      Expect(SupportedPolicy(policy) && push==lastPush+1 && PIC::nTotalSpecies==2 &&
             ion>=0 && ion<2 && electron==1-ion,"wind: unexpected policy, species or clock");
      Expect(!sphere || revision==PIC::Mesh::mesh->nMeshModificationCounter,
             "wind: changed sphere stencil geometry");
      // A fixed policy and geometry define the random experiment. A
      // single-sweep impulse can switch from enabled to census-only. The
      // physical push counter still advances even in OFF. Never
      // compare an owner-local tree modification counter across ranks.
      const bool combined=policy.scope==Scope::DownstreamLateralCoarse;
      Count signature[]{seed,push,Count(combined),Count(ion),Count(enabled)};
      // Even ranks with no downstream cells must enter the same branch.
      // Disagreement here would change the collective sequence below.
      MPI_Allreduce(MPI_IN_PLACE,signature,5,MPI_UINT64_T,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
      if(signature[0]!=seed || signature[1]!=push || signature[2]!=Count(combined) ||
         signature[3]!=Count(ion) || signature[4]!=Count(enabled)) Fatal(push,"rank disagreement");
      const auto localRevision=PIC::Mesh::mesh->nMeshModificationCounter;
      if(!lastPush) {
        Begin();
        initialSeed=seed;
        initialIon=ion;
        initialCombined=combined;
        revision=localRevision;
      }
      Expect(seed==initialSeed && ion==initialIon && combined==initialCombined &&
             revision==localRevision,"wind: changed setup");
      OwnerRequest request;
      request.step={push,1,1,push-1};
      request.localMeshRevision=localRevision;
      request.configuration=seed;
      request.mode=enabled?OwnerMode::IsolatedCommit:OwnerMode::Shadow;
      request.exchangeComplete=request.claimsComplete=true;
      // Every accepted group consumes 16 originals and creates 15 new
      // identities in their existing slots. No original can be selected
      // twice in a push. This bound is local and does not reserve slots.
      request.maxOperands=2*std::size_t(PB::GetAllPartNum());
      request.arrivals.reserve(arrivals.size());
      for(const auto slot:arrivals)
        request.arrivals.push_back({push,push-1,request.arrivals.size()+1,slot});
      SelectionContext mesh;
      mesh.ion=ion;
      mesh.electron=electron;
      mesh.centralPatch=true;
      mesh.origin.fill(centre);
      mesh.halfWidth=patch;
      mesh.coarseWidth=h;
      mesh.windX=-1; // direction only. The wind adapter checks the physical U_x.
      Planner planner(policy,mesh,request,seed,enabled,sphere.get());
      auto report=enabled ? owners.Run(request,planner) : Observe(request,planner,ion);
      if(report.error!=OwnerError::None || report.committed!=enabled) {
        std::fprintf(stderr,"population owner error global=%d local=%d\n",
                     int(report.error),int(report.localError));
        Fatal(push,"owner preparation failed");
      }
      audit.BeginStep();
      for(const auto& cell:planner.changed) Verify(cell,ion,push);
      RecordStep(report,planner,enabled,combined,ion,electron,MPI_Wtime()-start);
      lastPush=push;
      return report;
    } catch(const std::exception& e) {
      Fatal(push,e.what());
    } catch(...) {
      Fatal(push,"unexpected wind adapter error");
    }
  }
};
}
