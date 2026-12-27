#pragma once
#include "ecsim/amr_policy_input.h"
#include "particle_population/population_selection.h"
#include <random>

// PC1 to PC3 development bridge. This compact mesh has a refined octant,
// not a centred wind patch. Use the diagnostic coarse mask and no body.
// Shadow followed by isolated commit exercises actual owner lists without
// adding any resampling hook to the production timestep.
namespace LinkedPopulationPolicy {
namespace P=PIC::ParticlePopulation;
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
namespace A=E::AMRPolicies;

// Independently redeposit the actual owner bytes on the populated coarse
// cell [6,7)^3. Include the protected arrival. Unlike the planner's tuple
// test this also checks the list surgery and the stored weight correction.
// A species' physical charge and block weight multiply every contribution
// equally here, so this comparison is in units of one base-weight ion.
// Rows 8..10 additionally measure the three diagonal raw second moments
// in solver velocity units. Given conserved mass and bulk momentum these
// fix the three diagonal thermal pressures for the entire coarse cell.
inline std::array<long double,11> StoredMoments(const long* head,int ion) {
  std::array<long double,11> totals{};
  if(head) for(long slot=*head;slot!=-1;slot=PB::GetNext(slot)) {
    if(int(PB::GetI(slot))!=ion) continue;
    P::Vec x{},v{};
    PB::GetX(x.data(),slot);
    PB::GetV(v.data(),slot);
    const auto w=PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(slot));
    if(!std::isfinite(w) || w<=0) Fail("invalid stored charge weight");
    for(unsigned c=0;c<8;++c) {
      long double q=w;
      for(int d=0;d<3;++d) {
        if(!(x[d]>=6 && x[d]<7)) Fail("stored charge outside coarse fixture cell");
        q*=(c&(1u<<d)) ? x[d]-6.L : 7.L-x[d];
      }
      totals[c]+=q;
    }
    for(int d=0;d<3;++d) {
      if(!std::isfinite(v[d])) Fail("invalid stored charge velocity");
      totals[8+d]+=static_cast<long double>(w)*v[d]*v[d];
    }
  }
  return totals;
}

inline void Run(const char* path) {
  namespace Input=AMPS::Input;
  A::Settings cfg;
  int valid=1;
  if(!PIC::ThisThread) {
    Input::Document doc;
    auto status=Input::ParseFile(path,&doc);
    if(status.ok() && (doc.root.blocks.size()!=1 || !doc.root.assignments.empty()))
      status=Input::Status::Error("population fixture requires exactly one AMR block");
    if(status.ok()) status=A::ParseBlock(doc.root.blocks.front(),cfg);
    if(!status.ok()) { std::fprintf(stderr,"%s\n",status.message.c_str()); valid=0; }
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if(!valid) Fail("population policy parse failure");
  A::BroadcastSettings(cfg);
  const auto& p=cfg.adaptive;
  // These checks constrain the test and its oracle. Arbitrary user input
  // must not grant access to an isolated list transaction in a live run.
  if(cfg.population!=A::Population::Adaptive || p.action!=P::Action::MergeOnly ||
     p.species!=P::Species::Ions || p.scope!=P::Scope::Coarse ||
     p.baseParticlesPerCell!=27 || p.targetPolicy!=P::TargetPolicy::Level ||
     (p.backend==P::Backend::PhaseSpace && p.mergeMethod!=P::MergeMethod::Fast &&
      !P::ChargeConstrained(p.mergeMethod)) ||
     (p.backend==P::Backend::Amps && p.locality!=P::Locality::Legacy) ||
     PIC::nTotalSpecies!=2 || PB::GetMaxNPart()<400)
    Fail("population policy fixture requires coarse ion merge and at least 400 slots");
  P::SelectionContext mapping;
  for(int s=0;s<PIC::nTotalSpecies;++s) {
    const auto q=PIC::MolecularData::GetElectricCharge(s);
    if(q>0) mapping.ion=s;
    if(q<0) mapping.electron=s;
  }
  if(mapping.ion<0 || mapping.electron<0) Fail("unresolved charged species");
  PIC::GYROKINETIC::SetGuidingCenterAllSpecies(false);
  E::DoDivECorrection=false;
  E::ParticleWeightTransport::Select(true,cfg.exchange==A::Exchange::Neighbors);
  for(unsigned i=0;i<PIC::DomainBlockDecomposition::nLocalBlocks;++i) {
    auto* b=PIC::DomainBlockDecomposition::BlockTable[i];
    if(!b->block || b->Thread!=PIC::ThisThread || !b->IsUsedInCalculationFlag || b->IsGhostNodeFlag) continue;
    b->block->SetLocalParticleWeight(2.5,mapping.ion);
    b->block->SetLocalParticleWeight(3.5,mapping.electron);
  }
  P::OwnerRequest request;
  request.step={1,1,1,0};
  request.localMeshRevision=PIC::Mesh::mesh->nMeshModificationCounter;
  request.configuration=std::stoull(A::PopulationDigest(cfg).substr(0,16),nullptr,16);
  request.exchangeComplete=request.claimsComplete=true;
  request.maxOperands=8192;
  constexpr std::uint64_t seed=8054;
  const long* coarseHead=nullptr;
  // Independent loading stream. Build both sites from global identities
  // in the cube [0,8)^3, with 64 markers per species. The separate 65th
  // proton at each site represents a successful arrival at this push.
  // The selector may only touch the 64 original coarse protons.
  for(int site=0;site<2;++site) {
    P::Vec x{};
    x.fill(site?1.25:6.5);
    const double h=site?.5:1.;
    auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
    if(!b) Fail("missing fixture site");
    if(b->Thread!=PIC::ThisThread) continue;
    int i,j,k;
    if(PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,b,false)<0) Fail("invalid fixture cell");
    long& head=b->block->FirstCellParticleTable[i+4*(j+4*k)];
    if(site==0) coarseHead=&head;
    for(int s=0;s<2;++s) {
      std::mt19937 rng(static_cast<unsigned>(seed+site*2+s));
      auto unit=[&] {return (rng()+.5)*0x1p-32;};
      for(int n=0;n<64+(s==mapping.ion);++n) {
        P::Vec position=x,v;
        for(int d=0;d<3;++d) {
          position[d]+=h*.9*(unit()-.5);
          v[d]=(unit()+unit()+unit()-1.5)/8;
        }
        const long slot=LinkedPopulationOwner::Insert(head,position,s);
        PB::SetV(v.data(),slot);
        if(n==64) request.arrivals.push_back({1,0,std::uint64_t(site),slot});
      }
    }
  }
  const auto before=StoredMoments(coarseHead,mapping.ion);
  P::OwnerController controller;
  LinkedPopulationOwner::Snapshot initial;
  P::BodyFreePlanner preview(p,mapping,request,seed);
  auto shadow=controller.Run(request,preview);
  initial.Unchanged();
  if(shadow.error!=P::OwnerError::None || shadow.committed) Fail("invalid population policy shadow");
  request.mode=P::OwnerMode::IsolatedCommit;
  P::BodyFreePlanner commit(p,mapping,request,seed);
  const auto result=controller.Run(request,commit);
  if(result.error!=P::OwnerError::None || !result.committed || result.global.before!=258 ||
     result.global.arrivals!=2 || result.global.added || !result.global.removed ||
     result.global.removed!=shadow.global.removed || preview.counts().draws!=commit.counts().draws)
    Fail("population policy shadow and commit disagree or missing activity");
  if(P::ChargeConstrained(p.mergeMethod)) {
    const auto after=StoredMoments(coarseHead,mapping.ion);
    const int rows=p.mergeMethod==P::MergeMethod::ChargeDiagonal ? 11 : 8;
    for(int c=0;c<rows;++c)
      if(std::abs(before[c]-after[c])>2.e-13L*(before[c]+after[c]))
        Fail("isolated charge merge changed stored corner deposit or kinetic diagonal");
  }
  for(int s=0;s<2;++s) {
    const auto& ledger=result.globalSpecies[s];
    const bool ion=s==mapping.ion;
    const auto lost=ion?result.global.removed:0;
    if(ledger.before!=(ion?130u:128u) || ledger.after+lost!=ledger.before ||
       ledger.arrivals!=(ion?2u:0u) || std::abs(ledger.weightAfter-ledger.weightBefore)>
       2.e-13L*(ledger.weightBefore+ledger.weightAfter)) Fail("population policy per-species ledger");
  }
  // 8^3 parent cells minus 4^3 covered cells. Count each eligible ion
  // cell once. The 512 fine cells and all electrons must stay masked.
  std::uint64_t local[]{commit.counts().selected,commit.counts().masked,commit.counts().draws},totals[3]{};
  MPI_Allreduce(local,totals,3,MPI_UINT64_T,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(totals[0]!=448 || totals[1]!=1472 || !totals[2]) Fail("population mask or keyed draw census");
  if(!PIC::ThisThread)
    std::cout<<"POPULATION_POLICY_PASS "<<A::PopulationReceipt(cfg)<<" seed="<<seed
             <<" eligible_cells="<<totals[0]<<" masked="<<totals[1]<<" draws="<<totals[2]
             <<" removed="<<result.global.removed<<" arrivals="<<result.global.arrivals<<std::endl;
}
}
