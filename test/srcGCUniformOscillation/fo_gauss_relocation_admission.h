#pragma once

namespace FullOrbitGaussRelocation {
// A signed movable marker of weight one and a passive marker of opposite
// charge determine the request through the actual ECSIM charge deposition.
// Keep E zero and both recorded charge levels equal. The uniform guide B
// does not enter this prescribed-snapshot correction. A one-axis
// perturbation within an open CIC interval then gives exactly
//
//   b = -(eta/gamma) rho,     rho V = q [S(X) - w_s S(X+d)].
//
// The two normalizations below are numerical test budgets in NORM density
// times sqrt(cell volume). They do not estimate a wake or a body's tolerance.
inline bool AdmissionFixture(const std::string& mode) {
  return mode=="admit-layer" || mode=="absolute-veto" || mode=="absolute-allow" ||
         mode=="endpoint-veto" || mode=="budget-rank" || mode=="budget-dual";
}

inline int CheckAdmission(const std::string& mode,int movable) {
  namespace Trial=FS::GaussTrial;
  const bool imbalanced=mode=="absolute-veto" || mode=="absolute-allow";
  const bool nonlinear=mode=="endpoint-veto";
  const bool refused=mode=="absolute-veto" || nonlinear;
  const double spectatorWeight=imbalanced ? 1.+1./32768 : 1.;
  Vec initial=nonlinear ? Vec{4.5+1./512,6.75,6.75} : Vec{4.75,6.75,6.75};
  Vec spectator=initial;
  spectator[0]+=nonlinear ? -1./1024 : 1./128;
  const int passive=movable==species[0] ? species[1] : species[0];
  GCorr::Settings cfg;
  cfg.movableSpecies=movable;
  cfg.cadence=dt;
  cfg.calibratedPilot=true;
  cfg.absoluteUnsupported=.01;
  if(nonlinear) cfg.gamma=1./16;
  // Four of the eight touched centres lie on x-index 4. The rest of the
  // section is empty, so a missed active-row exclusion also changes its
  // receipt. A rank-local error must be caught before history is established.
  const double layerLimit=mode=="absolute-veto" || (mode=="budget-rank" && PIC::ThisThread==1) ? 1.e-6 : 1.e-3;
  cfg.strata.push_back({"layer",{4,0,0},{5,cells[1],cells[2]},layerLimit});
  auto particleCount=[&](bool trace,const Vec& activeExpected) {
    int counts[2]{};
    double worst=0.;
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& cell) {
      for(long h=b->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];h>=0;h=PB::GetNext(h)){
        auto* record=PB::GetParticleDataPointer(h);
        Vec x,v;
        PB::GetX(x.data(),record);PB::GetV(v.data(),record);
        int s=PB::GetI(record);
        const bool responsive=s==movable;
        Check((responsive || s==passive) && v==Vec{0,0,responsive ? 1./16 : 2./16},
              "Gauss admission: changed marker identity or velocity");
        const double w=b->block->GetLocalParticleWeight(s)*PB::GetIndividualStatWeightCorrection(record);
        Check(w==(responsive ? 1.:spectatorWeight),"Gauss admission: changed represented charge");
        Check(cell==Index{int(std::floor(x[0])),int(std::floor(x[1])),int(std::floor(x[2]))},
              "Gauss admission: marker in wrong cell");
        const auto& expected=responsive ? activeExpected : spectator;
        if(trace || refused || !responsive) Check(x==expected,"Gauss admission: marker modified before or during a refusal");
        for(int d=0;d<3;++d) worst=std::max(worst,std::abs(x[d]-expected[d]));
        ++counts[responsive ? 0:1];
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&worst,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    Check(counts[0]==1 && counts[1]==1 && worst<=2.e-11,"Gauss admission: lost, duplicated or misplaced marker");
  };
  for(int t=0;t<2;++t){
    Vec x=t ? spectator:initial,v{0,0,(t+1.)/16};
    int s=t ? passive:movable;
    auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
    if(b->Thread!=PIC::ThisThread) continue;
    double w=(t ? spectatorWeight:1.)/b->block->GetLocalParticleWeight(s);
    PB::InitiateParticle(x.data(),v.data(),&w,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
  }
  particleCount(true,initial);
  if(mode=="budget-rank" || mode=="budget-dual"){
    Check(mode!="budget-rank" || PIC::nTotalThreads>=2,"Gauss admission: budget-rank needs multiple ranks");
    if(!PIC::ThisThread){std::printf("FO_GAUSS_GUARD_ARMED %s intact_markers=2\n",mode.c_str());std::fflush(stdout);}
    if(mode=="budget-dual") FS::DoDivECorrection=true;
    GCorr::Configure(cfg);
    Check(false,"Gauss admission: unsafe configuration accepted");
  }
  GCorr::Configure(cfg);
  GCorr::InitializeHistory();
  GCorr::AdvanceHistory();
  const auto old=FullOrbitGaussProjection::ReadCentre(FS::netChargeOldIndex);
  const auto before=FullOrbitGaussProjection::ReadCentre(FS::netChargeNewIndex);
  const auto event=GCorr::CorrectSnapshot();
  const auto after=FullOrbitGaussProjection::ReadCentre(FS::netChargeNewIndex);
  Check(old==before && old==FullOrbitGaussProjection::ReadCentre(FS::netChargeOldIndex),
        "Gauss admission: damaged charge history");
  if(refused) Check(before==after,"Gauss admission: refusal modified live charge");
  const std::string expectedStatus=nonlinear ? "line-search-refusal" : (refused ? "pilot-refusal":"applied");
  Check(event.status==expectedStatus && event.linearChange.size()==before.size(),
        "Gauss admission: wrong refusal stage or missing tangent");
  // At X's fractions (1/4,1/4,1/4), solve the independent 3x3 Gram system
  // (D^t D)u=D^t b, D=dS/dX. For spectator weight 1+2^-15 it gives these
  // rational displacements. The layer and global unresolved fractions are
  // 0.001835 and 0.001652; both are well within the 0.05 relative ceiling.
  // Thus switching ONLY the layer absolute allowance must reverse the verdict.
  Vec dx=imbalanced ? Vec{5730575./748683264,-125./23396352,-125./23396352} :
                       Vec{(cfg.eta/cfg.gamma)*(spectator[0]-initial[0]),0,0};
  const double q=std::abs(FS::Units::ParticleChargeMass(movable).qGaussian);
  double global2=0,layer2=0;
  for(int j=0;j<CellCount();++j) {
    const double remainder=-cfg.eta/cfg.gamma*before[j]-event.linearChange[j];
    global2+=remainder*remainder;
    if(j%cells[0]==4) layer2+=remainder*remainder;
  }
  Check(std::abs(std::sqrt(global2)-(imbalanced ? q*1.1175086538785988e-5:0.))<=2.e-11 &&
        std::abs(std::sqrt(layer2)-(imbalanced ? q*8.758628434229298e-6:0.))<=2.e-11,
        "Gauss admission: linear image disagrees with independent Gram projection");
  if(nonlinear) {
    // The tangent predicts -1/128. At full length it passes the centre knot
    // by 3/512. The production endpoint's charge consequently differs from
    // the linear request. Every shorter step undershoots the full request.
    // Test the *actual* reason for each refusal; an unsafe routing endpoint,
    // negative progress or a kernel failure cannot satisfy this control.
    Check(event.trials.attempts.size()==7,"Gauss admission: incomplete endpoint line search");
    for(size_t j=0;j<event.trials.attempts.size();++j){
      const auto& a=event.trials.attempts[j];
      Check(a.scale==std::ldexp(1.,-int(j)) && a.work.geometry && !a.work.material &&
            a.work.predicted.lo>0 && a.verdict==Trial::Verdict::MaterialBudget,
            "Gauss admission: endpoint material veto not enforced at each trial");
    }
  } else if(refused) Check(event.trials.attempts.empty(),"Gauss admission: regional linear veto reached line search");
  else Check(event.trials.attempts.size()==1 && event.trials.accepted() && event.scale==1 && event.trials.attempts[0].work.actual.lo>0,
             "Gauss admission: expected first trial to commit a measurable correction");
  Vec expected=initial;
  if(!refused) for(int d=0;d<3;++d) expected[d]+=dx[d];
  particleCount(false,expected);
  if(!PIC::ThisThread) std::printf("FO_GAUSS_ADMISSION %s ranks=%d status=%s linear_remaining=%.17g layer_remaining=%.17g trials=%zu intact_markers=2\n",
      mode.c_str(),PIC::nTotalThreads,event.status.c_str(),std::sqrt(global2),std::sqrt(layer2),event.trials.attempts.size());
  MPI_Finalize();return 0;
}
}
