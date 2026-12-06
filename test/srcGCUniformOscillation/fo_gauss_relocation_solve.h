#pragma once
#include "ecsim/gauss_correction.h"

namespace FullOrbitGaussRelocation {
namespace GCorr=FS::GaussCorrection;

// Given a movable signed charge q at X and an equal, opposite spectator at
// X+d, rho=q[S(X)-S(X+d)]/V. On one open CIC piece a shift along ONE axis
// is exactly linear even across a particle-bin or block boundary. With E=0
// and both charge levels equal, b=-eta*rho/gamma therefore lies exactly
// in the bounded, row-masked charge derivative's range. With one responsive
// marker and three independent derivative columns, the displacement is
// uniquely eta*d/gamma. This oracle uses analytic hats and the production
// marker load, never the solver's own derivative to generate its input.
inline int SolveBounded(const std::string& mode,int activeSpecies) {
  const bool sphere=mode!="face-solve",dry=mode=="frozen";
  const int passive=activeSpecies==species[0] ? species[1] : species[0];
  GCorr::Settings cfg;cfg.movableSpecies=activeSpecies;cfg.cadence=dt;cfg.protectSphere=sphere;
  cfg.sphereCentre=sphereCenter;cfg.sphereRadius=sphereRadius;
  GCorr::Configure(cfg);
  struct Pair {Vec active;int axis;double perturb;bool frozen;};
  std::vector<Pair> pairs{{{sphere ? 12.-1./256:1.-1./256,sphere ? 7.75:6.75,sphere ? 4.75:6.75},0,1./128,false}};
  // For the chosen protected marker the x=9.5 centre's support box
  // touches the sphere. The x=10.5 rows are outside the protection mask.
  // Before freezing, dS/dy is nonzero on those rows. Freezing this one
  // marker removes all movable support there; keep those rows scored.
  if (sphere) pairs.push_back({{10.25,7.75,4.75},1,dry ? 1./128:0.,true});
  else {
    // In the boundary half-cell the surviving centre-CIC hat is normalized
    // to one along the normal. A tangential charge perturbation has nonzero
    // physical density entirely on the pinned x=0 centre plane, where this
    // pair cannot contribute to the correction. Keep it in both histories
    // and verify that it neither changes nor contaminates the interior row.
    pairs.push_back({{.25,3.75,3.75},1,1./128,true});
  }
  auto charge=FS::Units::ParticleChargeMass(activeSpecies).qGaussian;
  std::vector<double> rho(CellCount()),predicted(CellCount()),unsupported(CellCount());
  auto hats=[&](const Vec& x,double q,std::vector<double>& out){
    Index base;Vec f;
    for(int d=0;d<3;++d){base[d]=int(std::floor(x[d]-.5));f[d]=x[d]-.5-base[d];}
    for(int corner=0;corner<8;++corner){Index row=base;double w=1;
      for(int d=0;d<3;++d){int side=(corner>>d)&1;row[d]=std::clamp(row[d]+side,0,cells[d]-1);w*=side ? f[d]:1-f[d];}
      out[CellID(row)]+=q*w;
    }
  };
  for(size_t n=0;n<pairs.size();++n) {
    const auto& pair=pairs[n];Vec specX=pair.active; specX[pair.axis]+=pair.perturb;
    std::vector<double> part(CellCount());
    hats(pair.active,charge,part);hats(specX,-charge,part);
    for(int j=0;j<CellCount();++j) {
      rho[j]+=part[j];
      // For these two disjoint compact supports the exact scored rows can
      // be enumerated without calling the implementation's body mask.
      int ix=j%cells[0];
      bool scored=ix>0 && (!pair.frozen || ix==10);
      if(scored) (pair.frozen ? unsupported:predicted)[j]-=cfg.eta/cfg.gamma*part[j];
    }
    for(int tag:{0,1}) {
      Vec x=tag ? specX : pair.active, v{0,0,double(2*n+tag+1)/16};
      int s=tag ? passive:activeSpecies;
      auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
      if(node->Thread!=PIC::ThisThread) continue;
      double correction=1./node->block->GetLocalParticleWeight(s);
      PB::InitiateParticle(x.data(),v.data(),&correction,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    }
  }
  GCorr::InitializeHistory();GCorr::AdvanceHistory();
  const auto before=FullOrbitGaussProjection::ReadCentre(FS::netChargeNewIndex);
  const auto old=FullOrbitGaussProjection::ReadCentre(FS::netChargeOldIndex);
  const auto event=GCorr::CorrectSnapshot();
  double p2=0,u2=0,err=0,peak=0;
  for(int j=0;j<CellCount();++j){p2+=predicted[j]*predicted[j];u2+=unsupported[j]*unsupported[j];}
  Check(p2>0 && (!dry || u2>0),"Gauss bounded solve: missing manufactured support or unsupported request");
  const double unreach=std::sqrt(u2/(p2+u2));
  Check(event.status==(dry?"incompatible":"applied") && event.linearChange.size()==rho.size(),
        "Gauss bounded solve: incorrect outcome or missing linear response");
  Check(std::abs(event.unsupported-unreach)<=2.e-11,"Gauss bounded solve: incorrect unsupported norm");
  const auto after=FullOrbitGaussProjection::ReadCentre(FS::netChargeNewIndex);
  Check(old==FullOrbitGaussProjection::ReadCentre(FS::netChargeOldIndex),"Gauss bounded solve: old charge altered");
  if(dry) Check(before==after && event.trials.attempts.empty(),"Gauss bounded solve: refusal changed live charge or tried a move");
  else Check(event.trials.accepted() && event.trials.attempts.size()==1 && event.scale==1.,
             "Gauss bounded solve: expected full-length first trial");
  std::vector<double> finalRho(CellCount());
  for(size_t n=0;n<pairs.size();++n){
    auto p=pairs[n];Vec sv=p.active;sv[p.axis]+=p.perturb;
    if(!dry && !p.frozen) p.active[p.axis]+=cfg.eta/cfg.gamma*p.perturb;
    hats(p.active,charge,finalRho);hats(sv,-charge,finalRho);
  }
  int count=0;
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& c){
    int id=CellID(c);
    for(double e:{old[id]-rho[id],before[id]-rho[id],after[id]-finalRho[id],event.linearChange[id]-predicted[id]}) {
      Check(std::isfinite(e),"Gauss bounded solve: nonfinite density or projection");
      err=std::max(err,std::abs(e));
    }
    // The first responding face layer is x=1; in the sphere case measure
    // the first face of the outer fixture support. Both have a nonzero
    // normal current-density response for the manufactured displacement.
    if(c[0]==(sphere ? 11:1)) peak=std::max(peak,std::abs(event.linearChange[id]));
    for(long h=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];h>=0;h=PB::GetNext(h)){
      Vec x,v;PB::GetV(v.data(),h);PB::GetX(x.data(),h);
      int t=int(v[2]*16)-1;
      Check(t>=0 && t<int(2*pairs.size()),"Gauss bounded solve: invalid particle tag");
      const auto& p=pairs[t/2];Vec truth=p.active;
      if(t%2) truth[p.axis]+=p.perturb;
      else if(!dry && !p.frozen) truth[p.axis]+=cfg.eta/cfg.gamma*p.perturb;
      Check(PB::GetI(h)==(t%2?passive:activeSpecies) && v==Vec{0,0,(t+1.)/16} &&
        Index{int(std::floor(x[0])),int(std::floor(x[1])),int(std::floor(x[2]))}==c,
        "Gauss bounded solve: marker identity, velocity or bin changed");
      if(dry || t%2 || p.frozen) Check(x==truth,"Gauss bounded solve: forbidden position write");
      for(int d=0;d<3;++d) err=std::max(err,std::abs(x[d]-truth[d]));
      ++count;
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&peak,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread) std::printf("FO_GAUSS_BOUNDED_SOLVE %s species=%d ranks=%d status=%s unsupported=%.17g expected=%.17g layer=%.17g error=%.17g\n",
    mode.c_str(),activeSpecies,PIC::nTotalThreads,event.status.c_str(),event.unsupported,unreach,peak,err);
  Check(count==int(2*pairs.size()) && peak>1.e-4 && err<=2.e-11,"Gauss bounded solve: analytical shape/position/layer mismatch");
  MPI_Finalize();return 0;
}
}
