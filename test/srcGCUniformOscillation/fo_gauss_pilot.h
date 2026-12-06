#pragma once
#include "ecsim/gauss_admission.h"
#include "ecsim/gauss_correction.h"

// Development exposure test. A quiet sinusoidal electron velocity perturbation
// on a neutral periodic pair loading excites a real, finite-k plasma response.
// No charge, E field, or correction request is overwritten after launch. The
// normal timestep supplies all 128 requests; the calibration and science
// budgets required for a planetary wake are independent of this experiment.
namespace FullOrbitGaussPilot {
using namespace ApplicationScreen;
namespace Correction=FS::GaussCorrection;
namespace Admission=FS::GaussAdmission;
inline Admission::Pilot coverage;
inline std::map<std::string,int> outcomes;
inline double maxRequest=0.,maxError=0.;
inline void Observe(const Correction::Event& e) {
  Check(std::isfinite(e.fullRequestNorm) && std::isfinite(e.fullRequestError),"pilot: invalid request enclosure");
  const bool resolved=e.fullRequestNorm>e.fullRequestError;
  const bool committed=e.status=="applied" && e.trials.accepted() && e.trials.attempts.back().work.actual.lo>0;
  coverage.Record(resolved,committed);
  ++outcomes[e.status];
  maxRequest=std::max(maxRequest,e.fullRequestNorm); maxError=std::max(maxError,e.fullRequestError);
}
// All moments use represented particles, gathered from unique physical owner
// bins. T/m below is the per-component three-dimensional velocity variance.
// The cold coherent wave contributes to the volume-wide velocity spread; this
// number alone cannot diagnose irreversible numerical heating.
inline void Moments(int cycle) {
  double sums[2][5]{};
  long double norms[2]{};
  FS::ComputeDivE();
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&) {
    const auto* row=Centre(b,i,j,k);
    int index=0;
    for (double gamma:{.5,.51}) {
      const long double r=row[FS::divEIndex]-4*pi*((1-gamma)*row[FS::netChargeOldIndex]+gamma*row[FS::netChargeNewIndex]);
      norms[index++]+=r*r*h*h*h;
    }
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      auto* record=PB::GetParticleDataPointer(p);
      const int sp=PB::GetI(record), s=sp==species[0] ? 0 : 1;
      const double w=b->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(record);
      auto* v=PB::GetV(record);
      sums[s][0]+=w;
      for(int d=0;d<3;++d){sums[s][1+d]+=w*v[d]; sums[s][4]+=w*v[d]*v[d];}
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,sums,10,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,norms,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread){
    std::printf("FO_GAUSS_PILOT_MOMENTS step=%d Rhalf=%.17Lg Rgamma=%.17Lg",cycle,std::sqrt(norms[0]),std::sqrt(norms[1]));
    for(int s=0;s<2;++s) {
      const double w=sums[s][0];
      Check(w>0,"pilot: missing species");
      double variance=sums[s][4]/w;
      for(int d=0;d<3;++d) variance-=std::pow(sums[s][d+1]/w,2);
      std::printf(" s%d_W=%.17g ux=%.17g uy=%.17g uz=%.17g variance=%.17g",s,w,sums[s][1]/w,sums[s][2]/w,sums[s][3]/w,variance/3.);
    }
    std::putchar('\n');
  }
}
inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check((argc==5 || argc==7) && periodicScreen,
        "usage: periodic 4-cell blocks --fo-gauss-pilot electron|ion on|off phase0|phase1 [uniform|taper base|half-dt|half-h]");
  const std::string which=argv[2],mode=argv[3],phase=argv[4];
  Check((which=="electron" || which=="ion") && (mode=="on" || mode=="off") &&
        (phase=="phase0" || phase=="phase1"),"unknown pilot setting");
  const std::string density=argc==7 ? argv[5] : "uniform";
  const std::string refinement=argc==7 ? argv[6] : "base";
  Check((density=="uniform" || density=="taper") &&
        (refinement=="base" || refinement=="half-dt" || refinement=="half-h"),"unknown pilot refinement");
  const int n=refinement=="half-h" ? 16 : 8;
  const double spacing=8./n, interval=refinement=="half-dt" ? .0625 : .125;
  const int physicalSteps=refinement=="half-dt" ? 256 : 128;
  // The periodic AMPS mesh adds one image block at either end. Four
  // physical blocks plus two image blocks cannot tile the dyadic root.
  // Double cells per block at h/2 to preserve the physical box exactly.
  const int perBlock=n/2;
  Check(blockCells==Index{perBlock,perBlock,perBlock},"pilot: compile two physical blocks per dimension");
  FullOrbitSparse::Initialize("rest",{n,n,n},spacing,interval);
  int physicalCells=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index&) {
    for(int d=0;d<3;++d)
      Check((block->xmax[d]-block->xmin[d])/blockCells[d]==spacing,"pilot: actual cell width mismatch");
    ++physicalCells;
  });
  MPI_Allreduce(MPI_IN_PLACE,&physicalCells,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(physicalCells==n*n*n,"pilot: incorrect physical cell count");
  const bool enabled=mode=="on";
  const int active=species[which=="electron" ? 0 : 1];
  ForOwnedCells([&](Block* b,int,int,int,const Index& c) {
    Vec x{(c[0]+.75)*h,(c[1]+.75)*h,(c[2]+.75)*h};
    // Fixed 8-unit domain and profile sampled at the actual particle
    // positions. Scale each marker by V so a grid refinement keeps the
    // same physical density. A one-unit-wide central region is empty.
    const double relativeDensity=density=="taper" ? std::clamp(std::abs(x[0]-4.)-.5,0.,1.) : 1.;
    if(relativeDensity==0) return;
    for(int sp:species) {
      Vec v{};
      if(sp==species[0]) v[0]=std::cos(2*pi*(x[0]/8.+(phase=="phase0" ? 0. : 1./16)))/128.;
      double w=(relativeDensity*h*h*h/16.)/b->block->GetLocalParticleWeight(sp);
      PB::InitiateParticle(x.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
    }
  });
  if (enabled) {
    Correction::Settings cfg;
    cfg.movableSpecies=active; cfg.cadence=.125;
    Correction::Configure(cfg); Correction::InitializeHistory(); Correction::observeEvent=Observe;
  } else { FS::ComputeNetCharge(false); FS::UpdateOldNetCharge(); }
  Moments(0);
  for(int t=1;t<=physicalSteps;++t) {
    PIC::TimeStep();
    if(!enabled) FS::ComputeNetCharge(true);
    Moments(t);
  }
  const bool qualified=coverage.Qualified();
  Check(!enabled || (!coverage.invalid && coverage.scheduled==128),"pilot: inconsistent or missing event witness");
  if(!PIC::ThisThread) {
    std::printf("FO_GAUSS_PILOT_V1 species=%s arm=%s phase=%s ranks=%d steps=%d scheduled=%zu resolved=%zu commits=%zu maxRequest=%.17g maxRequestError=%.17g exposure=%s\n",
       which.c_str(),mode.c_str(),phase.c_str(),PIC::nTotalThreads,physicalSteps,coverage.scheduled,coverage.requested,coverage.accepted,maxRequest,maxError,
       !enabled ? "control" : qualified ? "met" : "insufficient");
    std::printf("FO_GAUSS_REFINEMENT density=%s mesh=%d spacing=%.17g dt=%.17g cadence=.125 duration=16\n",density.c_str(),n,h,dt);
    for(const auto& e:outcomes) std::printf("FO_GAUSS_PILOT_OUTCOME %s %d\n",e.first.c_str(),e.second);
  }
  MPI_Finalize();
  return 0; // insufficient exposure is SKIPPED for efficacy, never a numerical pass
}
}
