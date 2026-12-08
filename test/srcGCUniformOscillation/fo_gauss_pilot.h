#pragma once
#include "ecsim/gauss_admission.h"
#include "ecsim/gauss_correction.h"
#include "ecsim/magnetic_diffusion.h"
#include "fo_gauss_box_direction.h"
#include "fo_gauss_history.h"
#include "fo_gauss_ampere.h"
#include "fo_gauss_taper_field.h"
#include "fo_gauss_taper_paths.h"
#include <cstdint>
#include <fstream>

// Development exposure test. A quiet sinusoidal electron velocity perturbation
// on a neutral periodic pair loading excites a real, finite-k plasma response.
// The normal timestep supplies all 128 requests. Its optional paired
// field-intervention diagnostic acts only on integer E after each push.
// Calibration and planetary science budgets are independent of the fixture.
namespace FullOrbitGaussPilot {
using namespace ApplicationScreen;
namespace Correction=FS::GaussCorrection;
namespace Admission=FS::GaussAdmission;
inline Admission::Pilot coverage;
inline std::map<std::string,int> outcomes;
inline double maxRequest=0.,maxError=0.;
// Stratum edges in half-length units. Both the 16^3 and 32^3 mesh
// put cell faces at these positions, so changing h does not move a
// physical stratum or count a cut cell in two budgets.
inline constexpr std::array<int,6> TaperCutsInHalfUnits{0,5,7,9,11,16};
inline constexpr std::array<const char*,5> TaperStrata{
    "left-bulk","left-flank","central-gap","right-flank","right-bulk"};
inline std::ofstream linearCentres,linearMarkers;
inline constexpr std::array<std::uint64_t,9> AuditSteps{1,16,32,48,64,80,96,112,128};

// A diagnostic of the already-frozen exposure run. Neither the capture
// times nor the correction admission decision depend on the audit data.
// The fields describe the request in density units and the uncapped image
// of A, with A = d(rho)/d(x) after charge-metric scaling. Marker positions
// and directions use the solver's normalized length. Charges are signed
// represented charges, including the local particle weight. A field file
// exists only on rank zero; particle files contain only unique local owners.
// Spell out the scalar layout so the Python side need not match C++ padding.
inline void WriteLinearAudit(const Correction::LinearAudit& audit) {
  const std::uint64_t step=coverage.scheduled+1;
  // Preserve the nine-frame binary replay format. The additional step-99
  // witness uses the same scalar layout in dedicated one-frame files, so the
  // existing independent nine-frame readers keep their exact contract.
  const bool extra=FullOrbitGaussHistory::enabled && step==FullOrbitGaussHistory::witnessStep;
  if (!extra && std::find(AuditSteps.begin(),AuditSteps.end(),step)==AuditSteps.end()) return;
  std::ofstream extraCentre,extraMarkers;
  if(extra){
    if(!PIC::ThisThread) extraCentre.open("gauss-99-centres.bin",FullOrbitGaussHistory::binary);
    extraMarkers.open("gauss-99-markers-r"+std::to_string(PIC::ThisThread)+".bin",FullOrbitGaussHistory::binary);
    FullOrbitGaussHistory::AllMarkers();
  }
  auto& centres=extra ? extraCentre : linearCentres;
  auto& markers=extra ? extraMarkers : linearMarkers;
  auto write=[](std::ofstream& stream,const auto& value) {
    stream.write(reinterpret_cast<const char*>(&value),sizeof(value));
  };
  if (!PIC::ThisThread) {
    write(centres,step);
    for(double x:audit.request) write(centres,x);
    for(double x:audit.solution.linearChange) write(centres,x);
    for(int active:audit.active) write(centres,std::uint8_t(active!=0));
    Check(bool(centres),"pilot: failed writing tangent centre state");
  }
  const std::uint64_t count=audit.markers.size();
  Check(count==audit.solution.displacement.size(),"pilot: tangent directions do not match marker order");
  write(markers,step);
  write(markers,count);
  for(size_t i=0;i<count;++i) {
    for(double x:audit.markers[i].position) write(markers,x);
    write(markers,audit.markers[i].charge);
    for(double x:audit.solution.displacement[i]) write(markers,x);
  }
  Check(bool(markers),"pilot: failed writing tangent marker state");
  if(extra){
    extraMarkers.close();
    if(!PIC::ThisThread) extraCentre.close();
    Check(extraMarkers && (PIC::ThisThread || extraCentre),"pilot: failed to close step-99 witness");
  }
}
inline void Observe(const Correction::Event& e) {
  Check(std::isfinite(e.fullRequestNorm) && std::isfinite(e.fullRequestError),"pilot: invalid request enclosure");
  const bool resolved=e.fullRequestNorm>e.fullRequestError;
  const bool committed=e.status=="applied" && e.trials.accepted() && e.trials.attempts.back().work.actual.lo>0;
  coverage.Record(resolved,committed);
  ++outcomes[e.status];
  maxRequest=std::max(maxRequest,e.fullRequestNorm); maxError=std::max(maxError,e.fullRequestError);
  if (!PIC::ThisThread) std::printf("FO_GAUSS_PILOT_REQUEST event=%zu norm=%.17g error=%.17g committed=%d\n",
      coverage.scheduled,e.fullRequestNorm,e.fullRequestError,int(committed));
}
// All moments use represented particles, gathered from unique physical owner
// bins. T/m below is the per-component three-dimensional velocity variance.
// The cold coherent wave contributes to the volume-wide velocity spread; this
// number alone cannot diagnose irreversible numerical heating.
inline void Moments(int cycle,bool saveRequest,std::ofstream& request,double eta,double gamma) {
  double sums[2][5]{};
  long double norms[2]{};
  std::vector<double> requestDensity(saveRequest ? CellCount() : 0);
  FS::ComputeDivE();
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& c) {
    const auto* row=Centre(b,i,j,k);
    int index=0;
    for (double gamma:{.5,.51}) {
      const long double r=row[FS::divEIndex]-4*pi*((1-gamma)*row[FS::netChargeOldIndex]+gamma*row[FS::netChargeNewIndex]);
      norms[index++]+=r*r*h*h*h;
    }
    // In Gaussian solver units, the density request b = eta R_gamma /
    // (4 pi gamma) has the same sign and units as the requested change
    // of the new centre charge. OFF advances both charge time levels
    // after each physical push. Write the canonical x-fastest lattice to
    // compare the local OFF requests with matched marker quadrature.
    if (saveRequest) requestDensity[c[0]+cells[0]*(c[1]+cells[1]*c[2])]=
        eta*(row[FS::divEIndex]/(4*pi)-(1-gamma)*row[FS::netChargeOldIndex]-
            gamma*row[FS::netChargeNewIndex])/gamma;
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
  if (saveRequest) {
    MPI_Allreduce(MPI_IN_PLACE,requestDensity.data(),CellCount(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) {
      request.write(reinterpret_cast<const char*>(requestDensity.data()),sizeof(double)*requestDensity.size());
      Check(bool(request),"pilot: could not write centre density request");
    }
  }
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
  Check((argc==5 || argc>=7) && periodicScreen,
        "usage: --fo-gauss-pilot electron|ion on|off phase0|phase1|phase2 [uniform|taper base|half-dt|half-h|half-h-dt|quarter-h [--write-requests [--double-axial-quadrature] | --calibrated B_domain B_left B_left_flank B_gap B_right_flank B_right [--audit-linear] [--double-axial-quadrature] [--box-direction] [--source-history]]]");
  const std::string which=argv[2],mode=argv[3],phase=argv[4];
  Check((which=="electron" || which=="ion") && (mode=="on" || mode=="off") &&
        (phase=="phase0" || phase=="phase1" || phase=="phase2"),"unknown pilot setting");
  const std::string density=argc>=7 ? argv[5] : "uniform";
  const std::string refinement=argc>=7 ? argv[6] : "base";
  Check((density=="uniform" || density=="taper") &&
        (refinement=="base" || refinement=="half-dt" || refinement=="half-h" ||
         refinement=="half-h-dt" || refinement=="quarter-h"),"unknown pilot refinement");
  const bool halfTime=refinement=="half-dt" || refinement=="half-h-dt";
  const int n=refinement=="quarter-h" ? 32 : (refinement=="half-h" || refinement=="half-h-dt") ? 16 : 8;
  const double spacing=8./n, interval=halfTime ? .0625 : .125;
  const int physicalSteps=halfTime ? 256 : 128;
  const bool enabled=mode=="on";
  bool saveRequest=false,auditLinear=false,boxDirection=false;
  int quadrature=1;
  Correction::Settings cfg;
  if (argc>7) {
    Check(density=="taper" && (n==16 || n==32),"pilot: calibrated diagnostics require the 16^3 or 32^3 taper");
    const std::string option=argv[7];
    if (!enabled && option=="--write-requests") {
      saveRequest=true;
      Check(argc==8 || (argc==9 && std::string(argv[8])=="--double-axial-quadrature"),
          "pilot: invalid OFF calibration arguments");
      quadrature=argc==9 ? 2 : 1;
    } else {
      Check(enabled && phase=="phase2" && option=="--calibrated" && argc>=14 && argc<=18,
          "pilot: invalid calibrated exposure arguments");
      // Use the same particle quadrature in the correction-off and
      // correction-on arms. The phase still separates the exposed runs
      // from the phases used to set the absolute refusal allowances.
      for (int argument=14;argument<argc;++argument) {
        const std::string flag=argv[argument];
        if (flag=="--audit-linear" && !auditLinear) auditLinear=true;
        else if (flag=="--box-direction" && !boxDirection) boxDirection=true;
        else if (flag=="--source-history" && !FullOrbitGaussHistory::enabled) FullOrbitGaussHistory::enabled=true;
        else if (flag=="--double-axial-quadrature" && quadrature==1) quadrature=2;
        else Check(false,"pilot: unknown or repeated calibrated option");
      }
      auto budget=[](const char* argument) {
        char* end=nullptr;
        const double value=std::strtod(argument,&end);
        Check(end!=argument && *end=='\0' && std::isfinite(value) && value>0.,
            "pilot: budget must be a finite positive density norm");
        return value;
      };
      cfg.calibratedPilot=true;
      cfg.absoluteUnsupported=budget(argv[8]);
      const int cellsPerHalfUnit=n/16;
      for (size_t r=0;r<TaperStrata.size();++r)
        cfg.strata.push_back({TaperStrata[r],{cellsPerHalfUnit*TaperCutsInHalfUnits[r],0,0},
            {cellsPerHalfUnit*TaperCutsInHalfUnits[r+1],n,n},budget(argv[9+r])});
    }
  }
  // The periodic AMPS mesh adds one image block at either end. Four
  // physical blocks plus two image blocks cannot tile the dyadic root.
  // Scale cells per block with the resolution to preserve the physical box
  // and the periodic image topology exactly. The time step is unchanged
  // for spatial refinement, and the displacement cap remains 1/64 cell.
  const int perBlock=n/2;
  const char* paths=std::getenv("AMPS_GAUSS_TAPER_PATHS");
  const char* diagnose=std::getenv("AMPS_GAUSS_AMPERE_AUDIT");
  const char* field=std::getenv("AMPS_GAUSS_TAPER_FIELD");
  // Both refinements are opt-in comparisons of the unaltered taper deck.
  // Keep the existing regional correction audit tied to its original mesh.
  Check(refinement!="half-h-dt" || field,"pilot: half-h-dt requires the field projection control");
  const bool auditMesh=n==16 || (field && n==32);
  namespace TaperField=FullOrbitGaussTaperField;
  if(field) {
    const std::string arm=field;
    Check(paths && (arm=="native" || arm=="projected"),"field projection: select native or projected with taper paths");
    TaperField::mode=arm=="native" ? TaperField::Mode::Native : TaperField::Mode::Projected;
  }
  const int options[]{diagnose!=nullptr,paths!=nullptr,field!=nullptr,
      TaperField::mode==TaperField::Mode::Projected};
  int participating[4]{};
  MPI_Allreduce(options,participating,4,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for(int count:participating)
    Check(!count || count==PIC::nTotalThreads,"Gauss probe: ranks disagree on diagnostic options");
  if(paths) {
    Check(std::string(paths)=="1" && diagnose && !enabled && saveRequest &&
        which=="electron" && phase=="phase2" && density=="taper" && auditMesh && quadrature==1,
        "taper trajectories: requires frozen OFF arm with Ampere audit");
    FullOrbitGaussTaperPaths::Reserve();
  }
  Check(!FullOrbitGaussHistory::enabled || (auditLinear && n==16 && quadrature==1 && which=="electron"),
        "pilot history: calibrated 16^3 Q1 electron pilot with linear audit required");
  Check(blockCells==Index{perBlock,perBlock,perBlock},"pilot: compile two physical blocks per dimension");
  Check(!FS::MagneticDiffusion::Enabled(),"pilot: expected magnetic diffusion off");
  FullOrbitSparse::Initialize("rest",{n,n,n},spacing,interval);
  int physicalCells=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index&) {
    for(int d=0;d<3;++d)
      Check((block->xmax[d]-block->xmin[d])/blockCells[d]==spacing,"pilot: actual cell width mismatch");
    ++physicalCells;
  });
  MPI_Allreduce(MPI_IN_PLACE,&physicalCells,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(physicalCells==n*n*n,"pilot: incorrect physical cell count");
  cfg.movableSpecies=species[which=="electron" ? 0 : 1];
  cfg.cadence=.125;
  const double phaseShift=phase=="phase0" ? 0. : phase=="phase1" ? 1./16 : 1./8;
  ForOwnedCells([&](Block* b,int,int,int,const Index& c) {
    Vec x{(c[0]+.75)*h,(c[1]+.75)*h,(c[2]+.75)*h};
    // Fixed 8-unit domain and profile sampled at the actual particle
    // positions. Scale each marker by V so a grid refinement keeps the
    // same physical density. A one-unit-wide central region is empty.
    const double relativeDensity=density=="taper" ? std::clamp(std::abs(x[0]-4.)-.5,0.,1.) : 1.;
    if(relativeDensity==0) return;
    for (int point=0;point<quadrature;++point) {
      Vec position=x;
      // Two half-weight markers bracket the original x sample inside the
      // same initial CIC segment. Keeping the original velocity preserves
      // initial centre/corner charge and current moments in exact arithmetic.
      if (quadrature==2) position[0]+=(point==0 ? -.125 : .125)*h;
      for(int sp:species) {
        Vec v{};
        if(sp==species[0]) v[0]=std::cos(2*pi*(x[0]/8.+phaseShift))/128.;
        double w=(relativeDensity*h*h*h/(16.*quadrature))/b->block->GetLocalParticleWeight(sp);
        const long marker=PB::InitiateParticle(position.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
        FullOrbitGaussTaperPaths::Tag(marker,c,sp);
      }
    }
  });
  if (enabled) {
    if(boxDirection) Correction::proposeDirection=FullOrbitGaussBox::Propose;
    Correction::Configure(cfg); Correction::InitializeHistory(); Correction::observeEvent=Observe;
  } else { FS::ComputeNetCharge(false); FS::UpdateOldNetCharge(); }
  if (auditLinear) {
    const auto binary=std::ios::out|std::ios::binary|std::ios::trunc;
    if (!PIC::ThisThread) {
      linearCentres.open("gauss-linear-centres.bin",binary);
      Check(bool(linearCentres),"pilot: could not open tangent centre output");
    }
    linearMarkers.open("gauss-linear-markers-r"+std::to_string(PIC::ThisThread)+".bin",binary);
    Check(bool(linearMarkers),"pilot: could not open tangent marker output");
    Correction::observeLinearAudit=WriteLinearAudit;
  }
  std::ofstream request;
  if (saveRequest && !PIC::ThisThread) {
    request.open("gauss-density-request.f64",std::ios::out|std::ios::binary|std::ios::trunc);
    Check(bool(request),"pilot: could not open centre density request output");
  }
  if(FullOrbitGaussHistory::enabled) FullOrbitGaussHistory::Open();
  if(diagnose) Check(std::string(diagnose)=="1" && which=="electron" && phase=="phase2" &&
      density=="taper" && auditMesh && quadrature==1 && (enabled ? boxDirection : saveRequest),
      "Ampere audit: select the frozen correction-off or regional taper arm");
  if(diagnose) FullOrbitGaussAmpere::Open(paths!=nullptr);
  if(paths) FullOrbitGaussTaperPaths::Open();
  TaperField::Open();
  FullOrbitGaussTaperPaths::Capture(0);
  TaperField::Capture(0);
  Moments(0,saveRequest,request,cfg.eta,cfg.gamma);
  if(FullOrbitGaussHistory::enabled) FullOrbitGaussHistory::WritePost(0,cfg);
  for(int t=1;t<=physicalSteps;++t) {
    PIC::TimeStep();
    if(!enabled) FS::ComputeNetCharge(true);
    FullOrbitGaussTaperPaths::Capture(t);
    TaperField::Capture(t);
    Moments(t,saveRequest,request,cfg.eta,cfg.gamma);
    if(FullOrbitGaussHistory::enabled) FullOrbitGaussHistory::WritePost(t,cfg);
  }
  TaperField::Close();
  if(paths) FullOrbitGaussTaperPaths::Close();
  if(diagnose) FullOrbitGaussAmpere::Close(physicalSteps);
  if(FullOrbitGaussHistory::enabled){
    FullOrbitGaussHistory::Close();
    if(!PIC::ThisThread) std::printf("FO_GAUSS_SOURCE_HISTORY_V1 pre=%d post=%d mesh=%d witness=%llu electric_component=x\n",
        physicalSteps,physicalSteps+1,n,static_cast<unsigned long long>(FullOrbitGaussHistory::witnessStep));
  }
  if (auditLinear) {
    Correction::observeLinearAudit=nullptr;
    linearMarkers.close();
    Check(bool(linearMarkers),"pilot: could not close tangent marker output");
    if (!PIC::ThisThread) {
      linearCentres.close();
      Check(bool(linearCentres),"pilot: could not close tangent centre output");
      std::printf("FO_GAUSS_LINEAR_AUDIT_V1 mesh=%d ranks=%d spacing=%.17g cap=%.17g\n",
          n,PIC::nTotalThreads,h,cfg.maxCellFraction);
    }
  }
  if (saveRequest && !PIC::ThisThread) {
    request.close();
    Check(bool(request),"pilot: could not close centre density request output");
    std::printf("FO_GAUSS_PILOT_CALIBRATION mesh=%d samples=%d axial_quadrature=%d eta=%.17g gamma=%.17g\n",
        n,physicalSteps+1,quadrature,cfg.eta,cfg.gamma);
  }
  const bool qualified=coverage.Qualified();
  Check(!enabled || (!coverage.invalid && coverage.scheduled==128),"pilot: inconsistent or missing event witness");
  if(!PIC::ThisThread) {
    std::printf("FO_GAUSS_PILOT_V1 species=%s arm=%s phase=%s ranks=%d steps=%d scheduled=%zu resolved=%zu commits=%zu maxRequest=%.17g maxRequestError=%.17g exposure=%s\n",
       which.c_str(),mode.c_str(),phase.c_str(),PIC::nTotalThreads,physicalSteps,coverage.scheduled,coverage.requested,coverage.accepted,maxRequest,maxError,
       !enabled ? "control" : qualified ? "met" : "insufficient");
    std::printf("FO_GAUSS_REFINEMENT density=%s mesh=%d spacing=%.17g dt=%.17g cadence=.125 duration=16\n",density.c_str(),n,h,dt);
    std::printf("FO_GAUSS_PILOT_LOADING axial_quadrature=%d block_cells=%d\n",quadrature,perBlock);
    const auto& report=FS::LinearSolverReport;
    std::printf("FO_GAUSS_PILOT_SOLVES solves=%ld cap=%d tolerance=%.17g relative_residual=%.17g not_converged=%ld nonfinite=%ld\n",
        report.nSolves,report.MaxIterPerCall,report.Tol,report.MaxRelativeResidual,report.nNotConverged,report.nNonFinite);
    for(const auto& e:outcomes) std::printf("FO_GAUSS_PILOT_OUTCOME %s %d\n",e.first.c_str(),e.second);
  }
  MPI_Finalize();
  return 0; // insufficient exposure is SKIPPED for efficacy, never a numerical pass
}
}
