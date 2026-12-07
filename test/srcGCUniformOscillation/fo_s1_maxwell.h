#pragma once
#include "ecsim/standalone_restart.h"

namespace FullOrbitS1Maxwell {
using namespace ApplicationScreen;

// Start every mode from zero on physical owners AND unused replicas. A
// subsequent initial-condition fill writes half-open owner nodes only. Thus
// withholding a field publication leaves genuine stale data at rank/image
// boundaries and cannot pass merely because a test initialized its own halo.
void ZeroFields() {
  FullOrbitMagnetic::InitializePeriodicFields([](const Index&,Vec& e,Vec& b) {
    e={}; b={};
  });
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  const std::string fault=argc==3 ? argv[2] : "none";
  Check(argc<=3 && (fault=="none" || fault=="stale-e" || fault=="stale-b" || fault=="broadband"),
        "S1 Maxwell: expected no argument, stale-e, stale-b or broadband");
  Check(periodicScreen && _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
        _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_,"S1 Maxwell: requires periodic NORM NEW assembly");
  FullOrbitSparse::Initialize("rest",{16,16,16},1.,.25,FullOrbitSparse::DiagnosticDomain::Periodic,ZeroFields);
  Check(FS::corrCoeff==0 && FS::theta==.5 && FS::cDt==.25 && FS::B_conv==1 && FS::E_conv==1 &&
        FS::length_conv==1 && !FS::MagneticDiffusion::Enabled() && !FS::ComovingCurrent::Enabled(),
        "S1 Maxwell: incompatible normalization or field configuration");
  FS::UpdateJMassMatrix(); // Empty physical mesh gives exactly zero Jhat and M.
  FS::BuildMatrix();
  const Index probes[]={{1,2,3},{2,1,3},{8,0,0},{8,8,1},{0,0,0}};
  const Vec eAmplitude{.75,-.5,.25}, bAmplitude{-.25,.5,1.};
  std::ofstream output("s1-maxwell-"+std::to_string(PIC::ThisThread)+".dat");
  Check(output.good(),"S1 Maxwell: cannot open owner records");
  output<<std::setprecision(17);
  // Broadband owner data excite longitudinal and transverse components in
  // every direction and are independent of layout. The sentinel is a record
  // label, never a Fourier index in the broadband arm.
  const bool broadband=fault=="broadband";
  const Index broadbandLabel{-1,-1,-1};
  for (const auto& probe:probes) {
    const auto mode=broadband ? broadbandLabel : probe;
    ZeroFields();
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      auto* b=Centre(n,i,j,k)+FS::CurrentBOffset/sizeof(double);
      const double cosine=std::cos(Phase(mode,x,.5)-.17);
      for (int d=0;d<3;++d)
        b[d]=broadband ? 2*Uniform(104729ULL+8*CellID(x)+3+d)-1 : bAmplitude[d]*cosine;
    });
    // This production helper publishes the two B and two E vectors using
    // the native periodic field-only packers. Neither Jhat nor M is sent.
    if (fault!="stale-b") FS::StandaloneRestart::PublishRestoredFields();
    FS::Solver->UpdateRhs(FS::UpdateRhs);
    // Old E=Jhat=M=0 isolates the magnetic term of the complete assembled
    // row: r_b = theta*c*dt*C_A*B. Save it while its data are still live.
    std::vector<Vec> ampere(CellCount());
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      auto* corner=n->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      const int first=3*corner->LinearSolverUnknownVectorIndex;
      Check(first>=0 && first+2<FS::Solver->MatrixRowTableLength,"S1 Maxwell: missing owner row");
      for (int d=0;d<3;++d) {
        auto* row=FS::Solver->MatrixRowTable[first+d];
        Check(row->CornerNode==corner && row->iVar==d,"S1 Maxwell: mismatched owner/component");
        ampere[CellID(x)][d]=row->Rhs/(FS::theta*FS::cDt);
      }
      const double sine=std::sin(Phase(mode,x)+.31);
      for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
        auto* e=Corner(n,i,j,k)+offset/sizeof(double);
        for (int d=0;d<3;++d)
          e[d]=broadband ? 2*Uniform(104729ULL+8*CellID(x)+d)-1 : eAmplitude[d]*sine;
      }
    });
    if (fault!="stale-e") FS::StandaloneRestart::PublishRestoredFields();
    // D_E operates on E^n, whereas Faraday reads E^(n+theta). The same
    // analytic field was written to BOTH levels above. Keep the positive
    // longitudinal divergence control independent of the div-curl identity.
    FS::ComputeDivE();
    std::vector<double> divE(CellCount()),divB(CellCount());
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      divE[CellID(x)]=Centre(n,i,j,k)[FS::divEIndex];
      divB[CellID(x)]=CornerMagneticDivergence(n,i,j,k);
    });
    FS::UpdateB(); // B^(n+1) = B^n - c*dt*C_F*E^(n+theta), then rotate offsets.
    // Publish the independently assembled C_A*B as a corner electric field.
    // All subsequent divergences therefore act on operator outputs, including
    // their seam copies. The observational div_B is linear, so differencing
    // the two intermediate divergences isolates div_B(C_F*E).
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      std::copy_n(ampere[CellID(x)].data(),3,Corner(n,i,j,k)+FS::CurrentEOffset/sizeof(double));
    });
    FS::StandaloneRestart::PublishRestoredFields();
    FS::ComputeDivE();
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      const int id=CellID(x);
      for (int m:mode) output<<m<<' ';
      for (int a:x) output<<a<<' ';
      for (double a:ampere[id]) output<<a<<' ';
      const auto* center=Centre(n,i,j,k);
      for (int d=0;d<3;++d)
        output<<(center[FS::PrevBOffset/sizeof(double)+d]-center[FS::CurrentBOffset/sizeof(double)+d])/FS::cDt<<' ';
      output<<divE[id]<<' '<<divB[id]<<' '<<center[FS::divEIndex]<<' '
            <<(divB[id]-CornerMagneticDivergence(n,i,j,k))/FS::cDt<<'\n';
    });
    if (fault!="none") break;
  }
  output.close();
  Check(output.good(),"S1 Maxwell: owner record write failed");
  if (PIC::ThisThread==0) std::printf("S1_MAXWELL_V1 ranks=%d cells=16 h=1 c=1 dt=.25 theta=.5 fault=%s\n",
                                       PIC::nTotalThreads,fault.c_str());
  MPI_Finalize();
  return 0;
}
}
