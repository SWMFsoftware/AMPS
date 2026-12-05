#pragma once
#include "ecsim/magnetic_diffusion.h"

namespace FullOrbitMagnetic {
using namespace ApplicationScreen;
namespace MD=FS::MagneticDiffusion;
inline std::string kind;

// Initialize both native time buffers at every allocated periodic image. The
// callback supplies corner E and centre B in Gaussian solver units using the
// wrapped cell index. The real production halo exchange follows the fill.
template<class Sample> void InitializePeriodicFields(Sample sample) {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* block=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!block->block) continue;
    auto origin=BlockOrigin(block);
    for (int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
      for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
        for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
          Index x{Wrap(origin[0]+i,cells[0]),Wrap(origin[1]+j,cells[1]),Wrap(origin[2]+k,cells[2])};
          Vec e{},b{};
          sample(x,e,b);
          // The stored fields are SI or NORM. The specified initial vectors
          // are Gaussian solver values. Populate both startup history slots.
          if (block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k)))
            for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep})
              for (int d=0;d<3;++d) Corner(block,i,j,k)[offset/sizeof(double)+d]=e[d]/FS::E_conv;
          if (i<blockCells[0]+ghostCells[0] && j<blockCells[1]+ghostCells[1] && k<blockCells[2]+ghostCells[2] &&
              block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k)))
            for (int offset:{FS::CurrentBOffset,FS::PrevBOffset})
              for (int d=0;d<3;++d) Centre(block,i,j,k)[offset/sizeof(double)+d]=b[d]/FS::B_conv;
        }
  }
  PIC::BC::ExternalBoundary::UpdateData();
}

// Integer-lattice parity represents the axial Nyquist singular vector.
void InitializeFields() {
  InitializePeriodicFields([](const Index& x,Vec& e,Vec& b) {
    const double parity=(x[0]%2 ? -1. : 1.);
    if (kind=="loaded") {
      // Uniform guide field makes the deposited gyro-rotation tensor
      // translationally invariant; the electric seed is on corners.
      const double wave=std::cos(2*pi*(3.*x[0]/cells[0]+2.*x[1]/cells[1]+double(x[2])/cells[2]));
      b={0,0,1}; e={wave,.5*wave,-.25*wave};
    } else if (kind=="constant") b={1,.25,-.5};
    else if (kind=="gain" || kind=="loss") {
      b[1]=parity;
      if (kind=="gain") e[2]=parity;
    } else if (kind=="null") b[2]=parity*(x[1]%2 ? -1. : 1.);
    else {
      const double angle=2*pi*(3*(x[0]+.5)/cells[0]+2*(x[1]+.5)/cells[1]+(x[2]+.5)/cells[2]);
      b={.5*std::cos(angle),-.75*std::sin(angle),.25*std::cos(angle+.3)};
    }
  });
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(periodicScreen,"magnetic diffusion fixture requires a periodic full-orbit deck");
  const bool replay=argc==4 && std::string(argv[3])=="repeat-faraday";
  Check(argc==3 || replay,"usage: --fo-magnetic-diffusion CASE [repeat-faraday]");
  const std::string label=argv[2];
  const bool midpoint=label.rfind("midpoint-",0)==0;
  kind=midpoint ? label.substr(9) : label;
  const bool twoSteps=midpoint && kind=="history";
  const bool zero=midpoint && kind=="zero";
  const bool invalidCoefficient=midpoint && kind=="anisotropic";
  if (twoSteps || zero || invalidCoefficient) kind="mixed";
  const bool loaded=kind=="loaded" && midpoint;
  if (loaded) Check(_PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_,
                    "magnetic loaded reference uses NORM particle units");
  const bool axial=kind=="gain" || kind=="loss";
  Check(loaded || axial || kind=="constant" || kind=="null" || kind=="mixed" || kind=="limited" || kind=="off",
        "magnetic diffusion: unknown fixture");
  ConfigureCurrentEstimator();
  FS::SolverConfig::Enable();
  Check(!midpoint || loaded || axial || kind=="constant" || kind=="null" || kind=="mixed",
        "unknown midpoint fixture");
  Vec fraction{.125,.125,.125};
  auto method=MD::Reconstruction::PiecewiseConstant;
  if (midpoint) {
    method=MD::Reconstruction::MidpointConstant;
    if (zero) fraction={};
    if (invalidCoefficient) fraction[1]=.0625;
  } else if (kind=="limited") {
    method=MD::Reconstruction::Minmod;
    fraction={.125,.0625,.03125};
  } else if (kind=="off") method=MD::Reconstruction::Off;
  else if (axial || kind=="null") fraction={.125,0,0};
  MD::Configure(method,fraction);
  PIC::Init_BeforeParser();
  cells={32,32,16}; h=2;
  // h is a stored (metre in SI) length. The solver uses cm and cm/s in SI;
  // preserving c*dt/(h*length_conv) gives the same Maxwell system in both builds.
  dt=(axial ? 2. : loaded ? .5 : .125)*h*FS::length_conv/FS::LightSpeed;
  double lo[3]{},hi[]={cells[0]*h,cells[1]*h,cells[2]*h};
  BuildScreenMesh(lo,hi,FullOrbitSparse::SparsePartitionWeight);
  if (loaded) {
    Check(PIC::nTotalSpecies==2,"midpoint magnetic fixture needs two species");
    for (int s=0;s<PIC::nTotalSpecies;++s) {
      const bool electron=PIC::MolecularData::GetElectricCharge(s)<0;
      PIC::MolecularData::SetElectricCharge((electron ? -1. : 1.)/PIC::Units::Factors.Si2NoQ,s);
      PIC::MolecularData::SetMass((electron ? 1. : 25.)/PIC::Units::Factors.Si2NoM,s);
    }
  }
  PIC::Mover::Init();
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  Periodic::InitBlockPairTable();
  for (int s=0;s<PIC::nTotalSpecies;++s) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,1.);
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();
  FS::theta=.5; FS::DoDivECorrection=false;
  FS::LinearSolverSettings.Tol=2e-13;
  FS::LinearSolverSettings.MaxIterPerCall=200;
  FS::LinearSolverSettings.MaxRestarts=3;
  FS::SetIC=InitializeFields;
  FS::Init_IC();
  Check(FS::dtTotal==dt,"magnetic diffusion: incorrect solve timestep");
  if (loaded) ForOwnedCells([&](Block* n,int,int,int,const Index& x) {
    // A co-located, stationary neutral pair at every cell centre gives Jhat=0,
    // with nonzero magnetized M from the ordinary charged-particle deposit.
    double pos[3],v[3]{};
    for (int d=0;d<3;++d) pos[d]=(x[d]+.5)*h;
    for (int s=0;s<2;++s) PB::InitiateParticle(pos,v,nullptr,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,n);
  });
  for (int step=1;step<=(twoSteps ? 2 : 1);++step) {
    FS::UpdateJMassMatrix();
    FS::TimeStep();
    if (replay) {
      FS::UpdateB(); // negative control: the preceding step already consumed dB_u
      Check(false,"magnetic diffusion fixture: stale increment reached Faraday");
    }

    // Owner arrays are the actual returned and stored fields, including all
    // blocks on each layout. The independent scorer checks the completeness
    // of their integer coordinates and solves the Fourier system separately.
    const std::string prefix=step==1 ? "magnetic-fields-" : "magnetic-fields-2-";
    FILE* out=std::fopen((prefix+std::to_string(PIC::ThisThread)+".bin").c_str(),"wb");
    Check(out!=nullptr,"magnetic diffusion: cannot open output");
    ForOwnedCells([&](Block* n,int i,int j,int k,const Index& x) {
      const auto* e=Corner(n,i,j,k)+FS::CurrentEOffset/sizeof(double);
      const auto* mid=Corner(n,i,j,k)+FS::OffsetE_HalfTimeStep/sizeof(double);
      const auto* b=Centre(n,i,j,k)+FS::CurrentBOffset/sizeof(double);
      auto* node=n->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const auto em=MD::Enabled() ? MD::LowerCornerEMF(node) : Vec{};
      double record[15];
      for (int d=0;d<3;++d) {
        record[d]=x[d]; record[3+d]=em[d]; record[6+d]=mid[d]*FS::E_conv;
        record[9+d]=e[d]*FS::E_conv; record[12+d]=b[d]*FS::B_conv;
      }
      Check(std::fwrite(record,sizeof(double),15,out)==15,"magnetic diffusion: write failed");
    });
    Check(std::fclose(out)==0,"magnetic diffusion: flush failed");
    if (PIC::ThisThread==0) {
      const auto& solver=FS::LinearSolverReport;
      const auto w=MD::LastWork();
      const double volume=CellCount()*std::pow(h*FS::length_conv,3);
      std::printf("FO_MAGNETIC_V1 %s %d %.17g %.17g %.17g %.21Le %.21Le\n",label.c_str(),PIC::nTotalThreads,
                  dt*FS::LightSpeed/(h*FS::length_conv),solver.ResidualNorm,solver.RhsNorm,
                  w.oldField*8*pi/volume,w.change*8*pi/volume);
    }
  }
  MPI_Finalize();
  return 0;
}
}
