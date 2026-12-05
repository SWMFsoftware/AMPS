#pragma once
#include "ecsim/magnetic_diffusion.h"

namespace FullOrbitMagnetic {
using namespace ApplicationScreen;
namespace MD=FS::MagneticDiffusion;
inline std::string kind;

// These are manufactured initial fields, not measured plasma observations.
// Integer-lattice parity represents the axial Nyquist singular vector. B_y
// and E_z have identical signed arrays on their respective staggered grids,
// so both curls on this pair have the positive singular value 2/h.
void InitializeFields() {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* block=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!block->block) continue;
    auto origin=BlockOrigin(block);
    for (int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
      for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
        for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
          Index x{Wrap(origin[0]+i,cells[0]),Wrap(origin[1]+j,cells[1]),Wrap(origin[2]+k,cells[2])};
          Vec e{},b{};
          const double parity=(x[0]%2 ? -1. : 1.);
          if (kind=="constant") b={1,.25,-.5};
          else if (kind=="gain" || kind=="loss") {
            b[1]=parity;
            if (kind=="gain") e[2]=parity;
          } else if (kind=="null") b[2]=parity*(x[1]%2 ? -1. : 1.);
          else {
            const double angle=2*pi*(3*(x[0]+.5)/cells[0]+2*(x[1]+.5)/cells[1]+(x[2]+.5)/cells[2]);
            b={.5*std::cos(angle),-.75*std::sin(angle),.25*std::cos(angle+.3)};
          }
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

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(periodicScreen,"magnetic diffusion fixture requires a periodic full-orbit deck");
  const bool replay=argc==4 && std::string(argv[3])=="repeat-faraday";
  Check(argc==3 || replay,"usage: --fo-magnetic-diffusion constant|gain|loss|null|mixed|limited|off");
  kind=argv[2];
  const bool axial=kind=="gain" || kind=="loss";
  Check(axial || kind=="constant" || kind=="null" || kind=="mixed" || kind=="limited" || kind=="off",
        "magnetic diffusion: unknown fixture");
  ConfigureCurrentEstimator();
  FS::SolverConfig::Enable();
  const Vec fraction=axial || kind=="null" ? Vec{.125,0,0} :
                     kind=="limited" ? Vec{.125,.0625,.03125} : Vec{.125,.125,.125};
  MD::Configure(kind=="off" ? MD::Reconstruction::Off :
                kind=="limited" ? MD::Reconstruction::Minmod : MD::Reconstruction::PiecewiseConstant,fraction);
  PIC::Init_BeforeParser();
  cells={32,32,16}; h=2;
  // h is a stored (metre in SI) length. The solver uses cm and cm/s in SI;
  // preserving c*dt/(h*length_conv) gives the same Maxwell system in both builds.
  dt=(axial ? 2. : .125)*h*FS::length_conv/FS::LightSpeed;
  double lo[3]{},hi[]={cells[0]*h,cells[1]*h,cells[2]*h};
  BuildScreenMesh(lo,hi,FullOrbitSparse::SparsePartitionWeight);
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
  FS::UpdateJMassMatrix(); // normal vacuum deposit sets all Jhat and M rows
  FS::TimeStep();
  if (replay) {
    FS::UpdateB(); // negative control: the preceding step already consumed dB_u
    Check(false,"magnetic diffusion fixture: stale increment reached Faraday");
  }

  // Owner arrays are the actual returned and stored fields, including all
  // blocks on each layout. The independent scorer checks the completeness
  // of their integer coordinates and solves the Fourier system separately.
  FILE* out=std::fopen(("magnetic-fields-"+std::to_string(PIC::ThisThread)+".bin").c_str(),"wb");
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
    std::printf("FO_MAGNETIC_V1 %s %d %.17g %.17g %.17g %.21Le %.21Le\n",kind.c_str(),PIC::nTotalThreads,
                dt*FS::LightSpeed/(h*FS::length_conv),solver.ResidualNorm,solver.RhsNorm,
                w.oldField*8*pi/volume,w.change*8*pi/volume);
  }
  MPI_Finalize();
  return 0;
}
}
