#pragma once
#include "fo_transport_halo.h"
// Periodic, normalized full-orbit verification. Only the initial state and
// the read-only plane averages below belong to the fixture. PIC::TimeStep
// advances Maxwell, moves and exchanges the particles and deposits their
// current and mass for the following solve.
namespace FullOrbitTransport {
using namespace ApplicationScreen;
namespace MD=FS::MagneticDiffusion;
constexpr double length=32, k=2*pi/length, guide=25, seedE=1.e-5;
inline bool wave;
inline double omegaMesh;

// With E=E_y+i E_z at the corners and k parallel to B0, the cold transverse
// ion-cyclotron/Alfvén branch lies between 0 and Omega_i=1. CIC to a
// cell-centred marker multiplies the field by S=cos(kh/2); the adjoint
// scatter gives a second S. K is the staggered first difference. h=0
// denotes the continuous plasma, including displacement current. Number
// density is one per species, m_e=1, m_i=25, q=±1, c=1.
double BranchFrequency(double spacing) {
  const double K=spacing ? 2*std::sin(k*spacing/2)/spacing : k;
  const double S=std::cos(k*spacing/2);
  double lo=0,hi=1;
  for (int i=0;i<58;++i) {
    const double w=(lo+hi)/2;
    const double value=w*w-K*K-4*pi*S*S*w*(1/(w+25)+.04/(w-1));
    if (value>0) hi=w; else lo=w;
  }
  return (lo+hi)/2;
}

double Front(double x) {
  // Periodic rising and falling fronts half a wavelength apart. The
  // normalization gives an exactly unit jump in the continuous profile.
  return .5*(1+std::tanh(std::sin(k*(x-4))/.25)/std::tanh(4.));
}

void Fields() {
  FullOrbitMagnetic::InitializePeriodicFields([](const Index& j,Vec& e,Vec& b) {
    const double x=j[0]*h,xc=x+h/2;
    if (wave) {
      const double K=2*std::sin(k*h/2)/h;
      e={0,seedE*std::cos(k*x),seedE*std::sin(k*x)};
      // Faraday gives B_perp = i K E_perp/omega: use the actual centre
      // coordinate, including the half-cell phase relative to the corners.
      b={guide,-seedE*K/omegaMesh*std::sin(k*xc),seedE*K/omegaMesh*std::cos(k*xc)};
    } else {
      // A right-going vacuum characteristic: B_y=f(x-t), E_z=-B_y at the
      // same physical point. Prescribe E only at launch, then solve freely.
      e[2]=-Front(x); b[1]=Front(xc);
    }
  });
}

void Load() {
  ForOwnedCells([](Block* block,int,int,int,const Index& j) {
    for (int d=0;d<3;++d) Check((block->xmax[d]-block->xmin[d])/blockCells[d]==h,
                                "front/wave: incorrect realized spacing");
    if (!wave) return;
    for (int s:species) Check(block->block->GetLocalParticleWeight(s)==h*h*h,
                              "front/wave: represented density must be one per species");
    Vec x{(j[0]+.5)*h,(j[1]+.5)*h,(j[2]+.5)*h};
    for (int a=0;a<2;++a) {
      const double qm=a ? .04 : -1.;
      const double v=seedE*qm*std::cos(k*h/2)/(omegaMesh-qm*guide);
      // v_y+i v_z=i(q/m) S E/(omega-Omega). The X^(1/2) lattice is
      // co-located and neutral. Its common axial coordinate has v_x=0
      // at launch; transverse translations leave the linear mode unchanged.
      Vec velocity{0,-v*std::sin(k*x[0]),v*std::cos(k*x[0])};
      PB::InitiateParticle(x.data(),velocity.data(),nullptr,&species[a],nullptr,
                           _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
    }
  });
}

void Observe(int n) {
  // Columns per physical x plane: owner count, six fields, fluctuation field
  // energy, then for each species N, sum(v_x,v_y,v_z), sum(|v|²).
  // Removing the guide before squaring retains a small wave on a large
  // background. Its linear cross term is recovered separately in the oracle.
  constexpr int stride=18;
  std::vector<double> out(stride*cells[0]);
  ForOwnedCells([&](Block* block,int i,int j,int l,const Index& index) {
    auto* row=out.data()+stride*index[0]; ++row[0];
    const auto* e=Corner(block,i,j,l)+FS::CurrentEOffset/sizeof(double);
    const auto* b=Centre(block,i,j,l)+FS::CurrentBOffset/sizeof(double);
    for(int d=0;d<3;++d) {
      const double fluct=b[d]-(d==0 && wave ? guide : 0);
      row[1+d]+=e[d]; row[4+d]+=fluct;
      row[7]+=(e[d]*e[d]+fluct*fluct)/(8*pi);
    }
    const int cell=i+blockCells[0]*(j+blockCells[1]*l);
    for (long p=block->block->FirstCellParticleTable[cell];p!=-1;p=PB::GetNext(p)) {
      auto* particle=PB::GetParticleDataPointer(p);
      const int spec=PB::GetI(particle);
      Check(block->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(particle)==h*h*h,
            "front/wave: actual deposited marker weight differs from n h^3");
      auto* pop=row+(spec==species[0] ? 8 : 13);
      const auto* v=PB::GetV(particle);
      ++pop[0];
      for (int d=0;d<3;++d) {pop[1+d]+=v[d]; pop[4]+=v[d]*v[d];}
    }
  });
  MPI_Reduce(PIC::ThisThread ? out.data() : MPI_IN_PLACE,out.data(),out.size(),
             MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread) {
    static FILE* file=std::fopen("transport-planes.bin","wb");
    Check(file && std::fwrite(out.data(),sizeof(double),out.size(),file)==out.size(),
          "front/wave: plane output failed");
    const auto w=MD::LastWork();
    std::printf("FO_TRANSPORT_STEP %d %.21Le %.21Le\n",n,w.oldField,w.change);
    if (n==steps) Check(std::fclose(file)==0,"front/wave: plane output close failed");
  }
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  const bool audit=argc==7 && std::string(argv[6])=="--two-step";
  const bool file=argc==8 && std::string(argv[6])=="--input";
  Check(argc==6 || audit || file,"usage: --fo-front-wave front|wave off|midpoint|minmod gridFactor timeFactor [--two-step | --input PATH]");
  const std::string kind=argv[2],arm=argv[3];
  wave=kind=="wave";
  const int g=std::stoi(argv[4]),t=std::stoi(argv[5]);
  Check((wave || kind=="front") && (arm=="off" || arm=="midpoint" || arm=="minmod") &&
        (g==1 || g==2) && (t==1 || t==2) && periodicScreen &&
        blockCells==Index{16*g,2*g,2*g},"front/wave: invalid arm, refinement or compiled mesh");
  FS::SolverConfig::Enable();
  Check(!audit || (!wave && arm=="off"),"halo audit requires the native vacuum front");
  const auto active=arm=="minmod" ? MD::Reconstruction::Minmod : MD::Reconstruction::MidpointConstant;
  if (file) MD::ConfigureFromFile(argv[7]);
  // With no file, the off comparison exercises the solver's process-start
  // default. An explicit Configure(Off) here would hide a default-on defect.
  else if (arm!="off") MD::Configure(active,{.125,.125,.125});
  Check(std::string(MD::Name())==(arm=="off" ? "off" : arm=="minmod" ? "lagged-minmod" : "midpoint-constant"),
        "front/wave: effective reconstruction differs from requested arm");
  omegaMesh=BranchFrequency(1./g);
  const double timestep=wave ? 2*pi/(BranchFrequency(0)*48*t) : .5/t;
  steps=wave ? 3*48*t : 16*t;
  if (audit) steps=2;
  FullOrbitSparse::Initialize("rest",{32*g,4*g,4*g},1./g,timestep,
                             FullOrbitSparse::DiagnosticDomain::Periodic,Fields,1./(g*g*g));
  Check(!FS::ComovingCurrent::Enabled() && FS::E_conv==1 && FS::B_conv==1 &&
        FS::corrCoeff==0,"front/wave: requires normalized laboratory current");
  FS::LinearSolverSettings.Tol=2.e-13;
  FS::LinearSolverSettings.MaxIterPerCall=200;
  FS::LinearSolverSettings.MaxRestarts=3;
  Load();
  if (!PIC::ThisThread) std::printf("FO_TRANSPORT_V1 %s %s %d %d %d %d %.17g %.17g\n",
      kind.c_str(),MD::Name(),g,t,PIC::nTotalThreads,steps,h,dt);
  Observe(0);
  for (int n=1;n<=steps;++n) {
    PIC::TimeStep();
    Observe(n);
    if (audit && n==1) AuditHalo();
  }
  MPI_Finalize();
  return 0;
}
}
