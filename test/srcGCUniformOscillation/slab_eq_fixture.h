#pragma once

#include "ecsim/boundary_diagnostics.h"
#include "ecsim/particle_units.h"
#include <array>

// Supporting production null evolution for SLAB-EQ. The independent
// Python Picard solution supplies the centre B. Every J, E, and particle
// advance in this driver comes from a normal ECSIM deposit or step.
namespace SlabEquilibrium {
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
constexpr int nx=64,ny=4,nz=4;
constexpr double h=1.0,a=0.1,gyroRadius=1.0/64.0;
constexpr double pi=3.1415926535897932384626433832795;
inline std::array<double,nx> field;
inline double Bref=1.0/1024.0,Eref=0.0;
inline double beta,pMean,numberDensity,speed,dt,electronMass,electronCharge,perturbation=0.0;
inline int electron=-1,ion=-1,finalStep=0;
inline bool fullOrbit=false;
inline std::uint64_t orbitSeed=0;
inline FILE* trace=nullptr;
inline FILE* replicaTrace=nullptr;
enum class ParallelControl { Off, TwoBeams, Cold };
inline ParallelControl parallelControl=ParallelControl::Off;

inline void Require(bool ok,const char* reason) {
  if (!ok) exit(__LINE__,__FILE__,reason);
}

inline double Resolution(double*) {return 1.05*std::sqrt(3.0)*h;}
inline double TimeStep(int,Block*) {return dt;}

inline int PeriodicIndex(int i) {return (i%nx+nx)%nx;}
inline int FirstXCell(const Block* node) {return std::lround(node->xmin[0]/h);}

inline void ObserveReplicas(FS::BoundaryDiagnostics::Stage stage,std::uint64_t generation) {
  using Stage=FS::BoundaryDiagnostics::Stage;
  if (stage!=Stage::BeforeAssembly && stage!=Stage::AfterAssembly && stage!=Stage::AfterSolve && stage!=Stage::AfterNewE &&
      stage!=Stage::DepositSnapshot && stage!=Stage::DepositComplete) return;
  // Inspect both copies of the transverse physical block interface that
  // first disagrees. Include the offset value for each actual field level.
  constexpr int location[3]={8,2,1};
  constexpr int cells[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  std::set<const PIC::Mesh::cDataCornerNode*> replicas;
  for (auto* node=PIC::Mesh::mesh->BranchBottomNodeList;node;node=node->nextBranchBottomNode) {
    if (!node->block || node->IsGhostNodeFlag) continue;
    if (stage==Stage::AfterAssembly) {
      // The row's E support across the y/z block edge at (8,1,2).
      const int origin[3]={FirstXCell(node),static_cast<int>(std::lround(node->xmin[1]/h)),
          static_cast<int>(std::lround(node->xmin[2]/h))};
      const int i=8-origin[0],j=1-origin[1],k=2-origin[2];
      if (i>=-1 && i<=cells[0]+1 && j>=-1 && j<=cells[1]+1 && k>=-1 && k<=cells[2]+1) {
        const auto* p=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        std::fprintf(replicaTrace,"H %llu %d %d %d %d %p\n",static_cast<unsigned long long>(generation),
            node->Thread,origin[0],origin[1],origin[2],static_cast<const void*>(p));
      }
    }
    int local[3];
    bool contains=true;
    for (int d=0;d<3;++d) {
      local[d]=location[d]-std::lround(node->xmin[d]/h);
      contains=contains && local[d]>=0 && local[d]<=cells[d];
    }
    if (!contains) continue;
    auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(local[0],local[1],local[2]));
    if (!corner) continue;
    replicas.insert(corner);
    const auto* base=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
    std::fprintf(replicaTrace,"%u %llu %d %d %d %d",static_cast<unsigned>(stage),
        static_cast<unsigned long long>(generation),node->Thread,local[0],local[1],local[2]);
    for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep,FS::OffsetE_DepositSnapshot,FS::JxOffsetIndex*static_cast<int>(sizeof(double))}) {
      const auto* value=reinterpret_cast<const double*>(base+offset);
      std::fprintf(replicaTrace," %a %a %a",value[0],value[1],value[2]);
    }
    std::fputc('\n',replicaTrace);
  }
  if (stage==Stage::AfterAssembly) {
    for (int index=0;index<FS::Solver->MatrixRowTableLength;++index) {
      auto* row=FS::Solver->MatrixRowTable[index];
      if (!replicas.count(row->CornerNode)) continue;
      const auto g=static_cast<unsigned long long>(generation);
      std::fprintf(replicaTrace,"R %llu %d %a\n",g,row->iVar,row->Rhs);
      int ordinal=0;
      for (const auto& term:row->support_corner_vector) {
        if (ordinal==102 || ordinal==156) std::fprintf(replicaTrace,"P %llu %d %d %p\n",
            g,row->iVar,ordinal,static_cast<void*>(term.corner));
        std::fprintf(replicaTrace,"Q %llu %d %d %d %a %a\n",
            g,row->iVar,ordinal++,static_cast<int>(term.quantity),term.coeff,FS::SampleRhsScalar(term));
      }
      ordinal=0;
      for (const auto& term:row->support_center_vector) std::fprintf(replicaTrace,"B %llu %d %d %d %a %a\n",
          g,row->iVar,ordinal++,static_cast<int>(term.quantity),term.coeff,FS::SampleRhsScalar(term));
      for (int term=0;term<row->nNonZeroElements;++term) std::fprintf(replicaTrace,"M %llu %d %d %a %a\n",
          g,row->iVar,term,row->Elements[term].MatrixElementParameterTable[0],row->ElementDataTable[term].MatrixElementValue);
    }
  }
}

inline void InitialFields() {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    const int first=FirstXCell(node);
    const int firstY=std::lround(node->xmin[1]/h),firstZ=std::lround(node->xmin[2]/h);
    for (int k=-1;k<=_BLOCK_CELLS_Z_+1;++k) for (int j=-1;j<=_BLOCK_CELLS_Y_+1;++j)
      for (int i=-1;i<=_BLOCK_CELLS_X_+1;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (!corner) continue;
        auto* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
          auto* e=reinterpret_cast<double*>(data+offset);
          std::fill_n(e,3,0.0);
          // A single periodic corner seeds every spatial Fourier mode.
          // The diagnostic amplitude and physical corner are rank independent.
          if (parallelControl!=ParallelControl::Off) {
            // One longitudinal wavelength along B: E_z(z)=E_0 cos(2*pi*z/L_z).
            constexpr double harmonic[nz]={1.0,0.0,-1.0,0.0};
            e[2]=Eref*perturbation*harmonic[((firstZ+k)%nz+nz)%nz];
          }
          else if (perturbation!=0 && PeriodicIndex(first+i)==8 && (firstY+j-1)%ny==0 && (firstZ+k-1)%nz==0) {
            e[0]=Eref*perturbation;
            e[1]=-0.5*e[0];
            e[2]=0.25*e[0];
          }
        }
      }
    for (int k=-1;k<_BLOCK_CELLS_Z_+1;++k) for (int j=-1;j<_BLOCK_CELLS_Y_+1;++j)
      for (int i=-1;i<_BLOCK_CELLS_X_+1;++i) {
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (!center) continue;
        auto* data=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        for (int offset:{FS::CurrentBOffset,FS::PrevBOffset}) {
          auto* b=reinterpret_cast<double*>(data+offset);
          b[FS::BxOffsetIndex]=b[FS::ByOffsetIndex]=0.0;
          b[FS::BzOffsetIndex]=Bref*field[PeriodicIndex(first+i)];
        }
      }
  }
  PIC::BC::ExternalBoundary::UpdateData();
}

inline double AbsB(const Block* node,int i,int j,int k) {
  auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
  Require(center!=nullptr,"SLAB-EQ: missing centre");
  const auto* b=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
      PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
  return b[FS::BzOffsetIndex];
}

inline double RingPhase(std::uint64_t key) {
  // A test-only, layout-independent random rotation of each four-phase
  // ring. Every phase is marginally uniform across the declared seeds.
  auto bits=key+0x9e3779b97f4a7c15ULL*(orbitSeed+1);
  bits=(bits^(bits>>30))*0xbf58476d1ce4e5b9ULL;
  bits=(bits^(bits>>27))*0x94d049bb133111ebULL;
  bits^=bits>>31;
  return 2*pi*static_cast<double>(bits>>11)*0x1p-53;
}

inline void LoadFullOrbitRing(Block* node,const double* center,double mu,double field,double gradient,
    std::uint64_t key,double parallel) {
  const double omega=electronCharge*field/electronMass;
  const double perpendicular=std::sqrt(2*mu*field/electronMass);
  const double drift=mu*gradient/(electronCharge*field);
  const double phase=RingPhase(key);
  for (int quadrant=0;quadrant<4;++quadrant) {
    const double phi=phase+quadrant*pi/2;
    const double vx=perpendicular*std::cos(phi),vy=perpendicular*std::sin(phi);
    // For B along z use rho=b×v_perp/Omega. The gyrocenter depends on
    // the signed electron charge, so x = X - vy/Omega, y = Y + vx/Omega.
    double x[3]={center[0]-vy/omega,center[1]+vx/omega,center[2]};
    double velocity[3]={vx,vy+drift,parallel};
    PB::InitiateParticle(x,velocity,nullptr,&electron,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
  }
}

inline void LoadParticles() {
  // Per physical cell: two x samples, a co-located ±v_parallel
  // electron pair at each, and one cold ion. The represented densities
  // match. The loaded invariant is mu(X)=p_perp(X)/(n*B_cont(X)).
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (node->IsGhostNodeFlag) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i) {
        double x[3]={node->xmin[0]+h*(i+0.5),node->xmin[1]+h*(j+0.5),node->xmin[2]+h*(k+0.5)};
        double velocity[3]={};
        PB::InitiateParticle(x,velocity,nullptr,&ion,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
        for (double offset:{0.25,0.75}) {
          x[0]=node->xmin[0]+h*(i+offset);
          const double s=x[0]/h;
          const double cosine=std::cos(2*pi*std::min(s,nx-s)/nx);
          const double continuous=Bref*std::sqrt(1-beta*a*cosine);
          const double mu=pMean*(1+a*cosine)/(numberDensity*continuous);
          if (fullOrbit) {
            const double kx=2*pi/(nx*h);
            const double gradient=Bref*Bref*beta*a*kx*std::sin(kx*x[0])/(2*continuous);
            const auto xc=static_cast<std::uint64_t>(std::floor(s));
            const auto yc=static_cast<std::uint64_t>(std::floor(x[1]/h));
            const auto zc=static_cast<std::uint64_t>(std::floor(x[2]/h));
            const auto key=4*(xc+nx*(yc+ny*zc))+(offset>0.5 ? 2 : 0);
            LoadFullOrbitRing(node,x,mu,continuous,gradient,key,-speed);
            LoadFullOrbitRing(node,x,mu,continuous,gradient,key+1,speed);
            continue;
          }
          double b[3],gradient[3][3];
          FS::GetGCMagneticFieldAndGradient(b,gradient,x,node,FS::CurrentBOffset);
          for (double sign:{-1.0,1.0}) {
            velocity[2]=sign*speed;
            const long ptr=PB::InitiateParticle(x,velocity,nullptr,&electron,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
            auto* data=PB::GetParticleDataPointer(ptr);
            PB::SetVParallel(velocity[2],data);
            PB::SetVNormal(std::sqrt(2*mu*b[2]/electronMass),data);
            PB::SetMagneticMoment(mu,data);
          }
        }
      }
  }
}

inline void Measure(int step) {
  // With transverse invariance, the Yee curl row is -[B_z(i)-B_z(i-1)]/h.
  // Compare it with 4*pi*J_y/c from the actual deposited corner. The
  // relative magnetic change includes both transverse components.
  double maximum[4]={};
  std::array<std::array<double,nx>,2> orbitCurrent{};
  int localCells=0;
  const int electricOffset=PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (node->IsGhostNodeFlag) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        const auto* base=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+electricOffset);
        const auto* e=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+electricOffset+FS::CurrentEOffset);
        const double curl=AbsB(node,i,j,k)-AbsB(node,i-1,j,k);
        const double source=4*pi*h*FS::length_conv*base[FS::JyOffsetIndex]/(FS::LightSpeed*FS::B_conv);
        if (fullOrbit && (step==0 || step==finalStep)) {
          const auto pos=PeriodicIndex(FirstXCell(node)+i);
          orbitCurrent[0][pos]+=4*pi*h*FS::length_conv*base[FS::JxOffsetIndex]/(FS::LightSpeed*FS::B_conv*Bref);
          orbitCurrent[1][pos]+=source/Bref;
        }
        maximum[0]=std::max(maximum[0],std::hypot(e[0],e[1],e[2])/Eref);
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        const auto* b=reinterpret_cast<const double*>(center->GetAssociatedDataBufferPointer()+
            PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
        const double change=std::hypot(b[FS::BxOffsetIndex],b[FS::ByOffsetIndex],
            b[FS::BzOffsetIndex]-Bref*field[PeriodicIndex(FirstXCell(node)+i)]);
        if (trace) std::fprintf(trace,"%d %d %d %d %a %a %a %a %a %a\n",step,
            FirstXCell(node)+i,static_cast<int>(std::lround(node->xmin[1]/h))+j,
            static_cast<int>(std::lround(node->xmin[2]/h))+k,e[0]/Eref,e[1]/Eref,e[2]/Eref,
            b[FS::BxOffsetIndex]/Bref,b[FS::ByOffsetIndex]/Bref,b[FS::BzOffsetIndex]/Bref);
        maximum[1]=std::max(maximum[1],change/Bref);
        maximum[2]=std::max(maximum[2],std::abs(curl+source)/Bref);
        maximum[3]=std::max(maximum[3],std::abs(source)/Bref);
        Require(std::isfinite(change+curl+source+e[0]+e[1]+e[2]),"SLAB-EQ: nonfinite deposited state");
        ++localCells;
      }
  }
  double norms[4];
  int cells;
  MPI_Allreduce(maximum,norms,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&localCells,&cells,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(cells==nx*ny*nz,"SLAB-EQ: physical cells do not tile the declared mesh");
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_STEP %d %.17g %.17g %.17g %.17g\n",step,norms[0],norms[1],norms[2],norms[3]);
  if (fullOrbit && (step==0 || step==finalStep)) {
    for (int i=0;i<nx;++i) std::printf("SLAB_EQ_ORBIT_J %d %d %.17g %.17g\n",step,i,
        orbitCurrent[0][i]/(ny*nz),orbitCurrent[1][i]/(ny*nz));
  }
}

inline int Run() {
  static_assert(_PIC_GC_BM_PAIR_MODE_==_PIC_GC_BM_PAIR_MODE__S2_CENTRE_ && _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_,
      "SLAB-EQ supporting fixture requires periodic S2_CENTRE");
  static_assert(_BLOCK_CELLS_X_==32 && _BLOCK_CELLS_Y_==2 && _BLOCK_CELLS_Z_==2,
      "SLAB-EQ uses eight physical blocks of 32x2x2");
  PIC::InitMPI();
  PIC::Init_BeforeParser();
  int steps;
  std::ifstream seed("slab-eq.input");
  Require(static_cast<bool>(seed>>beta>>steps) && beta>0 && beta*a<1 && steps>0,"SLAB-EQ: invalid beta or steps");
  finalStep=steps;
  for (auto& b:field) Require(static_cast<bool>(seed>>b) && b>0 && std::isfinite(b),"SLAB-EQ: invalid centre profile");
  double omegaDt=4.0;
  seed>>std::ws;
  if (!seed.eof()) Require(static_cast<bool>(seed>>omegaDt>>perturbation) && omegaDt>0 && std::isfinite(omegaDt) &&
      perturbation>=0 && std::isfinite(perturbation),"SLAB-EQ: invalid diagnostic scale or perturbation");
  if (const char* value=std::getenv("SLAB_EQ_ORBIT_SEED")) {
    char* end=nullptr;
    errno=0;
    orbitSeed=std::strtoull(value,&end,10);
    Require(errno==0 && value[0]>='0' && value[0]<='9' && end && *end=='\0' && PIC::nTotalThreads==1 &&
        omegaDt*std::sqrt(1+beta*a)<=0.2,"SLAB-EQ: invalid single-rank full-orbit seed or time step");
    fullOrbit=true;
  }
  if (const char* value=std::getenv("SLAB_EQ_PARALLEL_CONTROL")) {
    const std::string mode(value);
    Require(!fullOrbit && perturbation>0 && (mode=="beams" || mode=="cold"),
        "SLAB-EQ: choose beams or cold for the longitudinal control");
    parallelControl=mode=="beams" ? ParallelControl::TwoBeams : ParallelControl::Cold;
  }
  if (std::getenv("SLAB_EQ_FIELD_TRACE")) {
    char name[40];
    std::snprintf(name,sizeof name,"slab-field-rank%03d.txt",PIC::ThisThread);
    trace=std::fopen(name,"w");
    Require(trace!=nullptr,"SLAB-EQ: cannot open the field trace");
  }
  if (std::getenv("SLAB_EQ_REPLICA_TRACE")) {
    char name[40];
    std::snprintf(name,sizeof name,"slab-replicas-rank%03d.txt",PIC::ThisThread);
    replicaTrace=std::fopen(name,"w");
    Require(replicaTrace!=nullptr,"SLAB-EQ: cannot open the replica trace");
    FS::BoundaryDiagnostics::ObserveField=ObserveReplicas;
  }
  srand(100);
  rnd_seed(100);
  double lo[3]={},hi[3]={nx*h,ny*h,nz*h};
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  Periodic::Init(lo,hi,Resolution);
  if (PIC::ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("slab-eq.mesh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread!=0) PIC::Mesh::mesh->readMeshFile("slab-eq.mesh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  for (int s=0;s<PIC::nTotalSpecies;++s) {
    if (PIC::MolecularData::GetElectricCharge(s)<0) electron=s;
    if (PIC::MolecularData::GetElectricCharge(s)>0) ion=s;
  }
  Require(PIC::nTotalSpecies==2 && electron>=0 && ion>=0,"SLAB-EQ: expected electron and proton");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(electron,!fullOrbit);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;
  const auto units=FS::Units::ParticleChargeMass(electron);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  const auto proton=FS::Units::ParticleChargeMass(ion);
  // Match the NORM reference cyclotron rate in units of light crossing
  // time h/c. The NORM proton has unit mass and unit charge magnitude.
  Bref*=proton.mCode*FS::Units::LightSpeedSI/(std::abs(proton.qCode)*h);
#endif
  Eref=Bref*(FS::B_conv/FS::E_conv);
  electronMass=units.mCode;
  electronCharge=units.qCode;
  const double omega=std::abs(units.qCode)*Bref/electronMass;
  // T_parallel = p_mean/n. Set its speed by the maximum continuous
  // perpendicular gyro radius and set dt by the declared |Omega_ref|*dt.
  speed=gyroRadius*omega*std::sqrt((1-beta*a)/(2*(1+a)));
  const double gaussBref=Bref*FS::B_conv;
  // Magnetic pressure is B_G^2/(8*pi). In NORM both the field and the
  // species mass returned above are normalized already. In SI convert
  // the solver energy density in erg/cm^3 to the mover's J/m^3.
  pMean=beta*gaussBref*gaussBref/(8*pi);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  pMean*=FS::length_conv/FS::mass_conv;
#endif
  numberDensity=pMean/(electronMass*speed*speed);
  // The cold control changes the parallel distribution only. Its
  // perpendicular invariants, plasma frequency and Ampère load are fixed.
  if (parallelControl==ParallelControl::Cold) speed=0.0;
  dt=omegaDt/omega;
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  Periodic::InitBlockPairTable();
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(electron,numberDensity*h*h*h/(fullOrbit ? 16 : 4));
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(ion,numberDensity*h*h*h);
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();
  FS::AllowExperimentalGuidingCenterCoupling=true;
  FS::theta=0.5;
  FS::SetIC=InitialFields;
  FS::Init_IC();
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::BlockJacobiMass;
  FS::LinearSolverSettings.ResidualPolicy=FS::LinearSolverResidualPolicy::Error;
  FS::LinearSolverSettings.MaxRestarts=3;
  PIC::CPLR::FLUID::EFieldTol=1e-12;
  PIC::CPLR::FLUID::EFieldIter=200;
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_SETUP beta=%.17g dt=%.17g c=%.17g vz=%.17g B=%.17g E=%.17g density=%.17g\n",
      beta,dt,FS::LightSpeed/FS::length_conv,speed,Bref,Eref,numberDensity);
  LoadParticles();
  Periodic::ExchangeParticles();
  PIC::Parallel::UpdateGhostBlockData();
  FS::UpdateJMassMatrix();
  Measure(0);
  for (int step=1;step<=steps;++step) {
    PIC::TimeStep();
    PIC::BC::ExternalBoundary::UpdateData();
    const auto& solve=FS::LinearSolverReport;
    if (PIC::ThisThread==0) std::printf("SLAB_EQ_SOLVE %d %.17g %.17g %.17g %s\n",step,
        solve.RhsNorm/gaussBref,solve.ResidualNorm/gaussBref,solve.RelativeResidual,FS::LinearSolverStatusName(solve.Status));
    Measure(step);
  }
  if (PIC::ThisThread==0) std::printf("SLAB_EQ_COMPLETE %d\n",steps);
  if (trace) std::fclose(trace);
  if (replicaTrace) std::fclose(replicaTrace);
  MPI_Finalize();
  return EXIT_SUCCESS;
}
}
