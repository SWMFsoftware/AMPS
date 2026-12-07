#pragma once

// Independent of the proposed replacement current: this experiment observes
// what the *existing* laboratory-frame ECSIM scatter actually deposits. With
// prescribed E=0 the assembled Jhat is already the complete Maxwell current
// (M E_theta = 0). Its midpoint velocity is the magnetic rotation used by
// Lapenta2017. Advancing Maxwell here would excite a single-particle
// self-field and destroy the analytically known reference orbit.
namespace FullOrbitFaceOrbits {
using namespace ApplicationScreen;
inline double guideStrength;
inline void Prescribe() { b0=guideStrength; axis={0,0,1}; SetFields(); }

inline void MoveInPrescribedFields() {
  PIC::Mover::MoveParticles();
  PIC::Parallel::ExchangeParticleData();
  Periodic::ExchangeParticles();
}

inline void VerifyMesh(int n,double spacing) {
  int owned=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index& index) {
    ++owned;
    for (int d=0;d<3;++d)
      Check(index[d]>=0 && index[d]<n &&
          std::abs((block->xmax[d]-block->xmin[d])/blockCells[d]-spacing)<1e-12*spacing,
          "face orbit: physical extent or cell spacing differs from the card");
  });
  MPI_Allreduce(MPI_IN_PLACE,&owned,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(owned==n*n*n,"face orbit: incorrect physical cell count");
}

inline void Attach(int sp,Vec x,Vec v,double number) {
  auto* owner=PIC::Mesh::mesh->findTreeNode(x.data());
  Check(owner,"face orbit: marker has no owner");
  if(owner->Thread!=PIC::ThisThread) return;
  Check(owner->block && number>0 && std::isfinite(number),"face orbit: invalid marker or block");
  double weight=number/owner->block->GetLocalParticleWeight(sp);
  PB::InitiateParticle(x.data(),v.data(),&weight,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
}

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==3 && periodicScreen && blockCells==Index{8,8,8},
    "usage on fo-face-gyration-periodic: --fo-face-orbit gyro24|gyro48|small|oblique|axial|reverse");
  const std::string kind=argv[2];
  const bool gyrates=kind=="gyro24" || kind=="gyro48" || kind=="small";
  Check(gyrates || kind=="oblique" || kind=="axial" || kind=="reverse","face orbit: unknown case");
  const int period=kind=="gyro48" ? 48 : 24;
  const double interval=gyrates ? (period==24 ? 4. : 2.) : 0.25;
  const int last=gyrates ? 2*period : 160;
  Vec start{2.625,3.75,3.875}, velocity{.25,.1875,.125};
  guideStrength=0;
  if(gyrates) {
    // The signed electron gyrofrequency is -Bz. The Cayley rotation of v
    // through +2*pi/M is exact when |Omega| dt/2=tan(pi/M). The drift uses
    // v_new, not its mean. The chord length is 2*r*sin(pi/M). Offset the
    // first stored half-position to reproduce the oracle polygon exactly.
    const double a=2*pi/period, radius=kind=="small" ? .6 : 1.5;
    guideStrength=2*std::tan(a/2)/interval;
    velocity={0.,2*radius*std::sin(a/2)/interval,0.};
    start={8.3+radius+interval*std::sin(a)*velocity[1]/2,
           7.9-interval*std::cos(a)*velocity[1]/2,8.5};
  } else if(kind=="axial") velocity={.25,0,0};
  PIC::Mover::RequireECSIMFullOrbitMover();
  FullOrbitSparse::Initialize("rest",{16,16,16},1.,interval,
                              FullOrbitSparse::DiagnosticDomain::Periodic,Prescribe);
  VerifyMesh(16,1.);
  Check(FS::ComovingCurrent::Selection()==FS::ComovingCurrent::Mode::Laboratory &&
    !FS::DoDivECorrection && FS::corrCoeff==0 && !absorbingBody,"face orbit: incompatible field configuration");
  const int sp=species[gyrates || kind=="reverse" ? 0 : 1];
  constexpr double number=0x1p-14;
  Attach(sp,start,velocity,number);
  const double charge=FS::Units::ParticleChargeMass(sp).qGaussian*number;
  FILE* history=FullOrbitLedger::Open("orbit",0);
  std::vector<double> integral(CellCount()*3);
  if(!PIC::ThisThread) std::printf("FO_FACE_ORBIT_V1 %s %d %.17g %.17g %d\n",kind.c_str(),last,dt,charge,PIC::nTotalThreads);
  for(int step=0;step<=last;++step) {
    if(step<last) FS::UpdateJMassMatrix();
    // Deposit n samples on a closed cycle and steps 1..159 on the open
    // trail. Each cycle gets an independent signed map, in units of the
    // represented marker charge. The scorer reconstructs each face flux
    // from four *actual owner* corner currents, then takes its divergence.
    ForOwnedCells([&](Block* block,int i,int j,int k,const Index& index) {
      if(step<last && (gyrates || step>0)) {
        const auto* jhat=Corner(block,i,j,k)+FS::JxOffsetIndex;
        for(int d=0;d<3;++d) integral[3*CellID(index)+d]+=dt*jhat[d]/charge;
      }
      const int bin=i+blockCells[0]*(j+blockCells[1]*k);
      for(long id=block->block->FirstCellParticleTable[bin];id!=-1;id=PB::GetNext(id)) {
        const auto* x=PB::GetX(id); const auto* v=PB::GetV(id);
        FullOrbitLedger::Write(history,std::array<double,7>{double(step),x[0],x[1],x[2],v[0],v[1],v[2]});
      }
    });
    if(step==last-1 || (gyrates && step==period-1)) {
      FILE* f=FullOrbitLedger::Open("orbit-current",step+1);
      ForOwnedCells([&](Block*,int,int,int,const Index& index) {
        const int key=CellID(index);
        FullOrbitLedger::Write(f,std::array<double,4>{double(key),integral[3*key],integral[3*key+1],integral[3*key+2]});
      });
      Check(std::fclose(f)==0,"face orbit: incomplete current history");
      std::fill(integral.begin(),integral.end(),0.);
    }
    if(step<last) MoveInPrescribedFields();
  }
  Check(std::fclose(history)==0,"face orbit: incomplete orbit history");
  if(!PIC::ThisThread) std::puts("FO_FACE_ORBIT_END");
  MPI_Finalize(); return 0;
}
}
