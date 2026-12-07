#pragma once

// Linked, prescribed-field experiment in NORM units. Use the same charge
// deposit and the same closed-surface current observer as the self-consistent
// sphere experiment. Here the entire trajectory is fixed by E=B=0 and the
// initial condition. A measured charge/current mismatch can therefore be
// localized without fitting a velocity or subtracting an estimated force.
namespace FullOrbitFixedTransport {
using namespace ApplicationScreen;

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==5,"usage: --fo-fixed-transport electron|ion outward|inward|stationary base|halfdt|fine|fine-halfdt");
  const std::string sign=argv[2],direction=argv[3],level=argv[4];
  Check(sign=="electron" || sign=="ion","fixed transport: invalid species");
  Check(direction=="outward" || direction=="inward" || direction=="stationary","fixed transport: invalid direction");
  Check(level=="base" || level=="fine" || level=="halfdt" || level=="fine-halfdt","fixed transport: invalid resolution");
  Check(!periodicScreen && blockCells==Index{4,4,4},"fixed transport: requires bounded four-cell blocks");
  PIC::Mover::RequireECSIMFullOrbitMover();
  const bool fine=level=="fine" || level=="fine-halfdt";
  const bool half=level=="halfdt" || level=="fine-halfdt";
  const int n=fine ? 16 : 8;
  FullOrbitSparse::Initialize("rest",{n,n,n},fine ? .5 : 1.,half ? .0625 : .125,
      FullOrbitSparse::DiagnosticDomain::PinnedFace,[](){b0=0.; SetFields();});
  Check(FS::ComovingCurrent::Selection()==FS::ComovingCurrent::Mode::Laboratory &&
        !FS::DoDivECorrection && FS::corrCoeff==0. && !absorbingBody,"fixed transport: requires uncorrected laboratory current and empty box");

  // All dimensions and timesteps are dyadic. The upper z face is at 6.
  // Keeping the transverse coordinates away from its rim makes the two
  // transverse shape sums unity without forcing a marker onto a mesh knot.
  // The box has no plasma reservoir, embedded surface or Maxwell field solve.
  constexpr double represented=1./16384.;
  int sp=species[sign=="ion" ? 1 : 0];
  Vec start{31./8,33./8,direction=="outward" ? 497./128 : (direction=="inward" ? 913./128 : 6.125)};
  Vec velocity{0.,0.,direction=="outward" ? .25 : (direction=="inward" ? -.25 : 0.)};
  auto* owner=PIC::Mesh::mesh->findTreeNode(start.data());
  if(owner->Thread==PIC::ThisThread) {
    double correction=represented/owner->block->GetLocalParticleWeight(sp);
    PB::InitiateParticle(start.data(),velocity.data(),&correction,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
  }
  const int last=std::lround(13./dt), low=n/4,high=3*n/4;
  if(!PIC::ThisThread) std::printf("FO_FIXED_TRANSPORT_V1 species=%s direction=%s level=%s ranks=%d h=%.17g dt=%.17g steps=%d\n",
      sign.c_str(),direction.c_str(),level.c_str(),PIC::nTotalThreads,h,dt,last);
  for(int step=0;step<=last;++step) {
    // One sample at the deposition position X^(n+1/2). Jhat and M come
    // from the production assembly; at prescribed E_theta=0, M E_theta
    // vanishes. Read all six signed faces with the normal production-row
    // observer. The independent scorer uses only the launch and cell width.
    FS::ComputeNetCharge(false);
    FS::UpdateJMassMatrix();
    if(step==0) FS::BuildMatrix();
    FullOrbitBodyCharge::ObserveMidpointCurrent(false);

    // Sum full cell volumes once on physical owners. Store actual marker
    // phase space as a separate control against lost, duplicated, reweighted
    // or spuriously accelerated markers, including after crossing MPI bins.
    long double allCharge=0.,enclosed=0.,state[7]{};
    int live=0;
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& ix) {
      auto* centre=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const long double q=Centre(b,i,j,k)[FS::netChargeNewIndex]*centre->Measure;
      allCharge+=q;
      if(std::all_of(ix.begin(),ix.end(),[&](int t){return t>=low && t<high;})) enclosed+=q;
      const int bin=i+blockCells[0]*(j+blockCells[1]*k);
      for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
        auto* data=PB::GetParticleDataPointer(p);
        Check(PB::GetI(data)==sp,"fixed transport: unexpected particle species");
        ++live;
        for(int d=0;d<3;++d) {
          state[d]+=PB::GetX(data)[d];
          state[3+d]+=PB::GetV(data)[d];
        }
        state[6]+=b->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(data);
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,&live,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long double sums[]{allCharge,enclosed,state[0],state[1],state[2],state[3],state[4],state[5],state[6]};
    MPI_Allreduce(MPI_IN_PLACE,sums,9,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if(!PIC::ThisThread) {
      std::printf("FO_FIXED_SAMPLE %d %d",step,live);
      for(auto value:sums) std::printf(" %.17Lg",value);
      std::printf(" %.17Lg\n",FullOrbitBodyCharge::midpointCurrentFlux);
    }
    if(step<last) {
      PIC::Mover::MoveParticles();
      PIC::Parallel::ExchangeParticleData();
    }
  }
  if(!PIC::ThisThread) std::puts("FO_FIXED_TRANSPORT_END");
  MPI_Finalize();
  return 0;
}
}
