#pragma once
#include "pic.h"
#include "ecsim/solver_config.h"
#include <cerrno>

// Linked controls for the grad-div assembly and effective full-orbit push.
// All quantities below use the A.1 NORM fixture with c=1, Bz=1/8, dt=1/4.
// This adapter prescribes fields and particles; AMPS supplies the rotation,
// cache refresh, charge/mass deposit, movement and matrix assembly.
namespace FullOrbitGuards {
using namespace ApplicationScreen;

double InputValue(const char* token) {
  char* end=nullptr;
  errno=0;
  double value=std::strtod(token,&end);
  Check(end!=token && *end=='\0' && errno!=ERANGE,"guard fixture: invalid numerical argument");
  // NaN/Inf are intentional inputs to the C1 production refusal controls.
  return value;
}

void GradDiv(int argc,char** argv) {
  Check(argc>=4,"guard fixture: missing grad-div operation");
  const std::string op=argv[3];
  Check((op=="initial" && argc==4) ||
        ((op=="setter" || op=="rebuild" || op=="next-solve" || op=="rank-divergence") && argc==5),
        "usage: --fo-guard grad-div initial|setter value|rebuild value|next-solve value|rank-divergence value");
  // Each rank has the same production mesh, even on a vacuum launch. The
  // requested coefficient comes from the deck for the first build.
  // With no markers, B constant and E zero, the Maxwell increment vanishes.
  // This isolates matrix construction and cache invalidation. The receipt
  // and stored blend can change even though the homogeneous solution stays
  // exactly zero. An orbit or a wave would be needed to measure dispersion.
  FS::TimeStep();
  const double initial=FS::AssembledCorrectionFactorDivE();
  Check(std::isfinite(initial) && initial==FS::corrCoeff,"guard fixture: initial blend absent from matrix");
  if (op!="initial") {
    const double value=InputValue(argv[4]);
    if (op=="setter") FS::SetCorrectionFactorDivE(value);  // same setter as the FLUID reader
    else if (op!="rank-divergence" || PIC::ThisThread==1) FS::corrCoeff=value;
    if (op=="rebuild") FS::BuildMatrix();                  // including deliberate invalid rebuilds
    else FS::TimeStep();                                   // no intervening mesh change
    Check(FS::AssembledCorrectionFactorDivE()==value,"guard fixture: stale matrix blend on update");
  }
  if (PIC::ThisThread==0) std::printf("FO_GRAD_DIV_V1 %d %.17g %.17g\n",_PIC_STENCIL_NUMBER_,initial,FS::AssembledCorrectionFactorDivE());
}

void Mover(int argc,char** argv) {
  Check(argc==4,"usage: --fo-guard mover parallel|rotation|wrong-buffer");
  const std::string op=argv[3];
  Check(op=="parallel" || op=="rotation" || op=="wrong-buffer","guard fixture: unknown push control");
  // Set the midpoint field only. Every marker is strictly interior to its
  // block and the fields are constant on its complete interpolation support.
  // The planted wrong-buffer control gives the push the integer-time value.
  // The independent velocity criterion always uses the intended midpoint.
  const double Ez=(op=="parallel") ? 1./32 : 0.;
  const Vec initial=(op=="rotation") ? Vec{1./16,0,0} : Vec{0,0,0};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& cell) {
    auto* grid=Corner(node,i,j,k);
    grid[FS::OffsetE_HalfTimeStep/sizeof(double)+2]=Ez;
    if (cell!=Index{4,4,4}) return;
    for (int s:species) {
      double x[]={4.5,4.5,4.5}, correction=1; Vec v=initial;
      PB::InitiateParticle(x,v.data(),&correction,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    }
  });
  PIC::BC::ExternalBoundary::UpdateData();
  // Verify both gathered electric levels *before* the normal mover refresh,
  // and reconstruct the native implicit current at a corner shared by the
  // two markers. At the cell centre W=1/8 for all eight corners. For B along
  // z, t=qBdt/(2mc) gives v'_x=(1-t²)/(1+t²) v_x and v'_y=-2t/(1+t²)v_x;
  // parallel to B, v'_z-v_z=qEz dt/m. The Maxwell current includes the
  // full consistent 27-block mass action at the prescribed E^(n+theta).
  // NORM sets E_conv=1; qGaussian and mGaussian are the actual values read
  // through the production conversion. With dt=1/4 the z impulses are
  // -1/128 (electron) and +1/3200 (ion). The wrong-buffer control makes
  // E_mid zero but retains these same independently calculated targets.
  FS::UpdateJMassMatrix();
  FS::BuildMatrix();
  Vec expected[2], expectedCurrent{};
  for (int a=0;a<2;++a) {
    const auto p=FS::Units::ParticleChargeMass(species[a]);
    const double t=p.qGaussian*b0*dt/(2*p.mGaussian*FS::LightSpeed);
    expected[a]={(1-t*t)/(1+t*t)*initial[0],-2*t/(1+t*t)*initial[0],
                 op=="rotation" ? 0. : p.qGaussian*dt/(32*p.mGaussian)};
    for (int d=0;d<3;++d) expectedCurrent[d]+=p.qGaussian*(initial[d]+expected[a][d])/(16.*8*2);
  }
  // Each term above is q*(1/16)*(1/8)*(v^n+v^(n+1))/2: the represented
  // particle weight is 1/16, the centre-to-corner shape is 1/8 and the
  // midpoint velocity is the arithmetic mean of the endpoint velocities.
  // Unit cell volume is one. For the native moment below, only column z
  // contributes because E_x=E_y=0; the 27 z columns start at 2*27.
  // This comparison would detect a consistent mover combined with a
  // deposit sampling a different electric level or using the wrong weight.
  Vec numericalCurrent{};
  double seenE[2]{};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& cell) {
    if (cell!=Index{4,4,4}) return;
    // Probe the actual configured Boris force path at the two marker states.
    // The non-relativistic split returns a and omega such that
    // dv/dt=a + omega x v. With no target gravity or external coupler, both
    // are exactly zero even though the self-consistent midpoint E is finite.
    // This is the independently checked source contrast for the push test.
    for (long p=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];p!=-1;p=PB::GetNext(p)) {
      using PIC::Mover::BorisSplitAcceleration_default;
      auto* marker=PB::GetParticleDataPointer(p);
      double x[3],v[3],a[3],omega[3];
      PB::GetX(x,marker);
      PB::GetV(v,marker);
      _PIC_PARTICLE_MOVER__BORIS_SPLIT_ACCELERATION_(a,omega,PB::GetI(marker),p,x,v,node);
      for (int d=0;d<3;++d) Check(a[d]==0 && omega[d]==0,"guard fixture: unexpected background force");
    }
    auto* e=Corner(node,i,j,k);
    for (int dx=0;dx<=1;++dx) for (int dy=0;dy<=1;++dy) for (int dz=0;dz<=1;++dz) {
      auto* neighbour=Corner(node,i+dx,j+dy,k+dz);
      seenE[0]+=neighbour[FS::CurrentEOffset/sizeof(double)+2]/8;
      seenE[1]+=neighbour[FS::OffsetE_HalfTimeStep/sizeof(double)+2]/8;
    }
    for (int d=0;d<3;++d) {
      numericalCurrent[d]=e[FS::JxOffsetIndex+d];
      for (int c=0;c<27;++c)
        numericalCurrent[d]+=e[FS::MassMatrixOffsetIndex+FS::MassMatrixOffsetTable[d][54+c]]*Ez*FS::E_conv;
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,numericalCurrent.data(),3,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,seenE,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(seenE[0]==0 && seenE[1]==Ez,"guard fixture: incorrect initial field buffers");
  PIC::Mover::MoveParticles();
  Vec measured[2]{};
  int counts[2]{};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index&) {
    // FirstCellParticleTable uses the physical cell index, without ghosts.
    for (long ptr=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];ptr!=-1;ptr=PB::GetNext(ptr)) {
      auto* marker=PB::GetParticleDataPointer(ptr);
      const int s=(PB::GetI(marker)==species[0])?0:1;
      PB::GetV(measured[s].data(),marker);
      ++counts[s];
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (auto& v:measured) MPI_Allreduce(MPI_IN_PLACE,v.data(),3,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(counts[0]==1 && counts[1]==1,"guard fixture: wrong marker count");
  if (PIC::ThisThread==0) std::printf("FO_MOVER_V1 %s %s %s field=ECSIM-midpoint background_acceleration=0 background_rotation=0 E_integer_z=%.17g E_midpoint_z=%.17g electron=(%.17g,%.17g,%.17g) ion=(%.17g,%.17g,%.17g)\n",
    op.c_str(),PIC::Mover::EffectiveECSIMFullOrbitMover(),PIC::Mover::EffectiveECSIMFullOrbitMoverRoute(),seenE[0],seenE[1],
    measured[0][0],measured[0][1],measured[0][2],measured[1][0],measured[1][1],measured[1][2]);
  for (int s=0;s<2;++s) for (int d=0;d<3;++d)
    Check(std::isfinite(measured[s][d]) && std::abs(measured[s][d]-expected[s][d])<=64*std::numeric_limits<double>::epsilon()/16,
          "guard fixture: midpoint velocity mismatch");
  for (int d=0;d<3;++d)
    Check(std::isfinite(numericalCurrent[d]) && std::abs(numericalCurrent[d]-expectedCurrent[d])<=128*std::numeric_limits<double>::epsilon()/(16*8*16),
          "guard fixture: midpoint current mismatch");
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc>=4,"usage: amps --fo-guard grad-div|mover operation [value]");
  FS::SolverConfig::Enable();
  FullOrbitSparse::Initialize("rest");
  const std::string kind=argv[2];
  if (kind=="grad-div") GradDiv(argc,argv);
  else if (kind=="mover") Mover(argc,argv);
  else Check(false,"guard fixture: unknown guard");
  MPI_Finalize();
  return 0;
}
}
