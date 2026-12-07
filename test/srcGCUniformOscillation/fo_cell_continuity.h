#pragma once
#include "ecsim/centre_charge_transport.h"

// Passive records for a small uniform bounded mesh. The on/off comparison
// follows exactly the same mover, field solve, reservoir and particle exchange.
// Stream owner-keyed records to disk so the independent scorer can use the
// real staggered charge levels without asking production to rotate them again.
namespace FullOrbitCellContinuity {
using namespace ApplicationScreen;
namespace Store=FS::InsulatingBodyCharge;
using FullOrbitLedger::Write;
using FullOrbitLedger::Open;
inline int advance=0;
inline bool observe=false;
inline int NodalID(const Index& x) {
  return x[0]+(cells[0]+1)*(x[1]+(cells[1]+1)*x[2]);
}

template<class Visitor> void VisitCorners(Visitor visit) {
  // A boundary high plane is a distinct physical plane, including its
  // edges/vertex. On internal seams only the adjacent positive-side cell
  // owns the corner. CellID's periodic reduction would alias opposing walls.
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    for(int dz=0;dz<=int(x[2]==cells[2]-1);++dz)
      for(int dy=0;dy<=int(x[1]==cells[1]-1);++dy)
        for(int dx=0;dx<=int(x[0]==cells[0]-1);++dx) {
          Index at{x[0]+dx,x[1]+dy,x[2]+dz};
          visit(at,Corner(b,i+dx,j+dy,k+dz));
        }
  });
}

inline void Close(FILE* f) { Check(std::fclose(f)==0,"continuity: incomplete trace"); }

#include "fo_face_transport_witness.h"

inline void Current(bool before) {
  if(before) return;
  FullOrbitBodyCharge::ObserveMidpointCurrent(false); // independent interior-cube witness
  if(!observe) return;
  const int nodes=(cells[0]+1)*(cells[1]+1)*(cells[2]+1);
  std::vector<double> half(3*nodes);
  VisitCorners([&](const Index& x,const double* data) {
    for(int d=0;d<3;++d)
      half[3*NodalID(x)+d]=FS::E_conv*data[FS::OffsetE_HalfTimeStep/sizeof(double)+d];
  });
  MPI_Allreduce(MPI_IN_PLACE,half.data(),half.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  FILE* f=Open("current",advance);
  VisitCorners([&](const Index& x,const double* data) {
    // Evaluate the *consumed*, generally non-diagonal block row before the
    // end-of-push deposit overwrites it. Pinned-plane deposited currents
    // remain accessible as plasma witnesses. Constraint forces are separate.
    std::array<double,10> row{double(NodalID(x))};
    const auto* mass=data+FS::MassMatrixOffsetIndex;
    constexpr int shift[]={0,-1,1};
    for(int d=0;d<3;++d) {
      long double response=0.;
      for(int iz=0;iz<3;++iz) for(int iy=0;iy<3;++iy) for(int ix=0;ix<3;++ix) {
        const Index y{x[0]+shift[ix],x[1]+shift[iy],x[2]+shift[iz]};
        for(int v=0;v<3;++v) {
          const double m=mass[FS::MassMatrixOffsetTable[d][27*v+ix+3*iy+9*iz]];
          if(m==0.) continue;
          for(int a=0;a<3;++a) Check(y[a]>=0 && y[a]<=cells[a],"continuity: mass column outside pinned box");
          response+=static_cast<long double>(m)*half[3*NodalID(y)+v];
        }
      }
      row[1+d]=data[FS::JxOffsetIndex+d];row[4+d]=response;row[7+d]=half[3*NodalID(x)+d];
    }
    Write(f,row);
  });
  Close(f);
}

// Forward to the ordinary application callback exactly once. Capture its
// first contact and incident *kicked* velocity. These survive the deletion
// of the incident marker, or its reflection and migration to another rank.
inline int Contact(int sp,long id,double* x,double* v,double& interval,void* block,void* sphere) {
  const Vec contact{x[0],x[1],x[2]}, incident{v[0],v[1],v[2]};
  const int result=CollectAtSphere(sp,id,x,v,interval,block,sphere);
  const bool absorbed=result==_PARTICLE_DELETED_ON_THE_FACE_;
  Check(absorbed || result==_PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_,"continuity: unsupported disposition");
  if (observe) FaceWitness::SphereContact(int(sp==species[1]),contact,absorbed);
  std::printf("FO_CELL_CONTACT %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",
    advance,int(sp==species[1]),int(absorbed),contact[0],contact[1],contact[2],incident[0],incident[1],incident[2]);
  return result;
}

// Evaluate production's depositing-rank pointer stencil in scratch memory.
// The physical cell key and normalized weight let the offline oracle detect a
// missing positive-weight MPI neighbour even if the global charge still sums
// to q after renormalization. Ghost layers share the owner's physical key.
inline void WriteSupport(FILE* file,Block* b,const Index& blockOrigin,int speciesIndex,double* pos) {
  PIC::InterpolationRoutines::CellCentered::cStencil stencil(false);
  stencil=*PIC::InterpolationRoutines::CellCentered::Linear::InitStencil(pos,b);
  for(int t=0;t<stencil.Length;++t) {
    const int local=stencil.LocalCellID[t];
    Index key{blockOrigin[0]+local%_TOTAL_BLOCK_CELLS_X_-_GHOST_CELLS_X_,
      blockOrigin[1]+(local/_TOTAL_BLOCK_CELLS_X_)%_TOTAL_BLOCK_CELLS_Y_-_GHOST_CELLS_Y_,
      blockOrigin[2]+local/(_TOTAL_BLOCK_CELLS_X_*_TOTAL_BLOCK_CELLS_Y_)-_GHOST_CELLS_Z_};
    for(int d=0;d<3;++d) Check(key[d]>=0 && key[d]<cells[d],"continuity: external support key");
    Write(file,std::array<double,3>{double(speciesIndex),double(CellID(key)),stencil.Weight[t]});
  }
}

inline void Snapshot(bool sphere) {
  FILE* support=observe ? Open("support",advance) : nullptr;
  FILE* centres=Open("centre",advance),*markers=Open("particle",advance),*corners=Open("electric",advance);
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    auto* c=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    const auto* data=Centre(b,i,j,k);
    const auto* magnetic=data+FS::CurrentBOffset/sizeof(double);
    // Maxwell and the centre scatter divide by the full Cartesian volume,
    // also on cells intersecting the sphere. Mesh::Measure there may be
    // the exterior particle volume and would suppress both charge and flux.
    const double volume=h*h*h;
    Write(centres,std::array<double,7>{double(CellID(x)),data[FS::netChargeNewIndex]*volume,
      sphere ? Store::Density(c,false)*volume : 0., data[FS::divEIndex]*volume/(4*pi),
      magnetic[0],magnetic[1],magnetic[2]});
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      auto* particle=PB::GetParticleDataPointer(p);
      const int sp=PB::GetI(particle);
      const auto* pos=PB::GetX(particle);const auto* vel=PB::GetV(particle);
      const double charge=FS::Units::ParticleChargeMass(sp).qGaussian*b->block->GetLocalParticleWeight(sp)*
        PB::GetIndividualStatWeightCorrection(particle);
      if (observe) FaceWitness::Marker(int(sp==species[1]),charge,pos,vel);
      if(support) WriteSupport(support,b,{x[0]-i,x[1]-j,x[2]-k},int(sp==species[1]),PB::GetX(particle));
      Write(markers,std::array<double,9>{double(sp==species[1]),double(PIC::ThisThread),charge,
        pos[0],pos[1],pos[2],vel[0],vel[1],vel[2]});
    }
  });
  VisitCorners([&](const Index& x,const double* data){
    const auto* e=data+FS::CurrentEOffset/sizeof(double);
    Write(corners,std::array<double,4>{double(NodalID(x)),e[0],e[1],e[2]});
  });
  Close(centres);Close(markers);Close(corners);
  if(support) Close(support);
  if (observe) FaceWitness::FinishSnapshot();
}

inline void AddMarker(int sp,Vec x,Vec v) {
  auto* owner=PIC::Mesh::mesh->findTreeNode(x.data());
  if(owner->Thread!=PIC::ThisThread) return;
  double w=0x1p-14/owner->block->GetLocalParticleWeight(sp);
  PB::InitiateParticle(x.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
}

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==6,"usage: --fo-cell-continuity axial|oblique|exit|absorb|reflect|pair-sphere|pair-empty electron|ion base|halfdt|fine|fine-halfdt on|off");
  const std::string kind=argv[2],sign=argv[3],level=argv[4],mode=argv[5];
  const bool reflect=kind=="reflect" || kind=="reflect-late" || kind=="reflect-end";
  const bool absorb=kind=="absorb" || kind=="absorb-late" || kind=="absorb-end";
  const bool coupled=kind=="pair-sphere" || kind=="pair-empty",sphere=kind=="pair-sphere" || absorb || reflect;
  Check(coupled || sphere || kind=="axial" || kind=="oblique" || kind=="exit" || kind=="stationary","continuity: unknown fixture");
  Check(sign=="electron" || sign=="ion","continuity: unknown incident sign");
  Check(mode=="on" || mode=="off","continuity: invalid observer mode");
  observe=mode=="on";
  FaceWitness::prescribedExit=kind=="exit";
  const bool fine=level=="fine" || level=="fine-halfdt",half=level=="halfdt" || level=="fine-halfdt";
  Check(fine || half || level=="base","continuity: invalid refinement");
  Check(!periodicScreen && blockCells==Index{4,4,4} && FS::E_conv==1.,"continuity: bounded NORM build required");
  PIC::Mover::RequireECSIMFullOrbitMover();
  FS::SphereMaterial::Settings material;
  if(reflect) material.particleBoundary=FS::SphereParticleBoundary::Policy::Ambipolar;
  FS::SphereMaterial::Configure(material);
  if(sphere) Store::Register();
  sphereCenter={4.125,3.875,4.125};
  const int n=fine ? 16 : 8;
  const double baseStep=kind=="axial" ? .125 : .25;
  FullOrbitSparse::Initialize("rest",{n,n,n},fine ? .5 : 1.,half ? baseStep/2 : baseStep,
    sphere ? FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere : FullOrbitSparse::DiagnosticDomain::PinnedFace,
    coupled ? SetFields : +[](){b0=0.;SetFields();});
  Check(!FS::DoDivECorrection && FS::corrCoeff==0 && FS::theta==.5 && FS::ComovingCurrent::Selection()==FS::ComovingCurrent::Mode::Laboratory,
    "continuity: requires uncorrected laboratory midpoint current");
  FS::BoundedFullOrbitFields::Enable();
  if(sphere) {
    Store::InitializeFresh();
    absorbingBody->ParticleSphereInteraction=Contact; // same hit witness for the on/off replay
  }
  if(coupled) FS::BoundedFullOrbitFields::observeAdvanceExchange=Current;
  const int s=sign=="ion";
  double duration=6.;
  if(coupled || sphere) {
    // Prescribed contacts occur on the third push, inside a complete two-push
    // window. Reflection uses a tangent component so its chord is distinguishable.
    // Choose the transverse offset so the oblique orbit reaches the north
    // pole at the declared fraction f of step three. All coordinates are
    // dyadic. The physical sphere routine decides the endpoint convention.
    const double fraction=(kind=="absorb-end" || kind=="reflect-end") ? 1. :
      ((kind=="absorb-late" || kind=="reflect-late") ? .75 : .25);
    const double transit=(2.+fraction)*dt;
    Vec x=sphereCenter;
    x[2]+=sphereRadius+(coupled ? 3./128 : transit*.25);
    if(reflect) x[0]-=transit*.0625;
    AddMarker(species[s],x,{reflect ? .0625 : 0.,0.,-.25});
    if(coupled) AddMarker(species[1-s],x,{0.,0.,.25});
    else duration=2.;
  } else if(kind=="axial") {
    AddMarker(species[s],{31./8,33./8,497./128},{0.,0.,.25});duration=13.;
  } else if(kind=="stationary") {
    AddMarker(species[s],{3.875,4.125,6.125},{0.,0.,0.});duration=2.;
  } else if(kind=="exit") {
    // Off-centred near three physical walls; the first exit is solely at +x.
    AddMarker(species[s],{7.8125,.0625,7.9375},{.25,0.,0.});duration=2.;
  } else {
    AddMarker(species[s],{3.625,3.75,3.875},{.25,.1875,.125});duration=4.;
  }
  const int last=std::lround(duration/dt);
  if (observe && !PIC::ThisThread) std::puts("FO_FACE_TRANSPORT_V1");
  if(!PIC::ThisThread) std::printf("FO_CELL_V1 %s %s %s %s n=%d dt=%.17g last=%d ranks=%d\n",
    kind.c_str(),sign.c_str(),level.c_str(),mode.c_str(),n,dt,last,PIC::nTotalThreads);
  for(advance=0;advance<=last;++advance) {
    if(advance) {
      if(coupled) PIC::TimeStep();
      else {
        FS::UpdateJMassMatrix();
        if(advance==1) FS::BuildMatrix();
        Current(false);
        FS::SphereParticleBoundary::BeginSweep();
        PIC::Mover::MoveParticles();
        FS::SphereParticleBoundary::EndSweep();
        PIC::Parallel::ExchangeParticleData();
        if(sphere) Store::CompleteStep();
      }
    }
    // Both fixture arms publish these standard diagnostic buffers identically.
    // false preserves charge history. The observer itself only reads them and
    // never calls the correction, moves a particle or changes a Maxwell row.
    FS::ComputeNetCharge(false);FS::ComputeDivE();
    Snapshot(sphere);
    if(advance && coupled && observe) {
      auto* f=Open("matrix",advance);
      FullOrbitLedger::VisitReturnedRows(advance,[&](const Index& x,int d,double du,double rhs,double r,double err) {
        Write(f,std::array<double,6>{double(NodalID(x)),double(d),du,rhs,r,err});
      });
      Close(f);
      if(!PIC::ThisThread) {
        const auto& report=FS::LinearSolverReport;
        std::printf("FO_CELL_SOLVE %d %d %d %.17g %.17g\n",advance,int(report.Status),
          report.nGmresIterations,report.Tol,report.RelativeResidual);
      }
    }
    if(advance && !PIC::ThisThread) std::printf("FO_CELL_CUBE %d %.17Lg\n",advance,FullOrbitBodyCharge::midpointCurrentFlux);
  }
  if(!PIC::ThisThread) std::puts("FO_CELL_END");
  MPI_Finalize();return 0;
}
}
