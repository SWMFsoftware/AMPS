#pragma once
#include "ecsim/sphere_material.h"
#include "ecsim/sphere_particle_boundary.h"

// Full host mover with analytically straight drifts. An incoming negative
// marker, two competing positives, then a double-weight negative distinguish
// the policy's sign, absolute weight, strict positive threshold, and exact
// half-weight tie. A second surface cell is visited while the first has
// positive charge: a spatially lumped/global admission rule would fail.
// The application callback, control-volume charge transfer, exchange and
// snapshots below are the same entities used by the normal bounded run.
namespace FullOrbitSphereParticles {
using namespace ApplicationScreen;
namespace Policy=FS::SphereParticleBoundary;
namespace Store=FS::InsulatingBodyCharge;
inline void ZeroFields(){b0=0.;SetFields();}

// Leave a nonzero positive budget in the checkpoint. A missing or reset
// admission field reverses the next electron's disposition. Comparing only
// total particle charge or checking that the file opens would miss this.
inline int ResumeControl(const std::string& action,const std::string& directory) {
  namespace Restart=FS::StandaloneRestart;
  const bool resume=action=="resume",writer=action=="write";
  Check(resume || writer || action=="whole","invalid ambipolar restart action");
  if(resume) Restart::BeginResume();
  Store::Register();
  sphereCenter={4.125,3.875,4.125};
  FullOrbitSparse::Initialize("rest",{8,8,8},1.,.25,FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere,ZeroFields);
  FS::BoundedFullOrbitFields::Enable();
  constexpr std::uint64_t fixture=0x53504841504c3031ULL;
  if(resume){
    Check(Restart::Restore(directory,fixture)==1,"ambipolar test needs the completed first step");
    Store::InitializeRestored();
  } else Store::InitializeFresh();
  constexpr double w=0x1p-26;
  for(int n=resume?2:1;n<=(writer?1:3);++n) {
    if(n!=2) {
      Vec x=sphereCenter,v{};x[2]+=sphereRadius+1./128;v[2]=-.125;
      auto* from=PIC::Mesh::mesh->findTreeNode(x.data());
      if(from->Thread==PIC::ThisThread){
        int sp=species[n==1?1:0];
        double correction=w/from->block->GetLocalParticleWeight(sp);
        PB::InitiateParticle(x.data(),v.data(),&correction,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,from);
      }
    }
    PIC::TimeStep();
    double budget=0,surface=0; long long live=0;
    ForOwnedCells([&](Block* node,int i,int j,int k,const Index&){
      budget+=Policy::OwnedCharge(node,i,j,k);
      auto* cell=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      surface+=Store::Density(cell,false);  // each physical cell has unit volume
      for(long p=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];p!=-1;p=PB::GetNext(p)) ++live;
    });
    MPI_Allreduce(MPI_IN_PLACE,&budget,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&surface,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&live,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    const double expected=n<3 ? w*FS::Units::ParticleChargeMass(species[1]).qGaussian : 0.;
    Check(!live && std::abs(budget-expected)<=1e-13*w && std::abs(surface-expected)<=1e-13*w,
          "ambipolar restart discarded or replayed an admitted impact");
    if(!PIC::ThisThread) std::printf("FO_SPHERE_POLICY_HISTORY step=%d budget=%.17g retained=%.17g live=%lld\n",n,budget,surface,live);
  }
  if(writer) Restart::Save(directory,fixture);
  if(!PIC::ThisThread) std::printf("FO_SPHERE_POLICY_RESTART action=%s PASS\n",action.c_str());
  MPI_Finalize();return 0;
}
inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(!periodicScreen && (argc==3 || ((argc==5 || argc==7) && std::string(argv[3])=="-i")),
        "usage: --fo-sphere-particles absorb|ambipolar [-i FILE]");
  const std::string expected=argv[2];
  Check(expected=="absorb" || expected=="ambipolar","unknown sphere test oracle");
  const bool gated=expected=="ambipolar";
  auto material=argc>=5 ? FS::SphereMaterial::ReadInputFile(argv[4]) : FS::SphereMaterial::Settings{};
  FS::SphereMaterial::Configure(material);
  Check((Policy::Selection()==Policy::Policy::Ambipolar)==gated,"requested sphere policy differs from test oracle");
  if(argc==7){
    Check(gated,"restart discriminator requires ambipolar collection");
    return ResumeControl(argv[5],argv[6]);
  }
  Store::Register();
  const Index mesh{2*blockCells[0],2*blockCells[1],2*blockCells[2]};
  for(int d=0;d<3;++d) sphereCenter[d]=blockCells[d]-sphereRadius-1./128;
  FullOrbitSparse::Initialize("rest",mesh,1.,.25,FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere,ZeroFields);
  Store::InitializeFresh();
  int axis=0;
  auto points=[&](int d,int side,double distance){
    Vec x=sphereCenter;x[d]+=side*(sphereRadius+distance);return x;
  };
  // The two particles at a north pole reach the same first-contact cell
  // from opposite sides of a block face. Pick the first partitioned axis
  // deterministically and require that the four-rank run exercises it.
  bool split=false;
  for(int d=0;d<3 && !split;++d){
    Vec x0=points(d,1,1./256),x1=points(d,1,3./128);
    if(PIC::Mesh::mesh->findTreeNode(x0.data())->Thread!=PIC::Mesh::mesh->findTreeNode(x1.data())->Thread){
      axis=d;split=true;
    }
  }
  Check(PIC::nTotalThreads==1 || split,"sphere race control needs two distinct launch owners");
  if(_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ ||
     _SIMULATION_PARTICLE_WEIGHT_MODE_==_SINGLE_LOCAL_PARTICLE_WEIGHT_) {
    // Only owners set these weights. A reflected survivor crossing the
    // partition must carry the same represented charge with a different
    // correction factor on the receiving rank.
    for(int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b){
      Block* block=PIC::DomainBlockDecomposition::BlockTable[b];
      if(block->Thread!=PIC::ThisThread || !block->block || block->IsGhostNodeFlag) continue;
      const double weight=block->xmin[axis]>=blockCells[axis] ? .125 : .0625;
      for(int sp:species) block->block->SetLocalParticleWeight(weight,sp);
    }
  }
  const int incident[]={0,1,0,0,1,1};
  const int side[]={1,1,-1,1,1,1};
  const int number[]={1,2,1,1,1,2};
  const double weights[]={1.,1.,1.,2.,1.,1.};
  const int expectedAccepted[]={0,1,0,1,1,1};
  long long hits[2]{};
  int live=0;
  double positiveCell=0.,negativeCell=0.,worst=0.;
  for(int event=0;event<6;++event){
    const int sign=incident[event],sp=species[sign];
    const double q=FS::Units::ParticleChargeMass(sp).qGaussian*weights[event];
    for(int p=0;p<number[event];++p){
      Vec x=points(axis,side[event],p?3./128:1./256),v{};
      v[axis]=-.125*side[event];
      auto* launch=PIC::Mesh::mesh->findTreeNode(x.data());
      if(launch->Thread==PIC::ThisThread){
        int id=sp;
        double w=weights[event]/launch->block->GetLocalParticleWeight(id);
        PB::InitiateParticle(x.data(),v.data(),&w,&id,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,launch);
      }
    }
    Policy::BeginSweep();
    PIC::Mover::MoveParticles();
    Policy::EndSweep();
    PIC::Parallel::ExchangeParticleData();
    Store::CompleteStep();
    const int accepted=gated ? expectedAccepted[event] : number[event];
    hits[sign]+=accepted;live+=number[event]-accepted;
    (side[event]>0 ? positiveCell : negativeCell)+=q*accepted;
    long long observed[2]{},totalLive=0;
    MPI_Allreduce(sphereHits,observed,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Check(hits[0]==observed[0] && hits[1]==observed[1],"wrong signed physical collection count");
    Vec north=points(axis,1,0),south=points(axis,-1,0);
    double localError=0.;
    ForOwnedCells([&](Block* node,int i,int j,int k,const Index& index){
      const int ijk[]={i,j,k};
      double rho=0,expectedBudget=0;
      for(int pole=0;pole<2;++pole){
        const auto& contact=pole?south:north;
        const double charge=pole?negativeCell:positiveCell;
        bool inside=true;double shape=1.;
        for(int d=0;d<3;++d){
          inside&=std::floor(contact[d])==index[d];
          shape*=std::max(0.,1.-std::abs(contact[d]-(index[d]+.5)));
        }
        if(inside) expectedBudget+=charge;
        rho+=charge*shape;
      }
      auto* centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      localError=std::max(localError,std::abs(Store::Density(centre,false)-rho));
      if(gated) localError=std::max(localError,std::abs(Policy::OwnedCharge(node,i,j,k)-expectedBudget));
      const int bin=ijk[0]+blockCells[0]*(ijk[1]+blockCells[1]*ijk[2]);
      for(long p=node->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)){
        ++totalLive;
        auto* data=PB::GetParticleDataPointer(p);
        Vec pos,velocity;PB::GetX(pos.data(),data);PB::GetV(velocity.data(),data);
        const double represented=node->block->GetLocalParticleWeight(PB::GetI(data))*PB::GetIndividualStatWeightCorrection(data);
        localError=std::max(localError,std::abs(represented-1.));
        const double outward=(pos[axis]-sphereCenter[axis]>0) ? 1. : -1.;
        localError=std::max(localError,std::abs(outward*velocity[axis]-.125));
        for(int d=0;d<3;++d) if(d!=axis) localError=std::max(localError,std::abs(velocity[d]));
        Check(DistanceSquared(pos.data())>=sphereRadius*sphereRadius,"reflected marker entered sphere");
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,&totalLive,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&localError,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    worst=std::max(worst,localError);
    Check(totalLive==live && worst<1e-12,"sphere endpoint, represented charge or patch budget differs from analytic event");
  }
  if(!PIC::ThisThread) std::printf("FO_SPHERE_PARTICLES_V1 policy=%s ranks=%d remote=%d absorbed_negative=%lld absorbed_positive=%lld reflected=%d max_error=%.17g PASS\n",
    expected.c_str(),PIC::nTotalThreads,int(split),hits[0],hits[1],live,worst);
  MPI_Finalize();return 0;
}
}
