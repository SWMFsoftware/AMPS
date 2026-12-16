#pragma once

// Run through PIC::TimeStep and the selected bounded Maxwell dispatch on
// an actual AMPS octree. No particles are created. The analytic source
// is a single Cartesian line segment of represented charge +/-1 followed
// by eight steps with no external current. All units are Gaussian NORM.

#include "ecsim/bounded_composite_nodal.h"
#include "ecsim/gauss_relocation.h"

namespace FullOrbitB1Pulse {
using namespace ApplicationScreen;
namespace Boundary=FS::BoundedCompositeNodal;

void SplitCentredBlocks() {
  const double width=blockCells[0]*h;
  for(double z=8.+width/2;z<24.;z+=width)
    for(double y=8.+width/2;y<24.;y+=width)
      for(double x=8.+width/2;x<24.;x+=width) {
        double point[]{x,y,z};
        auto* leaf=PIC::Mesh::mesh->findTreeNode(point);
        Check(leaf && leaf->xmax[0]-leaf->xmin[0]==width &&
              PIC::Mesh::mesh->splitTreeNode(leaf),"B1 AMR patch could not be placed");
      }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}

inline int RunRelocationRoutes() {
  PIC::InitMPI();
  namespace Route=FS::GaussRelocation;
  Check(blockCells==Index{2,2,2} && !periodicScreen,
        "AMR relocation route test requires 2-cubed nonperiodic blocks");
  BeforeScreenOwnership=SplitCentredBlocks;
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,.125,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=0.;flow={};electric={};SetFields();},1.,0,+[](Block*){return 1.;});
  const int electron=species[0];
  for (int i=0;i<PIC::DomainBlockDecomposition::nLocalBlocks;++i) {
    auto* block=PIC::DomainBlockDecomposition::BlockTable[i];
    block->block->SetLocalParticleWeight(block->xmax[0]-block->xmin[0]==4. ? 1. : 8.,electron);
  }
  Route::Layout layout;
  layout.Initialize(PIC::nTotalSpecies,Route::Layout::Scope::FixedBoundedTwoLevels);
  Check(layout.mixed,"AMR relocation route test needs two leaf widths");

  struct Crossing { Vec start,finish,velocity; };
  std::vector<Crossing> crossings;
  std::vector<Route::Request> moves;
  // Actual physical coordinates of coarse/fine faces and an exact logical
  // ID in the third velocity component. Opposite directions are equally
  // represented. The displacement is below the fine-cell cap h/64.
  for (int axis=0; axis<3; ++axis) for (double face:{8.,24.})
    for (double x:{10.25,14.25,18.25,22.25}) for (double y:{10.25,14.25,18.25,22.25})
      for (double sign:{-1.,1.}) {
        Vec start{},finish{},velocity{.0625,-.125,(crossings.size()+1.)/1024.};
        start[axis]=face-sign/128.;
        start[(axis+1)%3]=x; start[(axis+2)%3]=y;
        finish=start;
        finish[axis]=face+sign/128.;
        crossings.push_back({start,finish,velocity});
        auto* block=PIC::Mesh::mesh->findTreeNode(start.data());
        auto* destination=PIC::Mesh::mesh->findTreeNode(finish.data());
        Check(block && destination && block->RefinmentLevel!=destination->RefinmentLevel,
              "AMR relocation route test missed interface");
        if (block->Thread!=PIC::ThisThread) continue;
        int i,j,k,s=electron;
        Check(PIC::Mesh::mesh->FindCellIndex(start.data(),i,j,k,block,false)>=0,
              "AMR relocation trial start is outside the owner");
        double correction=2./block->block->GetLocalParticleWeight(s);
        const auto particle=PB::InitiateParticle(start.data(),velocity.data(),&correction,
            &s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
        moves.push_back({particle,block,i+2*(j+2*k),finish});
      }
  const Route::Sphere obstruction{{8.,10.25,10.25},1./256.};
  const auto veto=Route::Preflight(layout,moves,&obstruction,false);
  Check(veto.status==Route::Status::TouchesBody && veto.routes.empty(),
        "AMR relocation failed the collective sphere veto");
  for (const auto& request:moves) {
    const auto particle=request.particle;
    auto* data=PB::GetParticleDataPointer(particle);
    const auto id=static_cast<std::size_t>(PB::GetV(data)[2]*1024.)-1;
    Vec position{};
    PB::GetX(position.data(),data);
    Check(position==crossings.at(id).start && PB::GetI(data)==electron &&
          request.origin->block->GetLocalParticleWeight(electron)*
          PB::GetIndividualStatWeightCorrection(data)==2.,
          "AMR relocation veto mutated a marker or its weight");
  }
  // Another collective preflight also checks the original cell-list
  // membership and source ownership for every marker from the veto.
  auto tx=Route::Preflight(layout,moves);
  Check(tx.status==Route::Status::Ready,"AMR relocation route unexpectedly refused");
  int counts[4]{};
  for (const auto& route:tx.routes) {
    const bool remote=route.physicalBlock->Thread!=PIC::ThisThread;
    const bool refine=route.physicalBlock->RefinmentLevel>route.move.origin->RefinmentLevel;
    ++counts[2*remote+refine];
    Check(route.correction!=PB::GetIndividualStatWeightCorrection(route.move.particle),
          "AMR relocation route test failed to exercise unequal base weights");
  }
  MPI_Allreduce(MPI_IN_PLACE,counts,4,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Route::Commit(tx);
  std::vector<int> seen(crossings.size());
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&){
    for (long p=block->block->FirstCellParticleTable[i+2*(j+2*k)];p!=-1;p=PB::GetNext(p)) {
      auto* data=PB::GetParticleDataPointer(p);
      const auto id=static_cast<std::size_t>(PB::GetV(data)[2]*1024.)-1;
      Vec position{};
      PB::GetX(position.data(),data);
      const auto& expected=crossings.at(id);
      int ip,jp,kp;
      Check(PIC::Mesh::mesh->FindCellIndex(position.data(),ip,jp,kp,block,false)>=0 &&
            ip==i && jp==j && kp==k && position==expected.finish &&
            std::equal(expected.velocity.begin(),expected.velocity.end(),PB::GetV(data)) &&
            PB::GetI(data)==electron && block->block->GetLocalParticleWeight(electron)*
            PB::GetIndividualStatWeightCorrection(data)==2.,
            "AMR relocation changed represented charge, velocity or destination");
      ++seen[id];
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),static_cast<int>(seen.size()),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(std::all_of(seen.begin(),seen.end(),[](int count){return count==1;}),
        "AMR relocation duplicated or lost a marker");
  Check(counts[0]>0 && counts[1]>0 && (PIC::nTotalThreads==1 || (counts[2]>0 && counts[3]>0)),
        "AMR relocation did not exercise the required ownership and level transitions");
  if (!PIC::ThisThread)
    std::printf("P3_AMR_ROUTES local_coarsen=%d local_refine=%d remote_coarsen=%d remote_refine=%d veto=PASS\n",
                counts[0],counts[1],counts[2],counts[3]);
  MPI_Finalize();
  return 0;
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==7,"usage: --fo-b1-pulse native|composite uniform|central face|edge|entry +/-1 0.125|0.0625 none|cross|hanging|impulse|lift");
  const std::string method=argv[1],geometry=argv[2],path=argv[3],fault=argv[6];
  const double sign=std::stod(argv[4]),step=std::stod(argv[5]);
  Check((method=="native" || method=="composite") && (geometry=="uniform" || geometry=="central") &&
        (path=="face" || path=="edge" || path=="entry") &&
        (sign==1. || sign==-1.) && (step==.125 || step==.0625) &&
        (fault=="none" || fault=="cross" || fault=="impulse" || fault=="lift" ||
         (fault=="hanging" && geometry=="central" && path=="face")),
        "B1 invalid linked fixture");
  Check(blockCells==Index{2,2,2} && !periodicScreen,
        "B1 requires 2-cubed nonperiodic blocks");
  if(geometry=="central") BeforeScreenOwnership=SplitCentredBlocks;
  FS::AMRPolicies::Settings amr;
  amr.weight=FS::AMRPolicies::Weight::Conservative;
  FS::AMRPolicies::Configure(amr);
  // Use a nonzero affine scalar lift as an additional wall witness. Its
  // curl is zero, so the independent pulse solution remains the same in
  // perturbation variables.
  const Vec boost{.125,-.0625,.03125};
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,step,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=0.;flow={};electric={.125,-.0625,.03125};SetFields();},1.,0,
      +[](Block*){return 1.;});
  FS::corrCoeff=0.;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
  FS::LinearSolverSettings.MaxIterPerCall=60;
  FS::LinearSolverSettings.MaxRestarts=4;
  FS::setParticle_BC=nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();
  Boundary::PulseSpecification test{};
  test.start=path=="face" ? Vec{6.25,16.5,16.375} : path=="edge" ?
             Vec{6.5,24.75,22.25} : Vec{0.,16.75,17.125};
  test.finish=path=="face" ? Vec{8.625,17.125,16.625} : path=="edge" ?
              Vec{9.,23.,23.25} : Vec{3.,17.5,17.875};
  test.sign=sign;
  test.coarseCount=8;
  test.fault=fault.c_str();
  Boundary::EnablePrescribedPulse({boost,Vec{},Vec{},Boundary::Current::Laboratory,false},
                                  method=="native",test);
  for(int i=0;i<9;++i) PIC::TimeStep();
  Check(Boundary::LastStep().step==9 && Boundary::LastStep().pushed==0,
        "B1 did not complete nine vacuum steps");
  MPI_Finalize();
  return 0;
}

// Two co-located species distinguish force balance from mixed response.
// The cold pair gives zero net current because E0 + U x B0 = 0 for both
// q/m values. A thermal velocity on just one species breaks cancellation
// and excites the gradient part of the electric field at the AMR face.
inline long loadedIdOffset=-1;
inline int sourcePush=0;
inline std::string sourceCase;

inline void TagLoaded(long slot,std::uint64_t id) {
  std::memcpy(PB::GetParticleDataPointer(slot)+loadedIdOffset,&id,sizeof id);
}

inline long LoadedInlet() {
  // Advance the known face draw over its arrival age. A corner-rim
  // control takes the same path but fails the tangential check before
  // looking up an owner. The ordinary AMPS source hook runs after
  // transport exchange and before the linked charge inventory.
  if(sourcePush!=2 && sourcePush!=4) return 0;
  const int a=sourcePush==2 ? 0 : 1;
  const Vec face{32.,sourceCase=="corner-rim" ? 32.-dt/32. : 18.,17.};
  Vec v{-.125,.125,0.},endpoint{};
  const double age=.5*dt;
  for(int d=0;d<3;++d) endpoint[d]=face[d]+age*v[d];
  if(endpoint[1]>=32.) {
    // Reflecting or clipping the draw would change the physical source.
    // A rim rejection contributes no live particle to the inventory.
    if(PIC::ThisThread==0)
      Boundary::RecordLoadedArrival(false,100+sourcePush,a==0 ? -1./64. : 1./64.,
                                   face,endpoint,v,age);
    return 0;
  }
  auto* owner=PIC::Mesh::mesh->findTreeNode(endpoint.data());
  Check(owner,"B1 source endpoint left the box");
  if(owner->Thread!=PIC::ThisThread) return 0;
  int sp=species[a];
  double correction=(1./64.)/owner->block->GetLocalParticleWeight(sp);
  const auto slot=PB::InitiateParticle(endpoint.data(),v.data(),&correction,&sp,nullptr,
                                      _PIC_INIT_PARTICLE_MODE__ADD2LIST_,owner);
  TagLoaded(slot,100+sourcePush);
  Boundary::RecordLoadedArrival(true,100+sourcePush,a==0 ? -1./64. : 1./64.,
                                face,endpoint,v,age);
  return 1;
}

inline int RunLoaded(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==10 || argc==11,
        "usage: --fo-b1-loaded native|composite uniform|central face|edge|corner x|y|z +/-1 0.125|0.0625 cold|electron|ion laboratory|relative|split none|cross|gradient [no-source|inflow|reverse-escape|corner-rim]");
  const std::string method=argv[1],geometry=argv[2],path=argv[3],coordinate=argv[4],
                    launch=argv[7],source=argv[8],fault=argv[9];
  const double sign=std::stod(argv[5]),step=std::stod(argv[6]);
  Check((method=="native" || method=="composite") && (geometry=="uniform" || geometry=="central") &&
        (path=="face" || path=="edge" || path=="corner") &&
        (coordinate=="x" || coordinate=="y" || coordinate=="z") &&
        (sign==1. || sign==-1.) && (step==.125 || step==.0625) &&
        (launch=="cold" || launch=="electron" || launch=="ion") &&
        (source=="laboratory" || source=="relative" || source=="split") &&
        (fault=="none" || fault=="cross" || fault=="gradient"),"B1 invalid loaded case");
  Check(blockCells==Index{2,2,2} && !periodicScreen,"B1 loaded requires 2-cubed bounded blocks");
  if(argc==11) {
    sourceCase=argv[10];
    Check(coordinate=="x" &&
          (sourceCase=="no-source" || sourceCase=="inflow" ||
           sourceCase=="reverse-escape" || sourceCase=="corner-rim"),
          "B1 source control requires an x-directed declared route");
    PB::RequestDataStorage(loadedIdOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
  }
  if(geometry=="central") BeforeScreenOwnership=SplitCentredBlocks;
  FS::AMRPolicies::Settings amr;
  amr.weight=FS::AMRPolicies::Weight::Conservative;
  FS::AMRPolicies::Configure(amr);
  const int normal=coordinate[0]-'x',transverse=(normal+1)%3,binormal=(normal+2)%3;
  const Vec guide=[&]{Vec v{};v[transverse]=.125;return v;}();
  Vec wind{},lift{};
  wind[normal]=-sign/8.;
  lift[binormal]=sign/64.;
  // Initialize both stock time slots to the declared uniform lift and
  // guide. The linked sampler reads the enriched field through its
  // owning leaf during the push.
  static Vec initialLift,initialGuide;
  initialLift=lift;
  initialGuide=guide;
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,step,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=.125;axis=initialGuide;for(auto& v:axis)v*=8.;
            flow={};electric=initialLift;SetFields();},1./64.,0,+[](Block*){return 1.;});
  FS::corrCoeff=0.;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
  FS::LinearSolverSettings.MaxIterPerCall=60;
  FS::LinearSolverSettings.MaxRestarts=4;
  FS::setParticle_BC=sourceCase=="inflow" || sourceCase=="corner-rim" ? LoadedInlet : nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();
  // InstallSpecies normally uses ion mass 25. This card instead fixes
  // the NORM masses and checks the conversion before either field solve.
  for(int a=0;a<2;++a) {
    const double mass=a==0 ? 1./16. : 1.;
    PIC::MolecularData::SetMass(mass/PIC::Units::Factors.Si2NoM,species[a]);
    Check(std::abs(FS::Units::ParticleChargeMass(species[a]).mGaussian/mass-1.)<=1.e-15,
          "B1 loaded mass conversion");
  }
  Vec x{16.,16.,16.};
  // Reverse the direction at the same positive patch face. The offset
  // half a nominal step avoids an ambiguous leaf on the first crossing.
  x[normal]=24.+sign*step/16.;
  x[transverse]=path=="face" ? 16.+1./3. : 24.-step/32.;
  x[binormal]=path=="corner" ? 24.-step/32. : 16.-1./5.;
  if(sourceCase=="reverse-escape") x[normal]=sign>0. ? step/16. : 32.-step/16.;
  auto* block=PIC::Mesh::mesh->findTreeNode(x.data());
  Check(block,"B1 loaded launch has no owning block");
  if(block->Thread==PIC::ThisThread)
    for(int a=0;a<2;++a) {
      if(sourceCase=="reverse-escape" && a==1) continue;
      auto velocity=wind;
      if((a==0 && launch=="electron") || (a==1 && launch=="ion"))
        velocity[transverse]+=sign/64.;
      int sp=species[a];
      double correction=(1./64.)/block->block->GetLocalParticleWeight(sp);
      const auto slot=PB::InitiateParticle(x.data(),velocity.data(),&correction,&sp,nullptr,
                                          _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
      if(loadedIdOffset>=0) TagLoaded(slot,a+1);
    }
  Boundary::EnableLoadedField({lift,guide,wind,source=="laboratory" ? Boundary::Current::Laboratory :
                               Boundary::Current::Comoving,false},method=="native",
                              {8,source.c_str(),fault.c_str(),loadedIdOffset});
  for(sourcePush=1;sourcePush<=9;++sourcePush) PIC::TimeStep();
  Check(Boundary::LastStep().step==9,"B1 loaded did not finish nine steps");
  MPI_Finalize();
  return 0;
}
}
