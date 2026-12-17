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

void SplitShiftedBlocks() {
  const double width=blockCells[0]*h;
  for(double z=8.+width/2;z<24.;z+=width)
    for(double y=8.+width/2;y<24.;y+=width)
      for(double x=16.+width/2;x<24.;x+=width) {
        double point[]{x,y,z};
        auto* leaf=PIC::Mesh::mesh->findTreeNode(point);
        Check(leaf && leaf->xmax[0]-leaf->xmin[0]==width &&
              PIC::Mesh::mesh->splitTreeNode(leaf),"B1 shifted sphere patch could not be placed");
      }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}

inline int RunSphere(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc>=7,
        "usage: --fo-b1-sphere native|composite uniform|central|shifted dt input steps fault [quiet-steps [scalar] [save=step|resume=step] [checkpoint=file]]");
  const std::string method=argv[1],geometry=argv[2];
  const double step=std::stod(argv[3]);
  const int pushes=std::stoi(argv[5]);
  const int quiet=argc>=8 ? std::stoi(argv[7]) : 8;
  // A long hold begins only after the prescribed flight window. Keep
  // the original eight quiet steps for every existing invocation.
  const int flight=pushes-quiet;
  Check((method=="native" || method=="composite") &&
        (geometry=="uniform" || geometry=="central" || geometry=="shifted") &&
        (step==.125 || step==.0625) &&
        (quiet==8 || quiet*step==512.) && flight>=0 && flight<=16 &&
        blockCells==Index{2,2,2} && !periodicScreen,"B1 invalid prescribed sphere fixture");
  if(geometry=="central") BeforeScreenOwnership=SplitCentredBlocks;
  if(geometry=="shifted") BeforeScreenOwnership=SplitShiftedBlocks;
  FS::AMRPolicies::Settings amr;
  amr.weight=FS::AMRPolicies::Weight::Conservative;
  FS::AMRPolicies::Configure(amr);
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,step,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=0.;flow={};electric={};SetFields();},1.,0,+[](Block*){return 1.;});
  FS::corrCoeff=0.;
  // Match the neighbouring B1 verification cards. The compact assembled
  // multiplier solves directly, but native dispatch still validates the
  // whole solver configuration before installing that reference path.
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
  FS::LinearSolverSettings.MaxIterPerCall=60;
  FS::LinearSolverSettings.MaxRestarts=4;
  FS::setParticle_BC=nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();
  Boundary::PulseSpecification spec{};
  spec.sign=1.;
  spec.coarseCount=8;
  spec.fault=argv[6];
  spec.sphereInput=argv[4];
  spec.sphereQuietSteps=quiet;
  const auto parseEpoch=[pushes](const std::string& value) {
    std::size_t consumed=0;
    const auto epoch=std::stoul(value,&consumed);
    Check(epoch>0 && epoch<=static_cast<unsigned>(pushes) && consumed==value.size(),
          "B1 invalid sphere checkpoint epoch");
    return static_cast<unsigned>(epoch);
  };
  for(int i=8;i<argc;++i) {
    const std::string arg=argv[i];
    if(arg=="scalar" && !spec.spherePreserveScalar) spec.spherePreserveScalar=true;
    else if(arg.rfind("checkpoint=",0)==0 && !spec.sphereCheckpoint && arg.size()>11)
      spec.sphereCheckpoint=argv[i]+11;
    else if(arg.rfind("save=",0)==0 && !spec.sphereSaveStep)
      spec.sphereSaveStep=parseEpoch(arg.substr(5));
    else if(arg.rfind("resume=",0)==0 && !spec.sphereResumeStep)
      spec.sphereResumeStep=parseEpoch(arg.substr(7));
    else Check(false,"B1 invalid or duplicate sphere option");
  }
  Check(spec.sphereSaveStep<=static_cast<unsigned>(pushes) &&
        spec.sphereResumeStep<static_cast<unsigned>(pushes) &&
        !(spec.sphereSaveStep && spec.sphereResumeStep) &&
        bool(spec.sphereCheckpoint)==bool(spec.sphereSaveStep || spec.sphereResumeStep),
        "B1 invalid checkpoint epoch or path");
  Boundary::EnablePrescribedPulse({Vec{},Vec{},Vec{},Boundary::Current::Laboratory,false},
                                  method=="native",spec);
  for(unsigned i=spec.sphereResumeStep;i<static_cast<unsigned>(pushes);++i) PIC::TimeStep();
  Check(Boundary::LastStep().step==pushes-spec.sphereResumeStep && Boundary::LastStep().pushed==0,
        "B1 prescribed sphere did not complete the expected vacuum steps");
  MPI_Finalize();
  return 0;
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

// Grounded B1 cavity on [-16,16]^3 (AMPS's mesh chart is [0,32]^3).
// Take a scaled curl of A_z=product_d (1-s_d^2)^2, s=x/16. Both the
// polynomial and its first derivative vanish on the corresponding
// faces, so this curl meets the all-component pinned vector trace.
// Its trilinear approximation still needs the discrete H projection.
inline double cavityAmplitude=0.;
inline Vec CavitySeed(const Vec& x) {
  const Vec s{x[0]/16.,x[1]/16.,x[2]/16.};
  const Vec f{1.-s[0]*s[0],1.-s[1]*s[1],1.-s[2]*s[2]};
  return { -cavityAmplitude*s[1]*f[1]*f[0]*f[0]*f[2]*f[2],
            cavityAmplitude*s[0]*f[0]*f[1]*f[1]*f[2]*f[2],0. };
}

inline int RunCavity(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==5,"usage: --fo-b1-cavity native|composite uniform|central -2|-1|1|2 none|gradient");
  const std::string method=argv[1], geometry=argv[2], fault=argv[4];
  const int amplitude=std::stoi(argv[3]);
  Check((method=="native" || method=="composite") &&
        (geometry=="uniform" || geometry=="central") &&
        (std::abs(amplitude)==1 || std::abs(amplitude)==2) &&
        (fault=="none" || fault=="gradient") &&
        blockCells==Index{2,2,2} && !periodicScreen,
        "B1 invalid bounded cavity");
  if(geometry=="central") BeforeScreenOwnership=SplitCentredBlocks;
  constexpr double guide=1./8., step=1./8., density=1./64.;
  cavityAmplitude=amplitude*.5*2.5e-5*guide;
  PB::RequestDataStorage(loadedIdOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
  FS::AMRPolicies::Settings amr;
  amr.weight=FS::AMRPolicies::Weight::Conservative;
  FS::AMRPolicies::Configure(amr);
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,step,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=1./8.;axis={0.,0.,1.};flow={};electric={};SetFields();},
      1.,0,+[](Block*){return 1.;});
  for(int a=0;a<2;++a) {
    const double mass=a==0 ? 1./16. : 1.;
    PIC::MolecularData::SetMass(mass/PIC::Units::Factors.Si2NoM,species[a]);
    Check(std::abs(FS::Units::ParticleChargeMass(species[a]).mGaussian/mass-1.)<=1.e-15,
          "B1 cavity mass conversion");
  }
  FS::corrCoeff=0.;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
  FS::LinearSolverSettings.MaxIterPerCall=60;
  FS::LinearSolverSettings.MaxRestarts=4;
  FS::setParticle_BC=nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();

  // Two Gauss points per coordinate integrate every quadratic response
  // product of the local trilinear shapes and their bilinear gradients
  // exactly on the quiet loading. Co-located signed species give zero
  // initial charge while represented number scales with physical volume.
  const double gauss[2]{.5-.5/std::sqrt(3.),.5+.5/std::sqrt(3.)};
  long long markers=0;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&){
    const Index bin{i,j,k};
    const double width=(block->xmax[0]-block->xmin[0])/blockCells[0];
    Vec lower{};
    Index lattice{};
    for(int d=0;d<3;++d) {
      lower[d]=block->xmin[d]+width*bin[d];
      lattice[d]=int(std::lround(lower[d]/2.));
    }
    const auto leafKey=std::uint64_t(lattice[0]+16*(lattice[1]+16*lattice[2]));
    for(int q=0;q<8;++q) {
      Vec x{},velocity{};
      for(int d=0;d<3;++d) x[d]=lower[d]+width*gauss[q>>d&1];
      for(int a=0;a<2;++a) {
        int sp=species[a];
        double correction=density*width*width*width/(8.*block->block->GetLocalParticleWeight(sp));
        const auto slot=PB::InitiateParticle(x.data(),velocity.data(),&correction,&sp,nullptr,
                                            _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
        TagLoaded(slot,1+16*leafKey+2*q+a);
        ++markers;
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&markers,1,MPI_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(markers==16*(geometry=="uniform" ? 512 : 960),"B1 cavity loading census");
  Boundary::EnableLoadedField({Vec{},Vec{0.,0.,guide},Vec{},Boundary::Current::Laboratory,false},
                              method=="native",{8,"laboratory",fault.c_str(),loadedIdOffset,CavitySeed});
  for(int push=1;push<=4;++push) {
    PIC::TimeStep();
    Check(Boundary::LastStep().step==static_cast<unsigned long long>(push) &&
          Boundary::LastStep().pushed==markers,"B1 cavity lost physical markers");
  }
  if(PIC::ThisThread==0)
    std::printf("P3_WK_CAVITY geometry=%s method=%s ranks=%d amplitude=%.17g "
                "markers=%lld wall=grounded-pinned-vector guide=0.125 B_gather=volume\n",
                geometry.c_str(),method.c_str(),PIC::nTotalThreads,cavityAmplitude,markers);
  MPI_Finalize();
  return 0;
}
}
