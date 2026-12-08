#pragma once
#include "ecsim/sphere_particle_boundary.h"

// Linked billiard trajectories test the physical Lapenta2017 kick-and-drift,
// registered sphere callback, normal impulse, remainder, new particle bins
// and the ordinary post-push MPI exchange. Prescribed zero E and B isolate
// the contact geometry without bypassing the production mover. Positions,
// velocities and time below are in the fixture NORM units in the body frame.
namespace FullOrbitSphereReflection {
using namespace ApplicationScreen;
struct Ray {
  Vec launch,incident,contact,outgoing,first,second;
  bool impacts,absorbs;
};
inline std::vector<Ray> rays;
inline std::vector<int> hits;
inline std::string mode;
inline int which=0,sweep=0;
inline int threeBlockTag=-1;
inline double largestContactError=0.;
inline long long remoteContacts=0;

inline bool VaryingWeights(const std::string& name) {
  return name=="reflect-weight" || name=="reflect-weight-third";
}

inline double WeightOf(const Block* block,int sp) {
  // Owner bases 1,2,4 vary by block and species. On each rank's allocated
  // remote replicas install 32 instead; reading that ghost changes Q by at
  // least eightfold. Traversal is independent of particle layout.
  int key=sp;
  for(int d=0;d<3;++d) key+=(d%2+1)*int(std::lround(block->xmin[d]/blockCells[d]));
  return std::ldexp(1.,key%3);
}
inline void InstallWeightContrast(Block* b) {
  if(!b) return;
  if(b->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_){
    for(auto* child:b->downNode) InstallWeightContrast(child);
  } else if(b->block && b->IsUsedInCalculationFlag) {
    for(int sp:species) b->block->SetLocalParticleWeight(b->Thread==PIC::ThisThread ? WeightOf(b,sp):32.,sp);
  }
}

inline int Tag(long marker,Block* owner) {
  // A dyadic, unique represented weight survives reordering and particle
  // exchange without a test field. Use the independently known OWNER base.
  const double w=(VaryingWeights(mode) ? WeightOf(owner,which):1.)*PB::GetIndividualStatWeightCorrection(marker);
  const int id=static_cast<int>(std::lround((w-1)*256));
  Check(id>=0 && id<int(rays.size()) && w==1.+id/256.,"sphere reflection card: damaged marker tag");
  return id;
}

inline int Decide(int s,long marker,double* x,double* v,double& step,void* node,void* body) {
  if(mode=="reflect-interior") return _PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_;
  if(mode=="reflect-mutation") {v[0]+=1.;return _PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_;}
  auto* contactBlock=static_cast<Block*>(node);
  auto* launchBlock=PIC::Mesh::mesh->findTreeNode(PB::GetX(marker));
  const int id=Tag(marker,launchBlock);
  auto& ray=rays[id];
  if(id==threeBlockTag) {
    // Prove where the callback actually ran for THIS marker. A joint count
    // of remote contacts and remote endpoints can mix two different rays.
    auto* expectedContact=PIC::Mesh::mesh->findTreeNode(ray.contact.data());
    Check(contactBlock==expectedContact && contactBlock!=launchBlock,
          "sphere reflection card: wrong intermediate physical block on tagged ray");
  }
  // A single hook call and the true incident state distinguish a new physical
  // bounce from repeated callbacks at the previous step's surface endpoint.
  Check(sweep==0 && s==which && ray.impacts && body==absorbingBody && step==dt &&
        launchBlock->Thread==PIC::ThisThread && contactBlock==PIC::Mesh::mesh->findTreeNode(x),
        "sphere reflection card: spurious, repeated or incorrectly owned contact");
  std::lock_guard<std::mutex> lock(pushLock);
  for(int d=0;d<3;++d){
    largestContactError=std::max(largestContactError,std::abs(x[d]-ray.contact[d]));
    Check(std::abs(v[d]-ray.incident[d])<=2.e-13,"sphere reflection card: received incorrect incident velocity");
  }
  ++hits[id];
  remoteContacts+=contactBlock->Thread!=PIC::ThisThread;
  return ray.absorbs ? _PARTICLE_DELETED_ON_THE_FACE_ : _PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_;
}

inline bool Select(const std::string& m) {
  return m=="reflect" || VaryingWeights(m) || m=="reflect-kick" || m=="reflect-interior" || m=="reflect-mutation" || m=="reflect-layer";
}

inline int Run(const std::string& control,int sp) {
  Check(!periodicScreen,"sphere reflection card: requires bounded full-orbit build");
  mode=control;which=sp;
  const bool varying=VaryingWeights(mode);
  const bool physical=mode=="reflect" || mode=="reflect-kick" || varying;
  if(varying){
    Check(_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ &&
          _INDIVIDUAL_PARTICLE_WEIGHT_MODE_==_INDIVIDUAL_PARTICLE_WEIGHT_ON_,"sphere reflection card: local weights required");
    InstallWeightContrast(PIC::Mesh::mesh->rootTree);
  }
  // With uniform E and zero B the Lapenta update is v_new=v_old+q E dt/m.
  // Prescribe the velocity *after* that kick on the incident segment. A
  // second kick applied to the reflected remainder fails the first endpoint.
  const auto units=FS::Units::ParticleChargeMass(sp);
  const double kick=mode=="reflect-kick" ? units.qCode*electric[1]*dt/units.mCode : 0.;
  absorbingBody->ParticleSphereInteraction=Decide;
  // Take a contact exactly at an axis pole of the off-centre sphere. Define
  // incident normal travel D>0, tangential travel T and contact fraction f.
  // The plane normal at contact is an axis, so the independent expectation
  // flips just the incident normal component. The straight lines either side
  // of the contact are outside a convex sphere. No quadratic root finder or
  // production reflection formula is used to generate these reference values.
  for(int axis=0;axis<3;++axis) for(int sign:{-1,1}) for(double fraction:{.25,.5,1.}) for(int tangent:{-1,0,1}){
    if(mode=="reflect-kick" && fraction==1.) continue; // exact endpoint contacts belong to the zero-field card
    Vec point=sphereCenter;point[axis]+=sign*sphereRadius;
    Vec travel{};travel[axis]=-sign*1.5;travel[(axis+1)%3]=tangent*1.5;
    Ray ray{};
    ray.contact=point;ray.impacts=true;
    for(int d=0;d<3;++d){
      ray.launch[d]=point[d]-fraction*travel[d];
      const double out=d==axis ? -travel[d]:travel[d];
      ray.incident[d]=travel[d]/dt;ray.outgoing[d]=out/dt;
      ray.first[d]=point[d]+(1.-fraction)*out;
      ray.second[d]=ray.first[d]+out;
    }
    ray.second[1]+=dt*kick;
    rays.push_back(ray);
  }
  // An axis-only test would also pass a mistaken component sign flip.
  // Pythagorean triples supply two genuinely oblique orthonormal frames.
  // In their (normal,tangent) basis keep tangential travel +1 cell and
  // change normal travel from -1 to +1. The Cartesian updates mix axes.
  const std::array<Vec,2> normals{Vec{3./5,4./5,0.},Vec{0.,-5./13,12./13}};
  const std::array<Vec,2> tangents{Vec{-4./5,3./5,0.},Vec{0.,12./13,5./13}};
  for(size_t j=0;j<normals.size();++j){
    Ray r{};r.impacts=true;
    for(int d=0;d<3;++d){
      const double n=normals[j][d],t=tangents[j][d],travel=t-n,out=t+n;
      r.contact[d]=sphereCenter[d]+sphereRadius*n;
      r.launch[d]=r.contact[d]-travel/4;
      r.incident[d]=travel/dt;r.outgoing[d]=out/dt;
      r.first[d]=r.contact[d]+.75*out;r.second[d]=r.first[d]+out;
    }
    r.second[1]+=dt*kick;rays.push_back(r);
  }
  if(mode=="reflect-weight-third") {
    // R=17/16, h=1, block length=4, dt=32 in NORM. Prescribe a contact
    // at (−3/5,0,−4/5) on the unit sphere of directions. Over one full
    // timestep the incident displacement is (−1,1,3/2). Its component
    // along the normal is −3/5; reversing that component gives the exact
    // reflected displacement (−43/25,1,27/50). Use fixed rational values
    // here so this oracle is independent of the mover's mesh search,
    // intersection time and vector reflection routines. The two straight
    // segments meet at t=3dt/4. The wall changes direction. The card also
    // checks the kinetic energy and the represented charge after the bounce.
    Ray r{};r.impacts=true;
    const Vec normal{-3./5,0.,-4./5},incident{-1.,1.,1.5},outgoing{-43./25,1.,27./50};
    for(int d=0;d<3;++d) {
      r.contact[d]=sphereCenter[d]+sphereRadius*normal[d];
      r.launch[d]=r.contact[d]-.75*incident[d];
      r.first[d]=r.contact[d]+.25*outgoing[d];
      r.second[d]=r.first[d]+outgoing[d];
      r.incident[d]=incident[d]/dt;r.outgoing[d]=outgoing[d]/dt;
    }
    threeBlockTag=static_cast<int>(rays.size());rays.push_back(r);
  }
  // A launch exactly on the surface and directed outward has no hit. The
  // final ray takes the unmodified physical absorption path, which removes
  // its marker once and never contributes a reflected trajectory.
  Ray outward=rays.front();outward.impacts=false;outward.launch=outward.contact;
  outward.incident=outward.outgoing;
  for(int d=0;d<3;++d){outward.first[d]=outward.launch[d]+dt*outward.incident[d];outward.second[d]=outward.first[d]+dt*outward.incident[d];}
  outward.second[1]+=dt*kick;
  rays.push_back(outward);
  Ray deleted=rays.front();deleted.absorbs=true;rays.push_back(deleted);
  if(mode=="reflect-interior") {
    Ray bad{};bad.launch=sphereCenter;bad.incident={0,0,1./512};rays={bad};
  }
  hits.assign(rays.size(),0);
  int remoteDest=0,cellCrossings=0,changes[2]{},remoteChanges[2]{};
  for(size_t i=0;i<rays.size();++i){
    auto& r=rays[i];
    auto* b=PIC::Mesh::mesh->findTreeNode(r.launch.data());
    if(b->Thread!=PIC::ThisThread) continue;
    if(!r.absorbs && physical){
      auto* endpoint=PIC::Mesh::mesh->findTreeNode(r.first.data());
      Check(endpoint && endpoint->IsUsedInCalculationFlag,"sphere reflection card: manufactured endpoint leaves active mesh");
      remoteDest+=endpoint->Thread!=b->Thread;
      if(varying){
        auto* second=PIC::Mesh::mesh->findTreeNode(r.second.data());
        Block* path[]={b,endpoint,second};
        for(int j=0;j<2;++j) if(WeightOf(path[j],sp)!=WeightOf(path[j+1],sp)){
          ++changes[j];remoteChanges[j]+=path[j]->Thread!=path[j+1]->Thread;
        }
      }
      bool crossed=false;
      for(int d=0;d<3;++d) crossed|=std::abs(std::floor(r.first[d])-std::floor(r.launch[d]))>=1.;
      cellCrossings+=crossed;
    }
    double w=(1.+i/256.)/(varying ? WeightOf(b,sp):1.);
    Vec velocity=r.incident;velocity[1]-=kick;
    PB::InitiateParticle(r.launch.data(),velocity.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
  }
  if(mode=="reflect-layer"){
    Check(PIC::nTotalThreads>1,"sphere reflection card: layer control needs multiple ranks");
    for(int rank=0;rank<PIC::nTotalThreads;++rank) if(rank!=PIC::ThisThread)
        PIC::Mesh::mesh->ParallelSendRecvMap[PIC::ThisThread][rank]=false;
  }
  double worst[3]{};
  for(sweep=0;sweep<2;++sweep){
    if(varying) FS::SphereParticleBoundary::BeginSweep();
    PIC::Mover::MoveParticles();
    if(varying) FS::SphereParticleBoundary::EndSweep();
    if(!physical){
      // A rank with no local impact must wait for the rank exercising the
      // expected production error before declaring a missing guard.
      MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
      Check(false,"sphere reflection card: unsafe continuation returned to mover");
    }
    PIC::Parallel::ExchangeParticleData();
    std::vector<int> seen(rays.size());
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& cell){
      const int bin=i+blockCells[0]*(j+blockCells[1]*k);
      for(long p=b->block->FirstCellParticleTable[bin];p>=0;p=PB::GetNext(p)){
        const int id=Tag(p,b);auto& r=rays[id];auto* record=PB::GetParticleDataPointer(p);
        const double* x=PB::GetX(record);const double* v=PB::GetV(record);
        if(id==threeBlockTag && sweep==0) {
          auto* start=PIC::Mesh::mesh->findTreeNode(r.launch.data());
          auto* contact=PIC::Mesh::mesh->findTreeNode(r.contact.data());
          auto* end=PIC::Mesh::mesh->findTreeNode(r.first.data());
          const double launchBase=WeightOf(start,which),contactBase=WeightOf(contact,which),finalBase=WeightOf(end,which);
          const double represented=1.+id/256.;
          // The launch, contact and final blocks have different bases, so
          // converting at the wrong stop changes the received correction.
          // Each number is dyadic: exact equality checks catch a skipped,
          // duplicate, ghost-based, or contact-based conversion. The parent
          // physics does no work at the sphere and changes no marker weight.
          Check(start!=contact && start!=end && contact!=end && b==end && b->Thread==PIC::ThisThread &&
                (PIC::nTotalThreads!=4 || start->Thread!=end->Thread) &&
                launchBase!=contactBase && launchBase!=finalBase && contactBase!=finalBase &&
                b->block->GetLocalParticleWeight(which)==finalBase &&
                PB::GetIndividualStatWeightCorrection(p)==represented/finalBase,
                "sphere reflection card: tagged survivor does not carry the final owner's correction");
        }
        Check(!r.absorbs && PB::GetI(record)==which && b->block->GetLocalParticleWeight(which)==(varying ? WeightOf(b,which):1.),
              "sphere reflection card: lost species, absorbed marker or incorrect represented weight");
        const auto& expected=sweep==0 ? r.first:r.second;
        const double speed2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
        Vec expectedVelocity=r.outgoing;
        if(sweep) expectedVelocity[1]+=kick;
        const double reference2=sweep ? Dot(expectedVelocity,expectedVelocity) : Dot(r.incident,r.incident);
        worst[2]=std::max(worst[2],std::abs(speed2-reference2));
        for(int d=0;d<3;++d) {
          Check(std::isfinite(x[d]) && std::isfinite(v[d]) && int(std::floor(x[d]))==cell[d],
                "sphere reflection card: nonfinite state or incorrect owner bin");
          worst[0]=std::max(worst[0],std::abs(x[d]-expected[d]));
          worst[1]=std::max(worst[1],std::abs(v[d]-expectedVelocity[d]));
        }
        ++seen[id];
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,seen.data(),int(seen.size()),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for(size_t i=0;i<rays.size();++i) Check(seen[i]==int(!rays[i].absorbs),"sphere reflection card: missing or duplicated marker");
  }
  MPI_Allreduce(MPI_IN_PLACE,hits.data(),int(hits.size()),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for(size_t i=0;i<rays.size();++i) Check(hits[i]==int(rays[i].impacts),"sphere reflection card: incorrect physical impact count");
  MPI_Allreduce(MPI_IN_PLACE,&remoteDest,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&cellCrossings,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&remoteContacts,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&largestContactError,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,worst,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(cellCrossings>0 && (PIC::nTotalThreads==1 || (remoteDest>0 && remoteContacts>0)),
        "sphere reflection card: missing cell, remote-endpoint or remote-contact coverage");
  Check(largestContactError<=2.e-12 && worst[0]<=2.e-12 && worst[1]<=2.e-13 && worst[2]<=2.e-14,
        "sphere reflection card: exceeded coordinate, velocity or energy bound");
  if(varying){
    MPI_Allreduce(MPI_IN_PLACE,changes,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,remoteChanges,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for(int j=0;j<2;++j) Check(changes[j]>0 && (PIC::nTotalThreads==1 || remoteChanges[j]>0),
                               "sphere reflection card: missing unequal-weight block crossings");
    if(!PIC::ThisThread) std::printf("FO_SPHERE_WEIGHT first=%d ordinary_second=%d remote_first=%d remote_second=%d ghost_weight=32\n",
      changes[0],changes[1],remoteChanges[0],remoteChanges[1]);
    if(threeBlockTag>=0 && !PIC::ThisThread) {
      // seen[id] and hits[id] have already required a unique receiver and
      // real contact globally. Emit the path for the identical tagged ray.
      auto& ray=rays[threeBlockTag];
      auto* start=PIC::Mesh::mesh->findTreeNode(ray.launch.data());
      auto* contact=PIC::Mesh::mesh->findTreeNode(ray.contact.data());
      auto* end=PIC::Mesh::mesh->findTreeNode(ray.first.data());
      const double w=1.+threeBlockTag/256.;
      std::printf("FO_SPHERE_WEIGHT_THIRD id=%d owners=%d,%d,%d bases=%.17g,%.17g,%.17g represented=%.17g final_correction=%.17g\n",
                  threeBlockTag,start->Thread,contact->Thread,end->Thread,WeightOf(start,which),WeightOf(contact,which),
                  WeightOf(end,which),w,w/WeightOf(end,which));
    }
  }
  if(!PIC::ThisThread) std::printf("FO_SPHERE_REFLECTION ranks=%d species=%d loaded=%zu contacts=%zu reflected=%zu absorbed=1 outbound=1 cells=%d remoteEnds=%d remoteContacts=%lld Xc=%.17g X=%.17g V=%.17g speed2=%.17g\n",
      PIC::nTotalThreads,sp,rays.size(),rays.size()-1,rays.size()-2,cellCrossings,remoteDest,remoteContacts,
      largestContactError,worst[0],worst[1],worst[2]);
  MPI_Finalize();return 0;
}
}
