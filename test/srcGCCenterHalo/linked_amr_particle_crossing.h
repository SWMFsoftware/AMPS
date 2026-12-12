// Prescribed-field transport witness. Included in the centre-halo fixture
// namespace so the diagnostic can reuse that fixture's actual 2:1 mesh,
// uniform field buffer initialization, and normal AMPS ownership services.

namespace LinkedAMRParticleCrossing {

long marker_id_offset=-1;
constexpr unsigned max_markers=14;
double push_interval=0.125;
bool use_local_weights=false;
namespace Transport=Solver::ParticleWeightTransport;


// The step is fixed for every block so a crossing uses the same integration
// rule on each side. Local stepping across a refinement transition would
// need a separate crossing-and-remainder oracle.
double ParticleInterval(int, Block*) {return push_interval;}

struct Launch {
  std::array<double,3> x;
  std::array<double,3> physical_v;
};

std::array<Launch,max_markers> MakeLaunches(bool gyro) {
  std::array<Launch,max_markers> launches{};
  unsigned id=0;
  if (gyro) {
    // Four magnetic paths cross x=4 in an interior part of the interface.
    // Two initial transverse positions sample two sets of destination
    // blocks. All four have a uniform field, including during migration.
    for (const double y : {1.25, 3.25})
      for (const double s : {1.0, -1.0}) {
        launches[id++]={{4.0-s*15.0/128.0,y,1.25},{s/4.0,s/16.0,s/16.0}};
      }
  } else {
    // A bit mask selects one, two, or three simultaneous crossings. These
    // are face, edge, and corner passages through the refined cube. The
    // dyadic offset leaves the interface strictly between sampled times.
    for (unsigned mask=1;mask<=7;++mask)
      for (const double s : {1.0, -1.0}) {
        Launch& launch=launches[id++];
        for (unsigned d=0;d<3;++d) {
          const bool crosses=mask&(1u<<d);
          launch.x[d]=crosses ? 4.0-s*15.0/128.0 : 1.25;
          launch.physical_v[d]=crosses ? s/4.0 : 0.0;
        }
      }
  }
  return launches;
}

double Correction(unsigned id) {return 1.0+id/16.0;}

void Seed(const std::array<Launch,max_markers>& launches, unsigned count,
          int spec, double gyrofrequency) {
  const double phase=gyrofrequency*push_interval/2.0;
  for (unsigned id=0;id<count;++id) {
    auto x=launches[id].x;
    auto v=launches[id].physical_v;
    // The mover stores X at integer t and drifts with the velocity after
    // the Cayley rotation. Store the exact physical v(-dt/2) initially,
    // making the new velocity at +dt/2 the drift for X(0)->X(dt).
    // For B along +z, d(vx+i*vy)/dt = -i*Omega*(vx+i*vy).
    v[0]=std::cos(phase)*launches[id].physical_v[0]-std::sin(phase)*launches[id].physical_v[1];
    v[1]=std::sin(phase)*launches[id].physical_v[0]+std::cos(phase)*launches[id].physical_v[1];
    Block* node=PIC::Mesh::mesh->findTreeNode(x.data());
    if (node==nullptr || !Physical(node)) Fail("AMR particle crossing: seed outside physical mesh");
    if (node->Thread!=PIC::ThisThread) continue;
    // Keep the same represented launch population as the global deck.
    // Any later change therefore belongs to the ownership transfer.
    double correction=2.0*Correction(id)/node->block->GetLocalParticleWeight(spec);
    const long p=Particle::InitiateParticle(x.data(),v.data(),&correction,&spec,nullptr,
                                             _PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    std::memcpy(Particle::GetParticleDataPointer(p)+marker_id_offset,&id,sizeof(id));
  }
}

void Record(FILE* file, int step, int recordedSpecies) {
  for (unsigned int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node) || node->Thread!=PIC::ThisThread || node->block==nullptr)
      Fail("AMR particle crossing: invalid owned physical block");
    const double h=(node->xmax[0]-node->xmin[0])/block_side;
    for (int k=0;k<block_side;++k)
      for (int j=0;j<block_side;++j)
        for (int i=0;i<block_side;++i) {
          // Particle lists exist only for physical cells. The field-cell
          // index helper includes ghost cells and does not index this table.
          const int bin=i+block_side*(j+block_side*k);
          for (long p=node->block->FirstCellParticleTable[bin];p!=-1;p=Particle::GetNext(p)) {
            double x[3], v[3];
            Particle::GetX(x,p);
            Particle::GetV(v,p);
            auto* data=Particle::GetParticleDataPointer(p);
            if(Particle::GetI(data)!=recordedSpecies) continue;
            unsigned id=0;
            std::memcpy(&id,data+marker_id_offset,sizeof(id));
            const int spec=Particle::GetI(data);
            int ix=0,iy=0,iz=0;
            // Verify particle-list indexing as well as geometric ownership.
            // A correct geometric find alone could miss a particle retained
            // in the source list after a move or exchange.
            if (PIC::Mesh::mesh->findTreeNode(x)!=node ||
                PIC::Mesh::mesh->FindCellIndex(x,ix,iy,iz,node,false)<0 ||
                ix!=i || iy!=j || iz!=k)
              Fail("AMR particle crossing: particle not in its geometric owner cell");
            const double correction=Particle::GetIndividualStatWeightCorrection(data);
            const double weight=correction*node->block->GetLocalParticleWeight(spec);
            const auto units=Solver::Units::ParticleChargeMass(spec);
            std::fprintf(file,"P %d %u %d %.17g %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                         step,id,node->Thread,h,spec,correction,weight,units.qCode,units.mCode,
                         x[0],x[1],x[2],v[0],v[1],v[2]);
          }
        }
  }
}

// A source chooses a birth population N=4 in the destination representation.
// N is first observable in the native charge deposit after the particle lists
// and MPI exchange commit. Keep the endpoints exactly at cell centres so the
// centre-CIC stencil has one nonzero entry and the charge oracle needs no
// adaptive field-transfer or boundary-shape assumption.
void BirthDeposit(int species) {
  Transport::Enable();
  push_interval=2.;
  PIC::ParticleWeightTimeStep::LocalTimeStep=ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  SetUniformSmokeFields(2,0.);
  std::array<double,3> first{},second{},v{};
  Block* from=nullptr; Block* to=nullptr;
  int axis=0;
  for(;axis<3;++axis) {
    first.fill(1.5);first[axis]=3.5;
    second=first;second[axis]=4.5;
    from=PIC::Mesh::mesh->findTreeNode(first.data());
    to=PIC::Mesh::mesh->findTreeNode(second.data());
    if(PIC::nTotalThreads==1 || from->Thread!=to->Thread) break;
  }
  if(axis==3 || !from || !to || from==to) Fail("birth deposit: missing requested ownership crossing");
  v[axis]=.5;
  for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode)
    if(b->block) b->block->SetLocalParticleWeight(b->Thread!=PIC::ThisThread ? 64.:b==to ? 8.:2.,species);
  // An injection callback dispatches in a running mover, which has already
  // allocated its per-thread ECSIM gather buffers and loaded the launch
  // block. Reproduce that lifecycle with one empty normal sweep, then load
  // the birth block through the same two production cache entry points.
  PIC::Mover::MoveParticles();
  {
    Transport::Sweep birthSweep;
    if(from->Thread==PIC::ThisThread) {
      PIC::Mover::SetBlock_E(from);
      PIC::Mover::SetBlock_B(from);
      long newborn=Particle::GetNewParticle();
      Particle::SetI(species,newborn);
      Particle::SetX(first.data(),newborn);
      Particle::SetV(v.data(),newborn);
      Particle::SetIndividualStatWeightCorrection(.5,newborn);
      PIC::Mover::DispatchParticleMover(newborn,push_interval,from);
    }
    PIC::Mover::CommitTempParticleMovingListsToFirstCellParticleTable();
  }
  PIC::Parallel::ExchangeParticleData();
  const double unitCharge=Solver::Units::ParticleChargeMass(species).qGaussian;
  for(int stage=1;stage<=2;++stage) {
    auto* expectedBlock=stage==1 ? to:from;
    auto const& point=stage==1 ? second:first;
    const double base=stage==1 ? 8.:2.;
    const double correction=stage==1 ? .5:2.;
    int count=0;
    double charge=0.,offTarget=0.;
    // Evaluate production rho, then integrate its physical owner cells in
    // the units used by ComputeNetCharge (Gaussian charge per mesh volume).
    Solver::ComputeNetCharge(false);
    for(unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j) {
      auto* b=PIC::DomainBlockDecomposition::BlockTable[j];
      if(!Physical(b) || b->Thread!=PIC::ThisThread) continue;
      for(int k=0;k<block_side;++k) for(int y=0;y<block_side;++y) for(int x=0;x<block_side;++x) {
        int bin=x+block_side*(y+block_side*k);
        auto* centre=b->block->GetCenterNode(_getCenterNodeLocalNumber(x,y,k));
        const auto* data=reinterpret_cast<double*>(centre->GetAssociatedDataBufferPointer()+
                                                     PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset);
        double q=data[Solver::netChargeNewIndex]; // uniform physical cell volume = 1
        charge+=q;
        if(b->xmin[0]+x+.5!=point[0] || b->xmin[1]+y+.5!=point[1] || b->xmin[2]+k+.5!=point[2]) offTarget+=std::abs(q);
        for(auto ptr=b->block->FirstCellParticleTable[bin];ptr!=-1;ptr=Particle::GetNext(ptr)) {
          if(b!=expectedBlock || Particle::GetI(ptr)!=species || b->block->GetLocalParticleWeight(species)!=base ||
             Particle::GetIndividualStatWeightCorrection(ptr)!=correction ||
             !std::equal(point.begin(),point.end(),Particle::GetX(ptr))) Fail("birth deposit: wrong owner, position or weight");
          ++count;
          if(stage==1) {
            // Reverse the known drift between observations solely to force
            // a return to the original block during the next ordinary step.
            auto reverse=v;reverse[axis]*=-1;Particle::SetV(reverse.data(),ptr);
          }
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&charge,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&offTarget,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if(count!=1 || charge!=4.*unitCharge || offTarget!=0.) Fail("birth deposit: native centre charge differs from represented birth charge");
    if(PIC::ThisThread==0)
      std::printf("FO_WEIGHT_BIRTH_DEPOSIT PASS stage=%d owner=%d remote=%d species=%d q=%.17g base=%.17g correction=%.17g Q=%.17g outside=%.17g\n",
                  stage,expectedBlock->Thread,int(from->Thread!=to->Thread),species,unitCharge,base,correction,charge,offTarget);
    if(stage==1) {PIC::Mover::MoveParticles();PIC::Parallel::ExchangeParticleData();}
  }
}

void Run(bool mixed,const char* policyPath=nullptr) {
  const char* choice=std::getenv("AMPS_AMR_CROSSING_CASE");
  const std::string_view scenario=choice ? choice : "";
  const bool gyro=scenario=="gyro-base" || scenario=="gyro-half";
  if (!(scenario=="straight" || gyro))
    Fail("AMR particle crossing: expected straight, gyro-base or gyro-half case");
  PIC::Mover::RequireECSIMFullOrbitMover();
  push_interval=scenario=="gyro-half" ? 0.0625 : 0.125;
  const int steps=scenario=="gyro-half" ? 32 : 16;
  const double field=gyro ? 0.5 : 0.0;
  const char* local=std::getenv("AMPS_AMR_CROSSING_LOCAL_WEIGHTS");
  use_local_weights=local && std::string_view(local)=="1";
  if (local && !use_local_weights)
    Fail("AMR particle crossing: expected AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1");
  if (use_local_weights &&
      (!mixed || _SIMULATION_PARTICLE_WEIGHT_MODE_!=_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ ||
       _INDIVIDUAL_PARTICLE_WEIGHT_MODE_!=_INDIVIDUAL_PARTICLE_WEIGHT_ON_))
    Fail("AMR particle crossing: local weights need a mixed local-weight build");

  const char* selector=std::getenv("AMPS_AMR_WEIGHT_TEST");
  const std::string_view arm=selector ? selector:"legacy";
  const bool conservative=arm!="legacy";
  if(conservative && arm!="owner" && arm!="poison" && arm!="reverse" && arm!="pair" &&
       arm!="guards" && arm!="stale" && arm!="unroutable" && arm!="wrong-mover" && arm!="late" &&
       arm!="remote-unroutable" && arm!="wrong-owner" && arm!="gc-species" && arm!="birth-deposit")
    Fail("AMR particle crossing: unrecognized transport arm");
  int spec=-1,negative=-1;
  for (int s=0;s<PIC::nTotalSpecies;++s) {
    PIC::GYROKINETIC::SetGuidingCenterSpecies(s,false);
    if (negative<0 && PIC::MolecularData::GetElectricCharge(s)<0) negative=s;
    if (spec<0 && PIC::MolecularData::GetElectricCharge(s)>0.0) spec=s;
  }
  if (spec<0 || marker_id_offset<0)
    Fail("AMR particle crossing: missing positive species or marker ID slot");
  // Stored species metadata are in SI even in a NORM build. Choose the
  // SI values whose converted mover operands q and m are both unity.
  PIC::MolecularData::SetElectricCharge(1.0/PIC::Units::Factors.Si2NoQ,spec);
  PIC::MolecularData::SetMass(1.0/PIC::Units::Factors.Si2NoM,spec);
  const auto units=Solver::Units::ParticleChargeMass(spec);
  if (units.qCode!=1.0 || units.mCode!=1.0)
    Fail("AMR particle crossing: unexpected solver units for q or m");
  if(arm=="birth-deposit") {
    if(mixed || gyro) Fail("birth deposit: requires uniform bounded geometry and zero fields");
    BirthDeposit(spec);
    return;
  }
  PIC::ParticleWeightTimeStep::LocalTimeStep=ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  if (PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec)!=push_interval)
    Fail("AMR particle crossing: unexpected global step");
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec,2.0);
  if(arm=="wrong-mover") PIC::Mover::UserDefinedMoverManager=[](){};
  if(arm=="gc-species") PIC::GYROKINETIC::SetGuidingCenterSpecies(spec,true);
  if(policyPath) {
    Solver::AMRPolicies::ConfigureFromFile(policyPath);
    if(Solver::AMRPolicies::PresplitEnabled() || conservative!=Transport::Enabled())
      Fail("AMR particle crossing: runtime policy disagrees with crossing card");
  } else if(conservative && arm!="late") Transport::Enable();
  if(arm=="pair") {
    if(gyro || negative<0) Fail("AMR particle crossing: paired signs need straight case");
    PIC::MolecularData::SetElectricCharge(-1.0/PIC::Units::Factors.Si2NoQ,negative);
    PIC::MolecularData::SetMass(1.0/PIC::Units::Factors.Si2NoM,negative);
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(negative,2.0);
  }
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    // Set block storage explicitly even for the equal-weight control. The
    // global setter initializes a different species array. The poison arm
    // corrupts only nonowner copies; all physical owners retain their bases.
    for (auto* node=PIC::Mesh::mesh->BranchBottomNodeList;node;node=node->nextBranchBottomNode) {
      if (!node->block || !Physical(node)) continue;
      const double width=(node->xmax[0]-node->xmin[0])/block_side;
      double base=use_local_weights && width==0.5 ? (arm=="reverse" ? 0.25 : 8.) : 2.;
      if(arm=="poison" && node->Thread!=PIC::ThisThread) base=64.;
      node->block->SetLocalParticleWeight(base,spec);
      if(arm=="pair") node->block->SetLocalParticleWeight(base,negative);
    }
  }

  // Prescribe both B slots and the background/midpoint E slots on the
  // ordinary AMPS mesh, then exchange resident blocks. This diagnostic
  // intentionally has no Maxwell solve, J assembly, or Gauss correction.
  SetUniformSmokeFields(2,field);
  const unsigned count=gyro ? 4 : max_markers;
  Seed(MakeLaunches(gyro),count,spec,units.qCode*field/units.mCode);

  if(arm=="pair") Seed(MakeLaunches(false),count,negative,0.);
  char path[64];
  std::snprintf(path,sizeof(path),"crossing-rank-%03d.txt",PIC::ThisThread);
  FILE* file=std::fopen(path,"wx");
  if (file==nullptr) Fail("AMR particle crossing: cannot create rank record");
  std::fprintf(file,"I %d %d %d %s %.17g %d %.17g %u %d %s %s\n",PIC::ThisThread,
               PIC::nTotalThreads,mixed,choice,push_interval,steps,field,count,spec,
               PIC::Mover::EffectiveECSIMFullOrbitMover(),PIC::Mover::EffectiveECSIMFullOrbitMoverRoute());
  for (unsigned int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    const auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    std::fprintf(file,"L %d %.17g %.17g %.17g %.17g %.17g %.17g\n",node->Thread,
                 node->xmin[0],node->xmin[1],node->xmin[2],node->xmax[0],node->xmax[1],node->xmax[2]);
  }
  FILE* negativeFile=nullptr;
  if(arm=="pair") {
    std::snprintf(path,sizeof(path),"negative-rank-%03d.txt",PIC::ThisThread);
    negativeFile=std::fopen(path,"wx");
    if(!negativeFile) Fail("AMR particle crossing: cannot create negative rank record");
    std::fprintf(negativeFile,"I %d %d %d %s %.17g %d %.17g %u %d %s %s\n",PIC::ThisThread,
                 PIC::nTotalThreads,mixed,choice,push_interval,steps,field,count,negative,
                 PIC::Mover::EffectiveECSIMFullOrbitMover(),PIC::Mover::EffectiveECSIMFullOrbitMoverRoute());
    for(unsigned b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
      auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
      std::fprintf(negativeFile,"L %d %.17g %.17g %.17g %.17g %.17g %.17g\n",node->Thread,
                   node->xmin[0],node->xmin[1],node->xmin[2],node->xmax[0],node->xmax[1],node->xmax[2]);
    }
    Record(negativeFile,0,negative);
  }
  Record(file,0,spec);
  if(arm=="guards" || arm=="unroutable" || arm=="remote-unroutable" || arm=="wrong-owner") {
    // Exercise allocation during the actual publication lifetime. Distinct
    // dyadic bases make an erroneous second conversion directly observable.
    Transport::Sweep publication;
    auto* from=PIC::DomainBlockDecomposition::BlockTable[0];
    Block* to=nullptr;
    for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode)
      if(Physical(b) && Transport::Routable(b) && b->RefinmentLevel!=from->RefinmentLevel) {to=b;break;}
    if(!to) Fail("weight contract: control lacks unequal destination");
    if(arm=="unroutable") Transport::Finish(-1,spec,from,nullptr,false);
    if(arm=="remote-unroutable" || arm=="wrong-owner") {
      Block* remote=nullptr;
      for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode)
        if(Physical(b) && b->Thread!=PIC::ThisThread && Transport::Routable(b)) {remote=b;break;}
      if(!remote) Fail("weight fault needs a live remote destination");
      // Corrupt exactly one transport prerequisite after publishing. In the
      // first case the block and its positive weight remain in the plan,
      // but no MPI particle transfer can reach that owner. In the second
      // case it looks local although its saved weight came from a peer.
      if(arm=="remote-unroutable") PIC::Mesh::mesh->ParallelSendRecvMap[PIC::ThisThread][remote->Thread]=false;
      else remote->Thread=PIC::ThisThread;
      Transport::Finish(-1,spec,from,remote,false);
      Fail("weight fault: bad route or stale publication accepted");
    }
    long born=Particle::GetNewParticle();
    Particle::SetIndividualStatWeightCorrection(0.5,born);
    Transport::Finish(born,spec,from,to,false);
    if(Particle::GetIndividualStatWeightCorrection(born)!=0.5)
      Fail("weight contract: newborn converted");
    Particle::DeleteParticle(born);
    std::printf("FO_WEIGHT_BIRTH_CONTROL rank=%d correction=0.5 PASS\n",PIC::ThisThread);
  }
  for (int step=1;step<=steps;++step) {
    // Use the same coupled time-step call order as the production path.
    // Observe only after exchange. Otherwise remotely arriving markers
    // could still reside in the forwarding lists on the origin rank.
    PIC::Mover::MoveParticles();
    PIC::Parallel::ExchangeParticleData();
    if(step==1 && arm=="stale") ++PIC::Mesh::mesh->nMeshModificationCounter;
    if(step==1 && arm=="late") Transport::Enable();
    Record(file,step,spec);
    if(negativeFile) Record(negativeFile,step,negative);
  }
  if(negativeFile && std::fclose(negativeFile)!=0) Fail("weight contract: failed negative record");
  if (std::fclose(file)!=0) Fail("AMR particle crossing: cannot close rank record");
}

// Cross each of the six physical periodic faces from all four transverse
// owner blocks. Poison every image, including locally allocated images, and
// every nonowner copy of a physical block. The only meaningful destination
// weight is the published value of the real block at the wrapped endpoint.
void PeriodicRun() {
  namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
  const int species=0, count=24;
  for(int s=0;s<PIC::nTotalSpecies;++s) PIC::GYROKINETIC::SetGuidingCenterSpecies(s,false);
  if(!Transport::Enabled()) Fail("periodic weight card: enable owner transport in the input deck");
  PIC::ParticleWeightTimeStep::LocalTimeStep=ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  auto weight=[](Block* b) {
    return std::ldexp(1.,int(b->xmin[0]>=4)+2*int(b->xmin[1]>=4)+4*int(b->xmin[2]>=4));
  };
  for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode)
    if(b->block) b->block->SetLocalParticleWeight(Physical(b) && b->Thread==PIC::ThisThread ? weight(b):256.,species);
  SetUniformSmokeFields(2,0.);
  std::array<std::array<double,3>,count> endpoints{};
  int id=0,remote=0;
  for(int axis=0;axis<3;++axis) for(double u:{2.,6.}) for(double w:{2.,6.}) for(int sign:{-1,1}) {
    std::array<double,3> x{},v{};
    x[axis]=sign<0 ? 1./32 : 8.-1./32;
    x[(axis+1)%3]=u;x[(axis+2)%3]=w;
    v[axis]=sign*.5;
    endpoints[id]=x;endpoints[id][axis]+=push_interval*v[axis]-sign*8.;
    auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
    auto* real=PIC::Mesh::mesh->findTreeNode(endpoints[id].data());
    if(!b || !real || !Physical(b) || !Physical(real) || weight(b)==weight(real))
      Fail("periodic weight card: invalid crossing geometry");
    if(b->Thread==PIC::ThisThread){
      int sp=species;
      double correction=(1.+id/32.)/weight(b);
      auto ptr=Particle::InitiateParticle(x.data(),v.data(),&correction,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
      std::memcpy(Particle::GetParticleDataPointer(ptr)+marker_id_offset,&id,sizeof(id));
      remote+=real->Thread!=b->Thread;
    }
    ++id;
  }
  PIC::Mover::MoveParticles();
  PIC::Parallel::ExchangeParticleData();
  Periodic::ExchangeParticles();
  std::array<int,count> seen{};
  for(unsigned j=0;j<PIC::DomainBlockDecomposition::nLocalBlocks;++j){
    auto* b=PIC::DomainBlockDecomposition::BlockTable[j];
    if(!Physical(b)) continue;
    for(int bin=0;bin<block_side*block_side*block_side;++bin)
      for(auto ptr=b->block->FirstCellParticleTable[bin];ptr!=-1;ptr=Particle::GetNext(ptr)){
        auto* data=Particle::GetParticleDataPointer(ptr);
        int tag=-1;std::memcpy(&tag,data+marker_id_offset,sizeof(tag));
        if(tag<0 || tag>=count || ++seen[tag]!=1 || !std::equal(endpoints[tag].begin(),endpoints[tag].end(),Particle::GetX(data)) ||
           weight(b)*Particle::GetIndividualStatWeightCorrection(data)!=1.+tag/32.)
          Fail("periodic weight card: incorrect endpoint, population or identity");
      }
  }
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),count,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&remote,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if(!std::all_of(seen.begin(),seen.end(),[](int n){return n==1;}) || (PIC::nTotalThreads>1 && !remote))
    Fail("periodic weight card: missing survivor or remote-owner exposure");
  if(PIC::ThisThread==0) std::printf("FO_PERIODIC_WEIGHT PASS survivors=%d remote=%d\n",count,remote);
}
} // namespace LinkedAMRParticleCrossing
