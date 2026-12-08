// Prescribed-field transport witness. Included in the centre-halo fixture
// namespace so the diagnostic can reuse that fixture's actual 2:1 mesh,
// uniform field buffer initialization, and normal AMPS ownership services.

namespace LinkedAMRParticleCrossing {

long marker_id_offset=-1;
constexpr unsigned max_markers=14;
double push_interval=0.125;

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
    double correction=Correction(id);
    const long p=Particle::InitiateParticle(x.data(),v.data(),&correction,&spec,nullptr,
                                             _PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    std::memcpy(Particle::GetParticleDataPointer(p)+marker_id_offset,&id,sizeof(id));
  }
}

void Record(FILE* file, int step) {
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

void Run(bool mixed) {
  const char* choice=std::getenv("AMPS_AMR_CROSSING_CASE");
  const std::string_view scenario=choice ? choice : "";
  const bool gyro=scenario=="gyro-base" || scenario=="gyro-half";
  if (!(scenario=="straight" || gyro))
    Fail("AMR particle crossing: expected straight, gyro-base or gyro-half case");
  PIC::Mover::RequireECSIMFullOrbitMover();
  push_interval=scenario=="gyro-half" ? 0.0625 : 0.125;
  const int steps=scenario=="gyro-half" ? 32 : 16;
  const double field=gyro ? 0.5 : 0.0;

  int spec=-1;
  for (int s=0;s<PIC::nTotalSpecies;++s) {
    PIC::GYROKINETIC::SetGuidingCenterSpecies(s,false);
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
  PIC::ParticleWeightTimeStep::LocalTimeStep=ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  if (PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec)!=push_interval)
    Fail("AMR particle crossing: unexpected global step");
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec,2.0);

  // Prescribe both B slots and the background/midpoint E slots on the
  // ordinary AMPS mesh, then exchange resident blocks. This diagnostic
  // intentionally has no Maxwell solve, J assembly, or Gauss correction.
  SetUniformSmokeFields(2,field);
  const unsigned count=gyro ? 4 : max_markers;
  Seed(MakeLaunches(gyro),count,spec,units.qCode*field/units.mCode);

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
  Record(file,0);
  for (int step=1;step<=steps;++step) {
    // Use the same coupled time-step call order as the production path.
    // Observe only after exchange. Otherwise remotely arriving markers
    // could still reside in the forwarding lists on the origin rank.
    PIC::Mover::MoveParticles();
    PIC::Parallel::ExchangeParticleData();
    Record(file,step);
  }
  if (std::fclose(file)!=0) Fail("AMR particle crossing: cannot close rank record");
}

} // namespace LinkedAMRParticleCrossing
