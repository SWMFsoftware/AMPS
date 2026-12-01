// Supporting B-1 witness, opt-in through the centre-halo test only.
// Included inside the test namespace after the field-buffer helpers.
namespace PeriodicMarkerWitness {

namespace Diagnostics = Solver::BoundaryDiagnostics;
namespace Dbdt = PIC::GYROKINETIC::Dbdt;

constexpr double interval = periodic_marker_interval;
constexpr double marker_weight = 0x1p-40;
constexpr double marker_moment = 0x1p-25;
constexpr int wave[side]{0, 1, 2, 3, 4, 3, 2, 1};
constexpr std::array<double, 3> guide{0.0, 0.00625, 0.0046875};

FILE* trace = nullptr;
int step = 0;

int Wrap(int i) {return (i % side + side) % side;}

void SeedFields() {
  // B_y(z) and B_z(y) are discretely divergence free. The transverse
  // E_x(y,z) has zero initial E.B and produces both Faraday increments:
  //   Delta B_y = -dt D_z E_x,  Delta B_z = dt D_y E_x.
  // The two initial B levels are equal. This is an explicit zero-chord
  // initialization for the supporting LAGGED observation mode.
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree, [](Block* node, const Index& origin) {
    for (int k=-1; k<=block_side; ++k) for (int j=-1; j<=block_side; ++j)
      for (int i=-1; i<=block_side; ++i) {
        const int y=Wrap(origin[1]+j), z=Wrap(origin[2]+k);
        auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (center) {
          const double b[3]{guide[0], guide[1]+0x1p-17*wave[z], guide[2]+0x1p-17*wave[y]};
          for (int offset : {Solver::CurrentBOffset,Solver::PrevBOffset})
            std::copy_n(b,3,Magnetic(center,offset));
        }
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (corner) {
          const double e[3]{0x1p-20*(wave[y]+wave[z]),0.0,0.0};
          for (int offset : {Solver::CurrentEOffset,Solver::OffsetE_HalfTimeStep})
            std::copy_n(e,3,Electric(corner,offset));
        }
      }
  });
}

void Fields(Diagnostics::Stage stage, std::uint64_t generation) {
  if (stage!=Diagnostics::Stage::AfterNewE && stage!=Diagnostics::Stage::DepositBegin) return;
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree,[&](Block* node, const Index& origin) {
    if (!Physical(node) || node->Thread!=PIC::ThisThread) return;
    for (int k=0;k<block_side;++k) for (int j=0;j<block_side;++j) for (int i=0;i<block_side;++i) {
      if (stage==Diagnostics::Stage::AfterNewE) {
        auto* center=Cell(node,i,j,k);
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        std::fprintf(trace,"F %d %llu %d %d %d",step,static_cast<unsigned long long>(generation),
            origin[0]+i,origin[1]+j,origin[2]+k);
        for (int offset : {Solver::PrevBOffset,Solver::CurrentBOffset}) WriteVector(trace,Magnetic(center,offset));
        for (int offset : {Solver::OffsetE_DepositSnapshot,Solver::OffsetE_HalfTimeStep,Solver::CurrentEOffset})
          WriteVector(trace,Electric(corner,offset));
        std::fputc('\n',trace);
      }
      else {
        // This inventory reads the authoritative particle after the
        // normal MPI and periodic exchanges and before deposition.
        for (long p=node->block->FirstCellParticleTable[i+block_side*(j+block_side*k)]; p!=-1; p=Particle::GetNext(p)) {
          auto* data=Particle::GetParticleDataPointer(p);
          std::fprintf(trace,"D %d %llu %d",step,static_cast<unsigned long long>(generation),Particle::GetI(data));
          WriteVector(trace,Particle::GetX(data));
          double velocity[3];
          Particle::GetV(velocity,data);
          WriteVector(trace,velocity);
          std::fprintf(trace," %a %a %a\n",Particle::GetVParallel(data),Particle::GetMagneticMoment(data),
              Particle::GetIndividualStatWeightCorrection(data)*node->block->GetLocalParticleWeight(Particle::GetI(data)));
        }
      }
    }
  });
}

void Push(std::uint64_t generation, Diagnostics::PushKind kind, long ptr, int species,
    const double* x, const double* velocity, const Block*) {
  if (kind!=Diagnostics::PushKind::GuidingCenter || generation==0) Fail("periodic marker push is absent or unpaired");
  auto* data=Particle::GetParticleDataPointer(ptr);
  const auto units=Solver::Units::ParticleChargeMass(species);
  std::fprintf(trace,"P %d %llu %d %a %a %a %a",step,static_cast<unsigned long long>(generation),species,
      units.qCode,units.mCode,Particle::GetVParallel(data),Particle::GetMagneticMoment(data));
  WriteVector(trace,x);
  WriteVector(trace,velocity);
  std::fputc('\n',trace);
}

void Sample(bool predictor, const double x[3], const double b[3], const double grad[3][3],
    const double* en, const double e[3], const double rate[3], const double v[3]) {
  // This existing mover observer receives the actual kernel inputs and
  // velocity computed at X or X*. Geometry below identifies the leaf
  // and its S2 support on this rank without replacing any mover data.
  double position[3]{x[0],x[1],x[2]};
  auto* node=PIC::Mesh::mesh->findTreeNode(position);
  if (!node || !node->block) Fail("periodic marker sampled an unavailable leaf");
  const Index origin=Origin(node);
  std::fprintf(trace,"S %d %d %d %d %d %d %d",step,predictor,node->Thread,origin[0],origin[1],origin[2],en!=nullptr);
  WriteVector(trace,x);
  WriteVector(trace,b);
  for (const auto& row : {grad[0],grad[1],grad[2]}) WriteVector(trace,row);
  WriteVector(trace,e);
  if (en) WriteVector(trace,en);
  WriteVector(trace,rate);
  WriteVector(trace,v);
  std::fputc('\n',trace);
  Magnetization::Stencil stencil;
  Magnetization::BuildStencil(x,node,stencil);
  for (int n=0; n<stencil.size; ++n) {
    const auto& entry=stencil.entry[n];
    std::fprintf(trace,"C %d %d %d %d %d %a",step,predictor,origin[0]+entry.center[0],
        origin[1]+entry.center[1],origin[2]+entry.center[2],entry.weight);
    WriteVector(trace,entry.derivative);
    WriteVector(trace,Magnetic(stencil.center[n],Solver::PrevBOffset));
    std::fputc('\n',trace);
  }
}

void Run(FILE* output, std::string_view scenario) {
  if (!periodic || si || (scenario!="face" && scenario!="edge")) Fail("invalid periodic marker witness fixture");
  trace=output;
  const bool polarization=std::getenv("AMPS_GC_MARKER_POLARIZATION")!=nullptr;
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=polarization;
  int electron=-1;
  for (int s=0;s<PIC::nTotalSpecies;++s) {
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,marker_weight);
    if (PIC::GYROKINETIC::IsGuidingCenterSpecies(s)) electron=s;
  }
  if (electron<0) Fail("periodic marker witness needs a GC electron");
  Solver::SetIC=SeedFields;
  Solver::Init_IC();
  if (Solver::dtTotal!=interval) Fail("periodic marker fixture has the wrong time step");
  Dbdt::DeclareMagneticHistory(interval);
  Solver::LinearSolverSettings.Preconditioner=Solver::LinearSolverPreconditioner::BlockJacobiMass;
  Solver::LinearSolverSettings.MaxRestarts=5;
  Solver::LinearSolverSettings.ResidualPolicy=Solver::LinearSolverResidualPolicy::Error;
  PIC::CPLR::FLUID::EFieldTol=5e-13;
  PIC::CPLR::FLUID::EFieldIter=200;

  std::fprintf(trace,"T %s %d %a %a %a\n",scenario.data(),polarization,interval,marker_weight,marker_moment);
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree,[](Block* node, const Index& origin) {
    std::fprintf(trace,"L %d %d %d %d\n",node->Thread,origin[0],origin[1],origin[2]);
  });

  double x[3]{1.25,3.5,scenario=="face" ? 0.5 : 7.5};
  const double vpar=scenario=="face" ? 0x1.4p-4 : 0x1.8p-4;
  auto* node=PIC::Mesh::mesh->findTreeNode(x);
  if (node && node->Thread==PIC::ThisThread) {
    const auto units=Solver::Units::ParticleChargeMass(electron);
    double b[3], grad[3][3], e[3];
    Solver::GetGCMagneticFieldAndGradient(b,grad,x,node,Solver::CurrentBOffset);
    Solver::GetGCElectricField(e,x,node,Solver::CurrentEOffset);
    PIC::GYROKINETIC::Implicit::cResponse response;
    using Status=PIC::GYROKINETIC::Implicit::Status;
    if (PIC::GYROKINETIC::Implicit::ComputeImplicitResponse(b,grad,vpar,marker_moment,units.qCode,units.mCode,
        interval,Solver::theta,nullptr,false,response)!=Status::Success) Fail("periodic marker startup response failed");
    // D34 starts at the instantaneous GC transport law with zero lag
    // and without polarization. Advance only through PIC::TimeStep.
    double v[3], midpoint;
    PIC::GYROKINETIC::Implicit::Evaluate(response,e,midpoint,v);
    for (int d=0;d<3;++d) v[d]+=(vpar-midpoint)*response.Bstar[d]/response.Bstar_par;
    const long p=Particle::InitiateParticle(x,v,nullptr,&electron,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    auto* data=Particle::GetParticleDataPointer(p);
    Particle::SetVParallel(vpar,data);
    Particle::SetVNormal(std::sqrt(2*marker_moment*response.geo.absB/units.mCode),data);
    Particle::SetMagneticMoment(marker_moment,data);
    Dbdt::CommitGCVelocity(data,v);
  }
  Diagnostics::ObserveField=Fields;
  Diagnostics::ObservePush=Push;
  Dbdt::ObserveTransport=Sample;
  for (step=0;step<2;++step) PIC::TimeStep();
  Dbdt::ObserveTransport=nullptr;
  Diagnostics::ObservePush=nullptr;
  Diagnostics::ObserveField=nullptr;
  std::fprintf(trace,"END\n");
}

} // namespace PeriodicMarkerWitness
