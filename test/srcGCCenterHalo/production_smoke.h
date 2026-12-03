// Included inside the fixture's private namespace with its common mesh
// helpers. The reference gather, deposit and curl are in check_production.py.

namespace Solver = PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Magnetization = Solver::Magnetization;
namespace Particle = PIC::ParticleBuffer;

struct WitnessParticle {
  double x[3];
  double mu;
  double correction;
};

constexpr WitnessParticle production_particles[] = {
    {{0.25, 0.25, 0.25}, 0.125, 1.0},
    {{3.75, 3.75, 3.75}, 0.1875, 1.5},
    {{4.25, 3.75, 4.25}, 0.25, 0.75},
    {{7.75, 7.75, 7.75}, 0.3125, 1.25},
};

#ifdef AMPS_GC_PERIODIC_MARKER_WITNESS
constexpr double periodic_marker_interval=64.0; // h/c in the NORM fixture
#endif

double ParticleInterval(int, Block*) {
#ifdef AMPS_GC_PERIODIC_MARKER_WITNESS
  if (periodic && std::getenv("AMPS_GC_PERIODIC_MARKER_WITNESS")) return periodic_marker_interval;
#endif
  return physical_smoke && si ? 0.125 * reference_length_m / light_si : 0.125;
}

double FieldReference() { return physical_smoke && si ? reference_tesla : 1.0; }

double MomentReference() {
  if (!physical_smoke) return 1.0;
  // The individual low magnetic moment makes rho_g << h. Increase the
  // number of physical particles represented by each marker by 2^60, so
  // the magnetization signal is unchanged. In SI, mu[J/T] = 10^-3 mu_G,
  // with mu_G = mu_norm B0[G] L0[cm]^3 and B0=1 G, L0=100 cm.
  return std::ldexp(si ? 1.0e3 : 1.0, -60);
}

void SetUniformSmokeFields(int field_axis, double field_sign) {
  for (unsigned int b = 0; b < PIC::DomainBlockDecomposition::nLocalBlocks; ++b) {
    auto* block = PIC::DomainBlockDecomposition::BlockTable[b]->block;
    if (block == nullptr) continue;
    for (int k = -1; k <= block_side + 1; ++k)
      for (int j = -1; j <= block_side + 1; ++j)
        for (int i = -1; i <= block_side + 1; ++i) {
          auto* corner = block->GetCornerNode(_getCornerNodeLocalNumber(i, j, k));
          if (corner == nullptr) continue;
          char* data = corner->GetAssociatedDataBufferPointer() + PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
          std::fill_n(reinterpret_cast<double*>(data + Solver::CurrentEOffset), 3, 0.0);
          std::fill_n(reinterpret_cast<double*>(data + Solver::OffsetE_HalfTimeStep), 3, 0.0);
        }
    for (int k = -1; k <= block_side; ++k)
      for (int j = -1; j <= block_side; ++j)
        for (int i = -1; i <= block_side; ++i) {
          auto* center = block->GetCenterNode(_getCenterNodeLocalNumber(i, j, k));
          if (center == nullptr) continue;
          char* data = center->GetAssociatedDataBufferPointer() + PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
          for (const auto offset : {Solver::CurrentBOffset, Solver::PrevBOffset}) {
            auto* field = reinterpret_cast<double*>(data + offset);
            std::fill_n(field, 3, 0.0);
            field[field_axis] = field_sign * FieldReference();
          }
        }
  }
  if (periodic) PIC::Parallel::UpdateGhostBlockData();
  else PIC::Mesh::mesh->ParallelBlockDataExchange();
}

void SetSmokeFields() { SetUniformSmokeFields(2, 1.0); }

// Morton ordering splits two ranks at the physical z mid-plane. Case S
// uses the right-handed fixture axes (x,y,z)=(Z,Y,L-X) so that the declared
// fixture x mid-plane is that rank face. B_ref e_z is -B_ref e_X on the
// simulation mesh. The checker maps records back to the fixture axes.
void SetSharedStorageFields() { SetUniformSmokeFields(0, -1.0); }

void SeedProduction(FILE* output, int electron) {
  for (std::size_t id = 0; id < std::size(production_particles); ++id) {
    const auto& p = production_particles[id];
    double x[3]{p.x[0], p.x[1], p.x[2]}, v[3]{};
    Block* node = PIC::Mesh::mesh->findTreeNode(x);
    if (node == nullptr || !Physical(node)) Fail("cannot place production marker on physical mesh");
    if (node->Thread != PIC::ThisThread) continue;
    double correction = p.correction;
    const long ptr = Particle::InitiateParticle(x, v, &correction, &electron, nullptr,
                                               _PIC_INIT_PARTICLE_MODE__ADD2LIST_, node);
    auto* record = Particle::GetParticleDataPointer(ptr);
    const double mass_si = PIC::MolecularData::GetMass(electron);
    const double mass = si ? mass_si : picunits::si2no_m(mass_si, PIC::Units::Factors);
    const double moment = p.mu * MomentReference();
    Particle::SetVParallel(0.0, record);
    Particle::SetVNormal(std::sqrt(2.0 * moment * FieldReference() / mass), record);
    Particle::SetMagneticMoment(moment, record);
    const double weight = node->block->GetLocalParticleWeight(electron) * Particle::GetIndividualStatWeightCorrection(record);
    std::fprintf(output, "P %zu %.17g %.17g %.17g %.17g %.17g\n", id, x[0], x[1], x[2], moment, weight);
  }
}

void DumpProductionFields(FILE* output) {
  VisitWorkingSet([&](const Index& origin, const Index& raw, Center* cell) {
    const auto* moment = Magnetization::MomentSlot(cell);
    std::fprintf(output, "M %d %d %d %d %d %d %.17g %.17g %.17g\n", origin[0], origin[1], origin[2],
                 raw[0], raw[1], raw[2], moment[0], moment[1], moment[2]);
  });

  for (unsigned int b = 0; b < PIC::DomainBlockDecomposition::nLocalBlocks; ++b) {
    auto* node = PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const Index origin = Origin(node);
    const int current = PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset + Solver::JxOffsetIndex * sizeof(double);
    for (int k = 0; k <= block_side; ++k)
      for (int j = 0; j <= block_side; ++j)
        for (int i = 0; i <= block_side; ++i) {
          const auto* data = node->block->GetCornerNode(_getCornerNodeLocalNumber(i, j, k))->GetAssociatedDataBufferPointer();
          const auto* diagnostic = reinterpret_cast<const double*>(data + Magnetization::CornerCurrentOffset);
          const auto* total = reinterpret_cast<const double*>(data + current);
          std::fprintf(output, "J %d %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",
                       origin[0], origin[1], origin[2], origin[0] + i, origin[1] + j, origin[2] + k,
                       diagnostic[0], diagnostic[1], diagnostic[2], total[0], total[1], total[2]);
        }
  }
}

void DumpTrialGather(FILE* output) {
  // The trial magnetic increment is +z on precisely one real centre,
  // (h/2,h/2,h/2). Fill its periodic replicas as well. This checks the
  // folded and periodic gather against the deposit without advancing B.
  VisitWorkingSet([&](const Index&, const Index& raw, Center* cell) {
    const auto inFirstCell = [](int axis) { return periodic ? (axis + side) % side == 0 : axis == 0; };
    char* data = cell->GetAssociatedDataBufferPointer() + PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
    reinterpret_cast<double*>(data + Solver::PrevBOffset)[2] =
        (inFirstCell(raw[0]) && inFirstCell(raw[1]) && inFirstCell(raw[2])) ? FieldReference() : 0.0;
  });
  for (std::size_t id = 0; id < std::size(production_particles); ++id) {
    const auto& p = production_particles[id];
    double x[3]{p.x[0], p.x[1], p.x[2]}, gathered[3]{}, gradient[3][3]{};
    auto* node = PIC::Mesh::mesh->findTreeNode(x);
    if (node->Thread != PIC::ThisThread) continue;
    Solver::GetGCMagneticFieldAndGradient(gathered, gradient, x, node, Solver::PrevBOffset);
    std::fprintf(output, "G %zu %.17g %.17g %.17g %.17g %.17g %.17g\n", id, gathered[0], gathered[1], gathered[2],
                 gradient[0][2], gradient[1][2], gradient[2][2]);
  }
}

void DumpCurrentRhs(FILE* output) {
  Solver::BuildMatrix();
  auto* linear_solver = Solver::Solver;
  linear_solver->UpdateRhs(Solver::UpdateRhs);
  for (int i = 0; i < linear_solver->MatrixRowTableLength; ++i) {
    const auto& row = *linear_solver->MatrixRowTable[i];
    int taps = 0;
    double sampled = 0.0;
    for (const auto& entry : row.support_corner_vector) {
      if (entry.quantity != Solver::RhsEntry::Quantity::J) continue;
      ++taps;
      sampled += Solver::SampleRhsScalar(entry);
    }
    const int x = std::lround(row.node->xmin[0]) + row.i;
    const int y = std::lround(row.node->xmin[1]) + row.j;
    const int z = std::lround(row.node->xmin[2]) + row.k;
    std::fprintf(output, "R %d %d %d %d %d %.17g\n", x, y, z, row.iVar, taps, sampled);
  }
}

#include "production_faraday.h"

void RunWallProbe(FILE* output) {
  auto* mesh=PIC::Mesh::mesh;
  const auto* root=mesh->rootTree;
  for (int d=0;d<3;++d) {
    if (root->xmin[d]!=xmin[d] || root->xmax[d]!=xmax[d]) Fail("wall probe changed a root endpoint");
  }
  const double width=xmax[1]-xmin[1];
  const double field=FieldReference();
  const double slope=field/width;
  const int magnetic=PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+Solver::CurrentBOffset;
  // Prescribe B_z = B_ref (y-y_min)/L on the real centres and their
  // copies. The boundary stencil folds indices, so it never reads the
  // analytic continuation in an exterior centre past a physical wall.
  for (auto* leaf=mesh->BranchBottomNodeList;leaf;leaf=leaf->nextBranchBottomNode) {
    if (!leaf->block) continue;
    const double h=(leaf->xmax[1]-leaf->xmin[1])/block_side;
    for (int k=-1;k<=block_side;++k) for (int j=-1;j<=block_side;++j) for (int i=-1;i<=block_side;++i) {
      auto* center=leaf->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      if (!center) continue;
      auto* B=reinterpret_cast<double*>(center->GetAssociatedDataBufferPointer()+magnetic);
      B[0]=B[1]=0.0;
      B[2]=slope*(leaf->xmin[1]+(j+0.5)*h-xmin[1]);
    }
  }
  double worstValue=0.0,worstDerivative=0.0;
  int wallCount[2]={};
  for (auto* leaf=mesh->ParallelNodesDistributionList[PIC::ThisThread];leaf;leaf=leaf->nextNodeThisThread) {
    const double h=(leaf->xmax[1]-leaf->xmin[1])/block_side;
    if (!leaf->block || std::abs(h/width-1.0/side)>16*std::numeric_limits<double>::epsilon())
      Fail("wall probe needs a uniform eight-cell mesh");
    for (int upper=0;upper<2;++upper) {
      const double edge=upper ? xmax[1] : xmin[1];
      if ((upper ? leaf->xmax[1] : leaf->xmin[1])!=edge) continue;
      ++wallCount[upper];
      // The tangential low/middle/high choices cover boundary interiors,
      // edges, corners and same-resolution MPI seams. Pass the known leaf
      // at an exact upper face, as the gather can have an interior trace
      // there even though the particle tree lookup uses a half-open box.
      for (const double u:{0.0,0.5,1.0}) for (const double v:{0.0,0.5,1.0})
        for (const double s:{0.0,0.25,0.5,0.75,1.0}) {
          double point[3]{u==1.0 ? leaf->xmax[0] : leaf->xmin[0]+u*(leaf->xmax[0]-leaf->xmin[0]),
              edge+(upper ? -s : s)*h,
              v==1.0 ? leaf->xmax[2] : leaf->xmin[2]+v*(leaf->xmax[2]-leaf->xmin[2])};
          double value[3]{},gradient[3][3]{};
          Solver::GetGCMagneticFieldAndGradient(value,gradient,point,leaf,Solver::CurrentBOffset);
          if (!std::isfinite(value[2]) || !std::isfinite(gradient[0][2]) ||
              !std::isfinite(gradient[1][2]) || !std::isfinite(gradient[2][2])) Fail("non-finite affine wall gather");
          // Folding the exterior S2 weight into the inside centre adds
          // +/- g h (1-s)^2/2 to the affine field (s is in cells) and
          // gives dB_z/dy = g s at either wall. Transverse derivatives
          // vanish, including where the tensor stencil folds twice.
          const double expect=slope*(point[1]-xmin[1])+(upper ? -1 : 1)*slope*h*(1-s)*(1-s)/2;
          worstValue=std::max(worstValue,std::abs(value[2]-expect)/field);
          worstDerivative=std::max({worstDerivative,std::abs(gradient[0][2])/slope,
              std::abs(gradient[1][2]/slope-s),std::abs(gradient[2][2])/slope});
          std::fprintf(output,"F %d %a %a %a %a %a %a %a %a %a %a\n",upper,s,
              point[0],point[1],point[2],edge,h,value[2],gradient[0][2],gradient[1][2],gradient[2][2]);
        }
    }
  }
  int globalWallCount[2];
  MPI_Allreduce(wallCount,globalWallCount,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (globalWallCount[0]!=4 || globalWallCount[1]!=4) Fail("missing exact wall leaves after mesh reload");
  std::fprintf(output,"T %d %d %.17g %.17g\n",globalWallCount[0],globalWallCount[1],worstValue,worstDerivative);
  if (worstValue>1e-12 || worstDerivative>1e-12) Fail("folded affine wall probe differed from reference");
}

void RunAmrDirectProbe(FILE* output, int electron) {
  // The marker is on the coarse side of x=4. Its S2 support still contains
  // the virtual coarse centre at (3.5,0.5,0.5). The actual leaf containing
  // that point is fine. No ECSIM matrix is built in this direct-gather test.
  double x[3]{4.25,0.75,0.75}, support[3]{3.5,0.5,0.5};
  auto* mesh=PIC::Mesh::mesh;
  auto* leaf=mesh->findTreeNode(x);
  const auto* fine=mesh->findTreeNode(support);
  if (periodic || !leaf || !fine || fine->RefinmentLevel!=leaf->RefinmentLevel+1)
    Fail("direct AMR probe lacks the intended coarse-to-fine support");
  if (leaf->Thread==PIC::ThisThread) {
    // The probe prescribes the uniform field for the initial record. The
    // Faraday helper gathers at birth and would trigger the guard before
    // the two valid controls and the test metadata could be recorded.
    double velocity[3]{},correction=1.0;
    const double mu=0.125*MomentReference();
    const auto ptr=Particle::InitiateParticle(x,velocity,&correction,&electron,nullptr,
        _PIC_INIT_PARTICLE_MODE__ADD2LIST_,leaf);
    auto* data=Particle::GetParticleDataPointer(ptr);
    Particle::SetVParallel(0.0,data);
    Particle::SetVNormal(std::sqrt(2*mu*FieldReference()/Solver::Units::ParticleChargeMass(electron).mCode),data);
    Particle::SetMagneticMoment(mu,data);
    std::fprintf(output,"P 0 %.17g %.17g %.17g %.17g %.17g\n",x[0],x[1],x[2],mu,
        leaf->block->GetLocalParticleWeight(electron)*correction);
  }

  // First exercise two valid stencils on exactly the same AMR mesh. The
  // first stays inside one coarse block. The second folds on the physical
  // upper wall, removing the would-be exterior centre prior to the check.
  int checks=0;
  for (const double x0 : {6.25,8.0}) {
    double point[3]{x0,6.25,6.25}, B[3]{}, gradient[3][3]{};
    double seed[3]{6.25,6.25,6.25};
    auto* owner=mesh->findTreeNode(seed);
    if (owner->Thread!=PIC::ThisThread) continue;
    Solver::GetGCMagneticFieldAndGradient(B,gradient,point,owner,Solver::CurrentBOffset);
    if (std::abs(B[2]-FieldReference())>16*std::numeric_limits<double>::epsilon()*FieldReference())
      Fail("valid AMR probe control did not gather the initialized field");
    ++checks;
  }
  int totalChecks=0;
  MPI_Allreduce(&checks,&totalChecks,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (totalChecks!=2) Fail("direct AMR probe missed a valid gather control");
  std::fprintf(output,"A %d %d %.17g %.17g %.17g\n",leaf->RefinmentLevel,fine->RefinmentLevel,x[0],x[1],x[2]);
  std::fprintf(output,"C %d\n",totalChecks);
  if (std::fflush(output)!=0) Fail("could not flush direct AMR fixture metadata");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (leaf->Thread==PIC::ThisThread) {
    double B[3]{}, gradient[3][3]{};
    Solver::GetGCMagneticFieldAndGradient(B,gradient,x,leaf,Solver::CurrentBOffset);
    Fail("direct GC gather allowed a stencil across a refinement transition");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
}

void RunAmrProbe(FILE* output, int electron, bool rebuild) {
  int level_min = std::numeric_limits<int>::max(), level_max = -1;
  for (auto* node = PIC::Mesh::mesh->BranchBottomNodeList; node; node = node->nextBranchBottomNode) {
    const int level = node->RefinmentLevel;
    level_min = std::min(level_min, level);
    level_max = std::max(level_max, level);
  }
  if (periodic || level_max != level_min + 1) Fail("AMR negative control needs a bounded mesh with two levels");
  double x[3]{6.25, 6.25, 6.25};
  auto* marker_block = PIC::Mesh::mesh->findTreeNode(x);
  if (marker_block == nullptr || marker_block->RefinmentLevel != level_min) Fail("AMR probe marker must lie in a coarse block");
  for (int d = 0; d < 3; ++d) {
    const double index = (x[d] - marker_block->xmin[d]) * block_side / (marker_block->xmax[d] - marker_block->xmin[d]);
    if (index < 1.0 || index >= block_side - 1) Fail("AMR probe marker's stencil touches a block boundary");
  }
  std::vector<LocalMarker> local;
  AddProductionMarker(output, local, 0, x, electron, 0.125, 1.0);
  std::fprintf(output, "A %d %d %.17g %.17g %.17g\n", level_min, level_max, x[0], x[1], x[2]);
  if (std::fflush(output) != 0) Fail("could not flush AMR probe metadata");
  if (rebuild) {
    // The registered rebuild is skipped until the first assembly saves a
    // stencil. Set that production callback and mark the block table stale
    // to exercise its actual dispatcher on a prescribed 2:1 test mesh.
    Solver::Solver->GetStencil = Solver::GetStencil;
    PIC::DomainBlockDecomposition::LastMeshModificationID = -1;
    PIC::DomainBlockDecomposition::UpdateBlockTable();
  } else {
    Solver::BuildMatrix();
  }
  Fail("AMR matrix guard allowed a non-uniform mesh");
}

#include "field_refresh.h"
#include "case_l.h"
#include "case_s.h"
#include "folded_work.h"

void RunProductionSmoke(std::string_view mode) {
  const bool case_l = mode == "--case-l" || mode == "--case-l-double";
  const bool case_s = mode == "--case-s";
  if (Magnetization::CenterMomentOffset < 0 || Magnetization::CornerCurrentOffset < 0) {
    Fail("production magnetization slots are not allocated");
  }
  int electron = -1;
  for (int spec = 0; spec < PIC::nTotalSpecies; ++spec) {
    if (PIC::MolecularData::GetElectricCharge(spec) < 0.0) electron = spec;
  }
  if (electron < 0) Fail("production witness requires an electron species");
  PIC::GYROKINETIC::SetGuidingCenterSpecies(electron, true);
  PIC::GYROKINETIC::Implicit::PolarizationEnabled = false;
  PIC::ParticleWeightTimeStep::LocalTimeStep = ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  const double base_weight = physical_smoke && !case_l ? std::ldexp(2.0, 60) : 2.0;
  for (int spec = 0; spec < PIC::nTotalSpecies; ++spec) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec, base_weight);
  PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
  PIC::FieldSolver::Electromagnetic::DomainBC.RecomputeBCType();
  Solver::AllowExperimentalGuidingCenterCoupling = true;
  Solver::DoDivECorrection = false;
  Solver::theta = 0.5;
  Solver::SetIC = case_l ? CaseL::Prescribe : case_s ? SetSharedStorageFields : SetSmokeFields;
  Solver::Init_IC();

  char path[64];
  std::snprintf(path, sizeof(path), "center-production-rank-%03d.txt", PIC::ThisThread);
  FILE* output = std::fopen(path, "w");
  if (output == nullptr) Fail("cannot open production witness record");
  const double mu_conversion = Solver::Units::MuToGaussian(Solver::Units::ActiveParticleUnits());
  std::fprintf(output, "I %d %d %d %.17g %.17g %.17g\n", PIC::ThisThread, PIC::nTotalThreads, periodic,
               mu_conversion, Solver::length_conv, Solver::LightSpeed);
  if (physical_smoke) std::fprintf(output, "U %.17g %.17g\n", Solver::dtTotal, FieldReference());
  if (case_l) {
    CaseL::Run(output, electron, mode == "--case-l-double");
  } else if (case_s) {
    RunSharedStorage(output, electron);
  } else if (mode == "--folded-work") {
    RunFoldedWork(output, electron);
  } else if (mode == "--field-refresh") {
    RunRefreshFixture(output);
  } else if (wall_probe) {
    RunWallProbe(output);
  } else if (mode == "--amr-direct-probe") {
    RunAmrDirectProbe(output,electron);
  } else if (amr_probe) {
    RunAmrProbe(output, electron, mode == "--amr-rebuild-probe");
  } else if (mode == "--faraday" || mode == "--faraday-double") {
    RunPeriodicFaraday(output, electron, mode == "--faraday-double");
  } else if (mode == "--quiet") {
    RunQuietBounded(output, electron);
  } else {
    SeedProduction(output, electron);
    Solver::UpdateJMassMatrix();
    DumpProductionFields(output);
    DumpCurrentRhs(output);
    DumpTrialGather(output);
  }
  if (std::fclose(output) != 0) Fail("cannot close production witness record");
}
