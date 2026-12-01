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

double ParticleInterval(int, Block*) {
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

void SetSmokeFields() {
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
            field[0] = 0.0;
            field[1] = 0.0;
            field[2] = FieldReference();
          }
        }
  }
  if (periodic) PIC::Parallel::UpdateGhostBlockData();
  else PIC::Mesh::mesh->ParallelBlockDataExchange();
}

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

void RunProductionSmoke(std::string_view mode) {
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
  const double base_weight = physical_smoke ? std::ldexp(2.0, 60) : 2.0;
  for (int spec = 0; spec < PIC::nTotalSpecies; ++spec) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec, base_weight);
  PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
  PIC::FieldSolver::Electromagnetic::DomainBC.RecomputeBCType();
  Solver::AllowExperimentalGuidingCenterCoupling = true;
  Solver::DoDivECorrection = false;
  Solver::theta = 0.5;
  Solver::SetIC = SetSmokeFields;
  Solver::Init_IC();

  char path[64];
  std::snprintf(path, sizeof(path), "center-production-rank-%03d.txt", PIC::ThisThread);
  FILE* output = std::fopen(path, "w");
  if (output == nullptr) Fail("cannot open production witness record");
  const double mu_conversion = Solver::Units::MuToGaussian(Solver::Units::ActiveParticleUnits());
  std::fprintf(output, "I %d %d %d %.17g %.17g %.17g\n", PIC::ThisThread, PIC::nTotalThreads, periodic,
               mu_conversion, Solver::length_conv, Solver::LightSpeed);
  if (physical_smoke) std::fprintf(output, "U %.17g %.17g\n", Solver::dtTotal, FieldReference());
  if (mode == "--field-refresh") {
    RunRefreshFixture(output);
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
