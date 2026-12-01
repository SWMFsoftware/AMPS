// Prescribed-field production witnesses. Included after the common smoke
// definitions. Independent field and work references are in check_faraday.py.

constexpr std::uint64_t faraday_seed = 0x8b972c40d63f2985ULL;
constexpr int marker_count = 4096;
using Vector = std::array<double, 3>;

std::uint64_t RandomBits(std::uint64_t index) {
  // Stateless SplitMix64 so the physical fixture is invariant to rank layout.
  std::uint64_t value = faraday_seed + (1 + index) * 0x9e3779b97f4a7c15ULL;
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

int GridId(const Index& xyz) {
  const auto wrap = [](int i) { return (i + side) % side; };
  return wrap(xyz[0]) + side * (wrap(xyz[1]) + side * wrap(xyz[2]));
}

Vector MagneticField(const Index& centre) {
  // B = z-hat + δB, with every δB component in [-1/8, 1/8].
  // The bounded amplitudes keep B away from zero in every S2 gather.
  Vector value{0.0, 0.0, 1.0};
  for (int d = 0; d < 3; ++d) {
    value[d] += (static_cast<int>(RandomBits(3 * GridId(centre) + d) % 33) - 16) / 128.0;
  }
  return value;
}

Vector HalfElectricField(const Index& corner) {
  Vector value{};
  for (int d = 0; d < 3; ++d) {
    value[d] = (static_cast<int>(RandomBits(2000 + 3 * GridId(corner) + d) % 33) - 16) / 64.0;
  }
  return value;
}

double* Magnetic(Center* cell, int offset) {
  return reinterpret_cast<double*>(cell->GetAssociatedDataBufferPointer()
                                   + PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset + offset);
}

void SetFaradayB() {
  VisitWorkingSet([](const Index&, const Index& raw, Center* cell) {
    Vector field = MagneticField(raw);
    for (auto& component : field) component *= FieldReference();
    std::copy(field.begin(), field.end(), Magnetic(cell, Solver::CurrentBOffset));
    std::copy(field.begin(), field.end(), Magnetic(cell, Solver::PrevBOffset));
  });
}

void SetFaradayE(FILE* output) {
  for (unsigned int n = 0; n < PIC::DomainBlockDecomposition::nLocalBlocks; ++n) {
    Block* node = PIC::DomainBlockDecomposition::BlockTable[n];
    if (!Physical(node)) continue;
    const Index origin = Origin(node);
    for (int k = 0; k <= block_side; ++k)
      for (int j = 0; j <= block_side; ++j)
        for (int i = 0; i <= block_side; ++i) {
          const Index raw{origin[0] + i, origin[1] + j, origin[2] + k};
          Vector field = HalfElectricField(raw);
          // A vacuum-scale electric field in SI is c B0, where the same
          // dimensionless value has Gaussian electric and magnetic scales
          // of one. The raw samples are written for the independent oracle.
          if (si) for (auto& component : field) component *= light_si * FieldReference();
          auto* corner = node->block->GetCornerNode(_getCornerNodeLocalNumber(i, j, k));
          char* base = corner->GetAssociatedDataBufferPointer() + PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
          std::copy(field.begin(), field.end(), reinterpret_cast<double*>(base + Solver::OffsetE_HalfTimeStep));
          std::fprintf(output, "E %d %d %d %.17g %.17g %.17g\n", raw[0], raw[1], raw[2], field[0], field[1], field[2]);
        }
  }
}

struct LocalMarker {
  int id;
  double x[3];
  Block* block;
  double old_magnetic[3];
};

void AddProductionMarker(FILE* output, std::vector<LocalMarker>& local, int id,
                         double* x, int electron, double mu, double correction) {
  Block* node = PIC::Mesh::mesh->findTreeNode(x);
  if (node == nullptr || !Physical(node)) Fail("cannot place Faraday marker on physical mesh");
  if (node->Thread != PIC::ThisThread) return;
  double v[3]{};
  const long ptr = Particle::InitiateParticle(x, v, &correction, &electron, nullptr,
                                             _PIC_INIT_PARTICLE_MODE__ADD2LIST_, node);
  auto* record = Particle::GetParticleDataPointer(ptr);
  LocalMarker marker{id, {x[0], x[1], x[2]}, node, {}};
  double gradient[3][3]{};
  Solver::GetGCMagneticFieldAndGradient(marker.old_magnetic, gradient, x, node, Solver::CurrentBOffset);
  const auto* b = marker.old_magnetic;
  const double abs_b = std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
  const double mass = Solver::Units::ParticleChargeMass(electron).mCode;
  mu *= MomentReference();
  Particle::SetVParallel(0.0, record);
  Particle::SetVNormal(std::sqrt(2.0 * mu * abs_b / mass), record);
  Particle::SetMagneticMoment(mu, record);
  const double weight = node->block->GetLocalParticleWeight(electron) * Particle::GetIndividualStatWeightCorrection(record);
  std::fprintf(output, "P %d %.17g %.17g %.17g %.17g %.17g\n", id, x[0], x[1], x[2], mu, weight);
  local.push_back(marker);
}

void DumpFaradayIncrement(FILE* output) {
  std::unordered_map<Center*, std::array<double, 3>> increments;
  VisitWorkingSet([&](const Index& origin, const Index& raw, Center* cell) {
    const double* before = Magnetic(cell, Solver::PrevBOffset);
    const double* after = Magnetic(cell, Solver::CurrentBOffset);
    increments.try_emplace(cell, Vector{after[0] - before[0], after[1] - before[1], after[2] - before[2]});
    std::fprintf(output, "D %d %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",
                 origin[0], origin[1], origin[2], raw[0], raw[1], raw[2],
                 before[0], before[1], before[2], after[0], after[1], after[2]);
  });
  // UpdateB swapped Current and Prev, and synchronized both B buffers.
  // Reuse the old buffer for ΔB after recording the original levels.
  // Form ΔB once per distinct object so aliases are never subtracted twice.
  for (const auto& [cell, increment] : increments) {
    std::copy(increment.begin(), increment.end(), Magnetic(cell, Solver::PrevBOffset));
  }
}

void RunPeriodicFaraday(FILE* output, int electron, bool double_weights) {
  if (!periodic) Fail("Faraday work fixture requires a periodic build");
  const int weight_scale = double_weights ? 2 : 1;
  std::fprintf(output, "T %.17g %.17g %.17g %d %llu\n", Solver::dtTotal, Solver::E_conv, Solver::B_conv,
               weight_scale, static_cast<unsigned long long>(faraday_seed));
  SetFaradayB();
  std::vector<LocalMarker> local;
  for (int id = 0; id < marker_count; ++id) {
    double x[3];
    for (int d = 0; d < 3; ++d) {
      x[d] = (1 + RandomBits(4000 + 5 * id + d) % (1024 * side - 1)) / 1024.0;
    }
    const double mu = (32 + RandomBits(4000 + 5 * id + 3) % 65) / 512.0;
    const double correction = weight_scale * (32 + RandomBits(4000 + 5 * id + 4) % 65) / 64.0;
    AddProductionMarker(output, local, id, x, electron, mu, correction);
  }
  Solver::UpdateJMassMatrix();
  // This is the regular step-13 halo call. The current flags have already
  // been cleared by UpdateJMassMatrix, so there is no second current sum.
  PIC::Parallel::ProcessBlockBoundaryNodes();
  DumpProductionFields(output);
  SetFaradayE(output);
  Solver::UpdateB();
  DumpFaradayIncrement(output);
  for (auto& marker : local) {
    double delta[3]{}, gradient[3][3]{};
    Solver::GetGCMagneticFieldAndGradient(delta, gradient, marker.x, marker.block, Solver::PrevBOffset);
    const auto* before = marker.old_magnetic;
    std::fprintf(output, "W %d %.17g %.17g %.17g %.17g %.17g %.17g\n", marker.id,
                 before[0], before[1], before[2], delta[0], delta[1], delta[2]);
  }
}

void RunQuietBounded(FILE* output, int electron) {
  if (periodic) Fail("quiet folded fixture requires the bounded build");
  std::vector<LocalMarker> local;
  for (int k = 0; k < 2 * side; ++k)
    for (int j = 0; j < 2 * side; ++j)
      for (int i = 0; i < 2 * side; ++i) {
        double x[3]{0.25 + 0.5 * i, 0.25 + 0.5 * j, 0.25 + 0.5 * k};
        const int id = i + 2 * side * (j + 2 * side * k);
        AddProductionMarker(output, local, id, x, electron, 0.125, 0.5);
      }
  Solver::UpdateJMassMatrix();
  PIC::Parallel::ProcessBlockBoundaryNodes();
  DumpProductionFields(output);
}
