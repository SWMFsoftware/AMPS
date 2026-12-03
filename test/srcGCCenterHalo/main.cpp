#include "pic.h"
#include "ecsim/gc_center_halo.h"
#include "ecsim/gc_magnetization.h"
#include "gyro/gc_implicit_response.h"
#ifdef AMPS_GC_PERIODIC_MARKER_WITNESS
#include "ecsim/boundary_diagnostics.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iterator>
#include <string_view>
#include <unordered_map>

namespace {

using PIC::FieldSolver::Electromagnetic::ECSIM::CenterMagnetizationHalo;
using Block = cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Center = PIC::Mesh::cDataCenterNode;
using Index = std::array<int, 3>;

constexpr int side = 8;
constexpr int block_side = 4;
constexpr double sentinel = -1024.0;
constexpr bool periodic = _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_;
double xmin[3]{0.0, 0.0, 0.0}, xmax[3]{side, side, side};
int scratch_offset = -1;
int corner_sentinel_offset=-1;

int AllocateCornerSentinel(int offset) {
  corner_sentinel_offset=offset;
  return sizeof(double);
}

bool amr_probe = false;
bool wall_probe = false;
bool physical_smoke = false;

constexpr bool si = _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_;
constexpr double light_si = 299792458.0;      // exact c in m/s
constexpr double reference_tesla = 1.0e-4;  // 1 G
constexpr double reference_length_m = 1.0;

void SetPhysicalNormalization() {
  // Set only this test's reference units before Init_BeforeParser. This
  // fixture uses U0=c so its normalized Maxwell equations and SI/Gaussian
  // Maxwell equations describe the same problem. For B0=1 G, L0=100 cm,
  // c_G=100 c, M0[g]=B0[G]^2 L0[cm]^3/c_G^2.
  constexpr double normalization_mass_kg = 1.0e3 / ((100 * light_si) * (100 * light_si));
  PIC::Units::Factors = picunits::build({reference_length_m, light_si, normalization_mass_kg});
}

[[noreturn]] void Fail(const char* reason) {
  exit(__LINE__, __FILE__, reason);
  std::abort();
}

double Resolution(double* point) {
  if (wall_probe) return 1.05 * std::sqrt(3.0) * (xmax[1]-xmin[1])/side;
  if (amr_probe && std::max({point[0], point[1], point[2]}) < 2.0) return 0.525 * std::sqrt(3.0);
  return 1.05 * std::sqrt(3.0);
}

int AllocateScratch(int offset) {
  scratch_offset = offset;
  return 6 * sizeof(double);
}

bool Physical(const Block* node) {
  for (int d = 0; d < 3; ++d) {
    if (node->xmin[d] < xmin[d] || node->xmax[d] > xmax[d]) return false;
  }
  return true;
}

Index Origin(const Block* node) {
  Index origin;
  for (int d = 0; d < 3; ++d) {
    origin[d] = std::lround(node->xmin[d]);
    if (node->xmin[d] != origin[d] || node->xmax[d] - node->xmin[d] != block_side) {
      Fail("centre halo witness expected physical blocks of four unit cells");
    }
  }
  return origin;
}

Center* Cell(Block* node, int i, int j, int k) {
  Center* cell = node->block->GetCenterNode(_getCenterNodeLocalNumber(i, j, k));
  if (cell == nullptr) Fail("centre halo witness could not access an expected centre");
  return cell;
}

double* Values(Center* cell) {
  return reinterpret_cast<double*>(cell->GetAssociatedDataBufferPointer() + scratch_offset);
}

template<class F>
void VisitWorkingSet(F visitor) {
  for (unsigned int b = 0; b < PIC::DomainBlockDecomposition::nLocalBlocks; ++b) {
    Block* node = PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const Index origin = Origin(node);
    for (int k = -1; k <= block_side; ++k)
      for (int j = -1; j <= block_side; ++j)
        for (int i = -1; i <= block_side; ++i) {
          const Index raw{origin[0] + i, origin[1] + j, origin[2] + k};
          if (!periodic && (raw[0] < 0 || raw[0] >= side || raw[1] < 0 || raw[1] >= side
                            || raw[2] < 0 || raw[2] >= side)) continue;
          visitor(origin, raw, Cell(node, i, j, k));
        }
  }
}

int Target(int offset, int local, int origin) {
  const int raw = origin + local + offset;
  // D25. This fixture folds the first exterior centre onto the adjacent
  // interior centre. The periodic fixture deposits to the raw ghost slot.
  if (!periodic && (raw == -1 || raw == side)) return local;
  return local + offset;
}

void Deposit(FILE* file, int cycle, int components) {
  // One particle per physical cell, at 0 or +h/4 from the cell centre.
  // The exact 1-D S2 weights in offset order (-1, 0, +1) are
  // (1, 6, 1)/8 and (1, 22, 9)/32. V = 1 and each prescribed vector is
  // the already weighted, volume-normalized input (-mu_G w b)/V.
  constexpr double weights[2][3]{{0.125, 0.75, 0.125}, {0.03125, 0.6875, 0.28125}};
  for (unsigned int b = 0; b < PIC::DomainBlockDecomposition::nLocalBlocks; ++b) {
    Block* node = PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const Index origin = Origin(node);
    for (int k = 0; k < block_side; ++k)
      for (int j = 0; j < block_side; ++j)
        for (int i = 0; i < block_side; ++i) {
          const int x = origin[0] + i, y = origin[1] + j, z = origin[2] + k;
          const double source[6]{32.0 + x + 2 * y + 3 * z, -11.0 + x - y + 2 * z,
                                 -32.0 - 3 * x + y - z, -16.0 + 2 * x + y + z,
                                 8.0 - x + 3 * y - z, -42.0 + 2 * x - y - 3 * z};
          std::fprintf(file, "S %d %d %d %d", cycle, x, y, z);
          for (int d = 0; d < components; ++d) std::fprintf(file, " %.17g", source[d]);
          std::fputc('\n', file);

          for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
              for (int dx = -1; dx <= 1; ++dx) {
                const double weight = weights[cycle][dx + 1] * weights[cycle][dy + 1] * weights[cycle][dz + 1];
                auto* value = Values(Cell(node, Target(dx, i, origin[0]), Target(dy, j, origin[1]),
                                          Target(dz, k, origin[2])));
                for (int d = 0; d < components; ++d) value[d] += weight * source[d];
              }
        }
  }
}

void Dump(FILE* file, int cycle, int components) {
  std::unordered_map<Center*, std::size_t> object_ids;
  VisitWorkingSet([&](const Index& origin, const Index& raw, Center* cell) {
    const auto object = object_ids.emplace(cell, object_ids.size()).first->second;
    const auto* value = Values(cell);
    std::fprintf(file, "H %d %d %d %d %d %d %d %zu", cycle, origin[0], origin[1], origin[2],
                 raw[0], raw[1], raw[2], object);
    for (int d = 0; d < 6; ++d) {
      if (d >= components && value[d] != sentinel) Fail("centre halo changed an adjacent data slot");
      std::fprintf(file, " %.17g", value[d]);
    }
    std::fputc('\n', file);
  });
}

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_

#include "production_smoke.h"

#endif

}  // namespace

int main(int argc, char** argv) {
  PIC::InitMPI();
  const std::string_view mode = argc == 2 ? argv[1] : "";
  amr_probe = mode == "--amr-probe" || mode == "--amr-rebuild-probe" || mode == "--amr-direct-probe";
  wall_probe = mode == "--decimal-wall-probe" || mode == "--translated-wall-probe";
  if (wall_probe) {
    if (periodic) Fail("physical wall probe requires bounded topology");
    const bool translated=mode=="--translated-wall-probe";
    std::fill_n(xmin,3,translated ? 1.13 : -0.1);
    std::fill_n(xmax,3,translated ? 1.43 : 0.2);
  }
  const bool field_fixture = mode == "--faraday" || mode == "--faraday-double" || mode == "--quiet";
  const bool case_l = mode == "--case-l" || mode == "--case-l-double";
  const bool case_s = mode == "--case-s";
  const bool folded_work = mode == "--folded-work";
  physical_smoke = mode == "--physical-production" || case_l || case_s || folded_work
                   || (si && (field_fixture || wall_probe || amr_probe));
  const bool production = mode == "--production" || mode == "--faraday" || mode == "--faraday-double"
                          || mode == "--quiet" || mode == "--field-refresh" || amr_probe || wall_probe || physical_smoke;
  if (argc != 1 && !production) Fail("unknown centre halo witness mode");
  if (si && production && !physical_smoke) Fail("SI build requires a physically scaled field fixture");
  if (physical_smoke) SetPhysicalNormalization();
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization::KeepMagnetizationCurrent = production;
#else
  if (production) Fail("production witness requires the S2_CENTRE compile-time switch");
#endif
  PIC::Init_BeforeParser();
  if (_BLOCK_CELLS_X_ != block_side || _BLOCK_CELLS_Y_ != block_side || _BLOCK_CELLS_Z_ != block_side) {
    Fail("centre halo witness expects four cells per block per axis");
  }
  PIC::IndividualModelSampling::RequestStaticCellData.push_back(AllocateScratch);
  if (mode == "--field-refresh")
    PIC::IndividualModelSampling::RequestStaticCellCornerData->push_back(AllocateCornerSentinel);
  PIC::Mesh::mesh->AllowBlockAllocation = false;
  if (periodic) PIC::BC::ExternalBoundary::Periodic::Init(xmin, xmax, Resolution);
  else PIC::Mesh::mesh->init(xmin, xmax, Resolution);
  if (PIC::ThisThread == 0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("center-halo.msh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread != 0 || wall_probe) PIC::Mesh::mesh->readMeshFile("center-halo.msh");
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation = true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  if (periodic) PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();
  PIC::BC::ExternalBoundary::UpdateData();
  if (scratch_offset < 0) Fail("centre halo witness has no associated data scratch storage");

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  if (production) {
    RunProductionSmoke(mode);
    MPI_Finalize();
    return 0;
  }
#endif

  const CenterMagnetizationHalo halo;
  VisitWorkingSet([](const Index&, const Index&, Center* cell) { std::fill_n(Values(cell), 6, sentinel); });
  char path[64];
  std::snprintf(path, sizeof(path), "center-halo-rank-%03d.txt", PIC::ThisThread);
  FILE* file = std::fopen(path, "w");
  if (file == nullptr) Fail("centre halo witness could not open its rank record");
  std::fprintf(file, "I %d %d %d\n", PIC::ThisThread, PIC::nTotalThreads, periodic);
  for (int cycle = 0; cycle < 2; ++cycle) {
    const int components = 3 * (cycle + 1);
    halo.Clear(scratch_offset, components);
    Deposit(file, cycle, components);
    halo.ReduceAndForward(scratch_offset, components);
    Dump(file, cycle, components);
  }
  if (std::fclose(file) != 0) Fail("centre halo witness could not close its rank record");
  MPI_Finalize();
  return 0;
}
