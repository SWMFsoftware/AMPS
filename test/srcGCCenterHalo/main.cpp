#include "pic.h"
#include "ecsim/gc_center_halo.h"
#include "ecsim/particle_weight_transport.h"
#include "ecsim/amr_policies.h"
#ifdef AMPS_LINKED_COCHAIN_PUSH
#include "ecsim/linked_particle_fields.h"
#include "ecsim/periodic_field_keys.h"
#include "ecsim/field_method_input.h"
#include "ecsim/composite_nodal.h"
#include "ecsim/sphere_particle_boundary.h"
#include "ecsim/compatible_field_gather.h"
#include "ecsim/compatible_field_krylov.h"
#endif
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
#include <cstring>
#include <iterator>
#include <map>
#include <string>
#include <set>
#include <string_view>
#include <tuple>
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
bool periodicCrossing = false;
int scratch_offset = -1;
int corner_sentinel_offset=-1;

int AllocateCornerSentinel(int offset) {
  corner_sentinel_offset=offset;
  return sizeof(double);
}

bool amr_probe = false;
bool uniform_fine = false;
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
  if (uniform_fine) return 0.525 * std::sqrt(3.0);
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

// Regression for the packing workspace of the full-orbit current preparer.
// The production halo maps aliases by pointer, so a centre seen from several
// block views is counted only once. A collective on the independent integer
// coordinates gives m_g, the number of distinct contributors to each site.
// Giving each object a component value a_g therefore predicts m_g*a_g after
// reverse/add and forward/copy. For copy-only, seed replicas with a wrong
// value: only the physical owner's a_g may survive. All values are small
// integers exactly representable in binary64, including the global sums.
void CheckWorkspace() {
  struct Record {
    int key = -1;
    bool owner = false;
    std::array<double,10> retained, fresh;
  };
  std::unordered_map<Center*,Record> records;
  VisitWorkingSet([&](const Index& origin,const Index& raw,Center* cell) {
    Index wrapped;
    bool interior = true;
    for (int d=0;d<3;++d) {
      wrapped[d] = (raw[d]+side)%side;
      interior = interior && raw[d]>=origin[d] && raw[d]<origin[d]+block_side;
    }
    const int key = wrapped[0]+side*(wrapped[1]+side*wrapped[2]);
    Record& rec = records[cell];
    if (rec.key!=-1 && rec.key!=key) Fail("workspace witness: alias maps to different physical indices");
    rec.key = key;
    rec.owner |= interior;
  });
  std::array<int,side*side*side> multiplicity{};
  for (const auto& item:records) ++multiplicity[item.second.key];
  MPI_Allreduce(MPI_IN_PLACE,multiplicity.data(),multiplicity.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  const CenterMagnetizationHalo halo(MPI_GLOBAL_COMMUNICATOR,true);
  auto workspace = halo.MakeWorkspace();
  const auto initial_capacity = workspace.CapacityBytes();
  int exchanges = 0;
  for (int sweep=0;sweep<2;++sweep) for (int width:{8,3,6,4}) for (bool sum:{false,true}) {
    ++exchanges;
    // Deliberately change the active values across calls. Include exterior
    // canaries and every unused component of a narrow message in the check.
    for (auto& item:records) {
      auto& rec = item.second;
      rec.retained.fill(sentinel);
      for (int d=0;d<width;++d)
        rec.retained[d+1] = (rec.owner || sum) ? 65536*exchanges+16*rec.key+d : sentinel;
      rec.fresh = rec.retained;
    }
    halo.ExchangeValues(width,sum,workspace,[&](Center* c){return records.at(c).retained.data()+1;});
    halo.ExchangeValues(width,sum,[&](Center* c){return records.at(c).fresh.data()+1;});
    for (const auto& item:records) {
      const auto& rec = item.second;
      if (std::memcmp(rec.retained.data(),rec.fresh.data(),rec.fresh.size()*sizeof(double)))
        Fail("workspace witness: retained and fresh halo values differ");
      for (int d=-1;d<9;++d) {
        const double expected = d>=0 && d<width
          ? (65536*exchanges+16*rec.key+d)*(sum ? multiplicity[rec.key] : 1) : sentinel;
        if (rec.retained[d+1]!=expected) Fail("workspace witness: component sum, copy or canary failed");
      }
    }
  }
  if (workspace.CapacityBytes()!=initial_capacity) Fail("workspace witness: packing capacity changed");
  std::printf("HALO_WORKSPACE_V1 rank=%d objects=%zu exchanges=%d retained_bytes=%zu\n",
              PIC::ThisThread,records.size(),exchanges,initial_capacity);
}

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_

#include "production_smoke.h"

#endif

// Topology-only witness. Cover this [0,8]^3 box with half-unit tiles. A
// coarse h=1 cell covers eight tiles and an h=1/2 cell covers one. Exactly
// one owner per tile proves that the physical leaves cover the requested
// volume without overlap, even for blocks owned on different processes.
// The level recorded for each tile also lets the scorer compare the entire
// hierarchy across MPI layouts; equal block counts alone cannot do that.
void CheckMeshOnly(bool refined) {
  constexpr int tiles=2*side, size=tiles*tiles*tiles;
  std::vector<int> occupancy(size),levelAt(size);
  long cells[2]{};
  double volume=0.;
  for (unsigned n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    Block* block=PIC::DomainBlockDecomposition::BlockTable[n];
    if (block->Thread!=PIC::ThisThread || !block->block || block->IsGhostNodeFlag) continue;
    if (!Physical(block) || block->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) Fail("mesh-only: nonphysical or nonleaf block");
    const double width=(block->xmax[0]-block->xmin[0])/block_side;
    if (width!=0.5 && width!=1.) Fail("mesh-only: unexpected cell width");
    Index lo;
    for (int d=0;d<3;++d) {
      lo[d]=int(2*block->xmin[d]);
      if (lo[d]!=2*block->xmin[d] || block->xmax[d]-block->xmin[d]!=block_side*width)
        Fail("mesh-only: cell bounds do not fit declared Cartesian lattice");
    }
    const int scale=int(2*width);
    for (int k=0;k<block_side;++k) for (int j=0;j<block_side;++j) for (int i=0;i<block_side;++i) {
      ++cells[scale-1];
      const double measure=Cell(block,i,j,k)->Measure;
      if (measure!=width*width*width) Fail("mesh-only: initialized cell volume differs from its bounds");
      volume+=measure;
    }
    const int span=block_side*scale;
    for (int k=lo[2];k<lo[2]+span;++k) for (int j=lo[1];j<lo[1]+span;++j) for (int i=lo[0];i<lo[0]+span;++i) {
      const int key=i+tiles*(j+tiles*k);
      ++occupancy[key];
      levelAt[key]=block->RefinmentLevel+1;
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,occupancy.data(),size,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // For a finest tile t, sum_r coverage_r(t)=1. With unique coverage,
  // summing level+1 retrieves its owner's level (zero denotes no entry).
  // Independently compare sum_c V_c to (8 fixture length units)^3. The
  // dyadic widths make these cubic volumes and this small sum exact in
  // binary64. Equal total volume by itself can hide overlaps and holes.
  MPI_Allreduce(MPI_IN_PLACE,levelAt.data(),size,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,cells,2,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&volume,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (std::any_of(occupancy.begin(),occupancy.end(),[](int n){return n!=1;}) || volume!=512)
    Fail("mesh-only: ownership or volume mismatch");
  const auto levels=std::minmax_element(levelAt.begin(),levelAt.end());
  if (!cells[1] || (refined ? (!cells[0] || *levels.second-*levels.first!=1) : (cells[0] || *levels.second!=*levels.first)))
    Fail("mesh-only: declared refinement levels absent");
  if (!PIC::ThisThread) {
    FILE* out=std::fopen("mesh-levels.txt","wx");
    if (!out) Fail("mesh-only: cannot create geometry record");
    for (int level:levelAt) std::fprintf(out,"%d\n",level-1);
    if (std::fclose(out)) Fail("mesh-only: cannot close geometry record");
    std::printf("FO_MESH_V1 ranks=%d coarse_cells=%ld fine_cells=%ld coarse_h=1 fine_h=%g volume=%.17g unique_tiles=%d\n",
                PIC::nTotalThreads,cells[1],cells[0],cells[0] ? 0.5 : 0.,volume,size);
  }
}

}  // namespace

#include "linked_cochain_amr.h"
#include "linked_cochain_particle_work.h"
#include "linked_charge_cavity.h"
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
#include "linked_amr_particle_crossing.h"
#include "linked_amr_population.h"
#include "linked_population_owner.h"
#include "linked_population_policy.h"
#ifdef AMPS_LINKED_COCHAIN_PUSH
#include "linked_cochain_crossing.h"
#include "linked_nodal_crossing.h"
#include "nodal_cavity_cycle.h"
#include "nodal_pc_cavity.h"
#include "linked_field_method.h"
#endif
#endif

int main(int argc, char** argv) {
  PIC::InitMPI();
  const std::string_view mode = argc>=2 ? argv[1] : "";
  const bool owner=argc==2 && mode=="--population-owner";
  const bool policyFixture=argc==3 && mode=="--population-policy";
  const bool population=owner || policyFixture || (argc==3 && (mode=="--amr-population" || mode=="--amr-population-uniform"));
  const bool weightInput=argc==3 && mode=="--amr-weight-input";
  if (argc>2 && !population && !weightInput && !(argc==3 && mode=="-i"))
    Fail("unexpected centre halo arguments");
  const bool vacuum = mode=="--linked-vacuum-amr" || mode=="--linked-vacuum-uniform";
  const bool particleWork = mode=="--linked-particle-work-amr" || mode=="--linked-particle-work-uniform";
  const bool chargeShell = mode=="--linked-charge-shell-amr" || mode=="--linked-charge-shell-uniform";
  const bool chargeCavity = chargeShell || mode=="--linked-charge-cavity-amr" || mode=="--linked-charge-cavity-uniform";
  const bool cochain = chargeCavity || particleWork || vacuum || mode=="--linked-cochain-amr" || mode=="--linked-cochain-uniform";
  const bool weightPeriodic = mode=="--periodic-weight-crossing";
  const bool crossing = weightPeriodic || weightInput || mode=="--amr-crossing-mixed" || mode=="--amr-crossing-uniform";
  const bool cavity=mode=="--nodal-cavity-uniform" || mode=="--nodal-cavity-central" ||
                    mode=="--nodal-cavity-wall" || mode=="--nodal-cavity-fine";
  // Both hierarchy modes build the same valid AMPS octree. The invalid
  // mode changes the declared width passed to the nodal constructor.
  // The compile-time boundary setting determines the fixture topology.
  const bool hierarchy=mode=="--nodal-hierarchy" || mode=="--nodal-hierarchy-invalid";
  const bool runtimeMethod = argc==3 && std::string_view(argv[1])=="-i";
#if defined(AMPS_LINKED_COCHAIN_PUSH) && _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  const auto configuration = runtimeMethod ? LinkedFieldMethod::Read(argv[2]) : LinkedFieldMethod::Options{};
  periodicCrossing = (runtimeMethod && configuration.periodic) || (hierarchy && periodic);
  // A hierarchy check calls the nodal geometry routine directly. The
  // native-method prohibition applies to explicit runtime solver inputs.
  if (runtimeMethod && periodicCrossing &&
      configuration.method==PIC::FieldSolver::Electromagnetic::ECSIM::FieldMethod::Native)
    Fail("coupled AMR: use the production wave application for periodic native ECSIM");
#else
  if(runtimeMethod || cavity || hierarchy) Fail("AMR ECSIM runtime methods require the dedicated coupled crossing build");
#endif
  const bool coupled = mode=="--linked-coupled-coarse" || mode=="--linked-coupled-mixed" ||
                       mode=="--linked-coupled-fine" || runtimeMethod || cavity || hierarchy;
  if (coupled && (periodic!=periodicCrossing || si || _AMR_MESH_TYPE_!=_AMR_MESH_TYPE__NON_UNIFORM_))
    Fail("coupled AMR: topology must match the NORM non-uniform mesh build");
  if(cochain && (periodic || _AMR_MESH_TYPE_!=_AMR_MESH_TYPE__NON_UNIFORM_))
    Fail("cochain AMR: expected bounded non-uniform mesh build");
  if(particleWork && si) Fail("cochain particle work: expected NORM build");
  if(chargeCavity && si) Fail("compatible charge cavity: expected NORM build");
  if(crossing && (periodic!=weightPeriodic || si || (!weightPeriodic && _AMR_MESH_TYPE_!=_AMR_MESH_TYPE__NON_UNIFORM_)))
    Fail("AMR particle crossing: expected bounded NORM non-uniform mesh build");
  if(population && (periodic || si || _AMR_MESH_TYPE_!=_AMR_MESH_TYPE__NON_UNIFORM_))
    Fail("AMR population: expected bounded NORM non-uniform mesh build");
  const bool meshOnly = mode=="--amr-mesh-only" || mode=="--uniform-mesh-only" || mode=="--amr-mesh-only-flat-control";
  const bool refined = meshOnly && mode!="--uniform-mesh-only";
  if (meshOnly && (periodic || (_AMR_MESH_TYPE_==_AMR_MESH_TYPE__NON_UNIFORM_)!=refined))
    Fail("mesh-only: incompatible compiled mesh type or boundary");
  amr_probe = mode == "--amr-probe" || mode == "--amr-rebuild-probe" || mode == "--amr-direct-probe" || mode=="--amr-mesh-only";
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
  if (argc != 1 && !production && !meshOnly && !cochain && !crossing && !coupled && !population && mode!="--workspace")
    Fail("unknown centre halo witness mode");
  if (si && production && !physical_smoke) Fail("SI build requires a physically scaled field fixture");
  if (physical_smoke) SetPhysicalNormalization();
#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization::KeepMagnetizationCurrent = production;
  if (crossing || coupled)
    PIC::ParticleBuffer::RequestDataStorage(LinkedAMRParticleCrossing::marker_id_offset,sizeof(unsigned),alignof(unsigned));
#else
  if (production) Fail("production witness requires the S2_CENTRE compile-time switch");
  if (crossing || coupled || population) Fail("AMR particle policies require the S2_CENTRE fixture build");
#endif
  PIC::Init_BeforeParser();
  if (_BLOCK_CELLS_X_ != block_side || _BLOCK_CELLS_Y_ != block_side || _BLOCK_CELLS_Z_ != block_side) {
    Fail("centre halo witness expects four cells per block per axis");
  }
  PIC::IndividualModelSampling::RequestStaticCellData.push_back(AllocateScratch);
  if (mode == "--field-refresh")
    PIC::IndividualModelSampling::RequestStaticCellCornerData->push_back(AllocateCornerSentinel);
  PIC::Mesh::mesh->AllowBlockAllocation = false;
  // The cochain modes deliberately stop before initializing ECSIM. Set
  // the refinement selector only for construction of their live mesh.
  if(cochain) amr_probe=mode=="--linked-cochain-amr" || mode=="--linked-vacuum-amr" ||
                       mode=="--linked-particle-work-amr" || mode=="--linked-charge-cavity-amr" ||
                       mode=="--linked-charge-shell-amr";
  if(crossing || population) amr_probe=owner || policyFixture || weightInput || mode=="--amr-crossing-mixed" || mode=="--amr-population";
  if(coupled) {
    amr_probe=mode=="--linked-coupled-mixed";
    uniform_fine=mode=="--linked-coupled-fine";
#if defined(AMPS_LINKED_COCHAIN_PUSH) && _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
    if (runtimeMethod) {
      amr_probe=configuration.mesh==LinkedFieldMethod::Mesh::Mixed;
      uniform_fine=configuration.mesh==LinkedFieldMethod::Mesh::Fine;
    }
#endif
  }
  if(cavity || hierarchy) {
    // Four base cells per side of each block give four base blocks
    // per axis in the 16-unit hierarchy cube when the initial h is 1.
    // Body registration belongs to the loaded-cavity fixture.
    std::fill_n(xmax,3,16.);
#if defined(AMPS_LINKED_COCHAIN_PUSH) && _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
    if (cavity) NodalCavity::ConfigureBody();
#endif
  }
  if(weightPeriodic) PIC::BC::ExternalBoundary::Periodic::InitUniformBox(xmin,xmax,2);
  else if (periodicCrossing) {
    std::fill_n(xmax,3,16.);
    PIC::BC::ExternalBoundary::Periodic::InitUniformBox(xmin,xmax,uniform_fine ? 8 : 4);
  }
  else if (periodic) PIC::BC::ExternalBoundary::Periodic::Init(xmin, xmax, Resolution);
  else PIC::Mesh::mesh->init(xmin, xmax, Resolution);
  if (PIC::ThisThread == 0) {
    PIC::Mesh::mesh->buildMesh();
    if (hierarchy) {
      // Two nested block-aligned cubes [4,12)^3 and [6,10)^3. With a
      // block length of 4 and then 2, the selected block centres are
      // 8 + (i - 1/2) width for i = 0,1 along each axis. Each split
      // halves the cell width and creates eight children. The nested
      // cubes leave a half-resolution buffer around the finest region.
      //
      // The periodic tree extends half a box past both physical faces.
      // A block below the midpoint has its image at x + 16 and a block
      // above has its image at x - 16. Combining the translated axes
      // gives seven images. Finish one whole refinement level, including
      // its images, before splitting the next. The fault leaves one
      // image coarser so the block-pair check rejects its indexing before
      // any field exchange.
      const bool dropImage=std::getenv("AMPS_PERIODIC_COARSE_IMAGE")!=nullptr;
      for (int width:{4,2}) {
        const int images=periodicCrossing ? 8 : 1;
        for (int a=0;a<2;++a) for (int b=0;b<2;++b) for (int c=0;c<2;++c)
          for (int image=0;image<images;++image) {
            if (width==2 && dropImage && image==7 && a==0 && b==0 && c==0) continue;
            double x[3]={8.+(a-.5)*width,8.+(b-.5)*width,8.+(c-.5)*width};
            for (int d=0;d<3;++d) if (image&(1u<<d)) x[d]+=x[d]<8. ? 16. : -16.;
            auto* node=PIC::Mesh::mesh->findTreeNode(x);
            if (!node || node->xmax[0]-node->xmin[0]!=width || !PIC::Mesh::mesh->splitTreeNode(node))
              Fail("nodal hierarchy: cannot refine the selected block or its image");
          }
      }
      // The root rank changed the tree after buildMesh made its leaf
      // list. Refresh the list before saving the mesh and distributing
      // its blocks so every rank enumerates the same hierarchy.
      PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
    }
    if(cavity && mode!="--nodal-cavity-uniform") {
      // Split exactly the eight 4-cell blocks in the declared patch,
      // or all 64 for the uniform-fine contact companion. The point
      // resolution callback can select adjacent blocks at an interface.
      const bool fine=mode=="--nodal-cavity-fine";
      const int count=fine ? 4 : 2;
      const double left=mode=="--nodal-cavity-wall" ? 0. : 4.;
      for(int i=0;i<count;++i) for(int j=0;j<count;++j) for(int k=0;k<count;++k) {
        double x[3]={2+4*i+(fine ? 0. : left),2.+4*j+(fine ? 0. : 4.),2.+4*k+(fine ? 0. : 4.)};
        auto* node=PIC::Mesh::mesh->findTreeNode(x);
        if(!node || node->xmax[0]-node->xmin[0]!=4. || !PIC::Mesh::mesh->splitTreeNode(node))
          Fail("bounded nodal cavity: cannot refine requested block");
      }
      PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
    }
    if (periodicCrossing && amr_probe) {
      // Refine one physical block and its seven images before allocating
      // node buffers. The generic resolution callback samples outside a
      // block as well and could tag adjacent blocks. Explicit cell-aligned
      // splits give the same physical patch in each translated octant.
      const bool dropImage=std::getenv("AMPS_PERIODIC_COARSE_IMAGE")!=nullptr;
      for (unsigned image=0;image<8;++image) {
        if (dropImage && image==7) continue;
        double x[3];
        for (int d=0;d<3;++d) x[d]=(image&(1u<<d)) ? 22. : 6.;
        auto* patch=PIC::Mesh::mesh->findTreeNode(x);
        if (!patch || patch->xmax[0]-patch->xmin[0]!=4. || !PIC::Mesh::mesh->splitTreeNode(patch))
          Fail("coupled AMR: cannot refine the periodic patch and its images");
      }
      // buildMesh populated this list before the explicit splits. Refresh
      // it on rank zero too. In particular, the initial block-local weight
      // publication walks this list and must see every fine child.
      PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
    }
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
  if (meshOnly || cochain || hierarchy) {
    PIC::DomainBlockDecomposition::UpdateBlockTable();
#if defined(AMPS_LINKED_COCHAIN_PUSH) && _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
    if (hierarchy) {
      // Validate physical/image block congruence before using the
      // catalogue. This path ends after assembly and geometry checks.
      // The particle mover and Maxwell time advance run in other modes.
      if (periodicCrossing) PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();
      LinkedNodalCrossing::CheckThreeLevelHierarchy(mode=="--nodal-hierarchy-invalid");
      MPI_Finalize();
      return 0;
    }
#endif
    if(chargeCavity) LinkedChargeCavity::Run(amr_probe,chargeShell);
    else if(particleWork) LinkedCochainParticleWork::Run(amr_probe);
    else if(cochain) LinkedCochainAMR::Run(amr_probe,vacuum);
    else CheckMeshOnly(refined);
    MPI_Finalize();
    return 0;
  }
  PIC::Init_AfterParser();
  PIC::Mover::Init();
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  if (periodic) PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();
  PIC::BC::ExternalBoundary::UpdateData();
  if (scratch_offset < 0) Fail("centre halo witness has no associated data scratch storage");

#if _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
#ifdef AMPS_LINKED_COCHAIN_PUSH
  if(cavity) {
    NodalCavity::Run(mode.substr(std::string_view("--nodal-cavity-").size()));
    MPI_Finalize();
    return 0;
  }
  if (coupled) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    const auto method=runtimeMethod ? configuration.method : FieldMethod::EdgeFace;
    if(!PIC::ThisThread) std::printf("FO_AMR_ECSIM_METHOD method=%s mesh=%s\n",
          FieldMethodName(method),amr_probe ? "mixed" : uniform_fine ? "fine" : "coarse");
    switch(method) {
      case FieldMethod::Native: LinkedFieldMethod::RunNative(uniform_fine); break;
      case FieldMethod::EdgeFace: LinkedCochainCrossing::Run(amr_probe,uniform_fine); break;
      case FieldMethod::CompositeNodal: LinkedNodalCrossing::Run(amr_probe,uniform_fine); break;
      case FieldMethod::ReconstructedSlab:
      case FieldMethod::Reconstructed3D: Fail("whole-edge reconstruction requires the periodic fast-wave packet fixture"); break;
    }
    MPI_Finalize();
    return 0;
  }
#else
  if (coupled) Fail("coupled AMR: requires the dedicated coupled build");
#endif
  if (crossing) {
    if(weightPeriodic) LinkedAMRParticleCrossing::PeriodicRun();
    else LinkedAMRParticleCrossing::Run(amr_probe,weightInput ? argv[2] : nullptr);
    MPI_Finalize();
    return 0;
  }
  if (population) {
    if (policyFixture) LinkedPopulationPolicy::Run(argv[2]);
    else if (owner) LinkedPopulationOwner::Run();
    else LinkedAMRPopulation::Run(argv[2],amr_probe);
    MPI_Finalize();
    return 0;
  }

  if (production) {
    RunProductionSmoke(mode);
    MPI_Finalize();
    return 0;
  }
#endif

  if (mode=="--workspace") {
    CheckWorkspace();
    MPI_Finalize();
    return 0;
  }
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
