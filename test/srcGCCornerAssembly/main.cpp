// GCV-24 step-0 witness for D28. Deposit a fixed population using the normal
// full-orbit ProcessCell path, then inspect the production RHS and matrix
// assembly. The physics and tolerance used to score this output live in the
// independent Python oracle. No time advance or field solve is required.

#include "pic.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

double xmin[3] = {0., 0., 0.};
double xmax[3] = {8., 8., 8.};

namespace {
namespace Solver = PIC::FieldSolver::Electromagnetic::ECSIM;
using Block = cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Corner = PIC::Mesh::cDataCornerNode;
using RhsEntry = Solver::RhsEntry;

constexpr int nCells = 8;
constexpr int cellsPerBlock = 4;
constexpr double dt = 0.125;
constexpr double backgroundB[3] = {0.25, -0.125, 0.5};
constexpr double backgroundE[3] = {0.0625, -0.03125, 0.125};
constexpr bool periodic = _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_;

[[noreturn]] void Fail(const char* msg) {
  exit(__LINE__, __FILE__, msg);
  std::abort();
}

bool RealBlock(Block* block) {
  for (int d = 0; d < 3; ++d) {
    if (block->xmin[d] < xmin[d] || block->xmax[d] > xmax[d]) return false;
  }
  return true;
}

double Resolution(double*) { return 1.05 * std::sqrt(3.0); }
double ParticleInterval(int, Block*) { return dt; }

void SetFields() {
  for (int n = 0; n < PIC::DomainBlockDecomposition::nLocalBlocks; ++n) {
    auto* block = PIC::DomainBlockDecomposition::BlockTable[n]->block;
    if (!block) continue;

    for (int k = -1; k <= cellsPerBlock + 1; ++k)
      for (int j = -1; j <= cellsPerBlock + 1; ++j)
        for (int i = -1; i <= cellsPerBlock + 1; ++i) {
          auto* corner = block->GetCornerNode(_getCornerNodeLocalNumber(i, j, k));
          if (!corner) continue;
          char* data = corner->GetAssociatedDataBufferPointer()
                     + PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
          for (int d = 0; d < 3; ++d) {
            reinterpret_cast<double*>(data + Solver::CurrentEOffset)[d] = backgroundE[d];
            reinterpret_cast<double*>(data + Solver::OffsetE_HalfTimeStep)[d] = backgroundE[d];
          }
        }

    for (int k = -1; k <= cellsPerBlock; ++k)
      for (int j = -1; j <= cellsPerBlock; ++j)
        for (int i = -1; i <= cellsPerBlock; ++i) {
          auto* center = block->GetCenterNode(_getCenterNodeLocalNumber(i, j, k));
          if (!center) continue;
          char* data = center->GetAssociatedDataBufferPointer()
                     + PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
          for (int d = 0; d < 3; ++d) {
            reinterpret_cast<double*>(data + Solver::CurrentBOffset)[d] = backgroundB[d];
            reinterpret_cast<double*>(data + Solver::PrevBOffset)[d] = backgroundB[d];
          }
        }
  }

  if (periodic) PIC::Parallel::UpdateGhostBlockData();
  else PIC::Mesh::mesh->ParallelBlockDataExchange();
}

using Index = std::array<int, 3>;

Index Coordinates(Block* block, Index local) {
  for (int d = 0; d < 3; ++d) {
    // h = 1 is checked on every block. Coordinate wrapping maps the
    // extended periodic mesh to its 8^3 independent physical corner rows.
    local[d] += static_cast<int>(std::lround(block->xmin[d]));
    if (periodic) local[d] = (local[d] + nCells) % nCells;
  }
  return local;
}

std::array<double,3> AdvanceProbeField(const Index& x,bool half) {
  // Dyadic values keep the arithmetic exact. The old field and half-step
  // field vary across the mesh, so a stale copy leaves a known signal.
  return half ? std::array<double,3>{(3+x[0]+2*x[1]+4*x[2])/128.0,2.0/128,7.0/128}
              : std::array<double,3>{(1+x[0]+2*x[1]+4*x[2])/64.0,2.0/64,3.0/64};
}

void ProbeBoundedEAdvance(FILE* output) {
  if (periodic) Fail("bounded E advance witness requires physical walls");
  const int base=PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  const auto visit=[&](auto record) {
    for (auto* leaf=PIC::Mesh::mesh->BranchBottomNodeList;leaf;leaf=leaf->nextBranchBottomNode) {
      if (!leaf->block || !leaf->IsUsedInCalculationFlag) continue;
      for (int k=0;k<=cellsPerBlock;++k) for (int j=0;j<=cellsPerBlock;++j) for (int i=0;i<=cellsPerBlock;++i) {
        auto* corner=leaf->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (!corner) Fail("bounded E advance witness could not locate a real corner");
        char* data=corner->GetAssociatedDataBufferPointer()+base;
        const auto x=Coordinates(leaf,{i,j,k});
        record(leaf,x,i<cellsPerBlock && j<cellsPerBlock && k<cellsPerBlock,
               reinterpret_cast<double*>(data+Solver::CurrentEOffset),
               reinterpret_cast<double*>(data+Solver::OffsetE_HalfTimeStep));
      }
    }
  };
  visit([](Block*,const Index& x,bool,double* E,double* H) {
    const auto current=AdvanceProbeField(x,false), half=AdvanceProbeField(x,true);
    std::copy_n(current.begin(),3,E);
    std::copy_n(half.begin(),3,H);
  });
  // This is the production E advance and the production bounded exchange.
  // The declared theta is 1/2, so E^{n+1}=2 E^{n+theta}-E^n at a cell's
  // lower corner. Upper-domain corners have no cell update in this routine.
  Solver::UpdateE();
  visit([output](Block* leaf,const Index& x,bool active,const double* E,const double* H) {
    const auto owner=Coordinates(leaf,{0,0,0});
    std::fprintf(output,"E %d %d %d %d %d %d %d %d %a %a %a %a %a %a\n",
        x[0],x[1],x[2],owner[0],owner[1],owner[2],leaf->Thread,active,
        E[0],E[1],E[2],H[0],H[1],H[2]);
  });
}

Index ColumnCoordinates(Block* block, int localNumber) {
  constexpr int strideX = 1 + _TOTAL_BLOCK_CELLS_X_;
  constexpr int strideY = 1 + _TOTAL_BLOCK_CELLS_Y_;
  return Coordinates(block, {
      localNumber % strideX - _GHOST_CELLS_X_,
      (localNumber / strideX) % strideY - _GHOST_CELLS_Y_,
      localNumber / (strideX * strideY) - _GHOST_CELLS_Z_});
}

void Seed(FILE* particles, int spec) {
  int localBlocks = 0;
  for (int n = 0; n < PIC::DomainBlockDecomposition::nLocalBlocks; ++n) {
    auto* block = PIC::DomainBlockDecomposition::BlockTable[n];
    if (!block->block || !RealBlock(block)) continue;
    for (int d = 0; d < 3; ++d) {
      if (block->xmax[d] - block->xmin[d] != cellsPerBlock) {
        Fail("GCV-24 expected block side 4 and cell size 1");
      }
    }
    ++localBlocks;
    const Index origin = Coordinates(block, {0, 0, 0});
    std::fprintf(particles, "B %d %d %d\n", origin[0], origin[1], origin[2]);

    // One ion per cell gives each physical corner support in every adjacent
    // cell. Unequal velocities and weights prevent decomposition mistakes from
    // cancelling, and dyadic offsets exercise all 8 CIC weights exactly.
    for (int k = 0; k < cellsPerBlock; ++k)
      for (int j = 0; j < cellsPerBlock; ++j)
        for (int i = 0; i < cellsPerBlock; ++i) {
          const Index cell = Coordinates(block, {i, j, k});
          double position[3] = {cell[0] + 0.25, cell[1] + 0.375, cell[2] + 0.625};
          double velocity[3] = {
              0.5 + (cell[0] + 2 * cell[1]) / 64.0,
              0.375 + (cell[1] + 3 * cell[2]) / 128.0,
              0.25 + (cell[2] + 2 * cell[0]) / 64.0};
          double correction = 1.0 + ((cell[0] + 2 * cell[1] + 3 * cell[2]) % 7) / 8.0;
          PIC::ParticleBuffer::InitiateParticle(position, velocity, &correction, &spec, nullptr,
                                                _PIC_INIT_PARTICLE_MODE__ADD2LIST_, block);
          std::fprintf(particles, "P %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                       position[0], position[1], position[2],
                       velocity[0], velocity[1], velocity[2], correction);
        }
  }
  int globalBlocks = 0;
  MPI_Allreduce(&localBlocks, &globalBlocks, 1, MPI_INT, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  if (globalBlocks != 8) Fail("GCV-24 expected eight physical blocks");
}

void DumpAssembly(FILE* file) {
  // These are the exact callbacks ECSIM::TimeStep supplies before its
  // linear solve. The mass contribution to each element is
  // A_cd = A_vacuum,cd + 4 pi theta dt M_cd in solver units.
  auto* solver = Solver::Solver;
  solver->UpdateRhs(Solver::UpdateRhs);
  solver->UpdateMatrixNonZeroCoefficients(Solver::UpdateMatrixElement);

  for (int index = 0; index < solver->MatrixRowTableLength; ++index) {
    const auto& row = *solver->MatrixRowTable[index];
    const Index x = Coordinates(row.node, {row.i, row.j, row.k});
    int jTaps = 0;
    double observedJ = 0.;
    for (const auto& entry : row.support_corner_vector) {
      if (entry.quantity == RhsEntry::Quantity::J) {
        observedJ = Solver::SampleRhsScalar(entry);
        ++jTaps;
      }
    }

    std::fprintf(file, "R %d %d %d %d %d %.17g %.17g\n",
                 x[0], x[1], x[2], row.iVar, jTaps, observedJ, row.Rhs);
    if (jTaps == 0) continue;  // Physical constraint row.

    // The RHS supports sample M times a known nonzero E component. Record
    // the raw sample from the production accessor so the oracle also checks
    // mass taps whose columns were compacted out of the matrix.
    for (const auto& entry : row.support_corner_vector) {
      if (entry.quantity != RhsEntry::Quantity::MassMatrix || !entry.corner) continue;
      const int tap = static_cast<int>(entry.aux_index) / 9;
      constexpr int shift[3] = {0, -1, 1};
      if (tap < 0 || tap >= 27) Fail("GCV-24 invalid RHS mass tap");
      const Index local = {row.i + shift[tap % 3],
                           row.j + shift[(tap / 3) % 3],
                           row.k + shift[tap / 9]};
      if (entry.corner != row.node->block->GetCornerNode(
            _getCornerNodeLocalNumber(local[0], local[1], local[2]))) {
        Fail("GCV-24 RHS mass tap points to the wrong field corner");
      }
      const Index y = Coordinates(row.node, local);
      std::fprintf(file, "H %d %d %d %d %d %d %d %d %.17g\n",
                   x[0], x[1], x[2], row.iVar, y[0], y[1], y[2],
                   entry.component, Solver::SampleRhsScalar(entry));
    }

    for (int j = 0; j < row.nNonZeroElements; ++j) {
      const auto& item = row.Elements[j];
      const auto& coefficient = row.ElementDataTable[j];
      if (item.MatrixElementSupportTable[0] == nullptr) continue;
      const Index y = ColumnCoordinates(item.node, item.CornerNodeID);
      const double M = *static_cast<const double*>(item.MatrixElementSupportTable[0]);
      std::fprintf(file, "M %d %d %d %d %d %d %d %d %.17g %.17g %.17g\n",
                   x[0], x[1], x[2], row.iVar, y[0], y[1], y[2], coefficient.iVar,
                   M, item.MatrixElementParameterTable[0], coefficient.MatrixElementValue);
    }
  }
}
}  // namespace

int main() {
  PIC::InitMPI();
#ifdef AMPS_ECSIM_P15_DIAGNOSTICS
  const bool unitAudit=std::getenv("AMPS_ECSIM_UNIT_USES")!=nullptr;
  if (unitAudit && std::getenv("AMPS_GCV24_ALTERNATE_UNIT_BASIS")) {
    // This basis intentionally separates q and m from the legacy e and amu
    // factors. The audit compares the operands and performs no time step.
    PIC::Units::Factors=picunits::build({2.0,299792458.0,2e-25});
  }
#else
  constexpr bool unitAudit=false;
#endif
  PIC::Init_BeforeParser();
  if ((!unitAudit && _PIC_FIELD_SOLVER_INPUT_UNIT_ != _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_)
      || _PIC_ECSIM_MODE_ != _PIC_ECSIM_MODE_NEW_
      || _PIC_FIELD_SOLVER_SAMPLE_SPECIES_ON_CORNER_ != _PIC_MODE_OFF_
      || _BLOCK_CELLS_X_ != cellsPerBlock || _BLOCK_CELLS_Y_ != cellsPerBlock
      || _BLOCK_CELLS_Z_ != cellsPerBlock || _GHOST_CELLS_X_ != 1
      || _GHOST_CELLS_Y_ != 1 || _GHOST_CELLS_Z_ != 1) {
    Fail("GCV-24 unexpected build configuration");
  }

  rnd_seed(100);
  PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
  PIC::Mesh::mesh->AllowBlockAllocation = false;
  if (periodic) PIC::BC::ExternalBoundary::Periodic::Init(xmin, xmax, Resolution);
  else PIC::Mesh::mesh->init(xmin, xmax, Resolution);

  if (PIC::ThisThread == 0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("gcv24.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  } else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("gcv24.msh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation = true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();
  PIC::Init_AfterParser();
  PIC::Mover::Init();

  PIC::ParticleWeightTimeStep::LocalTimeStep = ParticleInterval;
  PIC::ParticleWeightTimeStep::initTimeStep();
  for (int spec = 0; spec < PIC::nTotalSpecies; ++spec) {
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(spec, 1.);
  }
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  if (periodic) PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();
  PIC::BC::ExternalBoundary::UpdateData();

  int ion = -1;
  for (int spec = 0; spec < PIC::nTotalSpecies; ++spec) {
    if (PIC::MolecularData::GetElectricCharge(spec) > 0.) ion = spec;
  }
  if (ion < 0) Fail("GCV-24 expects a charged ion species");
  Solver::SetIC = SetFields;
  Solver::Init_IC();
  Solver::DoDivECorrection = false;
  Solver::theta = 0.5;

  char path[100];
  std::snprintf(path, sizeof(path), "gcv24-rank-%03d.txt", PIC::ThisThread);
  FILE* const output = std::fopen(path, "w");
  if (!output) Fail("GCV-24 could not open rank record");
  if (std::getenv("AMPS_GCV24_BOUNDED_E_ADVANCE_PROBE")) {
    ProbeBoundedEAdvance(output);
    if (std::fclose(output)!=0) Fail("could not close bounded E advance record");
    MPI_Finalize();
    return 0;
  }

  // Per physical particle, normalized solver units. No statistical factors
  // are folded into q or m, since the deposition sums use a single factor w.
  const double q = picunits::si2no_q(PIC::MolecularData::GetElectricCharge(ion), PIC::Units::Factors);
  const double m = picunits::si2no_m(PIC::MolecularData::GetMass(ion), PIC::Units::Factors);
  std::fprintf(output, "I %d %d %d %.17g %.17g %.17g %.17g %.17g "
                       "%.17g %.17g %.17g %.17g %.17g %.17g\n",
               PIC::ThisThread, PIC::nTotalThreads, periodic, q, m, Solver::dtTotal, Solver::LightSpeed,
               Solver::theta, backgroundB[0], backgroundB[1], backgroundB[2],
               backgroundE[0], backgroundE[1], backgroundE[2]);
  Seed(output, ion);
  Solver::UpdateJMassMatrix();
#ifdef AMPS_ECSIM_P15_DIAGNOSTICS
  if (unitAudit) {
    const auto& f=PIC::Units::Factors;
    std::printf("GCV-24 unit basis rank=%d mode=%s length_m=%a speed_mps=%a mass_kg=%a\n",PIC::ThisThread,
        _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_SI_ ? "SI" : "NORM",
        f.L0_cm/100.0,f.U0_cms/100.0,f.M0_g/1000.0);
    for (int s=0;s<PIC::nTotalSpecies;++s) std::printf("GCV-24 unit species rank=%d species=%d q_SI=%a m_SI=%a\n",
        PIC::ThisThread,s,PIC::MolecularData::GetElectricCharge(s),PIC::MolecularData::GetMass(s));
    Solver::ComputeNetCharge(false);
    if (std::fclose(output)!=0) Fail("could not close unit audit record");
    MPI_Finalize();
    return 0;
  }
#endif
  Solver::BuildMatrix();
  DumpAssembly(output);
  if (std::fclose(output) != 0) Fail("GCV-24 could not close rank record");
  MPI_Finalize();
  return 0;
}
