#ifndef SRCSEP_FINITE_WAVE_A5_MIGRATION_H
#define SRCSEP_FINITE_WAVE_A5_MIGRATION_H

#include "sep_finite_wave_a4_engine.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {

// Coordinates are signed distances [m] along the fixed material field line.
// In X1 the zero-diffusion material map gives s_new = s_old + v_parallel*dt.
// A cell owns [left,right); the exterior upper face belongs to no cell.
struct MappedPosition {
  std::uint64_t key;
  std::size_t sourceCell;
  double oldCoordinateM, newCoordinateM;
};

struct MigrationReceipt {
  std::uint64_t key;
  std::size_t sourceCell, destinationCell;
  double carriedParticleEnergyJ;    // w*sqrt(m²c⁴ + c²p²), rounded once for both cells.
  long double residualOpticalDepth; // Source clock at the cut, dimensionless.

  // The particle population's cell energy changes by E_in-E_out. Its
  // compensating migration account therefore receives E_out-E_in.
  double CellAccountJ(std::size_t cell) const {
    if (cell == sourceCell) return carriedParticleEnergyJ;
    if (cell == destinationCell) return -carriedParticleEnergyJ;
    return 0;
  }
};

// All cells use one seed: (seed,key,operator,event) identifies the same
// stream on either side of a shared face. Require unique keys across cells.
A4::Outcome ValidateMigrationCells(const std::vector<A4::Cell>& cells);

// Private A5 chronology transaction, on the static two-cell X1 tube. Every
// particle supplies its old and mapped coordinate. Crossers keep momentum,
// stop latches, event index and optical clock; the destination prepares
// rates against its own bins only at Rebase. The two cell energy accounts
// book +carriedParticleEnergyJ (source), -carriedParticleEnergyJ (destination).
// An invalid map, seed, empty cell or outer escape leaves *both* cells and the
// previous receipts intact. The caller publishes coordinates with its outer step.
A4::Outcome TransferMappedParticles(std::vector<A4::Cell>* cells,
                                    const std::vector<double>& faceCoordinatesM,
                                    const std::vector<MappedPosition>& mapped,
                                    long double cutTimeS,
                                    std::vector<MigrationReceipt>* receipts);
}}}} // namespace SEP::Validation::FiniteWaveEnergy::A5
#endif
