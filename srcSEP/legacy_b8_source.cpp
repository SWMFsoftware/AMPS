#include "legacy_b8_source.h"
#include "polarized_wave_native_adapter.h"
#include "util/sep_turbulence_core.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace Turbulence { namespace PICAdapter {
namespace {

namespace W = AlfvenTurbulence_Kolmogorov;
namespace SW = W::WaveNumberResolved;
namespace FL = PIC::FieldLine;
using Transport::Status;
using Transport::StatusCode;
using Transport::PICAdapter::CouplingRecord;
using LegacyRates::SpectralBins;
using LegacyRates::SpeedPanels;

B8SourceDiagnostic* diagnostic = nullptr;

bool All(bool local) {
  const int ready = local ? 1 : 0;
  int ranksReady = 0;
  MPI_Allreduce(&ready, &ranksReady, 1, MPI_INT, MPI_MIN, MPI_GLOBAL_COMMUNICATOR);
  return ranksReady == 1;
}

bool Close(double a, double b, double scale) {
  return std::isfinite(a) && std::isfinite(b) &&
      std::fabs(a - b) <= 128 * std::numeric_limits<double>::epsilon() * scale;
}

Status Bad(const char* message) {
  return Status::Error(StatusCode::InvalidParticleState, message);
}

// Native line coordinates encode segment index plus a fractional distance.
// Intersect in this coordinate, then recover SI arc length using each cell's
// actual segment length. For a constant-velocity piece dt_i/dt = L_i/ΣL_i.
// The whole dwell time belongs to one cell for a stationary record.
Status Accumulate(const CouplingRecord& record, const B8CertifiedOrbit& orbit,
                  FL::cFieldLine& line, B8SourceDiagnostic& fixture,
                  std::vector<LegacyRates::PanelMoments>& byCell) {
  const double low = std::min(record.startCoordinate, record.finishCoordinate);
  const double high = std::max(record.startCoordinate, record.finishCoordinate);
  const int count = line.GetTotalSegmentNumber();
  if (!std::isfinite(low) || !std::isfinite(high) ||
      low < 0 || high > count || low >= count ||
      !std::isfinite(record.startCoordinate) || !std::isfinite(record.finishCoordinate))
    return Bad("B8 record lies outside the fixed material line");
  const int begin = static_cast<int>(std::floor(low));
  const int end = std::min(count-1, static_cast<int>(std::floor(high)));
  const double pathSign = record.finishCoordinate >= record.startCoordinate ? 1 : -1;
  double pathM = 0.0;
  for (int i = begin; i <= end; ++i) {
    const double width = std::min(high, i+1.0) - std::max(low, double(i));
    pathM += width * line.GetSegment(i)->GetLength();
  }
  const double speed = std::hypot(orbit.parallelMPerS, orbit.normalMPerS);
  const double expectedM = orbit.parallelMPerS * record.dtS;
  const double positionRoundoff = 128 * std::numeric_limits<double>::epsilon() *
      std::max(high, 1.0) * std::max(line.GetSegment(begin)->GetLength(),
                                    line.GetSegment(end)->GetLength());
  if (!Close(expectedM, record.signedPathM, speed * record.dtS) ||
      std::fabs(pathSign * pathM - record.signedPathM) > positionRoundoff ||
      (pathM == 0.0 && record.signedPathM != 0.0))
    return Bad("B8 path differs from its certified constant-velocity interval");

  for (int i = begin; i <= end; ++i) {
    auto* cell = line.GetSegment(i);
    const double width = std::min(high, i+1.0) - std::max(low, double(i));
    const double distanceM = width * cell->GetLength();
    const double share = pathM > 0 ? distanceM / pathM : 1.0;
    if (share == 0) continue;
    if (orbit.stationaryCell >= 0 && i != orbit.stationaryCell)
      return Bad("B8 certified in-cell population crossed a face");

    // The scored law assumes stationary, uniform proton plasma. Check it on
    // each piece, including adjacent cells reached by a crossing.
    double field[3], direction[3], velocity[3], numberDensity = 0.0;
    line.GetMagneticField(field, i+0.5);
    cell->GetDir(direction);
    cell->GetPlasmaDensity(0.5, numberDensity);
    cell->GetBegin()->GetPlasmaVelocity(velocity);
    const bool stationaryBegin = Vector3D::Length(velocity) == 0.0;
    cell->GetEnd()->GetPlasmaVelocity(velocity);
    if (!stationaryBegin || Vector3D::Length(velocity) != 0.0 ||
        !Close(Vector3D::DotProduct(field, direction),
               fixture.lineToField * fixture.plasma.magneticFieldT,
               fixture.plasma.magneticFieldT) ||
        !Close(numberDensity * fixture.plasma.protonMassKg,
               fixture.plasma.massDensityKgPerM3, fixture.plasma.massDensityKgPerM3))
      return Bad("B8 path left the certified uniform stationary proton background");

    LegacyRates::PathPiece piece;
    piece.hostParallelMPerS = fixture.lineToField * record.midpointParallelVelocityMPerS;
    piece.hostNormalMPerS = record.midpointNormalVelocityMPerS;
    piece.signedFieldDisplacementM = fixture.lineToField * pathSign * distanceM;
    piece.hostDurationS = record.dtS * share;
    piece.representedCount = record.statisticalWeight;
    auto status = LegacyRates::AddPathPiece(fixture.plasma, fixture.branch, piece, &byCell[i]);
    if (!status.ok()) return status;
  }
  return Status::Ok();
}

}  // namespace

Transport::Status SetB8SourceDiagnostic(B8SourceDiagnostic* fixture) {
  if (fixture && (diagnostic ||
      Transport::PICAdapter::CurrentRunPurpose() != Transport::PICAdapter::RunPurpose::ControlledDiagnostic ||
      (fixture->branch != -1 && fixture->branch != 1) ||
      (fixture->lineToField != -1 && fixture->lineToField != 1)))
    return Status::Error(StatusCode::UnsupportedConfiguration,
        "B8 source selection requires an isolated diagnostic and signed branch and field orientation");
  diagnostic = fixture;
  return Status::Ok();
}

bool B8SourceDiagnosticActive() { return diagnostic != nullptr; }

Transport::Status AdvanceB8Source(double dtS, const std::vector<CouplingRecord>& records) {
  auto& fixture = *diagnostic;
  const Configuration& config = ActiveConfiguration();
  const bool spectral = config.representation == Representation::Spectral;
  const auto authority = Polarized::PICAdapter::LegacyMutationPreflight("B8 signed source");
  const bool fixedGrid = !spectral ||
      Polarized::PICAdapter::LegacyFixedSpectralPreflight(config, "B8 signed source").ok();
  const bool admitted = authority.ok() && fixedGrid && FL::nFieldLine == 1 &&
      PIC::nTotalSpecies == 1 && W::ActiveFlag && EvolvesLocally(config.source) &&
      !config.advectionEnabled && !config.reflectionEnabled && !config.cascadeEnabled &&
      !config.shockInjectionEnabled && !W::ParticleCouplingMode &&
      fixture.plasma.protonMassKg == PIC::MolecularData::GetMass(0) &&
      fixture.plasma.protonChargeC == PIC::MolecularData::GetElectricCharge(0);
  if (!All(admitted))
    return Status::Error(StatusCode::UnsupportedConfiguration,
        "B8 source needs the legacy owner, fixed grid and stationary source-only proton mode");

  auto& line = FL::FieldLinesAll[0];
  const int count = line.GetTotalSegmentNumber();
  if (count < 3 || count > std::numeric_limits<int>::max() / (2 * int(SpeedPanels)) ||
      fixture.certifiedOrbits.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    return Bad("B8 line does not have a supported number of cells");
  std::vector<LegacyRates::PanelMoments> local(count);
  std::vector<double> duration(fixture.certifiedOrbits.size(), 0.0);
  Status recordStatus = Status::Ok();
  for (const auto& record : records) {
    const auto orbit = std::lower_bound(fixture.certifiedOrbits.begin(), fixture.certifiedOrbits.end(),
        record.stableParticleId, [](const B8CertifiedOrbit& row, std::uint64_t id) {
          return row.identity < id;
        });
    if (orbit == fixture.certifiedOrbits.end() || orbit->identity != record.stableParticleId) {
      recordStatus = Status::Error(StatusCode::UnsupportedConfiguration,
          "B8 particle is outside the certified population");
      break;
    }
    if (record.crossedBoundary) {
      recordStatus = Status::Error(StatusCode::OutOfDomain,
          "B8 exterior exit is outside the certified exposure");
      break;
    }
    if (!record.pitchAngleResolved || record.fieldLineId != 0 || record.species != 0 ||
        !(record.dtS > 0.0) || record.turbulenceStateIdentity.empty()) {
      recordStatus = Bad("B8 received an invalid source identity or interval");
      break;
    }
    const double speed = std::hypot(orbit->parallelMPerS, orbit->normalMPerS);
    if (!Close(record.midpointParallelVelocityMPerS, orbit->parallelMPerS, speed) ||
        !Close(record.midpointNormalVelocityMPerS, orbit->normalMPerS, speed) ||
        !Close(record.statisticalWeight, orbit->representedCount, orbit->representedCount) ||
        !Close(record.preMomentumKgMPerS, record.postMomentumKgMPerS,
               record.preMomentumKgMPerS)) {
      recordStatus = Bad("B8 accepted velocity, momentum or weight changed from its certified orbit");
      break;
    }
    recordStatus = Accumulate(record, *orbit, line, fixture, local);
    if (!recordStatus.ok()) break;
    duration[orbit-fixture.certifiedOrbits.begin()] += record.dtS;
  }
  // Every rank receives the first rejecting rank's type before any
  // moment normalization or wave proposal. A peer must not hide a
  // certificate or domain refusal behind a different generic status.
  const int noRejection = PIC::nTotalThreads;
  int rejectingRank = recordStatus.ok() ? noRejection : PIC::ThisThread;
  MPI_Allreduce(MPI_IN_PLACE,&rejectingRank,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (rejectingRank != noRejection) {
    int code = static_cast<int>(recordStatus.code);
    MPI_Bcast(&code,1,MPI_INT,rejectingRank,MPI_GLOBAL_COMMUNICATOR);
    return PIC::ThisThread == rejectingRank ? recordStatus :
        Status::Error(static_cast<StatusCode>(code),"a peer refused the B8 particle/path certificate");
  }

  if (!duration.empty())
    MPI_Allreduce(MPI_IN_PLACE, duration.data(), static_cast<int>(duration.size()),
                  MPI_DOUBLE, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  for (double elapsed : duration)
    if (!Close(elapsed, dtS, dtS))
      return Bad("B8 cohort lost or duplicated accepted host exposure");

  // Reduce additive count-seconds and pitch-count-seconds once, in the
  // identical physical segment/speed ordering on every replica. Every batch
  // is fresh, including an empty-source step.
  std::vector<long double> reduced(2 * SpeedPanels * count);
  for (int i = 0; i < count; ++i)
    for (std::size_t l = 0; l < SpeedPanels; ++l) {
      const std::size_t j = 2 * (i * SpeedPanels + l);
      reduced[j] = local[i][l].countSeconds;
      reduced[j+1] = local[i][l].pitchCountSeconds;
    }
  MPI_Allreduce(MPI_IN_PLACE, reduced.data(), static_cast<int>(reduced.size()),
                MPI_LONG_DOUBLE, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  fixture.moments.assign(count, LegacyRates::PanelMoments{});
  fixture.rates.assign(count, LegacyRates::RateResult{});
  fixture.localRecords = records;
  fixture.appliedMagneticJ = 0.0;
  for (int i = 0; i < count; ++i)
    for (std::size_t l = 0; l < SpeedPanels; ++l) {
      const std::size_t j = 2 * (i * SpeedPanels + l);
      fixture.moments[i][l].countSeconds = reduced[j];
      fixture.moments[i][l].pitchCountSeconds = reduced[j+1];
    }
  if (fixture.exposureOnly) return Status::Ok();
  if (!fixture.frozenRates.empty() &&
      (!fixture.certifiedOrbits.empty() || fixture.frozenRates.size() != local.size()))
    return Bad("B8 externally held rate history requires an empty native cohort");

  // Propose all writes before touching the owner. This stage records signed
  // external drive in magnetic J, E_B*expm1(Γ^E Δt), with Γ^E in host s⁻¹.
  // No particle buffer write or conversion to total Alfvén energy occurs.
  struct Proposal { double* owner; double after; };
  std::vector<Proposal> staged;
  long double deltaJ = 0.0L;
  bool proposalsValid = true;
  const int branchIndex = fixture.branch > 0 ? 0 : 1;
  for (int i = 0; i < count; ++i) {
    auto* cell = line.GetSegment(i);
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell, 0);
    auto& rate = fixture.rates[i];
    if (!fixture.frozenRates.empty()) rate = fixture.frozenRates[i];
    else if (std::any_of(fixture.moments[i].begin(), fixture.moments[i].end(),
                         [](const LegacyRates::PanelMoment& p) { return p.countSeconds != 0; }))
      rate = LegacyRates::Evaluate(fixture.plasma, volume, dtS,
          fixture.moments[i], LegacyRates::PopulationDomain::ControlledLinearPitch);
    else rate.status = Status::Ok();
    if (!rate.status.ok()) {
      proposalsValid = false;
      continue;
    }
    if (cell->Thread != PIC::ThisThread) continue;
    auto* datum = cell->GetDatum_ptr(spectral ? SW::SpectralWaveEnergy : W::CellIntegratedWaveEnergy);
    const std::size_t branchSize = spectral ? SpectralBins : 1;
    if (!datum || std::any_of(datum, datum+2*branchSize,
                             [](double e) { return !(e >= 0.0) || !std::isfinite(e); })) {
      proposalsValid = false;
      continue;
    }
    for (std::size_t j = 0; j < branchSize; ++j) {
      const double g = spectral ? rate.binRatePerS[j] : rate.integratedRatePerS;
      double* energy = datum + branchIndex * branchSize + j;
      if (g == 0.0 || *energy == 0.0) continue;
      const double after = *energy + *energy * std::expm1(g * dtS);
      if (!std::isfinite(after) || !(after > 0.0) || !(*energy > 0.0)) {
        proposalsValid = false;
        continue;
      }
      staged.push_back({energy, after});
      deltaJ += static_cast<long double>(after) - *energy;
    }
  }
  if (!All(proposalsValid))
    return Bad("B8 dimensional rate or magnetic-energy proposal failed before commit");
  for (const auto& proposal : staged) *proposal.owner = proposal.after;
  MPI_Allreduce(MPI_IN_PLACE, &deltaJ, 1, MPI_LONG_DOUBLE, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  fixture.appliedMagneticJ = static_cast<double>(deltaJ);

  // Publish the bin owner first in spectral mode, then derived branch
  // totals. The common adapter imports this image and performs its ordinary
  // final owner and coefficient-view export for both representations.
  if (spectral) {
    FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
    SW::UpdateIntegratedEnergyFromSpectrum(W::CellIntegratedWaveEnergy);
  }
  FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
  return Status::Ok();
}

} } }
