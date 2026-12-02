#include "sep_b8_native_validation.h"

#include "../legacy_b8_source.h"
#include "../turbulence_production_adapter.h"
#include "sep_run_configuration.h"
#include "sep_source_lifecycle.h"
#include "sep_turbulence_core.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

void amps_time_step();

namespace SEP { namespace Testing {
namespace {

namespace A = Transport::PICAdapter;
namespace C = Transport::Coefficient;
namespace FL = PIC::FieldLine;
namespace PB = PIC::ParticleBuffer;
namespace W = AlfvenTurbulence_Kolmogorov;
namespace SW = W::WaveNumberResolved;
namespace R = Turbulence::LegacyRates;
namespace Driver = Turbulence::PICAdapter;

enum class AdmissionControl { None, UnknownParticle, ChangedMomentum, ExteriorExit };

AdmissionControl AdmissionFixture(const std::string& name) {
  if (name == "guard-uncertified") return AdmissionControl::UnknownParticle;
  if (name == "guard-momentum") return AdmissionControl::ChangedMomentum;
  if (name == "guard-exit") return AdmissionControl::ExteriorExit;
  return AdmissionControl::None;
}

struct Input {
  std::string experiment;
  int branch = 0;
  int orientation = 0;
  double slope = 0;
  double density = 0;
  double volume = 0;
  double numberDensity = 0;
  double field = 0;
  double mass = 0;
  double charge = 0;
  double dt = 0;
  double historyTime = 0;
  std::array<double,R::SpectralBins> fractions{};
};

bool ReadInput(const std::string& path, Input& in) {
  std::ifstream stream(path);
  std::string schema;
  if (!(stream >> schema >> in.experiment >> in.branch >> in.orientation >> in.slope >>
        in.density >> in.volume >> in.numberDensity >> in.field >> in.mass >> in.charge >>
        in.dt >> in.historyTime) || schema != "srcsep-b8-native-v1")
    return false;
  long double sum = 0.0L;
  for (double& fraction : in.fractions) {
    if (!(stream >> fraction) || !std::isfinite(fraction) || fraction < 0) return false;
    sum += fraction;
  }
  std::string unused;
  return !(stream >> unused) && std::fabs(sum-1) <= 32*std::numeric_limits<double>::epsilon() &&
      (in.branch == -1 || in.branch == 1) && (in.orientation == -1 || in.orientation == 1) &&
      (in.slope == 0 || std::fabs(in.slope) == 0.2) &&
      (in.experiment == "source" || in.experiment == "history" ||
       in.experiment == "crossing" || in.experiment == "off-resonance" ||
       AdmissionFixture(in.experiment) != AdmissionControl::None) &&
      in.density > 0 && in.volume > 0 && in.numberDensity > 0 && in.field > 0 &&
      in.mass > 0 && in.charge > 0 && in.dt > 0 &&
      in.historyTime > 2*in.dt && in.fractions.back() == 0.0;
}

bool All(bool local) {
  int answer = local ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &answer, 1, MPI_INT, MPI_MIN, MPI_GLOBAL_COMMUNICATOR);
  return answer != 0;
}

long NoInjection() { return 0; }

struct SelectionScope {
  decltype(PIC::BC::UserDefinedParticleInjectionFunction) oldInjection =
      PIC::BC::UserDefinedParticleInjectionFunction;
  ~SelectionScope() {
    Driver::SetB8SourceDiagnostic(nullptr);
    PIC::BC::UserDefinedParticleInjectionFunction = oldInjection;
  }
};

// The source-only case freezes velocities through the native Constant
// D_mumu=0 provider, U=0 and d ln|B|/ds=0. These settings still exercise the
// real accepted FTE interval, local queue, physical clock and owner commit.
Transport::Status InstallConfiguration() {
  auto configuration = Run::Active().get();
  configuration.populationControl.minimumParticlesPerCell = 0;
  configuration.populationControl.maximumParticlesPerCell = 100000;
  configuration.mergeMinimum.value = 0;
  configuration.mergeMaximum.value = 100000;
  auto& wave = configuration.turbulence;
  wave.advectionEnabled = wave.reflectionEnabled = wave.cascadeEnabled = wave.shockInjectionEnabled = false;
  wave.coupling = Turbulence::CouplingPolicy::Disabled;
  auto& coefficient = configuration.coefficients;
  coefficient.source = C::SourceMode::SelfConsistent;
  coefficient.pitchAngle = C::PitchAngleKind::Constant;
  coefficient.constantDmumuPerS = 0.0;
  // The independent prescribed Tenishev MFP cannot read locally owned
  // waves. The selected Dmumu mover only reads the constant pitch rate.
  coefficient.meanFreePath = C::MeanFreePathKind::FromSpatial;
  coefficient.amplitudePolicy = C::TurbulenceAmplitudePolicy::Reject;
  auto status = Run::InstallActive(configuration);
  if (status.ok()) status = C::SetActiveConfiguration(coefficient);
  if (status.ok()) status = Turbulence::SetActiveConfiguration(wave);
  return status;
}

double* Stored(FL::cFieldLineSegment* cell, bool spectral) {
  return cell->GetDatum_ptr(spectral ? SW::SpectralWaveEnergy : W::CellIntegratedWaveEnergy);
}

std::vector<double> CopyWave(FL::cFieldLine& line, bool spectral) {
  const std::size_t count = spectral ? 2*R::SpectralBins : 2;
  std::vector<double> values;
  for (int i = 0; i < line.GetTotalSegmentNumber(); ++i) {
    const double* energy = Stored(line.GetSegment(i), spectral);
    values.insert(values.end(), energy, energy + count);
  }
  return values;
}

std::vector<double> CopyPublishedWave(FL::cFieldLine& line, bool spectral) {
  auto state = CopyWave(line,spectral);
  for (int i = 0; i < line.GetTotalSegmentNumber(); ++i) {
    auto* cell = line.GetSegment(i);
    const double* total = Stored(cell,false);
    const double* density = cell->GetDatum_ptr(W::WaveEnergyDensity);
    state.insert(state.end(),total,total+2);
    state.insert(state.end(),density,density+3);
  }
  return state;
}

bool ScoreAdmissionRefusal(AdmissionControl control, FL::cFieldLine& line, bool spectral,
                           double dtS, const Driver::B8SourceDiagnostic& diagnostic,
                           std::ostream& trace, Result& result) {
  // Begin from the actual first host step's accepted queue records.
  // In the negative replay change one record at the real queue boundary
  // while every other record is admissible. Calling the native wave
  // driver directly exposes its typed return before the full host's
  // fatal-error policy can abort MPI and prevent owner readback.
  using Transport::StatusCode;
  const StatusCode expected = control == AdmissionControl::UnknownParticle ?
      StatusCode::UnsupportedConfiguration : control == AdmissionControl::ExteriorExit ?
      StatusCode::OutOfDomain : StatusCode::InvalidParticleState;
  const auto before = CopyPublishedWave(line,spectral);
  const auto previousDriveJ = diagnostic.appliedMagneticJ;
  auto records = diagnostic.localRecords;
  bool edited = false;
  bool staged = true;
  for (auto& record : records) {
    if (edited) break;
    if (control == AdmissionControl::UnknownParticle) {
      record.stableParticleId += UINT64_C(1000000);
    } else if (control == AdmissionControl::ChangedMomentum) {
      record.postMomentumKgMPerS *= 1.01;
    } else {
      if (record.midpointParallelVelocityMPerS <= 0) continue;
      // Place the accepted orbit a quarter of its unimpeded path from
      // the cap. Use the actual FTE clipping helper to produce its
      // shorter time and signed SI displacement at the line endpoint.
      const int count = line.GetTotalSegmentNumber();
      const double attemptedM = record.midpointParallelVelocityMPerS*record.dtS;
      record.startCoordinate = count -
          0.25*attemptedM/line.GetSegment(count-1)->GetLength();
      double clippedM = 0;
      const auto clip = A::ClipPathToFieldLineBoundary(
          record.fieldLineId,record.startCoordinate,attemptedM,&record.finishCoordinate,&clippedM);
      staged = clip.ok() && record.finishCoordinate == count &&
          clippedM > 0 && clippedM < attemptedM;
      record.dtS *= clippedM/attemptedM;
      record.signedPathM = clippedM;
      record.crossedBoundary = true;
      record.eventType = A::CouplingEventType::BoundaryExit;
    }
    edited = true;
  }
  int localEdits = edited ? 1 : 0, globalEdits = 0;
  MPI_Allreduce(&localEdits,&globalEdits,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (!All(staged) || globalEdits != 1) return false;
  for (const auto& record : records) A::QueueWaveContribution(record);
  const double noShock = std::numeric_limits<double>::quiet_NaN();
  const auto refusal = Driver::Advance(dtS,noShock,noShock);
  const bool unchanged = CopyPublishedWave(line,spectral) == before;
  const bool driveUnchanged = diagnostic.appliedMagneticJ == previousDriveJ;
  const bool drained = A::PendingWaveContributionsEmpty();
  trace << "1,0,guard," << localEdits << ',' << static_cast<int>(refusal.code)
        << ',' << static_cast<int>(expected) << ',' << unchanged
        << ',' << driveUnchanged << ',' << drained << ',' << globalEdits << '\n';
  result.metrics.push_back({"admission_refusal_code",double(static_cast<int>(refusal.code)),
      double(static_cast<int>(expected)),"=","status"});
  result.metrics.push_back({"admission_wave_state_unchanged",double(unchanged),1,"=","flag"});
  return All(refusal.code == expected && unchanged && driveUnchanged && drained);
}

void SeedParticle(FL::cFieldLine& line, double coordinate, const Driver::B8CertifiedOrbit& orbit,
                  double globalWeight) {
  auto* cell = line.GetSegment(coordinate);
  if (cell->Thread != PIC::ThisThread) return;
  const long p = PB::GetNewParticle(cell->FirstParticleIndex);
  PB::SetI(0,p);
  PB::SetFieldLineId(0,p);
  PB::SetFieldLineCoord(coordinate,p);
  PB::SetVParallel(orbit.parallelMPerS,p);
  PB::SetVNormal(orbit.normalMPerS,p);
  PB::SetIndividualStatWeightCorrection(orbit.representedCount / globalWeight,p);
  double x[3];
  line.GetCartesian(x,coordinate);
  PB::SetX(x,p);
  A::InitializeParticleTransportStateWithIdentity(p, orbit.identity);
}

bool ValidatePublished(FL::cFieldLine& line, bool spectral) {
  const double eps = 32 * std::numeric_limits<double>::epsilon();
  for (int i = 0; i < line.GetTotalSegmentNumber(); ++i) {
    auto* cell = line.GetSegment(i);
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    const double* total = Stored(cell, false);
    const double* density = cell->GetDatum_ptr(W::WaveEnergyDensity);
    for (int branch = 0; branch < 2; ++branch) {
      long double sum = total[branch];
      if (spectral) {
        sum = 0.0L;
        for (std::size_t j = 0; j < R::SpectralBins; ++j)
          sum += Stored(cell,true)[branch*R::SpectralBins+j];
      }
      if (std::fabs(total[branch]-sum) > eps*sum ||
          std::fabs(density[branch]*volume-total[branch]) > eps*total[branch]) return false;
    }
    const double sum = total[0] + total[1];
    const double helicity = sum > 0 ? (total[0]-total[1])/sum : 0;
    if (std::fabs(density[2]-helicity) > eps) return false;
  }
  return true;
}

Result RunNative() {
  Result result;
  const auto context = GetExecutionContext();
  if (context.inputPath.empty()) {
    result.status = Status::Skip;
    result.message = "requires an explicit B8 native rate request in a fresh process";
    return result;
  }
  result.status = Status::Error;
  Input in;
  if (!All(ReadInput(context.inputPath,in) && !context.artifactDirectory.empty() &&
      A::CurrentRunPurpose() == A::RunPurpose::ControlledDiagnostic &&
      Background::ConfiguredProvider() == Background::Provider::Analytic &&
      FL::nFieldLine == 1 && W::ActiveFlag && !W::ParticleCouplingMode &&
      PIC::nTotalSpecies == 1 && PB::GetAllPartNum() == 0 && A::PendingWaveContributionsEmpty())) {
    result.message = "B8 requires an explicit SI request, untouched analytic proton line and coupling off";
    return result;
  }
  auto& line = FL::FieldLinesAll[0];
  constexpr int fixtureCells = 64;
  if (!All(line.GetTotalSegmentNumber() >= fixtureCells && !line.ExternallyManagedGeometry &&
      in.mass == PIC::MolecularData::GetMass(0) && in.charge == PIC::MolecularData::GetElectricCharge(0))) {
    result.message = "B8 does not have the reviewed geometry storage or physical proton species";
    return result;
  }
  // A Parker spiral is curved at a shared face. Build the approved fixed,
  // straight tube before registering its material owner, with two different
  // segment lengths so cell exposure must use physical metres. Repartition
  // the resized native line using PIC's normal edge ownership.
  line.CutBack(line.GetTotalSegmentNumber()-fixtureCells);
  Background::SnapshotStore::Instance().ResetForTests();
  double x = 0.8*_AU_;
  double field[3]{in.orientation*in.field,0,0}, zero[3]{};
  for (int i = 0; i <= fixtureCells; ++i) {
    double position[3]{x,0,0};
    auto* vertex = line.GetVertex(i);
    vertex->SetX(position);
    vertex->SetMagneticField(field);
    vertex->SetPlasmaDensity(in.numberDensity);
    vertex->SetPlasmaVelocity(zero);
    x += i % 2 == 0 ? 1e8 : 1.2e8;
  }
  line.UpdateLength();
  PIC::ParallelFieldLines::StaticDecompositionSegmentNumber(line.GetFirstSegment());
  PIC::ParallelFieldLines::GenerateThreadSegmentTable();
  const int count = line.GetTotalSegmentNumber();
  const bool spectral = SW::IsActive();
  const bool crossing = in.experiment == "crossing";
  const bool history = in.experiment == "history";
  const bool offResonance = in.experiment == "off-resonance";
  const auto admission = AdmissionFixture(in.experiment);
  int center = count/2;
  if (crossing && PIC::nTotalThreads > 1) {
    // Bound crossing records at a real decomposition face. Each of its
    // neighboring cells then receives trajectories from both legal owners.
    for (int i = 1; i < count-2; ++i)
      if (line.GetSegment(i)->Thread != line.GetSegment(i+1)->Thread) {
        center = i;
        break;
      }
  }
  if (!All(count == fixtureCells && center < count-2 && center > 0)) {
    result.message = "B8 stationary fixture lacks its scored interior geometry";
    return result;
  }
  auto* cell = line.GetSegment(center);
  const double length = cell->GetLength();
  const double epoch = Background::SimulationTimeSeconds();
  const auto installed = InstallConfiguration();
  if (!All(installed.ok())) {
    result.message = installed.message;
    return result;
  }
  Mover::SelectProductionMover(Mover::ProductionMover::FocusedTransportDiffusion);
  AccountAdiabaticCoolingFlag = false;
  PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized = true;
  PIC::ParticleWeightTimeStep::GlobalTimeStep[0] = in.dt;

  FieldLine::FluxTubeGeometry::SetMagneticFluxWb(0,in.field*in.volume/length,
      "B8 stationary proton source verification",epoch);
  const auto owned = line.RegisterGeometryOwner("b8-stationary-source",epoch);
  const auto sourceLayout = SourceLifecycle::InitializeFreshDiagnosticLayout();
  if (!All(owned.ok() && sourceLayout.ok())) {
    result.message = owned.ok() ? sourceLayout.message : owned.message;
    return result;
  }

  // Seed the physical slab directly on the authoritative native owner.
  // The scoring fixture keeps the boundary at zero. For representability
  // place the entire resolved branch in the first supported zero-rate bin.
  const int branchIndex = in.branch > 0 ? 0 : 1;
  for (int i = 0; i < count; ++i) {
    auto* row = line.GetSegment(i);
    std::fill_n(Stored(row,false), 2, 0.0);
    if (spectral) std::fill_n(Stored(row,true), 2*R::SpectralBins, 0.0);
  }
  if (!crossing && cell->Thread == PIC::ThisThread) {
    Stored(cell,false)[branchIndex] = 1.0;
    if (spectral) {
      double* bins = Stored(cell,true) + branchIndex*R::SpectralBins;
      if (offResonance)
        bins[std::find_if(in.fractions.begin(),in.fractions.end(),
                         [](double value) { return value > 0; }) - in.fractions.begin()] = 1.0;
      else
        std::copy(in.fractions.begin(),in.fractions.end(),bins);
    }
  }
  if (spectral) {
    FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
    SW::UpdateIntegratedEnergyFromSpectrum(W::CellIntegratedWaveEnergy);
  }
  FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
  for (int i = 0; i < count; ++i) {
    auto* row = line.GetSegment(i);
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(row,0);
    const double* total = Stored(row,false);
    double* density = row->GetDatum_ptr(W::WaveEnergyDensity);
    density[0] = total[0]/volume;
    density[1] = total[1]/volume;
    const double sum = total[0]+total[1];
    density[2] = sum > 0 ? (total[0]-total[1])/sum : 0;
  }

  Driver::B8SourceDiagnostic diagnostic;
  diagnostic.plasma.magneticFieldT = in.field;
  diagnostic.plasma.massDensityKgPerM3 = in.numberDensity*in.mass;
  diagnostic.plasma.protonMassKg = in.mass;
  diagnostic.plasma.protonChargeC = in.charge;
  diagnostic.plasma.permeability = VacuumPermeability;
  diagnostic.plasma.lightSpeedMPerS = SpeedOfLight;
  diagnostic.branch = in.branch;
  diagnostic.lineToField = in.orientation;
  diagnostic.exposureOnly = crossing;
  std::vector<double> positions;
  auto seed = [&](double position, double parallel, double normal, double weight, int homeCell) {
    Driver::B8CertifiedOrbit orbit;
    orbit.identity = UINT64_C(8000) + diagnostic.certifiedOrbits.size();
    orbit.parallelMPerS = parallel;
    orbit.normalMPerS = normal;
    orbit.representedCount = weight;
    orbit.stationaryCell = homeCell;
    diagnostic.certifiedOrbits.push_back(orbit);
    positions.push_back(position);
  };
  if (crossing) {
    // Two opposite orbits hit the common face after one quarter or three
    // quarters of a step. A third orbit has nonzero transverse speed and no
    // displacement, hence contributes a complete dwell. Weights differ.
    const double rightLength = line.GetSegment(center+1)->GetLength();
    if (!All(std::min(length,rightLength) > 2e6*in.dt)) {
      result.message = "B8 crossing geometry cannot resolve its planned path";
      return result;
    }
    seed(center+1 - 0.25e6*in.dt/length, 1e6, std::sqrt(3.0)*1e6, 0.2*in.volume, -1);
    seed(center+1 + 0.75e6*in.dt/rightLength,-1e6,std::sqrt(3.0)*1e6,0.3*in.volume,-1);
    seed(center+0.5, 0, 2e6, 0.5*in.volume, center);
  } else {
    const auto population = R::MakeSmoothShell(diagnostic.plasma,in.branch,in.density,in.slope);
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    bool stationary = population.status.ok();
    for (const auto& node : population.nodes)
      stationary = stationary && std::fabs(node.hostParallelMPerS)*in.dt < 0.25*length;
    if (!All(stationary)) {
      result.message = "B8 smooth shell does not fit the frozen interior exposure";
      return result;
    }
    for (const auto& node : population.nodes)
      seed(center+0.5, in.orientation*node.hostParallelMPerS, node.hostNormalMPerS,
           node.representedDensityPerM3*volume, center);
  }
  // The endpoint speed nodes have positive but very small represented
  // counts. The host requires each individual correction >= 1e-50.
  // Rescale the common weight and inverse correction together, preserving
  // every represented count w = globalWeight * correction without omitting
  // or raising any endpoint node. Check the layout before owner allocation.
  const auto least = std::min_element(diagnostic.certifiedOrbits.begin(),
      diagnostic.certifiedOrbits.end(),[](const Driver::B8CertifiedOrbit& a,
                                           const Driver::B8CertifiedOrbit& b) {
        return a.representedCount < b.representedCount;
      });
  const double globalWeight = least == diagnostic.certifiedOrbits.end() ? 0 :
      std::min(in.volume,least->representedCount / 1e-45);
  bool validWeights = globalWeight > 0 && std::isfinite(globalWeight);
  for (const auto& orbit : diagnostic.certifiedOrbits) {
    const double correction = orbit.representedCount / globalWeight;
    validWeights = validWeights && correction >= 1e-50 && std::isfinite(correction);
  }
  if (!All(validWeights)) {
    result.message = "B8 endpoint counts do not fit the native statistical-weight representation";
    return result;
  }
  PIC::ParticleWeightTimeStep::GlobalParticleWeight[0] = globalWeight;
  for (std::size_t i = 0; i < positions.size(); ++i)
    SeedParticle(line,positions[i],diagnostic.certifiedOrbits[i],globalWeight);
  const std::size_t expectedRecords = diagnostic.certifiedOrbits.size();
  const A::ScopedVelocityGradientFixture gradient(std::array<double,9>{});
  SelectionScope scope;
  PIC::BC::UserDefinedParticleInjectionFunction = NoInjection;
  const auto selected = Driver::SetB8SourceDiagnostic(&diagnostic);
  if (!All(selected.ok())) {
    result.message = selected.message;
    return result;
  }

  std::ostringstream trace;
  trace << std::setprecision(std::numeric_limits<long double>::max_digits10)
        << "step,cell,kind,index,value,operand1,operand2,operand3,operand4,operand5\n";
  bool okay = ValidatePublished(line,spectral);
  int recordCount = 0;
  const double eps = 64*std::numeric_limits<double>::epsilon();
  const auto initial = CopyWave(line,spectral);
  auto step = [&](int stage, double dt, bool expectRecords, bool waveOnly) {
    const auto before = CopyWave(line,spectral);
    if (waveOnly) {
      // Once the native mover records have qualified the rate, a long
      // frozen history is an externally driven wave-operator experiment.
      // Use the same native wave driver and publication with a separate wave
      // exposure. The material host clock and its sampling dt remain fixed.
      const double noShock = std::numeric_limits<double>::quiet_NaN();
      const auto status = Driver::Advance(dt,noShock,noShock);
      if (!All(status.ok())) {
        okay = false;
        return before;
      }
    } else amps_time_step();
    const auto after = CopyWave(line,spectral);
    const int rowSize = spectral ? 2 * R::SpectralBins : 2;
    const auto ledger = Driver::LastStepLedger();
    okay = okay && ValidatePublished(line,spectral) && A::PendingWaveContributionsEmpty() &&
        ledger.particleExchangeJ == 0 && ledger.shockSourceJ == 0 &&
        ledger.boundaryExchangeJ == 0 && ledger.advectionFaceUpdates == 0 &&
        ledger.limiterActivations == 0 && ledger.physicalDissipationJ == 0;
    long double drive = 0.0L;
    int localRecords = static_cast<int>(diagnostic.localRecords.size());
    int globalRecords = 0;
    MPI_Allreduce(&localRecords,&globalRecords,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    okay = okay && (expectRecords ? globalRecords >= static_cast<int>(expectedRecords) : globalRecords == 0);
    if (expectRecords) recordCount = globalRecords;
    for (const auto& row : diagnostic.localRecords)
      trace << stage << ",0,path," << row.stableParticleId << ',' << row.startCoordinate << ','
            << row.finishCoordinate << ',' << row.dtS << ',' << row.signedPathM << ','
            << row.midpointParallelVelocityMPerS << ',' << row.midpointNormalVelocityMPerS << '\n';
    for (int i = crossing ? center : 0; i < (crossing ? center+2 : count); ++i) {
      auto* row = line.GetSegment(i);
      const double v = FieldLine::FluxTubeGeometry::SegmentVolumeM3(row,0);
      const auto& rate = diagnostic.rates[i];
      if (i == center || crossing) {
        trace << stage << ',' << i << ",cell," << row->Thread << ',' << v << ',' << dt << ','
              << rate.integratedRatePerS << ',' << rate.waveClock << ',' << row->GetLength() << ",0\n";
        for (std::size_t l = 0; l < R::SpeedPanels; ++l) {
          const auto p = diagnostic.moments[i][l];
          trace << stage << ',' << i << ",moment," << l << ',' << p.countSeconds
                << ',' << p.pitchCountSeconds << ",0,0,0,0\n";
          if (!expectRecords) okay = okay && p.countSeconds == 0 && p.pitchCountSeconds == 0;
        }
        for (std::size_t j = 0; j < R::SpectralBins; ++j)
          trace << stage << ',' << i << ",rate," << j << ',' << rate.binRatePerS[j]
                << ',' << rate.binFraction[j] << ",0,0,0,0\n";
      }
      for (int j = 0; j < rowSize; ++j) {
        const int index = i*rowSize+j;
        const bool measuredBranch = j / (rowSize/2) == branchIndex;
        const double g = !measuredBranch || crossing ? 0.0 :
            spectral ? rate.binRatePerS[j % R::SpectralBins] : rate.integratedRatePerS;
        // Keeping exact zeros and zero-rate bins is part of the owner
        // contract. For active bins evaluate the independently expressed
        // exponential map against the actual published readback.
        const long double exponent = static_cast<long double>(g)*dt;
        const double expected = static_cast<double>(before[index]*std::exp(exponent));
        const double allowance = eps * before[index];
        okay = okay && (g == 0 || before[index] == 0 ?
            after[index] == before[index] : std::fabs(after[index]-expected) <= allowance);
        drive += static_cast<long double>(after[index]) - before[index];
        if (i == center)
          trace << stage << ',' << i << ",energy," << j << ',' << after[index] << ','
                << before[index] << ',' << expected << ',' << g << ',' << allowance << ",0\n";
      }
    }
    okay = okay && std::fabs(drive-diagnostic.appliedMagneticJ) <= eps &&
        (!crossing || after == before);
    trace << stage << ',' << center << ",ledger," << globalRecords << ','
          << diagnostic.appliedMagneticJ << ',' << drive << ',' << PIC::ThisThread << ",0,0,0\n";
    return after;
  };

  const auto first = step(0,in.dt,true,false);
  if (admission != AdmissionControl::None) {
    const bool refused = ScoreAdmissionRefusal(admission,line,spectral,in.dt,diagnostic,trace,result);
    okay = okay && refused;
  }
  // Delete through the actual field-line lists after migration. Keep the
  // diagnostic selected so the empty next step exercises queue retirement.
  for (int i = 0; i < count; ++i) {
    auto* row = line.GetSegment(i);
    if (row->Thread == PIC::ThisThread)
      while (row->FirstParticleIndex >= 0)
        PB::DeleteParticle(row->FirstParticleIndex,row->FirstParticleIndex);
  }
  okay = okay && PB::GetAllPartNum() == 0;
  diagnostic.certifiedOrbits.clear();
  if (admission == AdmissionControl::None) {
    if (history) diagnostic.frozenRates = diagnostic.rates;
    const auto second = step(1,history ? 0.25*(in.historyTime-in.dt) : in.dt,false,history);
    if (history) step(2,0.75*(in.historyTime-in.dt),false,true);
    else okay = okay && first == second && diagnostic.appliedMagneticJ == 0;
  }
  if (crossing || (spectral && offResonance)) okay = okay && initial == first;

  const auto payload = trace.str();
  Output::ArtifactMetadata metadata;
  metadata.schemaVersion = "srcsep-b8-native-trace-v1";
  metadata.recordCount = std::count(payload.begin(),payload.end(),'\n')-1;
  metadata.configurationFingerprint = Background::CurrentConfigurationFingerprint();
  const std::string artifact = "b8-trace-rank-"+std::to_string(PIC::ThisThread)+".csv";
  const auto written = Output::WriteTransactional(context.artifactDirectory,artifact,payload,metadata);
  if (!All(written.status.ok())) {
    result.message = "cannot save B8 native evidence";
    return result;
  }
  result.artifacts.push_back(context.artifactDirectory+"/"+artifact);
  result.configuration = {spectral ? "representation=wave-number-resolved" : "representation=integrated",
      "fixture="+in.experiment,"source=controlled-signed-eq10;particle-payment=disabled"};
  result.metrics.push_back({"accepted_intervals",double(recordCount),double(expectedRecords),">=","count"});
  result.status = All(okay) ? Status::Pass : Status::Fail;
  if (admission != AdmissionControl::None)
    result.message = result.status == Status::Pass ?
        "native B8 admission returned the typed refusal and preserved the published wave state" :
        "native B8 admission accepted an invalid record, changed wave state or lost the refusal";
  else result.message = result.status == Status::Pass ?
      "native B8 exposure, magnetic-energy map, owner publication and empty-source checks passed" :
      "native B8 exposure, magnetic-energy map, owner publication or empty-source check failed";
  return result;
}

}  // namespace

Descriptor B8NativeDescriptor() {
  Descriptor descriptor;
  descriptor.id = "B8N01";
  descriptor.name = "Legacy two-wave signed particle-driven rates";
  descriptor.group = "legacy-two-wave-native";
  descriptor.description =
      "Trace certified proton exposure through native FTE-Dmumu, Eq. (10), and wave owner publication.";
  descriptor.initialization = InitializationLevel::NativeStorage;
  descriptor.runtime = RuntimeClass::Extended;
  descriptor.tags = {"native-process-exclusive"};
  descriptor.seedCapability = SeedCapability::FixedContract;
  descriptor.repeatSupported = false;
  descriptor.seedPolicy = "fixed deterministic quadrature cohort and native accepted interval identities";
  descriptor.stateIsolation = "one selected host callback per fresh process with explicit B8 input";
  descriptor.supportedBuildModes = "stationary analytic CPU line; native integrated and resolved legacy owners";
  descriptor.callback = RunNative;
  return descriptor;
}

} }
