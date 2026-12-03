#include "sep_b6_native_validation.h"

#include "../coefficient_providers.h"
#include "../physics_checkpoint.h"
#include "../physics_checkpoint_state.h"
#include "../sep.h"
#include "../transport_common.h"
#include "../turbulence_production_adapter.h"
#include "sep_background_runtime.h"
#include "sep_run_configuration.h"
#include "sep_source_lifecycle.h"
#include "sep_transactional_output.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

void amps_time_step();

namespace SEP { namespace Testing {
namespace {
namespace A = Transport::PICAdapter;
namespace C = Transport::Coefficient;
namespace FL = PIC::FieldLine;
namespace PB = PIC::ParticleBuffer;
namespace W = AlfvenTurbulence_Kolmogorov;
namespace SW = W::WaveNumberResolved;

struct Input {
  bool amplifiedExchange = false;
  bool crossing = false;
  bool noReplay = false;
  int sameBin = -1;
  int direction = 0;
  double field = 0, density = 0, volume = 0, speed = 0;
  double count = 0, epsilon = 0, va = 0, initialJ = 0, dt = 0, toleranceJ = 0;
  double kMin = 0, kMax = 0, candidateRate = 0, candidateMass = 0, candidateCharge = 0;
  std::vector<double> fractions;
  std::string restartRole, checkpoint;
};

bool All(bool accepted) {
  const int local = accepted ? 1 : 0;
  int global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MIN, MPI_GLOBAL_COMMUNICATOR);
  return global != 0;
}

bool ReadInput(const std::string& path, Input& values, bool restart) {
  // Both modes consume the same reference bundle. The runner verifies its
  // digest and exports round-trippable decimals, including exact zero bins.
  std::ifstream input(path);
  std::string header, purpose, extra;
  int bins = 0;
  if (!(input >> header >> purpose) || header != (restart?"srcsep-b10-history-v1":"srcsep-b6-native-v2"))
    return false;
  if (purpose == "resolved-same-bin") {
    if (!(input >> values.sameBin) || values.sameBin < 0 || values.sameBin >= W::IsotropicSEP::NK)
      return false;
  } else if (purpose != "source" && purpose != "integrated-exchange" &&
             purpose != "integrated-crossing" && purpose != "no-replay") return false;
  if (!(input >> values.direction >> values.field >> values.density
        >> values.volume >> values.speed >> values.count >> values.epsilon
        >> values.va >> values.initialJ >> values.dt >> values.toleranceJ
        >> values.kMin >> values.kMax >> values.candidateRate
        >> values.candidateMass >> values.candidateCharge >> bins) ||
      bins != W::IsotropicSEP::NK ||
      (values.direction != 1 && values.direction != -1)) return false;
  values.amplifiedExchange = purpose == "integrated-exchange";
  values.crossing = purpose == "integrated-crossing";
  values.noReplay = purpose == "no-replay";
  for (double x : {values.field, values.density, values.volume, values.speed, values.count,
                   values.epsilon, values.va, values.initialJ, values.dt, values.toleranceJ,
                   values.kMin, values.kMax, values.candidateMass, values.candidateCharge})
    if (!(x > 0) || !std::isfinite(x)) return false;
  if (values.speed >= SpeedOfLight || values.va >= SpeedOfLight ||
      values.epsilon >= 1 || values.kMin != W::IsotropicSEP::K_MIN ||
      values.kMax != W::IsotropicSEP::K_MAX ||
      !std::isfinite(values.candidateRate) || values.candidateRate*values.direction <= 0)
    return false;
  values.fractions.resize(bins);
  for (double& value : values.fractions)
    if (!(input >> value) || !std::isfinite(value) || value < 0.0) return false;
  if(restart && (!values.noReplay || !(input>>values.restartRole>>values.checkpoint) ||
      (values.restartRole!="continuous" && values.restartRole!="write" && values.restartRole!="resume")))
    return false;
  return !(input >> extra) &&
      std::abs(std::accumulate(values.fractions.begin(), values.fractions.end(), 0.0)-1.0) < 1e-14;
}

struct Probe {
  std::vector<A::CouplingRecord> records;
  std::array<std::vector<double>, 2> reduced;
  std::array<std::vector<double>, 2> adjacentReduced;
  FL::cFieldLineSegment* cell = nullptr;
  FL::cFieldLineSegment* adjacent = nullptr;
  int segmentId = -1;
  double mass = 0;
  double gyro = 0, kMin = 0, logStep = 0, legacyVA = 0;
  double fixedMomentum = 0;
  bool spectral = false;
  std::array<std::vector<long>,2> recipientBins;
  std::array<int,2> integratedRecipients{};
  std::array<double,2> representedRestJ{};
  double allRestJ = 0;
  std::vector<double> diffusion;
  long double beforeExchange = 0;
  unsigned reductionCalls = 0;
  bool observeEmptySource = false;
  int nonzeroReducedBins = 0;
  std::string error;
};

Probe* active = nullptr;

// Decode the actual particle buffer in the host plasma frame. The identity
// K = m*gamma^2*v^2/(gamma+1) avoids subtracting the rest energy.
long double ParticleK(const Probe& probe, FL::cFieldLineSegment* cell) {
  if (!cell || cell->Thread != PIC::ThisThread) return 0;
  long double total = 0;
  for (long p = cell->FirstParticleIndex; p >= 0; p = PB::GetNext(p)) {
    const long double v = std::hypot(static_cast<long double>(PB::GetVParallel(p)),
                                    static_cast<long double>(PB::GetVNormal(p)));
    const long double g = 1/std::sqrt(1-std::pow(v/SpeedOfLight, 2));
    const long double weight = PIC::ParticleWeightTimeStep::GlobalParticleWeight[PB::GetI(p)] *
                               PB::GetIndividualStatWeightCorrection(p);
    total += weight*probe.mass*g*g*v*v/(g+1);
  }
  return total;
}

void Record(const A::CouplingRecord& value) { active->records.push_back(value); }

int NonzeroStreamingBins() {
  int count = 0;
  for (int i = 0; i < FL::nFieldLine; ++i) {
    for (auto* segment = FL::FieldLinesAll[i].GetFirstSegment();
         segment; segment = segment->GetNext()) {
      for (auto* datum : {&W::G_plus_streaming, &W::G_minus_streaming}) {
        const double* bins = segment->GetDatum_ptr(*datum);
        if (!bins) return 1;
        count += std::count_if(bins, bins+datum->length, [](double g) { return g != 0.0; });
      }
    }
  }
  return count;
}

void AfterReduction() {
  // G is the raw native source buffer. Its historical SI normalization is
  // unresolved. The signed/bin witness exercises the contribution before
  // the manager clears it and leaves absolute physical scoring to B8.
  ++active->reductionCalls;
  if (active->observeEmptySource) active->nonzeroReducedBins = NonzeroStreamingBins();
  active->beforeExchange = ParticleK(*active,active->cell)+ParticleK(*active,active->adjacent);
  active->integratedRecipients = {};
  active->representedRestJ = {};
  active->allRestJ = 0;
  for (unsigned branch = 0; branch < 2; ++branch) {
    auto& datum = branch ? W::G_minus_streaming : W::G_plus_streaming;
    const double* source = active->cell->GetDatum_ptr(datum);
    active->reduced[branch].assign(source, source + datum.length);
    if (active->adjacent) {
      const double* neighbor = active->adjacent->GetDatum_ptr(datum);
      active->adjacentReduced[branch].assign(neighbor,neighbor+datum.length);
    }
    active->recipientBins[branch].clear();
  }
  for (auto* cell : {active->cell,active->adjacent}) {
    if (!cell || cell->Thread != PIC::ThisThread) continue;
    for (long p = cell->FirstParticleIndex; p >= 0; p = PB::GetNext(p)) {
      const double parallel = PB::GetVParallel(p);
      const double weight = PIC::ParticleWeightTimeStep::GlobalParticleWeight[PB::GetI(p)] *
                            PB::GetIndividualStatWeightCorrection(p);
      const double restJ = weight*active->mass*SpeedOfLight*SpeedOfLight;
      active->allRestJ += restJ;
      if (parallel == 0) continue;
      const int branch = parallel < 0 ? 0 : 1;
      if (!active->spectral) {
        // The integrated law chooses the end-of-move pitch hemisphere without
        // a k-bin test. This two-node fixture admits only a single recipient
        // when judging its payment. Check its momentum and weight domain before
        // using w m c² to measure the resolution of the conversion through gamma.
        const double speed = std::hypot(parallel,PB::GetVNormal(p));
        const double momentum = active->mass*speed/std::sqrt(1-std::pow(speed/SpeedOfLight,2));
        const double mu = parallel/speed;
        const double resonanceWeight = weight*momentum*momentum*mu*
            (parallel + (parallel < 0 ? -1 : 1)*active->legacyVA);
        if (momentum >= W::IsotropicSEP::P_MIN && momentum <= W::IsotropicSEP::P_MAX &&
            std::abs(resonanceWeight) >= 1e-30) {
          ++active->integratedRecipients[branch];
          active->representedRestJ[branch] += restJ;
        }
        continue;
      }
      // The historical spectral recipient law uses the *end-of-move*
      // plasma-frame parallel speed and k_r=Omega/|v_parallel|. It
      // omits the phase-speed and relativistic terms used for deposition.
      const double k = active->gyro/std::abs(parallel);
      const long bin = std::lround(std::log(k/active->kMin)/active->logStep);
      active->recipientBins[branch].push_back(bin);
    }
  }
}

long NoInjection() { return 0; }

void ObserveDeparture(const A::ParticleContext& context) {
  // Query the same production provider at identical p and mu on both
  // departures. The Jokipii coefficient is linear in delta B^2=2*mu0*E_B/V
  // at fixed phase space. This isolates publication from pitch diffusion.
  A::LocalBackground background;
  const auto status = A::EvaluateLocalBackground(context, &background);
  if (status.ok()) {
    const A::PICPitchAngleDiffusionProvider reader(context, background.identity);
    const auto coefficient = reader.Evaluate(0.0, active->fixedMomentum, 0.55);
    if (coefficient.status.ok() && coefficient.dMuMuPerS > 0) {
      active->diffusion.push_back(coefficient.dMuMuPerS);
    } else active->error = "invalid B6 departure coefficient: "+coefficient.status.message;
  } else active->error = status.message;
}

struct Callbacks {
  decltype(PIC::BC::UserDefinedParticleInjectionFunction) injection =
      PIC::BC::UserDefinedParticleInjectionFunction;
  ~Callbacks() {
    const auto cleared = A::SetDiagnosticWaveObservers(nullptr, nullptr, nullptr);
    if (!cleared.ok()) std::terminate();
    PIC::BC::UserDefinedParticleInjectionFunction = injection;
    active = nullptr;
  }
};

std::array<double,2> Branches(FL::cFieldLineSegment* cell) {
  const double* e = cell->GetDatum_ptr(W::CellIntegratedWaveEnergy);
  return {{e[0], e[1]}};
}

double Sum(const std::array<double,2>& energies) { return energies[0]+energies[1]; }

std::vector<double> CopyWaveEnergies(FL::cFieldLine& line, bool spectral) {
  std::vector<double> values;
  for (auto* segment = line.GetFirstSegment(); segment; segment = segment->GetNext()) {
    const auto branches = Branches(segment);
    values.insert(values.end(), branches.begin(), branches.end());
    if (spectral) {
      const double* bins = segment->GetDatum_ptr(SW::SpectralWaveEnergy);
      values.insert(values.end(), bins, bins+SW::SpectralWaveEnergy.length);
    }
  }
  return values;
}

bool ObserveHistorical(const std::string& label, FL::cFieldLine& line, bool spectral) {
  const auto path=GetExecutionContext().artifactDirectory+"/b10-"+label+"-"+
      std::to_string(PIC::ThisThread)+".txt";
  std::ofstream out(path);
  out<<std::setprecision(std::numeric_limits<double>::max_digits10)
     <<Background::SimulationTimeSeconds()<<' '<<PB::GetAllPartNum()<<'\n';
  for(double energy:CopyWaveEnergies(line,spectral))out<<energy<<'\n';
  const auto& ledger=Turbulence::PICAdapter::LastStepLedger();
  out<<ledger.particleExchangeJ<<' '<<ledger.shockSourceJ<<' '<<ledger.boundaryExchangeJ<<'\n';
  // The integrated reservoir stores magnetic J. The resolved cache stores
  // J/m^3 per bin and the cap multiplies by its current volume. Each lives
  // on the last segment's owner even when the published waves are replicas.
  for(const auto& cache:{W::CaptureIntegratedBoundaryCache(),SW::CaptureSpectralBoundaryCache()}) {
    out<<cache.lineCount<<' '<<cache.components;
    for(char set:cache.isSet)out<<' '<<static_cast<int>(set);
    for(double energy:cache.values)out<<' '<<energy;
    for(const auto& bins:cache.spectra)for(double value:bins)out<<' '<<value;
    out<<'\n';
  }
  out.close();
  return out.good();
}

bool RunEmptySourceStep(FL::cFieldLine& line, Probe& probe, double endEpochS,
                        std::ostream& trace, Result& result,const Input& in) {
  // The first step has joined its workers and consumed a nonzero source.
  // Remove the fixture cohort through the native list and particle-buffer
  // API. Coupling stays on and injection and other wave work stay off. In
  // the second real host step, the fresh source and exchange must be zero.
  int removed = 0;
  if (probe.cell->Thread == PIC::ThisThread) {
    auto& head = probe.cell->FirstParticleIndex;
    while (head >= 0) {
      PB::DeleteParticle(head, head);
      ++removed;
    }
  }
  int removedTotal = 0;
  MPI_Allreduce(&removed, &removedTotal, 1, MPI_INT, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  const bool resumed=in.restartRole=="resume";
  if (!All(removedTotal == (resumed?0:2) && PB::GetAllPartNum() == 0 && A::PendingWaveContributionsEmpty()))
    return false;

  if(!in.restartRole.empty()&&!resumed) {
    if(!All(ObserveHistorical("cut",line,probe.spectral)))return false;
    if(in.restartRole=="write") {
      const auto status=PhysicsCheckpoint::SaveCollective(in.checkpoint,1);
      if(!status.ok()) {probe.error=status.message;return false;}
      if(!All(ObserveHistorical("after-save",line,probe.spectral)))return false;
    }
  }
  probe.records.clear();
  probe.reductionCalls = 0;
  probe.observeEmptySource = true;
  const auto before = CopyWaveEnergies(line, probe.spectral);
  amps_time_step();
  const auto& ledger = Turbulence::PICAdapter::LastStepLedger();
  const bool unchanged = CopyWaveEnergies(line, probe.spectral) == before;
  if(!in.restartRole.empty()&&!All(ObserveHistorical("final",line,probe.spectral)))return false;
  const int localRecords = static_cast<int>(probe.records.size());
  int records = 0, nonzeroBins = 0;
  MPI_Allreduce(&localRecords, &records, 1, MPI_INT, MPI_SUM, MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&probe.nonzeroReducedBins, &nonzeroBins, 1, MPI_INT, MPI_MAX, MPI_GLOBAL_COMMUNICATOR);
  trace << "1,empty-source," << PIC::ThisThread << ",0," << probe.nonzeroReducedBins << ','
        << localRecords << ',' << ledger.particleExchangeJ << ',' << unchanged << ','
        << probe.reductionCalls << ",\n";
  result.metrics.push_back({"empty_step_mover_records", static_cast<double>(records), 0, "=", "count"});
  result.metrics.push_back({"empty_step_nonzero_reduced_bins", static_cast<double>(nonzeroBins), 0, "=", "count"});
  result.metrics.push_back({"empty_step_stage_exchange_j", ledger.particleExchangeJ, 0, "=", "magnetic J"});
  return All(records == 0 && probe.reductionCalls == 1 && nonzeroBins == 0 && unchanged &&
      ledger.particleExchangeJ == 0.0 && ledger.shockSourceJ == 0.0 && ledger.boundaryExchangeJ == 0.0 &&
      ledger.advectionFaceUpdates == 0 && PB::GetAllPartNum() == 0 && A::PendingWaveContributionsEmpty() &&
      Background::SimulationTimeSeconds() == endEpochS);
}

Result RunNative(bool restart) {
  Result result;
  const auto context = GetExecutionContext();
  if (context.inputPath.empty()) {
    result.status = Status::Skip;
    result.message = "requires the explicit B6 slab bundle and isolated native runner";
    return result;
  }
  result.status = Status::Error;
  Input in;
  if (!All(ReadInput(context.inputPath, in, restart) && !context.artifactDirectory.empty())) {
    result.message = "invalid B6 seed bundle or absent artifact destination";
    return result;
  }
  const bool spectral = SW::IsActive();
  const bool resumed=in.restartRole=="resume";
  const bool sameBin = in.sameBin >= 0;
  if (sameBin && (!spectral || in.fractions[in.sameBin] == 0)) {
    result.message = "same-bin witness requires a populated native spectral bin";
    return result;
  }
  if (in.amplifiedExchange && spectral) {
    result.message = "the amplified exchange fixture requires integrated wave storage";
    return result;
  }
  if (in.crossing && (spectral || PIC::nTotalThreads != 1 || in.direction != -1)) {
    result.message = "B6 crossing witness requires the backward integrated branch on one rank";
    return result;
  }
  // The amplified fixture must remain inside the Jokipii provider domain.
  // E_B is magnetic energy, so delta B²/B² = 2*mu0*E_B/(V*B²).
  if (in.amplifiedExchange && 2*VacuumPermeability*in.initialJ >= in.volume*in.field*in.field) {
    result.message = "the amplified seed exceeds the native coefficient amplitude domain";
    return result;
  }
  if (!All(Background::ConfiguredProvider() == Background::Provider::Analytic &&
           A::CurrentRunPurpose() == A::RunPurpose::ControlledDiagnostic &&
           FL::nFieldLine == 1 && PIC::nTotalSpecies == 1 && PB::GetAllPartNum() == 0 &&
           W::ActiveFlag && W::ParticleCouplingMode &&
#ifdef _OPENMP
           omp_get_max_threads() == 1 &&
#endif
           A::PendingWaveContributionsEmpty())) {
    result.message = "B6 requires a fresh one-line/one-species analytic diagnostic, coupling on, and one worker";
    return result;
  }

  // This descriptor is process-exclusive: PIC::TimeStep owns private
  // history. The fixture installs a stationary material map with actual
  // zero plasma velocity. The host still owns real particle time/reduction.
  auto& line = FL::FieldLinesAll[0];
  const int segments = line.GetTotalSegmentNumber();
  if (!All(segments >= 3 && !line.ExternallyManagedGeometry)) {
    result.message = "fixture requires an interior segment and unclaimed geometry";
    return result;
  }
  Probe probe;
  probe.spectral = spectral;
  probe.legacyVA = in.field/std::sqrt(VacuumPermeability*in.density*W::IsotropicSEP::M);
  probe.segmentId = segments/2;
  probe.cell = line.GetSegment(probe.segmentId);
  if (in.crossing) {
    if (probe.segmentId+1 >= segments-1) {
      result.message = "B6 crossing witness requires two consecutive interior cells";
      return result;
    }
    probe.adjacent = line.GetSegment(probe.segmentId+1);
  }
  const double length = probe.cell->GetLength();
  if (!All(std::isfinite(length) && in.speed*in.dt*2 < 0.25*length)) {
    result.message = "fixture trajectories cannot stay in the chosen interior segment";
    return result;
  }
  const double epoch = Background::SimulationTimeSeconds();
  auto configuration = Run::Active().get();
  // A B6 source-only witness does not advect, reflect, or cascade the
  // waves, nor inject new particles or waves. The native legacy manager
  // still evaluates its own resonance, transfers and bounds; the signed
  // reference rate in the bundle is used only by the assertion below.
  configuration.populationControl.minimumParticlesPerCell = 0;
  configuration.populationControl.maximumParticlesPerCell = 100000;
  configuration.mergeMinimum.value = configuration.populationControl.minimumParticlesPerCell;
  configuration.mergeMaximum.value = configuration.populationControl.maximumParticlesPerCell;
  configuration.turbulence.advectionEnabled = false;
  configuration.turbulence.reflectionEnabled = false;
  configuration.turbulence.cascadeEnabled = false;
  configuration.turbulence.shockInjectionEnabled = false;
  configuration.coefficients.source = C::SourceMode::SelfConsistent;
  configuration.coefficients.amplitudePolicy = C::TurbulenceAmplitudePolicy::Reject;
  configuration.coefficients.pitchAngle = C::PitchAngleKind::Jokipii1966;
  configuration.coefficients.spatial = C::SpatialKind::FromPitchAngle;
  configuration.coefficients.meanFreePath = C::MeanFreePathKind::FromSpatial;
  configuration.coefficients.spectrum.kMinAtReferencePerM = in.kMin;
  configuration.coefficients.spectrum.kMaxAtReferencePerM = in.kMax;
  configuration.coefficients.spectrum.kMinRadialExponent = 0;
  configuration.coefficients.spectrum.kMaxRadialExponent = 0;
  auto installed = Run::InstallActive(configuration);
  if (installed.ok()) installed = C::SetActiveConfiguration(configuration.coefficients);
  if (installed.ok()) installed = Turbulence::SetActiveConfiguration(configuration.turbulence);
  if (!All(installed.ok())) {
    result.message = installed.ok() ? "B6 configuration rejected by a peer" : installed.message;
    return result;
  }
  Mover::SelectProductionMover(Mover::ProductionMover::FocusedTransportDiffusion);
  AccountAdiabaticCoolingFlag = false;
  PIC::ParticleWeightTimeStep::GlobalTimeStep[0] = in.dt;
  PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized = true;
  PIC::ParticleWeightTimeStep::GlobalParticleWeight[0] = in.count;
  probe.mass = PIC::MolecularData::GetMass(0);
  probe.gyro = W::IsotropicSEP::Q*in.field/W::IsotropicSEP::M;
  probe.kMin = in.kMin;
  probe.logStep = std::log(in.kMax/in.kMin)/(in.fractions.size()-1);
  const double charge = PIC::MolecularData::GetElectricCharge(0);
  probe.fixedMomentum = probe.mass*in.speed/std::sqrt(1-std::pow(in.speed/SpeedOfLight, 2));
  Background::SnapshotStore::Instance().ResetForTests();

  double field[3], zero[3]{};
  probe.cell->GetDir(field);
  for (double& component : field) component *= in.field;
  for (auto* vertex = line.GetFirstVertex(); vertex; vertex = vertex->GetNext()) {
    vertex->SetMagneticField(field);
    vertex->SetPlasmaDensity(in.density);
    vertex->SetPlasmaVelocity(zero);
  }
  // Set Phi=|B| V/L on native geometry. Its SI volume accessor gives the
  // reference V in the scored segment and positive volumes elsewhere.
  FieldLine::FluxTubeGeometry::SetMagneticFluxWb(0, in.field*in.volume/length,
                                               "B6 static homogeneous source fixture", epoch);
  const auto ownership = line.RegisterGeometryOwner(restart?"b10-stationary-source":"b6-stationary-source", epoch);
  if (!All(ownership.ok())) {
    result.message = "could not register stationary B6 geometry";
    return result;
  }
  const auto sourceLayout=SourceLifecycle::InitializeFreshDiagnosticLayout();
  if (!All(sourceLayout.ok())) {
    result.message = sourceLayout.ok() ? "B6 source layout rejected by a peer" : sourceLayout.message;
    return result;
  }
  if(restart)PIC::SamplingMode=_DISABLED_SAMPLING_MODE_;

  const int branch = in.direction < 0 ? 1 : 0;
  auto* last = line.GetSegment(segments-1);
  if(!resumed) {
  // Start with an explicit nonzero native backward reservoir. Capture it
  // before exact interior seeding, as the standalone driver does. The
  // interior stage and assertion never overwrite the last segment.
  for (int i = 0; i < segments; ++i) {
    auto* cell = line.GetSegment(i);
    for (auto* datum : {&W::G_plus_streaming, &W::G_minus_streaming})
      std::fill_n(cell->GetDatum_ptr(*datum), datum->length, 0.0);
    double* energy = cell->GetDatum_ptr(W::CellIntegratedWaveEnergy);
    energy[0] = 0;
    energy[1] = cell == last ? in.initialJ : 0;
  }
  if (spectral) {
    SW::InitializeSpectrumFromIntegratedEnergy(W::CellIntegratedWaveEnergy);
    SW::ResetRightBoundarySpectrumInitialCondition();
    SW::CaptureRightBoundarySpectrumInitialCondition();
    SW::EnforceRightBoundarySpectrumInitialCondition();
  } else {
    W::ResetRightBoundaryEminusInitialCondition();
    W::CaptureRightBoundaryEminusInitialCondition(W::CellIntegratedWaveEnergy);
  }

  if (probe.cell->Thread == PIC::ThisThread) {
    double* energy = probe.cell->GetDatum_ptr(W::CellIntegratedWaveEnergy);
    energy[branch] = in.initialJ;
    if (probe.adjacent) probe.adjacent->GetDatum_ptr(W::CellIntegratedWaveEnergy)[branch] = in.initialJ;
    if (spectral) {
      double* spectrum = probe.cell->GetDatum_ptr(SW::SpectralWaveEnergy);
      for (std::size_t i = 0; i < in.fractions.size(); ++i)
        spectrum[branch*in.fractions.size()+i] = in.initialJ*in.fractions[i];
    }

    // ±1/sqrt(3) integrate number and the first pitch moment for the
    // wave-frame angular law (1+sigma*epsilon*mu)/2. Here mu is branch-
    // oriented, v'_parallel=sigma*v0*mu, and U=sigma*v_A. In the plasma
    // frame v_parallel=(v'_parallel+U)/(1+U*v'_parallel/c²) and
    // v_perp=v'_perp/[gamma_U*(1+U*v'_parallel/c²)] in m/s.
    // Keep the executable species alongside the analytic fixture constants
    // in the receipt. This bounded witness tests source routing and sign.
    for (int sign : {-1, 1}) {
      const double mu = sign/std::sqrt(3.0);
      const double u = in.direction*in.va;
      const double parallel = in.direction*in.speed*mu;
      const double boost = 1 + u*parallel/(SpeedOfLight*SpeedOfLight);
      const long p = PB::GetNewParticle(probe.cell->FirstParticleIndex);
      PB::SetI(0,p);
      PB::SetFieldLineId(0,p);
      // The native crossing starts the positive field-aligned node one
      // quarter of its unperturbed host step from the interior face.
      // Its measured endpoints determine the split after actual scattering.
      const double plasmaParallel = (parallel+u)/boost;
      const double offset = in.crossing && plasmaParallel > 0 ?
          1-0.25*plasmaParallel*in.dt/length : 0.5;
      PB::SetFieldLineCoord(probe.segmentId+offset,p);
      // The same-bin diagnostic uses the §3 historical orbit in the
      // plasma frame. Its |v_parallel|=v/2 gives k_r=Omega/|v_parallel|
      // at the selected bin center. The deposition formula's gamma and
      // phase-speed corrections must still leave k_d in that same bin.
      PB::SetVParallel(sameBin ? 0.5*in.speed*sign : (parallel+u)/boost,p);
      PB::SetVNormal(sameBin ? 0.5*in.speed*std::sqrt(3.0) :
          in.speed*std::sqrt((1-mu*mu)*(1-std::pow(u/SpeedOfLight,2)))/boost,p);
      PB::SetIndividualStatWeightCorrection(0.5*(1+in.direction*in.epsilon*mu),p);
      double x[3];
      line.GetCartesian(x,PB::GetFieldLineCoord(p));
      PB::SetX(x,p);
      A::InitializeParticleTransportStateWithIdentity(p, UINT64_C(6100)+(sign+1)/2);
    }
  }
  if (spectral) {
    FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
    SW::UpdateIntegratedEnergyFromSpectrum(W::CellIntegratedWaveEnergy);
  }
  FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
  // Publish the initial coefficient view using the same magnetic-J density
  // definition that the production adapter regenerates on its first step.
  for (int i = 0; i < segments; ++i) {
    auto* cell = line.GetSegment(i);
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    const auto e = Branches(cell);
    double* d = cell->GetDatum_ptr(W::WaveEnergyDensity);
    d[0] = e[0]/volume;
    d[1] = e[1]/volume;
    d[2] = Sum(e) == 0 ? 0 : (e[0]-e[1])/Sum(e);
  }
  }

  auto initial = Branches(probe.cell);
  const auto boundary = Branches(last);
  bool okay = std::abs(initial[branch]-in.initialJ) <= in.toleranceJ && initial[1-branch] == 0;
  if (spectral) {
    const double* spectrum = probe.cell->GetDatum_ptr(SW::SpectralWaveEnergy);
    for (std::size_t i=0; i<in.fractions.size(); ++i)
      okay = okay && spectrum[branch*in.fractions.size()+i] == in.initialJ*in.fractions[i]
                 && spectrum[(1-branch)*in.fractions.size()+i] == 0;
  }
  if (!All(resumed||okay)) { result.message = "exact native B6 staged seed readback failed"; return result; }
  if(resumed)okay=true;
  // U=0 at all vertices requires all nine entries of grad(U) to vanish.
  // Select the existing controlled derivative path explicitly. The normal
  // Parker radial provider correctly refuses this stationary fixture.
  const A::ScopedVelocityGradientFixture velocityGradient(std::array<double,9>{});
  Callbacks callbacks;
  active = &probe;
  PIC::BC::UserDefinedParticleInjectionFunction = NoInjection;
  if (!All(A::SetDiagnosticWaveObservers(ObserveDeparture, Record, AfterReduction).ok())) {
    result.message = "could not install read-only B6 probes";
    return result;
  }
  if(resumed) {
    Background::PrepareSnapshotForParticleStep();
    std::uint64_t completed=0;
    const auto status=PhysicsCheckpoint::LoadCollective(in.checkpoint,&completed);
    if(!status.ok()||completed!=1) {
      result.message=status.ok()?"B10 historical cut has the wrong interval":status.message;
      return result;
    }
    if(!All(ObserveHistorical("loaded",line,spectral)))return result;
  }

  std::ostringstream trace;
  trace << std::setprecision(17) << "step,kind,id,branch_or_bin,value,operand1,operand2,operand3,operand4,operand5\n";
  double firstRaw = 0, firstD = 0, feedbackError = 0, signedRestore = 0;
  double firstSourceError = 0, secondSourceError = 0;
  double secondSourceExcess = 0, secondReuseResidual = 0;
  bool reductionOkay = true, ledgerOkay = true, exchangeOkay = true, feedbackSensitive = false;
  const int cellCount = probe.adjacent ? 2 : 1;
  std::vector<double> previous(cellCount*2*in.fractions.size());
  const double sourceTolerance = 256*std::numeric_limits<double>::epsilon();
  const double legacyVA = probe.legacyVA;
  const double omega = W::IsotropicSEP::Q*in.field/W::IsotropicSEP::M;
  const double pi = std::acos(-1.0);
  const double sourcePrefactor = pi*pi*pi*std::pow(omega/in.field,2)/(W::IsotropicSEP::DLNP*in.volume);
  int records = 0;
  for (int step = 0; !resumed && step < ((in.crossing || in.noReplay) ? 1 : 2); ++step) {
    const std::string metric = step == 0 ? "first_step_" : "second_step_";
    probe.records.clear();
    probe.diffusion.clear();
    probe.reductionCalls = 0;
    const auto before = Branches(probe.cell);
    const auto adjacentBefore = probe.adjacent ? Branches(probe.adjacent) : std::array<double,2>{};
    std::vector<double> beforeSpectrum;
    if (sameBin) {
      const double* bins = probe.cell->GetDatum_ptr(SW::SpectralWaveEnergy)+branch*in.fractions.size();
      beforeSpectrum.assign(bins,bins+in.fractions.size());
    }

    // The second step deliberately displaces the last cell from its cached
    // reservoir. No particles or transport touch it. Consequently its
    // signed pre/post change isolates an actual restore on this host path.
    if (step == 1 && last->Thread == PIC::ThisThread) {
      const double factor = in.direction > 0 ? 0.75 : 1.25;
      last->GetDatum_ptr(W::CellIntegratedWaveEnergy)[1] *= factor;
      if (spectral) {
        double* spectrum = last->GetDatum_ptr(SW::SpectralWaveEnergy);
        for (std::size_t i=0; i<in.fractions.size(); ++i)
          spectrum[in.fractions.size()+i] *= factor;
      }
    }
    if (step == 1) {
      if (spectral) FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
      FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
    }
    const auto rightBefore = Branches(last);
    amps_time_step();
    const auto rightAfter = Branches(last);
    const double magneticRestore = rightAfter[1]-rightBefore[1];
    const auto ledger = Turbulence::PICAdapter::LastStepLedger();

    const auto after = Branches(probe.cell);
    const auto adjacentAfter = probe.adjacent ? Branches(probe.adjacent) : std::array<double,2>{};
    const long double ownerDelta = ParticleK(probe,probe.cell)+ParticleK(probe,probe.adjacent)-probe.beforeExchange;
    long double particleDelta = 0;
    MPI_Allreduce(&ownerDelta,&particleDelta,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    const double delta = (after[branch]-before[branch])+(adjacentAfter[branch]-adjacentBefore[branch]);
    // The source-stage particle change is decoded after the mover and
    // before the wave manager, then again after the manager. With Q02
    // magnetic storage, a closed exchange must satisfy
    // Delta K_particles + 2*Delta E_B = 0 in total-energy joules.
    const double residual = static_cast<double>(particleDelta)+2*delta;
    const int localRecords = static_cast<int>(probe.records.size());
    int stepRecords = 0;
    MPI_Allreduce(&localRecords,&stepRecords,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    records += stepRecords;
    bool stepOK = stepRecords >= 2 && probe.reductionCalls == 1 &&
        probe.error.empty() && A::PendingWaveContributionsEmpty() &&
        after[1-branch] == 0 && rightAfter[0] == boundary[0] &&
        ledger.boundaryExchangeJ == 0 && ledger.advectionFaceUpdates == 0 &&
        Background::SimulationTimeSeconds() == epoch+(step+1)*in.dt;
    const auto& raw = probe.reduced[branch];
    const double rawSum = std::accumulate(raw.begin(),raw.end(),0.0);
    stepOK = stepOK && rawSum*in.direction < 0;
    int localRecipients = 0;
    for (long bin : probe.recipientBins[branch]) {
      if (bin>=0 && bin<static_cast<long>(raw.size()) && raw[bin]!=0 &&
          in.fractions[bin]>0) ++localRecipients;
      trace << step << ",recipient,0," << branch << ',' << bin << ",,,,,\n";
    }
    int recipients = 0;
    MPI_Allreduce(&localRecipients,&recipients,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (spectral) {
      result.metrics.push_back({metric+"same_bin_recipients",static_cast<double>(recipients),0,"reported","count"});
    } else {
      MPI_Allreduce(&probe.integratedRecipients[branch],&recipients,1,MPI_INT,MPI_SUM,
                    MPI_GLOBAL_COMMUNICATOR);
      result.metrics.push_back({metric+"branch_recipients",static_cast<double>(recipients),0,"reported","count"});
    }
    // The native velocity conversion rounds gamma near unity. An O(eps)
    // error in gamma gives a relative kinetic-energy error O(eps/(gamma-1)),
    // or O(eps*w*m*c²) in represented J. Require the nominal historical
    // payment |Delta E_B| to exceed 64 such roundoff units. For the isolated
    // integrated transfer this is a per-recipient check. With no spectral
    // recipient, use the whole cohort's rest energy as a conservative scale
    // and measure the wave change against its exactly zero particle payment.
    const double localRestJ = spectral ? probe.allRestJ : probe.representedRestJ[branch];
    double restJ = 0;
    MPI_Allreduce(&localRestJ,&restJ,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    const double eps = std::numeric_limits<double>::epsilon();
    const double roundoffJ = 64*eps*restJ;
    const bool resolved = restJ > 0 && std::abs(delta) > roundoffJ && (spectral || recipients == 1);
    if (sameBin) {
      const double* bins = probe.cell->GetDatum_ptr(SW::SpectralWaveEnergy)+branch*in.fractions.size();
      // Verify the unclamped historical update directly in magnetic J. The
      // exponent is 2 G dt and the increment uses expm1 to avoid cancellation.
      // All other bins must be bitwise stable in this source-only fixture.
      const double exponent = 2*raw[in.sameBin]*in.dt;
      const double expected = beforeSpectrum[in.sameBin]*std::expm1(exponent);
      const double binChange = bins[in.sameBin]-beforeSpectrum[in.sameBin];
      const double binTolerance = 16*eps*(bins[in.sameBin]+beforeSpectrum[in.sameBin]);
      exchangeOkay = exchangeOkay && recipients == 1 && std::abs(exponent) < 0.05 &&
          std::abs(binChange-expected) <= binTolerance;
      for (std::size_t j = 0; j < raw.size(); ++j)
        if (static_cast<int>(j) != in.sameBin)
          exchangeOkay = exchangeOkay && raw[j] == 0 && bins[j] == beforeSpectrum[j];
      trace << step << ",same-bin,0," << in.sameBin << ',' << binChange << ',' << expected
            << ',' << exponent << ',' << particleDelta << ',' << residual << ',' << roundoffJ << '\n';
      result.metrics.push_back({metric+"same_bin_magnetic_change_j",binChange,0,"reported","magnetic J"});
      result.metrics.push_back({metric+"same_bin_exponent",exponent,0,"reported","dimensionless"});
    }
    if (in.amplifiedExchange || sameBin) {
      // For a sole recipient the historical request is -Delta E_B. The
      // magnetic storage convention requires -2*Delta E_B for closure.
      // Require that the two hypotheses are numerically distinguishable.
      exchangeOkay = exchangeOkay && resolved && std::abs(particleDelta+delta) <= roundoffJ &&
          std::abs(residual) > roundoffJ;
    }
    result.metrics.push_back({metric+"legacy_magnetic_change",delta,0,"reported","magnetic J"});
    result.metrics.push_back({metric+"particle_kinetic_change",static_cast<double>(particleDelta),0,"reported","J"});
    result.metrics.push_back({metric+"exchange_resolved",resolved ? 1.0 : 0.0,
        (in.amplifiedExchange || sameBin) ? 1.0 : 0.0,(in.amplifiedExchange || sameBin) ? "=" : "reported","count"});
    result.metrics.push_back({metric+"particle_conversion_roundoff_bound",roundoffJ,0,"reported","J"});
    if (resolved) result.metrics.push_back({metric+"physical_ledger_residual",residual,0,"reported","J"});
    if (step == 0 && !sameBin && !in.crossing) {
      const double candidateDelta = in.initialJ*std::expm1(in.candidateRate*in.dt);
      result.metrics.push_back({"first_step_candidate_integrated_wave_change",candidateDelta,0,"reported","magnetic J"});
      result.metrics.push_back({"first_step_native_to_candidate_change_magnitude",std::abs(delta/candidateDelta),0,"reported","dimensionless"});
    }
    // In this source-only fixture the only whole-line changes are the
    // scored cell and the last-cell overwrite. Compare each rank's stage
    // ledger to those independent post-publication operands at both steps.
    // The bound includes roundoff in the pre/post subtraction as well as
    // a relative share of the exchange and overwrite magnitudes. The small
    // exchange is therefore resolvable even beside a stationary reservoir.
    const double expectedStage = delta+magneticRestore;
    const double stageBound = 8*eps*(Sum(before)+Sum(after)+Sum(adjacentBefore)+Sum(adjacentAfter)+
                                    Sum(rightBefore)+Sum(rightAfter)) +
                              64*eps*(std::abs(delta)+std::abs(magneticRestore));
    const double stageError = std::abs(ledger.particleExchangeJ-expectedStage);
    ledgerOkay = ledgerOkay && stageError <= stageBound;
    const bool ownsCell = probe.cell->Thread == PIC::ThisThread;
    std::array<double,2> localRoleError{{ownsCell ? stageError : 0.0, ownsCell ? 0.0 : stageError}};
    std::array<double,2> roleError{};
    MPI_Allreduce(localRoleError.data(),roleError.data(),2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    result.metrics.push_back({metric+"stage_ledger_owner_error",roleError[0],stageBound,"<=","magnetic J"});
    if (PIC::nTotalThreads > 1)
      result.metrics.push_back({metric+"stage_ledger_nonowner_error",roleError[1],stageBound,"<=","magnetic J"});
    trace << step << ",stage-ledger," << PIC::ThisThread << ',' << probe.cell->Thread << ','
          << ledger.particleExchangeJ << ',' << expectedStage << ',' << stageError << ','
          << stageBound << ',' << delta << ',' << magneticRestore << '\n';
    // Reconstruct the historical deposit from this step's mover intervals.
    // The pitch sign selects sigma, k_res = Omega/(gamma*|vpar-sigma*v_A|),
    // and geometric midpoints of the log-grid centers select j. Each
    // contribution is G[sigma,j] += pi^3*(Omega/B)^2*w*p^2*v/(Delta ln(p)*V)
    // * f_c*(vpar-sigma*v_A)/k_j, where p=gamma*m*v and f_c is the fraction
    // of the mover path spent in the cell. Reconstruct it independently
    // by intersecting the record with each of the two permitted cells.
    // This checks the implemented raw source and its MPI lifetime. The
    // historical units and the independent Eq. (10) rate are separate tests.
    std::array<double,2> exposures{{0,0}};
    int faceCrossings = 0;
    const auto gridSize = in.fractions.size();
    std::vector<double> localFresh(previous.size()), fresh(previous.size());
    for (const auto& record : probe.records) {
      const double parallel = record.midpointParallelVelocityMPerS;
      const int legacyBranch = parallel < 0 ? 0 : 1;
      const int sigma = legacyBranch == 0 ? 1 : -1;
      const double speed = std::hypot(parallel,record.midpointNormalVelocityMPerS);
      const double gamma = 1/std::sqrt(1-std::pow(speed/SpeedOfLight,2));
      const double relative = parallel-sigma*legacyVA;
      const double k = omega/(gamma*std::abs(relative));
      const auto& source = probe.reduced[legacyBranch];
      const long bin = std::lround(std::log(k/in.kMin)/std::log(in.kMax/in.kMin)*
                                   (in.fractions.size()-1));
      const int startCell = static_cast<int>(record.startCoordinate);
      const int endCell = static_cast<int>(record.finishCoordinate);
      const bool inside = k >= in.kMin && k <= in.kMax && bin >= 0 &&
          bin < static_cast<long>(source.size()) && record.pitchAngleResolved && !record.crossedBoundary &&
          std::min(startCell,endCell) >= probe.segmentId &&
          std::max(startCell,endCell) < probe.segmentId+cellCount && std::abs(record.signedPathM)>0;
      stepOK = stepOK && inside;
      if (inside) {
        if (startCell != endCell) ++faceCrossings;
        const double x0 = std::min(record.startCoordinate, record.finishCoordinate);
        const double x1 = std::max(record.startCoordinate, record.finishCoordinate);
        const double center = in.kMin*std::exp(bin*probe.logStep);
        const double momentum = gamma*W::IsotropicSEP::M*speed;
        double residenceSum = 0.0;
        for (int j=std::min(startCell,endCell); j<=std::max(startCell,endCell); ++j) {
          auto* cell = line.GetSegment(j);
          const double intersection = std::min(x1, j+1.0)-std::max(x0, static_cast<double>(j));
          if (intersection == 0) continue;
          const double fraction = std::min(1.0, cell->GetLength()*intersection/std::abs(record.signedPathM));
          residenceSum += fraction;
          const double volumeRatio = in.volume/FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
          const double deposit = sourcePrefactor*volumeRatio*record.statisticalWeight*momentum*momentum*
              speed*fraction*relative/center;
          // Keep this witness in the unclipped range of the historical source.
          if (!(momentum >= W::IsotropicSEP::P_MIN && momentum <= W::IsotropicSEP::P_MAX &&
                fraction > 0 && std::abs(2*deposit*record.dtS) < 0.05 && deposit*(-sigma) > 0))
            stepOK = false;
          else localFresh[((j-probe.segmentId)*2+legacyBranch)*gridSize+bin] += deposit;
          trace << step << ",record-source," << record.stableParticleId << ',' << bin << ','
                << deposit << ',' << record.signedPathM << ',' << fraction << ',' << momentum
                << ',' << center << ',' << legacyBranch << '\n';
          if (in.crossing)
            trace << step << ",cell-residence," << record.stableParticleId << ',' << j << ','
                  << fraction*record.dtS << ',' << fraction << ',' << record.dtS << ",,,\n";
        }
        if (in.crossing) {
          // Coordinates carry a large integer cell index. An O(eps*x)
          // endpoint rounding error is amplified by the small coordinate
          // displacement when taking the ratio of reconstructed path lengths.
          const double fractionBound = 32*eps*std::max(std::abs(x0),std::abs(x1))/(x1-x0);
          stepOK = stepOK && std::abs(residenceSum-1) <= fractionBound;
        }
      }
      if (record.stableParticleId == 6100 || record.stableParticleId == 6101)
        exposures[record.stableParticleId-6100] += record.dtS;
      else stepOK = false;
      trace << step << ",record," << record.stableParticleId << ',' << legacyBranch
            << ',' << record.statisticalWeight << ',' << record.dtS << ',' << record.startCoordinate
            << ',' << record.finishCoordinate << ',' << parallel << ',' << record.midpointNormalVelocityMPerS << '\n';
    }
    std::array<double,2> globalExposure{};
    MPI_Allreduce(exposures.data(),globalExposure.data(),2,MPI_DOUBLE,MPI_SUM,
                  MPI_GLOBAL_COMMUNICATOR);
    for (const double seconds : globalExposure)
      stepOK = stepOK && std::abs(seconds-in.dt) <= 16*std::numeric_limits<double>::epsilon()*in.dt;
    MPI_Allreduce(localFresh.data(),fresh.data(),static_cast<int>(fresh.size()),MPI_DOUBLE,
                  MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    double sourceError = 0;
    for (int j=0; j<cellCount; ++j) for (unsigned b=0; b<2; ++b) {
      const auto& cellRates = j ? probe.adjacentReduced : probe.reduced;
      if (cellRates[b].size() != gridSize) {
        reductionOkay = false;
        continue;
      }
      for (std::size_t i=0; i<gridSize; ++i) {
        const std::size_t index = (2*j+b)*gridSize+i;
        const double observed = cellRates[b][i];
        const double excess = observed-fresh[index];
        const double scale = std::max(std::abs(observed), std::abs(fresh[index]));
        if (scale > 0) sourceError = std::max(sourceError,std::abs(excess)/scale);
        const double reuseResidual = excess-previous[index];
        reductionOkay = reductionOkay && std::isfinite(observed) && std::isfinite(fresh[index]);
        if (observed != 0 || fresh[index] != 0 || previous[index] != 0)
          trace << step << ",source," << b << ',' << i << ',' << observed << ','
                << fresh[index] << ',' << excess << ',' << previous[index] << ','
                << reuseResidual << ',' << probe.segmentId+j << '\n';
        if (step == 0) previous[index] = observed;
        else {
          secondSourceExcess = std::max(secondSourceExcess,std::abs(excess));
          secondReuseResidual = std::max(secondReuseResidual,std::abs(reuseResidual));
        }
      }
    }
    if (in.crossing) {
      stepOK = stepOK && faceCrossings == 1 && adjacentAfter[branch] != adjacentBefore[branch];
      result.metrics.push_back({"native_interior_face_crossings",static_cast<double>(faceCrossings),1,"=","count"});
      result.metrics.push_back({"adjacent_cell_magnetic_change",adjacentAfter[branch]-adjacentBefore[branch],0,"reported","magnetic J"});
    }
    reductionOkay = reductionOkay && sourceError <= sourceTolerance;
    (step == 0 ? firstSourceError : secondSourceError) = sourceError;

    double d = 0;
    const double localD = probe.diffusion.empty() ? 0 : probe.diffusion.front();
    MPI_Allreduce(&localD,&d,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (step == 0) {
      firstD = d;
      firstRaw = rawSum;
      // Resolved growth with an empty recipient bin is suppressed by the
      // manager's loss-capacity check. Damping can still change the wave
      // without paying a particle. Both are useful native discrepancies.
      const bool blockedGrowth = spectral && in.direction < 0 && recipients == 0;
      stepOK = stepOK && d > 0 &&
          (blockedGrowth ? delta == 0 : delta*in.candidateRate < 0) &&
          std::abs(magneticRestore) <= in.toleranceJ;
    } else if (firstD > 0) {
      const double expectedRatio = Sum(before)/Sum(initial);
      feedbackError = std::abs(d/firstD-expectedRatio);
      feedbackSensitive = std::abs(expectedRatio-1) > 64*eps;
      // A balanced or blocked source is a zero-change control. Only an
      // actual change large enough to reject the stale ratio of one tests
      // publication sensitivity at fixed probe momentum and pitch.
      stepOK = stepOK && feedbackError <= 32*eps && (feedbackSensitive || (spectral && in.direction < 0));
      signedRestore = 2*magneticRestore;
      stepOK = stepOK && (spectral ? magneticRestore*in.direction > 0 &&
          std::abs(rightAfter[1]-boundary[1]) <= in.toleranceJ :
          magneticRestore == 0);
    }
    trace << step << ",exchange,0," << branch << ',' << delta << ',' << particleDelta
          << ',' << residual << ',' << d << ',' << before[branch] << ',' << after[branch] << '\n';
    trace << step << ",exchange-resolution,0," << branch << ',' << roundoffJ << ','
          << (delta == 0 ? "zero-transfer" : resolved ? "resolved" : "unresolved") << ",,,,\n";
    trace << step << ",boundary,0,1," << rightBefore[1] << ',' << rightAfter[1] << ','
          << 2*magneticRestore << ',' << ledger.particleExchangeJ << ",,\n";
    okay = okay && stepOK;
  }
  // The second step needs a different oracle once the cohort is removed.
  // Run it even if the first ledger disagrees so source replay and owner
  // publication can be diagnosed separately on the same executable.
  const bool noReplayOkay = !in.noReplay || RunEmptySourceStep(line, probe, epoch+2*in.dt, trace, result,in);

  trace << "0,species,0,0," << probe.mass << ',' << charge << ',' << in.candidateMass << ','
        << in.candidateCharge << ',' << W::IsotropicSEP::M << ',' << W::IsotropicSEP::Q << '\n';
  Output::ArtifactMetadata metadata;
  metadata.schemaVersion = "srcsep-b6-native-trace-v2";
  const auto payload = trace.str();
  metadata.recordCount = static_cast<std::size_t>(std::count(payload.begin(), payload.end(), '\n')-1);
  metadata.configurationFingerprint = Background::CurrentConfigurationFingerprint();
  const std::string name = "b6-trace-rank-"+std::to_string(PIC::ThisThread)+".csv";
  const auto written = Output::WriteTransactional(context.artifactDirectory,name,payload,metadata);
  if (!All(written.status.ok())) {
    result.message = "could not save signed B6 native trace";
    return result;
  }
  result.artifacts.push_back(context.artifactDirectory+"/"+name);
  const bool sourceAgrees = All(reductionOkay);
  const bool ledgerAgrees = All(ledgerOkay);
  result.status = All(okay) && sourceAgrees && ledgerAgrees && exchangeOkay && noReplayOkay ? Status::Pass : Status::Fail;
  result.message = result.status == Status::Pass
      ? in.noReplay ? "native step with zero new records has zero reduced source and wave exchange"
                : in.crossing ? "native mover crossing reached both historical source cells"
                : sameBin ? "native resolved same-bin exchange resolves the historical half-payment"
                : in.amplifiedExchange ? "native integrated exchange resolves the historical half-payment"
                             : "native source witness reproduced the historical growth-sign discrepancy"
      : !sourceAgrees ? "reduced legacy source disagrees with current mover intervals"
      : !noReplayOkay ? (probe.error.empty()?"empty native step did not have zero source and wave exchange":probe.error)
      : !ledgerAgrees ? "native source-stage ledger disagrees with energy readback on at least one rank"
      : !exchangeOkay ? "native exchange did not resolve the expected bin and historical payment"
      : !probe.error.empty() ? probe.error :
        "B6 native trace missed a source, coordinate, clock, seed, or feedback assertion";
  result.configuration = {spectral ? "representation=wave-number-resolved" : "representation=integrated",
      "scope=native-characterization;legacy-physics=OPEN;source-only-interior",
      in.noReplay ? "fixture=no-replay" : in.crossing ? "fixture=integrated-crossing" : sameBin ? "fixture=resolved-same-bin" :
      in.amplifiedExchange ? "fixture=integrated-amplified-exchange" : "fixture=source-and-publication",
      in.noReplay ? "two-steps=actual-amps_time_step;second-step-empty-mover-queue" :
      in.crossing ? "one-step=actual-amps_time_step;interior-face-crossing" :
      "two-steps=actual-amps_time_step;moving-population=manufactured-cohort;boundary=step-two-overwrite-witness"};
  result.metrics.push_back({"joined_mover_records",static_cast<double>(records),resumed ? 0 :
      (in.crossing || in.noReplay) ? 2.0 : 4.0,">=","count"});
  result.metrics.push_back({"first_step_legacy_raw_source",firstRaw,0,in.direction>0?"<":">","native G"});
  result.metrics.push_back({"first_step_reduced_source_relative_error",firstSourceError,sourceTolerance,"<=","dimensionless"});
  if (!in.crossing && !in.noReplay) {
    result.metrics.push_back({"second_step_signed_boundary_restore",signedRestore,0,"reported","total J"});
    result.metrics.push_back({"second_step_reduced_source_relative_error",secondSourceError,sourceTolerance,"<=","dimensionless"});
    result.metrics.push_back({"second_step_max_reduced_source_excess",secondSourceExcess,0,"reported","native G"});
    result.metrics.push_back({"second_step_max_excess_minus_prior_source",secondReuseResidual,0,"reported","native G"});
    result.metrics.push_back({"next_diffusion_feedback_sensitive",feedbackSensitive ? 1.0 : 0.0,0,"reported","count"});
    result.metrics.push_back({"next_diffusion_ratio_error",feedbackError,
        32*std::numeric_limits<double>::epsilon(),"<=","dimensionless"});
  }
  result.metrics.push_back({"legacy_mass_relative_to_physical_proton",W::IsotropicSEP::M/in.candidateMass-1,0,"reported","dimensionless"});
  result.metrics.push_back({"legacy_charge_relative_to_physical_proton",W::IsotropicSEP::Q/in.candidateCharge-1,0,"reported","dimensionless"});
  const bool protonMatches = probe.mass == in.candidateMass && charge == in.candidateCharge;
  result.metrics.push_back({"physical_proton_constants_match_native_species",protonMatches ? 1.0 : 0.0,1,"=","count"});
  if (!All(protonMatches)) {
    result.status = Status::Error;
    result.message = "physical reference proton constants disagree with the executable species";
  }
  result.hasSeed = true;
  result.seed = A::CampaignRandomSeed;
  return result;
}
} // namespace

Descriptor B6NativeDescriptor() {
  Descriptor d;
  d.id = "B6N01";
  d.name = "Legacy two-wave native interior source witness";
  d.group = "legacy-two-wave-native";
  d.description = "Trace two native host steps from FTE-Dmumu through legacy reduction, energy exchange, and coefficient readback.";
  d.initialization = InitializationLevel::NativeStorage;
  d.runtime = RuntimeClass::Extended;
  d.tags = {"native-process-exclusive"};
  d.seedCapability = SeedCapability::FixedContract;
  d.repeatSupported = false;
  d.seedPolicy = "canonical B6 two-node cohort; fixed keyed host streams";
  d.stateIsolation = "one selected callback per fresh process with explicit B6 input";
  d.supportedBuildModes = "fixed analytic CPU field line with one worker, MPI, integrated or legacy spectral owner";
  d.callback = [] {return RunNative(false);};
  return d;
}
Result RunB10HistoricalRestart() {return RunNative(true);}
} }
