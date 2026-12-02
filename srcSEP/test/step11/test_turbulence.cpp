#include "sep_test_registry.h"
#include "../../util/sep_turbulence_core.h"
#include "../../util/sep_turbulence_validation.h"

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

using namespace SEP::Turbulence;

State B7State(std::size_t cells, Representation representation) {
  State state;
  state.configuration.representation = representation;
  state.configuration.source = representation == Representation::Spectral ?
      Source::SelfConsistentSpectral : Source::SelfConsistentIntegrated;
  state.configuration.coupling = CouplingPolicy::Disabled;
  state.configuration.advectionEnabled = false;
  state.configuration.reflectionEnabled = false;
  state.configuration.cascadeEnabled = false;
  state.configuration.shockInjectionEnabled = false;
  state.cells.resize(cells);
  for (CellState& cell : state.cells) {
    cell.lengthM = cell.volumeM3 = cell.alfvenSpeedMPerS = 1.0;
  }
  return state;
}

// Each full log-width bin integrates the same constant times k_j^(-2/3).
// The prescribed grid spans six decades in 127 intervals, so the normalized
// weights are an independent geometric progression with ratio 10^(-4/127).
std::vector<long double> B7ProjectionFractions() {
  std::vector<long double> weights(128);
  long double sum = 0.0L;
  for (std::size_t bin = 0; bin < weights.size(); ++bin) {
    weights[bin] = std::pow(10.0L, -4.0L * bin / 127.0L);
    sum += weights[bin];
  }
  for (long double& weight : weights) weight /= sum;
  return weights;
}

bool B7Near(double actual, long double expected) {
  return std::fabs(actual - expected) <=
      8 * std::numeric_limits<double>::epsilon() * std::fabs(expected);
}

bool B7MatchesProjection(const CellState& cell, std::size_t offset,
                         double joules) {
  const auto weights = B7ProjectionFractions();
  for (std::size_t bin = 0; bin < weights.size(); ++bin) {
    if (!B7Near(cell.spectralEnergyJ[offset + bin], joules * weights[bin]))
      return false;
  }
  return true;
}

bool B7InitialProjection() {
  State state = B7State(1, Representation::Spectral);
  state.cells[0].ePlusJ = 8.0;
  state.cells[0].eMinusJ = 3.0;
  if (!InitializeState(&state).ok() ||
      !B7MatchesProjection(state.cells[0], 0, 8.0) ||
      !B7MatchesProjection(state.cells[0], 128, 3.0)) return false;
  // A generic one-bin owner keeps the full amount in that bin. The linked
  // native legacy owner still requires its historical 128-bin allocation.
  state.configuration.spectralBins = 1;
  state.cells[0].spectralEnergyJ.clear();
  state.cells[0].ePlusJ = 8.0;
  state.cells[0].eMinusJ = 3.0;
  return InitializeState(&state).ok() &&
      state.cells[0].spectralEnergyJ == std::vector<double>{8.0, 3.0};
}

bool B7EmptyRefill() {
  State state = B7State(1, Representation::Spectral);
  state.configuration.shockInjectionEnabled = true;
  if (!InitializeState(&state).ok()) return false;
  state.cells[0].pendingShockMinusJ = 3.0;
  const StepResult step = Advance(&state, 1.0);
  return step.status.ok() && step.ledger.shockSourceJ == 3.0 &&
      B7MatchesProjection(state.cells[0], 0, 0.0) &&
      B7MatchesProjection(state.cells[0], 128, 3.0);
}

bool B7SpectralIdentity() {
  State state = B7State(1, Representation::Spectral);
  CellState& cell = state.cells[0];
  cell.spectralEnergyJ.assign(256, 0.0);
  // The terminal tail is individually representable, but it is too small
  // to change the rounded branch total. A terminal-bin remainder erases it.
  cell.spectralEnergyJ[5] = 1.0;
  cell.spectralEnergyJ[127] = std::ldexp(1.0, -56);
  const auto original = cell.spectralEnergyJ;
  return InitializeState(&state).ok() && Advance(&state, 1.0).status.ok() &&
      cell.spectralEnergyJ == original;
}

bool B7ShapeRescale() {
  State state = B7State(1, Representation::Spectral);
  state.configuration.shockInjectionEnabled = true;
  CellState& cell = state.cells[0];
  cell.spectralEnergyJ.assign(256, 0.0);
  // A real source must preserve the existing fractions while leaving
  // structural zeros exact. With the chosen minus energies, the discarded
  // terminal remainder scheme can manufacture positive power at bin 127.
  cell.spectralEnergyJ[5] = 1.0;
  cell.spectralEnergyJ[127] = std::ldexp(1.0, -56);
  cell.spectralEnergyJ[128 + 12] = 0.8;
  cell.spectralEnergyJ[128 + 40] = 0.9;
  const auto original = cell.spectralEnergyJ;
  if (!InitializeState(&state).ok()) return false;
  cell.pendingShockPlusJ = 0.25;
  cell.pendingShockMinusJ = 0.25;
  const long double minusTotal = static_cast<long double>(original[128 + 12]) +
                                 original[128 + 40];
  const long double minusScale = (cell.eMinusJ + 0.25) / minusTotal;
  if (!Advance(&state, 1.0).status.ok()) return false;
  for (std::size_t bin = 0; bin < 128; ++bin) {
    if (!B7Near(cell.spectralEnergyJ[bin], original[bin] * 1.25L) ||
        !B7Near(cell.spectralEnergyJ[128 + bin],
                original[128 + bin] * minusScale)) return false;
  }
  return true;
}

bool B7ProjectedBoundaries() {
  // With |c|=1 m/s, L=1 m and dt_host=7/8 s, the 0.8 donor safety
  // factor gives two equal substeps. Half of the input enters in the
  // first substep and advances by c h/L in the second. Use a host step
  // different from 1 s so the watts and joules contracts are distinct.
  const double hostStepS = 0.875;
  const long double lost = hostStepS / 4.0L;
  const long double retained = 1.0L - lost;
  for (int polarity : {-1, 1}) {
    for (bool innerFlux : {false, true}) {
      State state = B7State(1, Representation::Spectral);
      state.configuration.advectionEnabled = true;
      state.configuration.innerBoundary.policy = innerFlux ?
          BoundaryPolicy::SpecifiedIncomingFlux :
          BoundaryPolicy::SpecifiedIncomingEnergy;
      state.configuration.innerBoundary.value = innerFlux ? 4.0 / hostStepS : 4.0;
      state.configuration.outerBoundary.policy = innerFlux ?
          BoundaryPolicy::SpecifiedIncomingEnergy :
          BoundaryPolicy::SpecifiedIncomingFlux;
      state.configuration.outerBoundary.value = innerFlux ? 6.0 : 6.0 / hostStepS;
      state.cells[0].magneticPolarityAlongLine = polarity;
      if (!InitializeState(&state).ok()) return false;
      const StepResult step = Advance(&state, hostStepS);
      const std::size_t innerBranch = polarity > 0 ? 0 : 128;
      const std::size_t outerBranch = 128 - innerBranch;
      if (!step.status.ok() || step.diagnostics.advectionSubcycles != 2 ||
          !B7Near(step.ledger.innerBoundaryJ, 4.0L - lost * 6.0L) ||
          !B7Near(step.ledger.outerBoundaryJ, 6.0L - lost * 4.0L) ||
          !B7MatchesProjection(state.cells[0], innerBranch, 4.0L * retained) ||
          !B7MatchesProjection(state.cells[0], outerBranch, 6.0L * retained))
        return false;
    }
  }
  return true;
}

bool B7DonorVolumeCfl() {
  for (Representation representation :
       {Representation::Integrated, Representation::Spectral}) {
    State state = B7State(3, representation);
    state.configuration.advectionEnabled = true;
    for (std::size_t edge : {0U, 2U}) {
      state.cells[edge].volumeM3 = 9.0;
      state.cells[edge].alfvenSpeedMPerS = 3.0;
    }
    if (representation == Representation::Spectral) {
      state.cells[1].spectralEnergyJ.assign(256, 0.0);
      state.cells[1].spectralEnergyJ[12] = 2.0;
      state.cells[1].spectralEnergyJ[128 + 37] = 5.0;
    } else {
      state.cells[1].ePlusJ = 2.0;
      state.cells[1].eMinusJ = 5.0;
    }
    if (!InitializeState(&state).ok()) return false;
    // c_face=2 m/s and A_face=5 m² give 10 m³/s from the 1 m³
    // middle cell per branch. The old cell-local estimate permits more
    // than all its donor energy to leave in one step of this fixture.
    const auto limit = MaximumStableAdvectionStepS(state);
    if (!limit.status.ok() || !B7Near(limit.value, 0.08L)) return false;
    state.configuration.maximumSubsteps = 2;
    const auto beforeRejected = StateHash(state);
    const StepResult rejected = Advance(&state, 0.2);
    if (rejected.status.code != SEP::Transport::StatusCode::StepUnderflow ||
        StateHash(state) != beforeRejected) return false;
    state.configuration.maximumSubsteps = 10;
    const StepResult step = Advance(&state, 0.2);
    if (!step.status.ok() || step.diagnostics.advectionSubcycles != 3 ||
        step.diagnostics.limiterActivations != 0) return false;
    // With h=1/15 s, transport transfers 2/3 of the remaining donor and
    // removes 1/5 of the previous receiver content across the cap.
    long double donor = 1.0L, receiver = 0.0L;
    for (int cycle = 0; cycle < 3; ++cycle) {
      receiver = 0.8L * receiver + donor * 2.0L / 3.0L;
      donor /= 3.0L;
    }
    const long double lost = 1.0L - donor - receiver;
    if (!B7Near(state.cells[1].ePlusJ, 2.0L * donor) ||
        !B7Near(state.cells[1].eMinusJ, 5.0L * donor) ||
        !B7Near(state.cells[2].ePlusJ, 2.0L * receiver) ||
        !B7Near(state.cells[0].eMinusJ, 5.0L * receiver) ||
        !B7Near(step.ledger.innerBoundaryJ, -5.0L * lost) ||
        !B7Near(step.ledger.outerBoundaryJ, -2.0L * lost)) return false;
    if (representation == Representation::Spectral) {
      for (const CellState& cell : state.cells) {
        for (std::size_t bin = 0; bin < 256; ++bin) {
          if (bin != 12 && bin != 128 + 37 && cell.spectralEnergyJ[bin] != 0.0)
            return false;
        }
      }
    }
  }
  return true;
}

bool RunB7CoreRegressions() {
  const struct {
    const char* name;
    bool (*check)();
  } checks[] = {
      {"initial centered projection", B7InitialProjection},
      {"empty branch refill", B7EmptyRefill},
      {"authoritative spectral identity", B7SpectralIdentity},
      {"shape-preserving nonzero rescale", B7ShapeRescale},
      {"centered boundary input", B7ProjectedBoundaries},
      {"donor volume CFL", B7DonorVolumeCfl},
  };
  bool passed = true;
  for (const auto& check : checks) {
    const bool ok = check.check();
    std::cout << (ok ? "PASS" : "FAIL") << " B7 core "
              << check.name << '\n';
    passed = passed && ok;
  }
  return passed;
}

}  // namespace

int main() {
  if (!RunB7CoreRegressions()) return 1;
  const SEP::Testing::Registry registry(
      SEP::Testing::ControlledTurbulenceDescriptors());
  // The focused runner intentionally selects the explicit group so it executes
  // any future extended turbulence cases as well as the bounded routine set.
  const std::vector<const SEP::Testing::Descriptor*> selected =
      registry.Select({}, {"turbulence"}, false);
  const SEP::Testing::Summary summary = registry.Run(selected, std::cout);
  std::string error;
  if (!SEP::Testing::WriteJsonSummary(
          summary, "controlled-turbulence-results.json", &error) ||
      !SEP::Testing::WriteJUnitSummary(
          summary, "controlled-turbulence-results.xml", &error)) {
    std::cerr << "report error: " << error << '\n';
    return 2;
  }
  return summary.ExitCode();
}
