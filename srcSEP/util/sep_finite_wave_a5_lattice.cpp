#include "sep_finite_wave_a5_lattice.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Lattice {
namespace {

void Require(bool pass, const std::string& cause) {
  if (!pass) throw std::runtime_error(cause);
}

// Section 7, FWE25 item 1. A mathematical zero has no relative allowance.
// Include both unrounded operands in a failure so a sign, stiffness or
// representation error can be investigated on its original mesh.
void CheckLinear(Real measured, Real predicted, const std::string& where) {
  constexpr Real relative = 128 * std::numeric_limits<double>::epsilon();
  if (std::isfinite(measured) && std::isfinite(predicted) &&
      std::fabs(measured-predicted) <= relative * std::fabs(predicted)) return;
  std::ostringstream message;
  message << std::setprecision(std::numeric_limits<Real>::max_digits10)
          << where << " nonlinear rate: measured=" << measured << " predicted=" << predicted;
  throw std::runtime_error(message.str());
}

} // namespace

Lattice Assemble(const RC::Spectrum& spectrum, RC::Branch branch,
                 const RC::Particle& source, const MultiBinOptions& options,
                 const std::vector<double>& pitch) {
  Require(pitch.size() >= 3 && options.lowerStops && options.upperStops &&
          options.lowerWavePitch == pitch.front() && options.upperWavePitch == pitch.back() &&
          std::isfinite(options.particleWeight) && options.particleWeight > 0,
          "lattice requires two declared absorbing stops and a positive probe weight");
  Require(branch == RC::Branch::AlongB || branch == RC::Branch::AgainstB, "invalid branch");
  Require(options.helicity == RC::Helicity::Left || options.helicity == RC::Helicity::Right,
          "invalid helicity");
  for (std::size_t i=1; i<pitch.size(); ++i)
    Require(pitch[i]-pitch[i-1] == options.maximumPitchStep, "pitch nodes must match the step");
  const auto channel = 2*static_cast<std::size_t>(branch)+static_cast<std::size_t>(options.helicity);
  const auto& initial = spectrum.magneticEnergyJ[channel];
  const auto bins = initial.size();
  Require(bins > 0 && spectrum.kEdgesPerM.size() == bins+1 &&
          std::all_of(initial.begin(), initial.end(), [](double x) {
            return std::isfinite(2*x) && x > 0;
          }), "lattice rate calibration needs finite occupied bins");
  Lattice model{pitch.size(), bins, {}, {}};
  // q(z,W) is homogeneous and linear in the W_b. Doubling one component
  // at a time isolates its contribution even when C1 uses D=(D_L+D_R)/2
  // at a bin edge. An independent common doubling checks homogeneity.
  std::vector<std::vector<double>> powers{initial};
  for (std::size_t b=0; b<bins; ++b) {
    powers.push_back(initial);
    powers.back()[b] *= 2;
  }
  if (bins > 1) {
    powers.push_back(initial);
    for (auto& w : powers.back()) w *= 2;
  }
  for (std::size_t i=0; i<pitch.size(); ++i) {
    const bool stopped = i == 0 || i+1 == pitch.size();
    const auto begin = model.probes.size();
    std::array<std::size_t, 2> payment{};
    std::array<Real, 2> gain{};
    for (const auto& w : powers) {
      RC::Spectrum current = spectrum;
      current.magneticEnergyJ[channel] = w;
      const auto state = MakeMultiBinState(pitch[i], w);
      const auto support = PrepareSupport(current, branch, source, options, state);
      std::ostringstream place;
      place << std::setprecision(17) << "node=" << i << " zeta=" << pitch[i] << " W[J]=";
      for (auto x : w) place << ' ' << x;
      Require(support.status.ok(), place.str()+" support: "+support.status.message);
      const auto step = PrepareMultiBinStep(support.context, state);
      const auto code = stopped ? JumpCode::Absorbing : JumpCode::Ok;
      Require(step.status.code == code, place.str()+" step: "+step.status.message);
      model.probes.push_back({i,pitch[i],w,{step.rates.minusPerS,step.rates.plusPerS},
                              {step.minus.exchange.bin,step.plus.exchange.bin},step.atEdge,stopped});
      if (stopped) {
        Require(step.rates.minusPerS == 0 && step.rates.plusPerS == 0,
                place.str()+" absorbing node has outgoing flux");
        continue;
      }
      const std::array<const OneBinTarget*, 2> targets{{&step.minus, &step.plus}};
      for (std::size_t d=0; d<targets.size(); ++d) {
        const auto& target = *targets[d];
        const auto j = d == 0 ? i-1 : i+1;
        Require(model.probes.back().ratesPerS[d] > 0 && !target.depletion &&
                target.state.wavePitch == pitch[j] && target.exchange.bin < bins &&
                target.exchange.branch == branch && target.exchange.helicity == options.helicity,
                place.str()+" target is not a full adjacent paid jump");
        const auto e = target.canonicalEnergyChangeJ/options.particleWeight;
        if (model.probes.size() == begin+1) {
          payment[d] = target.exchange.bin;
          gain[d] = e;
        } else {
          Require(payment[d] == target.exchange.bin && e == gain[d],
                  place.str()+" magnetic power changed the elastic orbit or its partition");
        }
      }
    }
    if (stopped) continue;
    for (std::size_t d=0; d<2; ++d) {
      const auto q0 = model.probes[begin].ratesPerS[d];
      Link link{i, d == 0 ? i-1 : i+1, payment[d], State(bins), gain[d]};
      Real fitted = 0;
      for (std::size_t b=0; b<bins; ++b) {
        const Real dq = model.probes[begin+1+b].ratesPerS[d]-q0;
        link.ratePerJ[b] = dq/initial[b];
        Require(link.ratePerJ[b] >= 0, "negative rate response to magnetic power");
        fitted += link.ratePerJ[b]*initial[b];
      }
      std::ostringstream where;
      where << std::setprecision(std::numeric_limits<Real>::max_digits10)
            << "node=" << i << " zeta=" << pitch[i] << " direction=" << d;
      for (auto n=begin; n<model.probes.size(); ++n) {
        where << " W[J]=(";
        for (double w : model.probes[n].energiesJ) where << w << ' ';
        where << ") q[1/s]=" << model.probes[n].ratesPerS[d];
      }
      CheckLinear(q0, fitted, where.str());
      CheckLinear(model.probes.back().ratesPerS[d], 2*q0, where.str());
      model.links.push_back(link);
    }
  }
  return model;
}

State Advance(const Lattice& lattice, const State& initial, Real duration, Real weight,
              const A5Reference::ErrorControl& control) {
  Require(initial.size() == lattice.nodes+lattice.bins && std::isfinite(weight) && weight > 0,
          "invalid lattice state or represented population");
  // A directed link i->j carries flux F=n_i sum_b Q_ij,b W_b. Its
  // contribution to the two populations is (-F,+F). For an elastic jump
  // DeltaE=Gamma u p' Delta-zeta. The wave's total energy is 2 W, hence
  // dW_payment/dt = -(w_tot/2) DeltaE F. At absorbing endpoints there
  // are no outgoing links, and stopped probability remains in the state.
  return A5Reference::IntegrateRates(initial, lattice.nodes, duration, control,
      [&](const State& y, State& dy) {
        std::fill(dy.begin(), dy.end(), 0);
        for (const auto& link : lattice.links) {
          Real hazard = 0;
          for (std::size_t b=0; b<lattice.bins; ++b)
            hazard += link.ratePerJ[b]*y[lattice.nodes+b];
          const Real flux = y[link.source]*hazard;
          dy[link.source] -= flux;
          dy[link.target] += flux;
          dy[lattice.nodes+link.paymentBin] -= (weight/2)*link.particleGainJ*flux;
        }
      });
}

}}}} // namespace SEP::Validation::FiniteWaveEnergy::A5Lattice
