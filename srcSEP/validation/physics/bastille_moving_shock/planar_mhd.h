#ifndef SEP_BASTILLE_PLANAR_MHD_H
#define SEP_BASTILLE_PLANAR_MHD_H

#include "sep_coronal_cme/constants.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SEP::Bastille::PlanarMhd {

// A local, fixed Cartesian normal x points from the driver to the upstream.
// This single conducting ideal-gas column uses SI in the laboratory frame.
// In one dimension the divergence constraint makes B_x constant, so the
// finite-volume state contains only the two transported transverse fields.
constexpr std::size_t kStateSize = 7;
using State = std::array<double, kStateSize>;
enum Component : std::size_t { Rho, Mx, My, Mz, By, Bz, Energy };
constexpr double kMu0 = SEP::CoronalCME::Constants::kVacuumPermeabilityHPerM;

struct Primitive {
  double densityKgM3, pressurePa;
  std::array<double, 3> velocityMPerS;
  std::array<double, 2> tangentialFieldT;
};

inline double KineticEnergy(const Primitive& q) {
  const auto& v = q.velocityMPerS;
  return 0.5 * q.densityKgM3 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

inline double MagneticEnergy(const Primitive& q, double bnT) {
  const auto& b = q.tangentialFieldT;
  return (bnT * bnT + b[0] * b[0] + b[1] * b[1]) / (2. * kMu0);
}

inline void ValidateGas(double bnT, double gamma) {
  if (!(std::isfinite(bnT) && std::isfinite(gamma) && gamma > 1.))
    throw std::domain_error("invalid normal field or adiabatic index");
}

// Convert primitive variables to densities per unit volume. Deposit no
// artificial internal energy or pressure floor, so a failed state inversion
// is visible to the caller and cannot alter a conserved inventory silently.
inline State Pack(const Primitive& q, double bnT, double gamma) {
  ValidateGas(bnT, gamma);
  const double rho = q.densityKgM3;
  const auto& v = q.velocityMPerS;
  const auto& b = q.tangentialFieldT;
  const State state = {rho, rho * v[0], rho * v[1], rho * v[2], b[0], b[1],
                       q.pressurePa / (gamma - 1.) + KineticEnergy(q) + MagneticEnergy(q, bnT)};
  if (!(rho > 0. && q.pressurePa > 0.) ||
      !std::all_of(state.begin(), state.end(), [](double v) { return std::isfinite(v); }))
    throw std::domain_error("invalid MHD primitive state");
  return state;
}

inline Primitive Unpack(const State& state, double bnT, double gamma) {
  ValidateGas(bnT, gamma);
  const double rho = state[Rho];
  if (!(rho > 0.) ||
      !std::all_of(state.begin(), state.end(), [](double v) { return std::isfinite(v); }))
    throw std::domain_error("nonpositive mass density or nonfinite MHD state");
  Primitive q = {rho, 0., {state[Mx] / rho, state[My] / rho, state[Mz] / rho},
                  {state[By], state[Bz]}};
  q.pressurePa = (gamma - 1.) * (state[Energy] - KineticEnergy(q) - MagneticEnergy(q, bnT));
  if (!(std::isfinite(q.pressurePa) && q.pressurePa > 0.))
    throw std::domain_error("nonpositive or nonfinite MHD thermal pressure");
  return q;
}

struct PhysicalFlux {
  State flux;
  double minSpeedMPerS, maxSpeedMPerS;
};

inline PhysicalFlux EvaluateFlux(const State& state, double bnT, double gamma) {
  const Primitive q = Unpack(state, bnT, gamma);
  const auto& v = q.velocityMPerS;
  const auto& b = q.tangentialFieldT;
  const double magneticPressure = MagneticEnergy(q, bnT);
  const double totalPressure = q.pressurePa + magneticPressure;
  const double vb = v[0] * bnT + v[1] * b[0] + v[2] * b[1];

  // Total stress and Poynting flux are both required at an oblique shock.
  // The induction flux is the corresponding ideal electric-field term.
  const State flux = {state[Mx], state[Mx] * v[0] + totalPressure - bnT * bnT / kMu0,
      state[My] * v[0] - bnT * b[0] / kMu0, state[Mz] * v[0] - bnT * b[1] / kMu0,
      v[0] * b[0] - bnT * v[1], v[0] * b[1] - bnT * v[2],
      v[0] * (state[Energy] + totalPressure) - bnT * vb / kMu0};

  // The discriminant is written as a sum of squares to preserve the
  // near-parallel degeneracy without clipping a negative roundoff value.
  const double cs2 = gamma * q.pressurePa / q.densityKgM3;
  const double can2 = bnT * bnT / (kMu0 * q.densityKgM3);
  const double cat2 = (b[0] * b[0] + b[1] * b[1]) / (kMu0 * q.densityKgM3);
  const double ca2 = can2 + cat2;
  const double fast = std::sqrt(0.5 * (cs2 + ca2 +
      std::hypot(cs2 - ca2, 2. * std::sqrt(cs2) * std::sqrt(cat2))));
  if (!(std::isfinite(fast) && std::isfinite(v[0] - fast) && std::isfinite(v[0] + fast)) ||
      !std::all_of(flux.begin(), flux.end(), [](double v) { return std::isfinite(v); }))
    throw std::domain_error("nonfinite MHD face operands");
  return {flux, v[0] - fast, v[0] + fast};
}

inline State HllFlux(const State& left, const State& right,
                     const PhysicalFlux& a, const PhysicalFlux& b) {
  // Estimate the two bounding speeds from the full fast characteristics
  // of the states on either side. HLL collapses interior waves into one
  // fan state. It is deliberately dissipative at contacts and Alfvén waves.
  const double slow = std::min(a.minSpeedMPerS, b.minSpeedMPerS);
  const double fast = std::max(a.maxSpeedMPerS, b.maxSpeedMPerS);
  if (slow >= 0.) return a.flux;
  if (fast <= 0.) return b.flux;
  State flux{};
  for (std::size_t j = 0; j < flux.size(); ++j)
    flux[j] = (fast * a.flux[j] - slow * b.flux[j] +
               fast * slow * (right[j] - left[j])) / (fast - slow);
  return flux;
}

class Column {
  double dxM_, bnT_, gamma_, epochS_ = 0.;
  std::vector<State> cells_;
  State left_, right_;
  std::array<long double, kStateSize> netBoundaryIntegral_{};

public:
  Column(double dxM, double bnT, double gamma, std::vector<State> cells,
         const Primitive& leftGhost, const Primitive& rightGhost)
      : dxM_(dxM), bnT_(bnT), gamma_(gamma), cells_(std::move(cells)),
        left_(Pack(leftGhost, bnT, gamma)), right_(Pack(rightGhost, bnT, gamma)) {
    if (!(std::isfinite(dxM_) && dxM_ > 0.) || cells_.empty())
      throw std::invalid_argument("invalid planar MHD grid");
    for (const auto& q : cells_) Unpack(q, bnT_, gamma_);
  }

  const auto& Cells() const { return cells_; }
  const auto& NetBoundaryIntegral() const { return netBoundaryIntegral_; }
  double EpochS() const { return epochS_; }

  int AdvanceTo(double targetS, double cfl) {
    if (!(std::isfinite(targetS) && targetS >= epochS_ && cfl > 0. && cfl <= 0.45))
      throw std::invalid_argument("invalid MHD target time or CFL");
    const std::size_t n = cells_.size();
    const auto leftFlux = EvaluateFlux(left_, bnT_, gamma_);
    const auto rightFlux = EvaluateFlux(right_, bnT_, gamma_);
    auto speed = [](const PhysicalFlux& q) {
      return std::max(-q.minSpeedMPerS, q.maxSpeedMPerS);
    };
    std::vector<PhysicalFlux> cellFlux(n);
    std::vector<State> next(n), flux(n + 1);
    int steps = 0;
    while (epochS_ < targetS) {
      double maximum = std::max(speed(leftFlux), speed(rightFlux));
      for (std::size_t i = 0; i < n; ++i) {
        cellFlux[i] = EvaluateFlux(cells_[i], bnT_, gamma_);
        maximum = std::max(maximum, speed(cellFlux[i]));
      }
      const double remaining = targetS - epochS_;
      const double dt = std::min(remaining, dxM_ * (cfl / maximum));
      if (!(dt > 0. && epochS_ + dt > epochS_))
        throw std::domain_error("MHD CFL step is below time resolution");
      flux.front() = HllFlux(left_, cells_.front(), leftFlux, cellFlux.front());
      flux.back() = HllFlux(cells_.back(), right_, cellFlux.back(), rightFlux);
      for (std::size_t i = 1; i < n; ++i)
        flux[i] = HllFlux(cells_[i - 1], cells_[i], cellFlux[i - 1], cellFlux[i]);

      // Every cell shares one signed face flux, which cancels in the
      // interior column balance. Validate the whole next state before
      // publishing this CFL step. Earlier accepted steps survive a refusal.
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < kStateSize; ++j)
          next[i][j] = cells_[i][j] + (dt / dxM_) * (flux[i][j] - flux[i + 1][j]);
        Unpack(next[i], bnT_, gamma_);
      }
      for (std::size_t j = 0; j < kStateSize; ++j)
        netBoundaryIntegral_[j] += static_cast<long double>(dt) *
            (static_cast<long double>(flux.front()[j]) - flux.back()[j]);
      cells_.swap(next);
      epochS_ = dt < remaining ? epochS_ + dt : targetS;
      ++steps;
    }
    return steps;
  }
};

} // namespace SEP::Bastille::PlanarMhd

#endif
