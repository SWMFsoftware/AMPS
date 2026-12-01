#include "sep_finite_wave_a5_reference.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>

namespace R = SEP::Validation::FiniteWaveEnergy::A5Reference;

namespace {

using R::Real;
const Real Pi = std::acos(-1.0L);
constexpr Real C = 299792458, M = 1.67262192369e-27L, Q = 1.602176634e-19L;
constexpr Real Mu0 = 1.256637062e-6L, B = 5e-9L, V = 1e6L, VA = 4e5L;
constexpr Real Weight = 4e6L;
const Real Momentum = M * 2e7L / std::sqrt(1 - (2e7L / C) * (2e7L / C));
const Real Parallel = 0.4L * Momentum, Perpendicular = std::sqrt(0.84L) * Momentum;
const Real E0 = R::TotalEnergy(Parallel, Perpendicular, M, C);
const R::Orbit Plus = R::MakeOrbit(Parallel, Perpendicular, M, C, VA);
const R::Orbit Minus = R::MakeOrbit(Parallel, Perpendicular, M, C, -VA);
const Real KPlus = Q * B * Plus.gamma / Plus.waveMomentum;
const Real KMinus = Q * B * Minus.gamma / Minus.waveMomentum;

void Check(bool condition, const char* name) {
  if (!condition) throw std::runtime_error(name);
}

void Near(Real actual, Real expected, Real tolerance, const char* name) {
  if (std::abs(actual - expected) <= tolerance) return;
  std::cerr << name << " actual=" << actual << " expected=" << expected << " tolerance=" << tolerance << '\n';
  throw std::runtime_error(name);
}

void StoppedOrbit(const char* output) {
  const Real a0 = Pi * Mu0 * Q * Q / (V * 7 * KPlus);
  const Real wave = 1e6L * Plus.gamma * VA * Plus.waveMomentum / 8;
  const Real p = std::log(1.25L) / std::log(15.0L / 7);
  // Section 5.1's Green quadrature is independent of the FV mesh.
  constexpr Real Exit = 1104.282919482516L;
  Real previous = 0;
  for (unsigned faces : {8, 16, 32, 64, 128, 256, 512}) {
    R::State pitch(faces + 1);
    for (unsigned i = 0; i <= faces; ++i) pitch[i] = 0.25L + Real(i) / (2 * faces);
    const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, std::vector<std::size_t>(faces, 0),
                                      {a0}, true, true);
    const Real hit = R::HitProbability(mesh, wave, faces / 2);
    const Real mean = R::MeanExitTime(mesh, wave, faces / 2);
    Near(hit, p, p * 1e-13L, "exact resistance hit probability");
    if (output) {
      std::ofstream csv(std::string(output) + "/r1-" + std::to_string(faces) + ".csv");
      csv << std::scientific << std::setprecision(std::numeric_limits<Real>::max_digits10);
      csv << "delta,quantity,cpp,reference,difference\n";
      csv << 1 / (2 * Real(faces)) << ",hit_probability," << hit << ',' << p << ',' << hit - p << '\n';
      csv << 1 / (2 * Real(faces)) << ",mean_exit_s," << mean << ',' << Exit << ',' << mean - Exit << '\n';
      csv.close();
      Check(bool(csv), "failed to write R1 mesh CSV");
    }
    if (faces < 16 || faces > 256) continue;
    const Real error = std::abs(Exit - mean);
    if (previous > 0) {
      const Real order = std::log2(previous / error);
      Check(order >= 1.985L && order <= 2.005L, "exit-time order");
    }
    previous = error;
    std::cout << "R1 faces=" << faces << " exit_error_s=" << error << '\n';
  }
  // Three keyed nonuniform chains with exactly pinned endpoints and start.
  std::mt19937_64 random(20261129);
  std::uniform_real_distribution<Real> unit(0, 1);
  for (std::size_t faces : {8U, 24U, 64U}) {
    R::State pitch(faces + 1);
    pitch[0] = 0.25L;
    pitch[faces / 2] = 0.5L;
    pitch[faces] = 0.75L;
    for (std::size_t i = 1; i < faces / 2; ++i) {
      pitch[i] = 0.25L + 0.25L * unit(random);
      pitch[faces / 2 + i] = 0.5L + 0.25L * unit(random);
    }
    std::sort(pitch.begin(), pitch.end());
    const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, std::vector<std::size_t>(faces, 0),
                                      {a0}, true, true);
    Near(R::HitProbability(mesh, wave, faces / 2), p, p * 1e-13L, "nonuniform hit probability");
  }
  Check(previous <= 4.23e-4L, "exit-time error at finest mesh");
  Near(R::PitchConductance(-0.75L, -0.5L, a0), R::PitchConductance(0.5L, 0.75L, a0),
       1e-16L * a0, "negative pitch resistance");
}

void Equilibrium() {
  const Real a0 = Pi * Mu0 * Q * Q / (V * KPlus);
  const R::State pitch{0.25L, 0.3125L, 0.5L, 0.625L, 0.75L};
  const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, {0, 0, 1, 1}, {a0 / 6.4L, a0 / 0.6L},
                                    false, false);
  R::State n(mesh.nodes.size() + 2, 1e-9L);
  // Integrate the affine J analytically, independent of the midpoint
  // discrete measure. The density n/J must be stationary across the jump.
  const auto integratedJ = [](Real lo, Real hi) {
    return std::pow(Plus.gamma / C, 2) * Plus.waveMomentum *
        (Plus.waveEnergyJ * (hi - lo) + VA * Plus.waveMomentum * (hi * hi - lo * lo) / 2);
  };
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const Real lo = i == 0 ? pitch[i] : (pitch[i - 1] + pitch[i]) / 2;
    const Real hi = i + 1 == pitch.size() ? pitch[i] : (pitch[i] + pitch[i + 1]) / 2;
    n[i] = integratedJ(lo, hi);
  }
  const auto rhs = R::Derivative(mesh, n, Weight);
  Real outflow = 0;
  for (const auto& f : mesh.faces) outflow = std::max(outflow, n[5 + f.bin] * f.conductancePerJ);
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    Near(rhs[i], 0, 16 * std::numeric_limits<double>::epsilon() * outflow, "two-bin equilibrium");
}

void AuditFaces(const R::Mesh& mesh, const std::array<Real, 2>& waves) {
  // Every test activates exactly one face, independently measuring the
  // resulting I1-I3 receipts. A wrong bin, debit sign or factor 2 fails.
  std::mt19937_64 rng(20261129);
  std::uniform_real_distribution<Real> unit(0, 1);
  const Real eps = 16 * std::numeric_limits<double>::epsilon();
  for (unsigned k = 0; k < 4096; ++k) {
    const auto& f = mesh.faces[rng() % mesh.faces.size()];
    const auto& left = mesh.nodes[f.left];
    const auto& right = mesh.nodes[f.right];
    const Real u = mesh.waveSpeeds[f.bin];
    const R::Mesh one{{left, right}, {{0, 1, f.bin, f.conductancePerJ, f.deltaEnergyJ}}, mesh.waveSpeeds};
    const auto rhs = R::Derivative(one, {unit(rng), unit(rng), waves[0], waves[1]}, Weight);
    Near(rhs[0] + rhs[1], 0, 0, "face population receipt");
    Near(rhs[2 + 1 - f.bin], 0, 0, "untouched wave array");
    const Real waveEnergy = 2 * rhs[2 + f.bin];
    const Real dE = Weight * rhs[1] * (right.energyOffsetJ - left.energyOffsetJ);
    const Real dp = Weight * rhs[1] * (right.parallelMomentum - left.parallelMomentum);
    Near(dE + waveEnergy, 0, eps * std::max(std::abs(dE), std::abs(waveEnergy)), "face total energy");
    Near(dp + waveEnergy / u, 0, eps * std::max(std::abs(dp), std::abs(waveEnergy / u)),
         "face canonical momentum");
  }
}

std::array<Real, 2> InitialRates(const R::Mesh& mesh, const R::State& n) {
  const auto rhs = R::Derivative(mesh, n, 0);
  const auto moments = R::PopulationMoments(mesh, n);
  std::array<Real, 2> rates{{0, 0}};
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const Real de = mesh.nodes[i].energyOffsetJ - moments.meanEnergyOffsetJ;
    rates[0] += de * rhs[i];
    rates[1] += de * de * rhs[i];
  }
  return rates;
}

std::array<Real, 2> BoundaryMass(const R::TensorMesh& tensor, const R::State& state) {
  Real edge = 0, outside = 0;
  for (std::size_t i = 0; i < tensor.support.size(); ++i) {
    const std::size_t a = i / tensor.side, b = i % tensor.side;
    if (a == 0 || b == 0 || a + 1 == tensor.side || b + 1 == tensor.side) edge += state[i];
    if (tensor.support[i] != 3) outside += state[i];
  }
  return {{edge, outside}};
}

void AuditColumns(const R::TensorMesh& tensor, const std::array<Real, 2>& w) {
  const auto& mesh = tensor.mesh;
  const auto n = mesh.nodes.size();
  const auto color = [&](std::size_t i) { return (i / tensor.side + 2 * (i % tensor.side)) % 5; };
  // In a nearest-neighbour tensor stencil, a row and its four neighbours
  // have five distinct colors. Therefore a color probe isolates each
  // possible coefficient in that row without issuing N dense derivatives.
  std::array<R::State, 5> columns;
  R::State basis(n + 2);
  basis[n] = w[0];
  basis[n + 1] = w[1];
  for (std::size_t c = 0; c < columns.size(); ++c) {
    for (std::size_t i = 0; i < n; ++i) basis[i] = color(i) == c ? 1 : 0;
    columns[c] = R::Derivative(mesh, basis, 0);
  }

  std::vector<std::array<bool, 5>> used(n);
  R::State sums(n);
  Real scale = 0;
  for (std::size_t i = 0; i < n; ++i) {
    used[i][color(i)] = true;
    sums[i] = columns[color(i)][i];
    Check(sums[i] <= 0, "negative generator diagonal");
    scale = std::max(scale, -sums[i]);
  }
  for (const auto& face : mesh.faces) {
    for (const auto i : {face.left, face.right}) {
      const auto j = i == face.left ? face.right : face.left;
      const auto c = color(i);
      Check(!used[j][c], "overlapping generator column probe");
      used[j][c] = true;
      const Real coefficient = columns[c][j];
      Check(coefficient >= 0, "generator off-diagonal sign");
      sums[i] += coefficient;
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    Near(sums[i], 0, 16 * std::numeric_limits<double>::epsilon() * scale, "generator column mass");
    for (std::size_t c = 0; c < columns.size(); ++c)
      if (!used[i][c]) Near(columns[c][i], 0, 0, "generator coefficient outside stencil");
  }
  std::cout << "F2 side=" << tensor.side << " generator_columns_audited=" << n << '\n';
}

void ChartChecks(const char* output) {
  const Real k = std::max(KPlus, KMinus);
  const R::Chart chart{M, C, VA, B, V, Q, Mu0, Parallel, Perpendicular, k / 0.85L, 20 * k};
  const std::array<Real, 2> w{{1e6L * Plus.gamma * VA * Plus.waveMomentum / 8,
                               1e6L * Minus.gamma * VA * Minus.waveMomentum / 8}};
  const Real z = Plus.gamma * (Parallel - VA * E0 / (C * C)) / Plus.waveMomentum;
  const Real d = Pi * Mu0 * Q * Q * (1 - z * z) * C * C /
      (V * (chart.kHigh - chart.kLow) * z * Plus.gamma * E0 * Plus.waveMomentum);
  constexpr Real Sig = 0.02L;
  const Real t = Sig * Sig / (2 * w[0] * d);
  const auto quadrature = R::GaussianMomentRates(chart, Sig, w, 0.30L, 800);
  Near(quadrature[0], -8.7250134668e-20L, 1e-28L, "published planning mean-energy rate");
  Near(quadrature[1], 1.0157736908e-32L, 1e-41L, "published planning energy-variance rate");

  std::array<Real, 2> previous{{0, 0}};
  R::State baseT, base2T;
  const R::ErrorControl rk{1e-11L, 1e-19L, 1e-22L, 0.2L};
  for (const std::size_t radius : {40, 80, 160}) {
    const Real step = 0.24L / radius;
    const auto tensor = R::MakeChartMesh(chart, step, radius);
    const auto& mesh = tensor.mesh;
    const auto initial = R::InitialGaussian(tensor, step, Sig, w);
    const auto n = mesh.nodes.size();
    const Real direct = R::DirectPhaseMeasure(E0, C, VA, tensor.energyStepJ[0], tensor.energyStepJ[1]);
    Near(mesh.nodes[n / 2].measure, direct, direct * 1e-12L, "direct d^3 p");
    if (radius == 40) AuditFaces(mesh, w);
    const auto rates = InitialRates(mesh, initial);
    for (std::size_t j = 0; j < 2; ++j) {
      const Real error = std::abs((rates[j] - quadrature[j]) / quadrature[j]);
      if (previous[j] > 0) {
        const Real order = std::log2(previous[j] / error);
        Check(order >= 1.98L && order <= 2.02L, "initial moment rate order");
      }
      previous[j] = error;
    }
    std::cout << "F2 side=" << tensor.side << " initial_rate_relative_errors="
              << previous[0] << ',' << previous[1] << '\n';

    AuditColumns(tensor, w);
    if (radius != 160) {
      // Uniformization provides an independent nonnegative trajectory for
      // fixed W. The weighted L1 comparison covers every chart node.
      const auto positive = R::Uniformize(mesh, initial, t, 1e-17L);
      const auto fixedRk = R::Integrate(mesh, initial, t, 0, rk);
      Real error = 0;
      for (std::size_t i = 0; i < n; ++i) {
        Check(positive[i] >= 0, "uniformization nonnegative");
        error += std::abs(positive[i] - fixedRk[i]);
      }
      // Development roundoff envelope for the population L1 comparison.
      // A5.9 derives the formal allowance from independent refinement.
      Check(error <= 64 * std::numeric_limits<double>::epsilon(), "uniformization vs RK");
      std::cout << "F2 side=" << tensor.side << " uniformization_RK_L1=" << error << '\n';
    }
    const auto atT = R::Integrate(mesh, initial, t, Weight, rk);
    const auto at2T = R::Integrate(mesh, atT, t, Weight, rk);
    const auto wall = BoundaryMass(tensor, atT), wall2 = BoundaryMass(tensor, at2T);
    const auto initialMoment = R::PopulationMoments(mesh, initial);
    const auto moment = R::PopulationMoments(mesh, at2T);
    Near(moment.mass, 1, 1e-13L, "trajectory population");
    Check(wall[0] <= 1e-10L && wall[1] <= 1e-9L, "chart walls at T");
    Check(wall2[0] <= 2e-7L && wall2[1] <= 1e-6L, "chart walls at 2T");
    const Real dE = Weight * (moment.meanEnergyOffsetJ - initialMoment.meanEnergyOffsetJ);
    Near(dE + 2 * (at2T[n] - w[0] + at2T[n + 1] - w[1]), 0, 1e-13L * w[0],
         "trajectory total energy");
    std::cout << "F2 side=" << tensor.side << " 2T_wave_ratios=" << at2T[n] / w[0] << ',' << at2T[n + 1] / w[1]
              << " 2T_delta_energy_variance_J2=" << moment.varianceEnergyJ2 - initialMoment.varianceEnergyJ2
              << " edge_mass=" << wall2[0] << " outside_mass=" << wall2[1]
              << " min_population=" << *std::min_element(at2T.begin(), at2T.begin() + n) << '\n';
    if (output) {
      // Save unrounded C++ outputs with mesh and unit metadata for the
      // independently integrated Python chart. The comparison adds
      // reference values and differences to a separate receipt.
      std::ofstream csv(std::string(output) + "/f2-" + std::to_string(tensor.side) + ".csv");
      csv << std::scientific << std::setprecision(std::numeric_limits<Real>::max_digits10);
      csv << "delta,time,plus_ratio,minus_ratio,delta_var_j2,edge_mass,outside_mass\n";
      csv << step << ",T," << atT[n] / w[0] << ',' << atT[n + 1] / w[1] << ','
          << R::PopulationMoments(mesh, atT).varianceEnergyJ2 - initialMoment.varianceEnergyJ2
          << ',' << wall[0] << ',' << wall[1] << '\n';
      csv << step << ",2T," << at2T[n] / w[0] << ',' << at2T[n + 1] / w[1] << ','
          << moment.varianceEnergyJ2 - initialMoment.varianceEnergyJ2
          << ',' << wall2[0] << ',' << wall2[1] << '\n';
      csv.close();
      Check(bool(csv), "failed to write F2 mesh CSV");
    }
    if (radius == 40) {
      baseT = {atT[n], atT[n + 1]};
      base2T = {at2T[n], at2T[n + 1]};
      auto empty = initial;
      empty[n + 1] = 0;
      Check(R::Integrate(mesh, empty, 2 * t, Weight, rk).back() == 0, "zero-power bin invariant");
      auto half = rk;
      half.maximumStepS /= 2;
      const auto tighter = R::Integrate(mesh, initial, 2 * t, Weight, half);
      for (std::size_t b = 0; b < 2; ++b)
        Near(tighter[n + b], at2T[n + b], 1e-11L * w[b], "RK step cap convergence");
    }
  }
  Check(previous[0] <= 7.4e-6L && previous[1] <= 3.6e-6L, "finest moment quadrature error");
  for (const bool inward : {true, false}) {
    constexpr Real step = 0.006L;
    const auto tensor = R::MakeChartMesh(chart, step, inward ? 40 : 50, inward);
    const auto n = tensor.mesh.nodes.size();
    const auto initial = R::InitialGaussian(tensor, step, Sig, w);
    const auto atT = R::Integrate(tensor.mesh, initial, t, Weight, rk);
    const auto at2T = R::Integrate(tensor.mesh, atT, t, Weight, rk);
    for (std::size_t b = 0; b < 2; ++b) {
      Near(atT[n + b], baseT[b], w[b] * 1e-7L, "boundary perturbation at T");
      Near(at2T[n + b], base2T[b], w[b] * 1e-7L, "boundary perturbation at 2T");
    }
  }
}

} // namespace

int main(int argc, char** argv) {
  std::cout << std::scientific << std::setprecision(12);
  try {
    Check(argc <= 2, "usage: continuum [output-directory]");
    StoppedOrbit(argc == 2 ? argv[1] : nullptr);
    Equilibrium();
    ChartChecks(argc == 2 ? argv[1] : nullptr);
  } catch (const std::exception& e) {
    std::cerr << "A5.1 development check: " << e.what() << '\n';
    return 1;
  }
  std::cout << "A5.1 development checks PASS\n";
}
