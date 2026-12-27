// test_wind_cells.cpp -- ring-cell integrals of the wind, fluxes through
// radial faces and the heating power of shells, cell by cell on the meshes
// of the brief.
//
// Oracles:
//   * every cell of the four mesh pairs (256 x 64, 512 x 128, 769 x 193,
//     1024 x 256: 492481 cells): the library's closed form against
//     2 pi * [adaptive integral of the literal radial integrand over the
//     cell's radial interval] * [adaptive integral of sin(theta) over its
//     band].  The integrands are products of a function of r and of
//     sin(theta), for which the product of the two adaptive integrals is the
//     2-D integral;
//   * a genuinely nested 2-D adaptive quadrature of f(r) r^2 sin(theta) on
//     sample cells (polar cells, thin and thick cells, the whole domain),
//     which checks the volume element and the factor 2 pi separately;
//   * fluxes through every radial face: the point value at that radius times
//     r^2 times the band's solid angle (they must not depend on r);
//   * conservation in integral form with library values only: the energy
//     budget of a cell, [u0 gamma p A/(gamma - 1)] over its radial faces =
//     heating - u0 * gravity, and the momentum budget;
//   * additivity: the sum over the cells of a mesh equals the value of the
//     domain as one cell.

#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#include "adaptive_quadrature.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "reference_model.hpp"
#include "solar_test_support.hpp"

namespace sol = AMPS::MHD::Reference::Solar;
namespace st = amhd_solar_test;

namespace {

const sol::SolarParameters kParams;
const st::Model kModel;

constexpr int kFamilies = 6;
const char* const kFamilyName[kFamilies] = {"mass",          "radial momentum", "integral of p",
                                            "integral of Q", "kinetic energy",  "gravity force"};

/// Literal radial integrand of family k, already times r^2.
long double RadialIntegrand(int family, long double r) {
  const long double r2 = r * r;
  switch (family) {
    case 0: return kModel.WindRho(r) * r2;
    case 1: return kModel.WindRho(r) * kModel.u0 * r2;
    case 2: return kModel.WindP(r) * r2;
    case 3: return kModel.WindQ(r) * r2;
    case 4: return 0.5L * kModel.WindRho(r) * kModel.u0 * kModel.u0 * r2;
    default: return kModel.WindRho(r) * kModel.gm / r2 * r2;
  }
}

/// The library's value of family k for a cell.
long double Library(int family, const sol::RingCell& cell) {
  switch (family) {
    case 0: return sol::WindCellMass(kParams, cell);
    case 1: return sol::WindCellRadialMomentum(kParams, cell);
    case 2: return sol::WindCellPressureIntegral(kParams, cell);
    case 3: return sol::WindCellHeatingPower(kParams, cell);
    case 4: return sol::WindCellKineticEnergy(kParams, cell);
    default: return sol::WindCellGravityForce(kParams, cell);
  }
}

/// Converged adaptive integral; a failure makes *worst_estimate infinite.
template <class F>
long double Quad(const F& f, long double a, long double b, long double* worst_estimate) {
  const st::QuadratureResult r = st::Integrate(f, a, b);
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

void TestMeshes() {
  const long double two_pi = 2.0L * st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst worst[kFamilies];
  st::Worst additivity, magnetic_flux, mass_flux;
  long cells = 0, faces = 0;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nr = r.size() - 1, nt = t.size() - 1;
    const std::string mesh_name =
        std::to_string(st::kRadialCells[mesh]) + " x " + std::to_string(st::kThetaCells[mesh]);
    // Adaptive integrals: one per radial interval and family, one per band.
    std::vector<std::vector<long double>> radial(kFamilies, std::vector<long double>(nr));
    for (int family = 0; family < kFamilies; ++family) {
      for (std::size_t i = 0; i < nr; ++i) {
        radial[static_cast<std::size_t>(family)][i] =
            Quad([family](long double x) { return RadialIntegrand(family, x); }, r[i], r[i + 1],
                 &worst_estimate);
      }
    }
    std::vector<long double> band(nt);
    for (std::size_t j = 0; j < nt; ++j) {
      band[j] = Quad([](long double x) { return std::sin(x); }, t[j], t[j + 1], &worst_estimate);
    }
    // Every cell, every family.
    std::vector<st::CompensatedSum> total(kFamilies);
    for (std::size_t i = 0; i < nr; ++i) {
      for (std::size_t j = 0; j < nt; ++j) {
        const sol::RingCell cell{r[i], r[i + 1], t[j], t[j + 1]};
        for (int family = 0; family < kFamilies; ++family) {
          const std::size_t f = static_cast<std::size_t>(family);
          const long double value = Library(family, cell);
          total[f].Add(value);
          worst[family].AddLazy(st::RelErr(value, two_pi * radial[f][i] * band[j]), [&] {
            return mesh_name + " cell (" + std::to_string(i) + ", " + std::to_string(j) + ")";
          });
        }
        ++cells;
      }
    }
    // Additivity: the domain as one cell.
    const sol::RingCell domain{r.front(), r.back(), t.front(), t.back()};
    for (int family = 0; family < kFamilies; ++family) {
      additivity.Add(st::RelErr(total[static_cast<std::size_t>(family)].Value(),
                                Library(family, domain)),
                     mesh_name + " " + kFamilyName[family]);
    }
    // Fluxes through every radial face of every band: the literal point
    // value at that radius, times r^2, times the band's solid angle.
    for (std::size_t j = 0; j < nt; ++j) {
      const long double flux_b = sol::RadialMagneticFlux(kParams, t[j], t[j + 1]);
      const long double flux_m = sol::WindMassFlux(kParams, t[j], t[j + 1]);
      for (std::size_t i = 0; i <= nr; ++i) {
        const long double x = r[i];
        const auto label = [&] {
          return mesh_name + " face " + std::to_string(i) + ", band " + std::to_string(j);
        };
        magnetic_flux.AddLazy(st::RelErr(flux_b, two_pi * kModel.WindB(x) * x * x * band[j]),
                              label);
        mass_flux.AddLazy(
            st::RelErr(flux_m, two_pi * kModel.WindRho(x) * kModel.u0 * x * x * band[j]), label);
        ++faces;
      }
    }
  }
  st::Note(std::to_string(cells) + " ring cells and " + std::to_string(faces) +
           " radial faces checked");
  for (int family = 0; family < kFamilies; ++family) {
    st::CheckLE(std::string("wind ") + kFamilyName[family] + ", every cell (" +
                    worst[family].where + ")",
                worst[family].value, st::kGate,
                std::string("wind ") + kFamilyName[family] + ", relative difference");
  }
  st::CheckLE("radial magnetic flux, every face and band (" + magnetic_flux.where + ")",
              magnetic_flux.value, st::kGate, "radial magnetic flux, relative difference");
  st::CheckLE("wind mass flux, every face and band (" + mass_flux.where + ")", mass_flux.value,
              st::kGate, "wind mass flux, relative difference");
  st::CheckLE("sum over the cells = domain as one cell (" + additivity.where + ")",
              additivity.value, st::kGate, "additivity, relative difference");
  st::CheckLE("quadrature error estimates of the mesh checks", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestNested() {
  // Sample cells: the first, a middle and the last radial cell of each mesh
  // combined with the polar band, a band across theta_c and the last band;
  // thick shells; the whole domain; a cell on the south pole.
  std::vector<sol::RingCell> cells;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nr = r.size() - 1, nt = t.size() - 1;
    for (std::size_t i : {std::size_t{0}, nr / 3, nr - 1}) {
      for (std::size_t j : {std::size_t{0}, nt / 4, nt - 1}) {
        cells.push_back(sol::RingCell{r[i], r[i + 1], t[j], t[j + 1]});
      }
    }
  }
  cells.push_back(sol::RingCell{kModel.r_in, kModel.r_out, 0.0L, 1.5707963267948966L});
  cells.push_back(sol::RingCell{kModel.r_in, 2.0L * kModel.r_in, 0.3L, 2.9L});
  cells.push_back(sol::RingCell{7.0L * kModel.r_sun, 7.0L * kModel.r_sun * (1.0L + 1.0e-6L),
                                1.0L, 1.0L + 1.0e-6L});
  cells.push_back(sol::RingCell{3.0L * kModel.r_sun, 9.0L * kModel.r_sun, 3.0L,
                                3.141592653589793L});
  const long double two_pi = 2.0L * st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst worst;
  for (std::size_t c = 0; c < cells.size(); ++c) {
    const sol::RingCell& cell = cells[c];
    for (int family = 0; family < kFamilies; ++family) {
      const st::QuadratureResult q = st::Integrate2D(
          [family, two_pi](long double r, long double theta) {
            // RadialIntegrand already contains r^2.
            return two_pi * RadialIntegrand(family, r) * std::sin(theta);
          },
          cell.r_min_m, cell.r_max_m, {}, cell.theta_min_rad, cell.theta_max_rad, {});
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      worst.Add(st::RelErr(Library(family, cell), q.value),
                "cell " + std::to_string(c) + " " + kFamilyName[family]);
    }
  }
  st::CheckLE("nested 2-D quadrature, " + std::to_string(cells.size()) +
                  " sample cells, six integrals (" + worst.where + ")",
              worst.value, st::kGate, "wind cell integrals against nested 2-D quadrature");
  st::CheckLE("quadrature error estimates of the nested integrals", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
  // Zero-measure cells.
  const sol::RingCell flat_r{kModel.r_in, kModel.r_in, 0.2L, 0.4L};
  const sol::RingCell flat_t{kModel.r_in, 2.0L * kModel.r_in, 0.2L, 0.2L};
  bool zero = true;
  for (int family = 0; family < kFamilies; ++family) {
    if (Library(family, flat_r) != 0.0L || Library(family, flat_t) != 0.0L) zero = false;
  }
  st::Check(zero, "cells of zero radial or angular width give exactly 0");
}

void TestShellHeating() {
  // Random shells between faces of the meshes, random bands between faces.
  st::Random random(77ULL);
  const long double two_pi = 2.0L * st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst worst;
  for (int trial = 0; trial < 200; ++trial) {
    const int mesh = trial % 4;
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    std::size_t i1 = random.Next() % r.size(), i2 = random.Next() % r.size();
    std::size_t j1 = random.Next() % t.size(), j2 = random.Next() % t.size();
    if (i1 > i2) std::swap(i1, i2);
    if (j1 > j2) std::swap(j1, j2);
    if (i1 == i2 || j1 == j2) continue;
    const long double radial =
        Quad([](long double x) { return RadialIntegrand(3, x); }, r[i1], r[i2], &worst_estimate);
    const long double band =
        Quad([](long double x) { return std::sin(x); }, t[j1], t[j2], &worst_estimate);
    worst.Add(st::RelErr(sol::WindShellHeatingPower(kParams, r[i1], r[i2], t[j1], t[j2]),
                         two_pi * radial * band),
              "trial " + std::to_string(trial));
  }
  // The whole domain of the brief and the full sphere outside r0.
  const long double half_pi = 1.5707963267948966L;
  const long double radial = Quad([](long double x) { return RadialIntegrand(3, x); },
                                  kModel.r_in, kModel.r_out, &worst_estimate);
  const long double band =
      Quad([](long double x) { return std::sin(x); }, 0.0L, half_pi, &worst_estimate);
  const long double domain =
      sol::WindShellHeatingPower(kParams, kModel.r_in, kModel.r_out, 0.0L, half_pi);
  worst.Add(st::RelErr(domain, two_pi * radial * band), "whole domain");
  st::Note("heating power of the domain 2.5..50 R_sun, theta in [0, pi/2]: " + st::Full(domain) +
           " W");
  st::CheckLE("heating power of shells against adaptive quadrature (" + worst.where + ")",
              worst.value, st::kGate, "shell heating power, relative difference");
  st::CheckLE("quadrature error estimates of the shell integrals", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
  // Elementary value: to infinity over the full sphere it is 4 pi Q0 r0^3.
  const sol::DerivedConstants d = sol::Derive(kParams);
  const long double r0 = kParams.r0_m;
  const long double far = sol::WindShellHeatingPower(kParams, r0, 1.0e30L * r0, 0.0L,
                                                     3.141592653589793L);
  st::CheckLE("heating power of r0..1e30 r0 over the sphere = 4 pi Q0 r0^3",
              st::RelErr(far, 4.0L * st::kTestPi * d.q0_W_m3 * r0 * r0 * r0), st::kGate,
              "shell heating power, relative difference");
}

void TestBudgets() {
  // Steady conservation laws of the wind, integrated over a ring cell.
  //   energy:   [u0 (rho u0^2/2 + gamma p/(gamma-1)) A]_a^b = heating - u0 * gravity
  //             (the kinetic part of the flux is the same on both faces);
  //   momentum: [(rho u0^2 + p) A]_a^b - integral of (2 p / r) dV = -gravity
  //             (the geometric source 2p/r is the divergence of the unit
  //             radial vector times p; rho u0^2 A is the same on both faces).
  // Everything is a library value except the geometric source, which is an
  // adaptive integral of the library's pressure.
  const long double gamma = kParams.gamma, u0 = kParams.u0_m_s;
  long double worst_estimate = 0.0L;
  st::Worst energy, momentum, kinetic;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nt = t.size() - 1;
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      for (std::size_t j : {std::size_t{0}, nt / 2, nt - 1}) {
        const sol::RingCell cell{r[i], r[i + 1], t[j], t[j + 1]};
        const auto label = [&] {
          return "N = " + std::to_string(st::kRadialCells[mesh]) + ", cell (" +
                 std::to_string(i) + ", " + std::to_string(j) + ")";
        };
        const long double pa_a = sol::WindState(kParams, cell.r_min_m).p_Pa *
                                 sol::RadialFaceArea(cell.r_min_m, t[j], t[j + 1]);
        const long double pa_b = sol::WindState(kParams, cell.r_max_m).p_Pa *
                                 sol::RadialFaceArea(cell.r_max_m, t[j], t[j + 1]);
        const long double heating = sol::WindCellHeatingPower(kParams, cell);
        const long double gravity = sol::WindCellGravityForce(kParams, cell);
        // Energy: both sides are negative; relative to u0 * gravity.
        const long double lhs = u0 * gamma / (gamma - 1.0L) * (pa_b - pa_a);
        energy.AddLazy(std::fabs(lhs - (heating - u0 * gravity)) / (u0 * gravity), label);
        // Momentum.
        const long double source =
            sol::BandSolidAngle(t[j], t[j + 1]) *
            Quad([](long double x) { return 2.0L * sol::WindState(kParams, x).p_Pa * x; },
                 cell.r_min_m, cell.r_max_m, &worst_estimate);
        momentum.AddLazy(std::fabs((pa_b - pa_a) - source + gravity) / gravity, label);
        // Definitions tied together: kinetic energy = u0 * momentum / 2.
        kinetic.AddLazy(st::RelErr(sol::WindCellKineticEnergy(kParams, cell),
                                   0.5L * u0 * sol::WindCellRadialMomentum(kParams, cell)),
                        label);
      }
    }
  }
  const char* metric = "conservation budgets, relative residual";
  st::CheckLE("energy budget of a cell (" + energy.where + ")", energy.value, st::kGate, metric);
  st::CheckLE("momentum budget of a cell (" + momentum.where + ")", momentum.value, st::kGate,
              metric);
  st::CheckLE("kinetic energy = u0 * radial momentum / 2", kinetic.value, st::kGate, metric);
  st::CheckLE("quadrature error estimates of the budgets", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

}  // namespace

int main() {
  try {
    TestMeshes();
    TestNested();
    TestShellHeating();
    TestBudgets();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.wind_cells");
}
