// test_static_cells.cpp -- ring-cell integrals of the static atmosphere:
// mass and integral of p, both proportional to
//     I(a, b) = integral of r^2 exp[3 (r0/r - 1)] dr over [a, b].
//
// The library evaluates I with a 16-point Gauss-Legendre rule on panels
// (wind_profiles.hpp).  It is checked here against two independent
// evaluations:
//   * second evaluation (gate 1e-13): the closed form with the exponential
//     integral, e^-3 [F(b) - F(a)],
//     F(r) = exp(c/r)(r^3/3 + c r^2/6 + c^2 r/6) - (c^3/6) Ei(c/r), c = 3 r0,
//     in long double with the test's own Ei series;
//   * the adaptive Gauss-Kronrod quadrature of the literal integrand.
// on every radial cell of the four meshes, on every ring cell of the four
// mesh pairs, on thin and on wide cells and on cells below r0.
//
// The test also measures what the choice of method rests on: how far the
// closed form cancels on the mesh cells when it is evaluated in binary64,
// and that the Gauss rule does not change when its panels are refined.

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

/// Literal integrand r^2 exp[3 (r0/r - 1)] of the brief.
long double Integrand(long double r) { return r * r * std::exp(3.0L * (kModel.r0 / r - 1.0L)); }

/// Adaptive integral of the literal integrand; a failure makes
/// *worst_estimate infinite.
long double Quad(long double a, long double b, long double* worst_estimate) {
  const st::QuadratureResult r = st::Integrate(Integrand, a, b);
  if (!r.converged) *worst_estimate = HUGE_VALL;
  *worst_estimate = std::fmax(*worst_estimate, r.RelError());
  return r.value;
}

/// The Ei closed form evaluated entirely in binary64, as a solver would
/// evaluate it (std::expint is the C++17 library function).
double ClosedFormBinary64(double r0, double a, double b) {
  const double c = 3.0 * r0;
  const auto antiderivative = [c](double r) {
    return std::exp(c / r) * (r * r * r / 3.0 + c * r * r / 6.0 + c * c * r / 6.0) -
           c * c * c / 6.0 * std::expint(c / r);
  };
  return std::exp(-3.0) * (antiderivative(b) - antiderivative(a));
}

void TestRadialCells() {
  long double worst_estimate = 0.0L;
  st::Worst against_ei, against_quad, refinement, binary64;
  long cells = 0;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    for (std::size_t i = 0; i + 1 < r.size(); ++i) {
      const long double a = r[i], b = r[i + 1];
      const auto label = [&] {
        return "N = " + std::to_string(st::kRadialCells[mesh]) + ", cell " + std::to_string(i);
      };
      const long double library = sol::StaticRadialIntegral(kParams, a, b);
      against_ei.AddLazy(st::RelErr(library, st::StaticRadialIntegralEi(kModel.r0, a, b)), label);
      against_quad.AddLazy(st::RelErr(library, Quad(a, b, &worst_estimate)), label);
      refinement.AddLazy(st::RelErr(sol::StaticRadialIntegral(kParams, a, b, 2), library), label);
      refinement.AddLazy(st::RelErr(sol::StaticRadialIntegral(kParams, a, b, 5), library), label);
      binary64.AddLazy(st::RelErr(ClosedFormBinary64(kParams.r0_m, r[i], r[i + 1]), library),
                       label);
      ++cells;
    }
  }
  st::Note(std::to_string(cells) + " radial cells of the four meshes checked");
  st::CheckLE("radial integral against the Ei closed form, every mesh cell (" +
                  against_ei.where + ")",
              against_ei.value, st::kStaticGate, "static radial integral against the Ei form");
  st::CheckLE("radial integral against adaptive quadrature, every mesh cell (" +
                  against_quad.where + ")",
              against_quad.value, st::kStaticGate,
              "static radial integral against adaptive quadrature");
  st::CheckLE("Gauss rule unchanged by 2 and 5 times finer panels (" + refinement.where + ")",
              refinement.value, 1.0e-17L, "static radial integral, change under refinement");
  st::CheckLE("quadrature error estimates of the radial cells", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
  // The reason for the method: the closed form in binary64 on the same cells.
  st::Note("Ei closed form evaluated in binary64 on the mesh cells: worst relative error " +
           st::Sci(binary64.value) + " (" + binary64.where + "); requirement 1e-13");
  st::Check(binary64.value > st::kStaticGate,
            "the binary64 closed form does not meet 1e-13 on the mesh cells",
            "worst " + st::Sci(binary64.value));
}

void TestRingCells() {
  const long double two_pi = 2.0L * st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst mass_quad, pressure_quad, mass_ei, pressure_ei, additivity;
  long cells = 0;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nr = r.size() - 1, nt = t.size() - 1;
    const std::string mesh_name =
        std::to_string(st::kRadialCells[mesh]) + " x " + std::to_string(st::kThetaCells[mesh]);
    std::vector<long double> radial_quad(nr), radial_ei(nr), band(nt);
    for (std::size_t i = 0; i < nr; ++i) {
      radial_quad[i] = Quad(r[i], r[i + 1], &worst_estimate);
      radial_ei[i] = st::StaticRadialIntegralEi(kModel.r0, r[i], r[i + 1]);
    }
    for (std::size_t j = 0; j < nt; ++j) {
      const st::QuadratureResult q =
          st::Integrate([](long double x) { return std::sin(x); }, t[j], t[j + 1]);
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      band[j] = q.value;
    }
    st::CompensatedSum total_mass, total_pressure;
    for (std::size_t i = 0; i < nr; ++i) {
      for (std::size_t j = 0; j < nt; ++j) {
        const sol::RingCell cell{r[i], r[i + 1], t[j], t[j + 1]};
        const auto label = [&] {
          return mesh_name + " cell (" + std::to_string(i) + ", " + std::to_string(j) + ")";
        };
        const long double mass = sol::StaticCellMass(kParams, cell);
        const long double pressure = sol::StaticCellPressureIntegral(kParams, cell);
        total_mass.Add(mass);
        total_pressure.Add(pressure);
        // Literal: rho = rho0 exp[...], p = cT2 rho.
        const long double angular = two_pi * band[j];
        mass_quad.AddLazy(st::RelErr(mass, kModel.rho0 * radial_quad[i] * angular), label);
        mass_ei.AddLazy(st::RelErr(mass, kModel.rho0 * radial_ei[i] * angular), label);
        pressure_quad.AddLazy(
            st::RelErr(pressure, kModel.CT2() * kModel.rho0 * radial_quad[i] * angular), label);
        pressure_ei.AddLazy(
            st::RelErr(pressure, kModel.CT2() * kModel.rho0 * radial_ei[i] * angular), label);
        ++cells;
      }
    }
    const sol::RingCell domain{r.front(), r.back(), t.front(), t.back()};
    additivity.Add(st::RelErr(total_mass.Value(), sol::StaticCellMass(kParams, domain)),
                   mesh_name + " mass");
    additivity.Add(
        st::RelErr(total_pressure.Value(), sol::StaticCellPressureIntegral(kParams, domain)),
        mesh_name + " integral of p");
  }
  st::Note(std::to_string(cells) + " ring cells checked");
  st::CheckLE("static mass against the Ei closed form, every cell (" + mass_ei.where + ")",
              mass_ei.value, st::kStaticGate, "static mass against the Ei form");
  st::CheckLE("static integral of p against the Ei closed form, every cell (" +
                  pressure_ei.where + ")",
              pressure_ei.value, st::kStaticGate, "static integral of p against the Ei form");
  st::CheckLE("static mass against adaptive quadrature, every cell (" + mass_quad.where + ")",
              mass_quad.value, st::kStaticGate, "static mass against adaptive quadrature");
  st::CheckLE("static integral of p against adaptive quadrature, every cell (" +
                  pressure_quad.where + ")",
              pressure_quad.value, st::kStaticGate,
              "static integral of p against adaptive quadrature");
  st::CheckLE("sum over the cells = domain as one cell (" + additivity.where + ")",
              additivity.value, st::kStaticGate, "additivity, relative difference");
  st::CheckLE("quadrature error estimates of the ring cells", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestThinAndWide() {
  long double worst_estimate = 0.0L;
  // Thin cells: the Gauss rule keeps its relative accuracy, the closed form
  // loses about 1/delta digits even in long double.
  st::Worst thin, thin_ei;
  for (long double delta : {1.0e-4L, 1.0e-6L, 1.0e-8L, 1.0e-10L, 1.0e-12L}) {
    for (long double radius : {2.5L, 4.0L, 10.0L, 30.0L, 50.0L}) {
      const long double a = radius * kModel.r_sun;
      const long double b = a * (1.0L + delta);
      const std::string label = "delta " + st::Sci(delta) + " at " + st::Full(radius) + " R_sun";
      const long double library = sol::StaticRadialIntegral(kParams, a, b);
      thin.Add(st::RelErr(library, Quad(a, b, &worst_estimate)), label);
      thin_ei.Add(st::RelErr(st::StaticRadialIntegralEi(kModel.r0, a, b), library), label);
    }
  }
  st::CheckLE("thin cells, relative width 1e-4..1e-12, against adaptive quadrature (" +
                  thin.where + ")",
              thin.value, st::kStaticGate, "static radial integral against adaptive quadrature");
  st::Note("Ei closed form in long double on the same thin cells: worst relative difference " +
           st::Sci(thin_ei.value) + " (" + thin_ei.where + ")");
  // A thin cell is the midpoint value times the width to second order.
  {
    const long double a = 10.0L * kModel.r_sun, b = a * (1.0L + 1.0e-9L);
    st::CheckLE("thin cell against midpoint value times width",
                st::RelErr(sol::StaticRadialIntegral(kParams, a, b),
                           Integrand(0.5L * (a + b)) * (b - a)),
                st::kStaticGate, "static radial integral against adaptive quadrature");
  }
  // Wide cells and cells below r0 (many panels, stiffer integrand).
  st::Worst wide_quad, wide_ei, refinement;
  st::Random random(3ULL);
  std::vector<std::pair<long double, long double>> intervals = {
      {kModel.r_in, kModel.r_out},
      {kModel.r0, 1000.0L * kModel.r0},
      {0.5L * kModel.r0, 2.0L * kModel.r0},
      {0.2L * kModel.r0, kModel.r0},
      {0.05L * kModel.r0, 0.06L * kModel.r0}};
  for (int trial = 0; trial < 60; ++trial) {
    const long double a = random.LogUniform(0.1L * kModel.r0, 30.0L * kModel.r0);
    intervals.emplace_back(a, a * (1.0L + random.LogUniform(1.0e-3L, 30.0L)));
  }
  for (const auto& interval : intervals) {
    const long double a = interval.first, b = interval.second;
    const std::string label =
        "[" + st::Full(a / kModel.r0) + ", " + st::Full(b / kModel.r0) + "] r0";
    const long double library = sol::StaticRadialIntegral(kParams, a, b);
    wide_quad.Add(st::RelErr(library, Quad(a, b, &worst_estimate)), label);
    wide_ei.Add(st::RelErr(library, st::StaticRadialIntegralEi(kModel.r0, a, b)), label);
    refinement.Add(st::RelErr(sol::StaticRadialIntegral(kParams, a, b, 3), library), label);
  }
  st::CheckLE("wide cells and cells below r0 against adaptive quadrature (" + wide_quad.where +
                  ")",
              wide_quad.value, st::kStaticGate,
              "static radial integral against adaptive quadrature");
  st::CheckLE("wide cells and cells below r0 against the Ei closed form (" + wide_ei.where + ")",
              wide_ei.value, st::kStaticGate, "static radial integral against the Ei form");
  st::CheckLE("wide cells: Gauss rule unchanged by 3 times finer panels (" + refinement.where +
                  ")",
              refinement.value, 1.0e-17L, "static radial integral, change under refinement");
  st::CheckLE("quadrature error estimates of the thin and wide cells", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
  st::Check(sol::StaticRadialIntegral(kParams, kModel.r_in, kModel.r_in) == 0.0L,
            "zero-width interval gives exactly 0");
  const long double domain = sol::StaticCellMass(
      kParams, sol::RingCell{kModel.r_in, kModel.r_out, 0.0L, 1.5707963267948966L});
  st::Note("static mass of the domain 2.5..50 R_sun, theta in [0, pi/2]: " + st::Full(domain) +
           " kg");
}

void TestNested() {
  // The volume element and the factor 2 pi, by a nested 2-D quadrature of
  // the literal density and pressure on sample cells.
  std::vector<sol::RingCell> cells;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> r = st::LogRadialFaces(st::kRadialCells[mesh]);
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    const std::size_t nr = r.size() - 1, nt = t.size() - 1;
    for (std::size_t i : {std::size_t{0}, nr / 2, nr - 1}) {
      for (std::size_t j : {std::size_t{0}, nt - 1}) {
        cells.push_back(sol::RingCell{r[i], r[i + 1], t[j], t[j + 1]});
      }
    }
  }
  cells.push_back(sol::RingCell{kModel.r_in, kModel.r_out, 0.0L, 1.5707963267948966L});
  cells.push_back(sol::RingCell{kModel.r_in, 3.0L * kModel.r_in, 0.4L, 3.0L});
  const long double two_pi = 2.0L * st::kTestPi;
  long double worst_estimate = 0.0L;
  st::Worst worst;
  for (std::size_t c = 0; c < cells.size(); ++c) {
    const sol::RingCell& cell = cells[c];
    const st::QuadratureResult mass = st::Integrate2D(
        [two_pi](long double r, long double theta) {
          return two_pi * kModel.StaticRho(r) * r * r * std::sin(theta);
        },
        cell.r_min_m, cell.r_max_m, {}, cell.theta_min_rad, cell.theta_max_rad, {});
    const st::QuadratureResult pressure = st::Integrate2D(
        [two_pi](long double r, long double theta) {
          return two_pi * kModel.StaticP(r) * r * r * std::sin(theta);
        },
        cell.r_min_m, cell.r_max_m, {}, cell.theta_min_rad, cell.theta_max_rad, {});
    if (!mass.converged || !pressure.converged) worst_estimate = HUGE_VALL;
    worst_estimate = std::fmax(worst_estimate, std::fmax(mass.RelError(), pressure.RelError()));
    worst.Add(st::RelErr(sol::StaticCellMass(kParams, cell), mass.value),
              "cell " + std::to_string(c) + " mass");
    worst.Add(st::RelErr(sol::StaticCellPressureIntegral(kParams, cell), pressure.value),
              "cell " + std::to_string(c) + " integral of p");
  }
  st::CheckLE("nested 2-D quadrature, " + std::to_string(cells.size()) +
                  " sample cells, mass and integral of p (" + worst.where + ")",
              worst.value, st::kStaticGate, "static cell integrals against nested 2-D quadrature");
  st::CheckLE("quadrature error estimates of the nested integrals", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

}  // namespace

int main() {
  try {
    TestRadialCells();
    TestRingCells();
    TestThinAndWide();
    TestNested();
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.static_cells");
}
