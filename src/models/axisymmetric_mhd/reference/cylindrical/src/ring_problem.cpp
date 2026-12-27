// ring_problem.cpp -- magnetic-ring-1 driver: mesh alignment, time stepping,
// bin integrals, flank transport and self-consistency diagnostics.
// See ring_problem.hpp for the problem statement.  SI units.

#include "amps_mhd_reference_cylindrical/ring_problem.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

#include "amps_mhd_reference_cylindrical/stencils.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

namespace {

constexpr const char* kWhere = "Cylindrical::RunRing";
const double kPi = std::acos(-1.0);

/// A length (in units of r0) must be a whole number of cells.  The tolerance
/// 1e-9 cells is far above the rounding of decimal inputs such as 1.15 * 512
/// and far below any meaningful misalignment.
constexpr double kAlignmentToleranceCells = 1.0e-9;

/// The boundary counts as undisturbed while every monitored quantity stays
/// within this fraction of its background scale.  The scheme itself perturbs
/// a uniform state by a few 1e-15 per hundred steps (test_background), so
/// 1e-12 separates round-off from a physical disturbance of 5e-12 of the ring
/// amplitude A = 0.2.
constexpr double kBoundaryTolerance = 1.0e-12;

/// Tolerance of the t = 0 bin-operator check (bins of p - p0 against the
/// closed-form Gaussian integral).  The check validates bin placement and
/// volume weighting, not accuracy: a misplaced or mis-weighted bin changes the
/// sum at the percent level, while the fourth-order bin formula is accurate
/// to better than 1e-4 for sigma >= 5 cells.
constexpr double kInitialBinOperatorTolerance = 1.0e-3;

long long AlignedCount(double length_over_r0, int cells_per_r0, const char* what) {
  const double x = length_over_r0 * cells_per_r0;
  const double k = std::round(x);
  if (!std::isfinite(x) || std::fabs(x - k) > kAlignmentToleranceCells)
    throw ReferenceError(
        ErrorKind::kInvalidInput, kWhere,
        std::string(what) + " = " + std::to_string(length_over_r0) +
            " r0 is not a whole number of cells at " + std::to_string(cells_per_r0) +
            " cells per r0 (" + std::to_string(x) +
            " cells); choose a mesh whose cell edges coincide with the bin edges");
  return static_cast<long long>(k);
}

struct BinLayout {
  int i_lo = 0, j_lo = 0;        // first cell column / row of the window
  int per_bin_r = 0, per_bin_z = 0;
};

BinLayout MakeBinLayout(const RingConfig& c, const GridSpec& g) {
  if (c.bins_r < 1 || c.bins_z < 1)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "need at least one bin per direction");
  if (!(c.window_r_hi > c.window_r_lo) || !(c.window_z_hi > c.window_z_lo))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "empty comparison window");
  BinLayout b;
  b.i_lo = static_cast<int>(AlignedCount(c.window_r_lo - c.r_min, c.cells_per_r0,
                                         "window_r_lo - r_min"));
  b.j_lo = static_cast<int>(AlignedCount(c.window_z_lo - c.z_min, c.cells_per_r0,
                                         "window_z_lo - z_min"));
  b.per_bin_r = static_cast<int>(AlignedCount((c.window_r_hi - c.window_r_lo) / c.bins_r,
                                              c.cells_per_r0, "radial bin width"));
  b.per_bin_z = static_cast<int>(AlignedCount((c.window_z_hi - c.window_z_lo) / c.bins_z,
                                              c.cells_per_r0, "axial bin width"));
  if (b.per_bin_r < 1 || b.per_bin_z < 1)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "bins are narrower than one cell");
  // The bin formulas reach two nodes / one cell beyond the window; keep the
  // window at least kGhostLayers cells inside the domain so that only evolved
  // unknowns enter.
  if (b.i_lo < kGhostLayers || b.j_lo < kGhostLayers ||
      b.i_lo + c.bins_r * b.per_bin_r > g.nr - kGhostLayers ||
      b.j_lo + c.bins_z * b.per_bin_z > g.nz - kGhostLayers)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "comparison window must lie at least " +
                             std::to_string(kGhostLayers) + " cells inside the domain");
  return b;
}

void ValidateConfig(const RingConfig& c) {
  auto positive = [](double v, const char* name) {
    if (!(v > 0.0) || !std::isfinite(v))
      throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                           std::string(name) + " must be positive and finite");
  };
  positive(c.r0_m, "r0");
  positive(c.rho0_kg_m3, "rho0");
  positive(c.alfven_speed_m_s, "Alfven speed");
  positive(c.sound_speed_m_s, "sound speed");
  positive(c.gamma - 1.0, "gamma - 1");
  positive(c.mu0_H_m, "mu0");
  positive(c.sigma, "sigma");
  positive(c.t_end_factor, "t_end factor");
  if (!std::isfinite(c.amplitude) || !(c.amplitude > -1.0))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "amplitude must exceed -1");
  if (c.cells_per_r0 < 1)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "cells_per_r0 must be positive");
  if (!(c.cfl > 0.0) || !(c.cfl <= 1.0))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "cfl must be in (0, 1]");
  if (c.steps < 0)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "steps must be >= 0");
  if (c.flank_panels < 1)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "flank_panels must be positive");
  if (!(c.flank_z_hi > c.flank_z_lo))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "empty flank z range");
}

/// Largest relative deviation from the uniform background in the outermost
/// layer of interior cells and on the boundary nodes.
double BoundaryDeviation(const Solver& s, double rho0, double e0, double bz0, double speed) {
  const GridSpec& g = s.grid();
  const State& u = s.state();
  double worst = 0.0;
  auto cell = [&](int i, int j) {
    const double r = g.r_center_m(i);
    const double d0 = std::fabs(u.q[kMass](i, j) - rho0 * r) / (rho0 * r);
    const double d1 = std::fabs(u.q[kMomentumR](i, j)) / (rho0 * speed * r);
    const double d2 = std::fabs(u.q[kMomentumZ](i, j)) / (rho0 * speed * r);
    const double d3 = std::fabs(u.q[kEnergy](i, j) - e0 * r) / (e0 * r);
    worst = std::fmax(worst, std::fmax(std::fmax(d0, d1), std::fmax(d2, d3)));
  };
  auto node = [&](int f, int m) {
    const double r = g.r_node_m(f);
    const double psi0 = 0.5 * bz0 * r * r;
    worst = std::fmax(worst, std::fabs(u.psi(f, m) - psi0) / std::fabs(psi0));
  };
  for (int j = 0; j < g.nz; ++j) {
    cell(0, j);
    cell(g.nr - 1, j);
  }
  for (int i = 0; i < g.nr; ++i) {
    cell(i, 0);
    cell(i, g.nz - 1);
  }
  for (int m = 0; m <= g.nz; ++m) {
    node(0, m);
    node(g.nr, m);
  }
  for (int f = 0; f <= g.nr; ++f) {
    node(f, 0);
    node(f, g.nz);
  }
  return worst;
}

}  // namespace

const std::array<const char*, kRingQuantities>& RingQuantityNames() {
  static const std::array<const char*, kRingQuantities> kNames = {
      "dp", "rho_vR", "rho_vz", "BR", "dBz", "drho", "dE"};
  return kNames;
}

const std::array<const char*, kRingQuantities>& RingQuantityColumns() {
  static const std::array<const char*, kRingQuantities> kColumns = {
      "int_dp_Pa_m3",   "int_rho_vR_kg_m_s", "int_rho_vz_kg_m_s", "int_BR_T_m3",
      "int_dBz_T_m3",   "int_drho_kg",       "int_dE_J"};
  return kColumns;
}

double RingAxialField_T(const RingConfig& c) {
  return std::sqrt(c.mu0_H_m * c.rho0_kg_m3) * c.alfven_speed_m_s;
}

double RingPressure_Pa(const RingConfig& c) {
  return c.rho0_kg_m3 * c.sound_speed_m_s * c.sound_speed_m_s / c.gamma;
}

double RingEndTime_s(const RingConfig& c) {
  return c.t_end_factor * c.r0_m /
         std::sqrt(c.sound_speed_m_s * c.sound_speed_m_s +
                   c.alfven_speed_m_s * c.alfven_speed_m_s);
}

GridSpec MakeRingGrid(const RingConfig& c) {
  ValidateConfig(c);
  GridSpec g;
  g.nr = static_cast<int>(AlignedCount(c.r_max - c.r_min, c.cells_per_r0, "r_max - r_min"));
  g.nz = static_cast<int>(AlignedCount(c.z_max - c.z_min, c.cells_per_r0, "z_max - z_min"));
  g.r_min_m = c.r_min * c.r0_m;
  g.r_max_m = c.r_max * c.r0_m;
  g.z_min_m = c.z_min * c.r0_m;
  g.z_max_m = c.z_max * c.r0_m;
  ValidateGrid(g);
  MakeBinLayout(c, g);  // throws on misalignment
  return g;
}

// Bin integrals.  With dV = 2 pi R dR dz and the stored unknowns (solver.hpp):
//   * rho, rho v_R, rho v_z, E: the cell integral IS the stored unknown,
//       int U dV = 2 pi dr dz q; the background rho0 R_i (E0 R_i) is removed
//       cell by cell before summation.
//   * p - p0: fourth-order cell quadrature of the centre point values,
//       int f R dR dz = dr dz [w + (1/24)(second differences of w in R and z)],
//       w = R_i (p_c - p0).
//   * B_R: by Stokes, int B_R R dR dz = -int [psi(R, z_hi) - psi(R, z_lo)] dR,
//       exact in z; the R-integral along the two bin edges uses the
//       four-point interval rule on the nodal psi.
//   * B_z - B_z0: int (B_z - B_z0) R dR dz =
//       int [dpsi(R_hi, z) - dpsi(R_lo, z)] dz, dpsi = psi - B_z0 R^2/2,
//       exact in R; the z-integral uses the same interval rule.
// A bin integral is the plain sum of these cell integrals; for the two field
// components the cell-edge terms interior to a bin cancel identically.
std::vector<RingBin> ComputeRingBins(const RingConfig& c, Solver& solver) {
  const GridSpec& g = solver.grid();
  const BinLayout lay = MakeBinLayout(c, g);
  const Solver::CenterValues& cen = solver.EvaluateCenters();
  const State& u = solver.state();
  const double dr = g.dr_m(), dz = g.dz_m();
  const double rho0 = c.rho0_kg_m3, p0 = RingPressure_Pa(c), bz0 = RingAxialField_T(c);
  const double e0 = p0 / (c.gamma - 1.0) + 0.5 * bz0 * bz0 / c.mu0_H_m;
  const double two_pi = 2.0 * kPi;
  auto wp = [&](int i, int j) { return g.r_center_m(i) * (cen.p(i, j) - p0); };
  auto dpsi = [&](int f, int m) {
    const double r = g.r_node_m(f);
    return u.psi(f, m) - 0.5 * bz0 * r * r;
  };

  std::vector<RingBin> bins;
  bins.reserve(static_cast<std::size_t>(c.bins_r) * static_cast<std::size_t>(c.bins_z));
  for (int ir = 0; ir < c.bins_r; ++ir) {
    const int i0 = lay.i_lo + ir * lay.per_bin_r, i1 = i0 + lay.per_bin_r;
    for (int iz = 0; iz < c.bins_z; ++iz) {
      const int j0 = lay.j_lo + iz * lay.per_bin_z, j1 = j0 + lay.per_bin_z;
      RingBin b;
      b.ir = ir;
      b.iz = iz;
      b.r_lo_m = g.r_node_m(i0);
      b.r_hi_m = g.r_node_m(i1);
      b.z_lo_m = g.z_node_m(j0);
      b.z_hi_m = g.z_node_m(j1);
      b.volume_m3 = kPi * (b.r_hi_m - b.r_lo_m) * (b.r_hi_m + b.r_lo_m) * (b.z_hi_m - b.z_lo_m);
      CompensatedSum mass, mom_r, mom_z, energy, pressure;
      for (int i = i0; i < i1; ++i) {
        const double r = g.r_center_m(i);
        for (int j = j0; j < j1; ++j) {
          mass.Add(u.q[kMass](i, j) - rho0 * r);
          mom_r.Add(u.q[kMomentumR](i, j));
          mom_z.Add(u.q[kMomentumZ](i, j));
          energy.Add(u.q[kEnergy](i, j) - e0 * r);
          const double w = wp(i, j);
          pressure.Add(w + Stencil::kAverageToPoint *
                               (Stencil::SecondDifference(wp(i - 1, j), w, wp(i + 1, j)) +
                                Stencil::SecondDifference(wp(i, j - 1), w, wp(i, j + 1))));
        }
      }
      CompensatedSum flux_r, flux_z;
      for (int i = i0; i < i1; ++i) {
        auto w = [&](int f) { return u.psi(f, j1) - u.psi(f, j0); };
        flux_r.Add(Stencil::IntervalMean4(w(i - 1), w(i), w(i + 1), w(i + 2)));
      }
      for (int j = j0; j < j1; ++j) {
        auto w = [&](int m) { return dpsi(i1, m) - dpsi(i0, m); };
        flux_z.Add(Stencil::IntervalMean4(w(j - 1), w(j), w(j + 1), w(j + 2)));
      }
      const double cell = two_pi * dr * dz;
      b.integral[kRingPressure] = cell * pressure.value();
      b.integral[kRingMomentumR] = cell * mom_r.value();
      b.integral[kRingMomentumZ] = cell * mom_z.value();
      b.integral[kRingFieldR] = -two_pi * dr * flux_r.value();
      b.integral[kRingFieldZ] = two_pi * dz * flux_z.value();
      b.integral[kRingDensity] = cell * mass.value();
      b.integral[kRingEnergy] = cell * energy.value();
      bins.push_back(b);
    }
  }
  return bins;
}

RingResult RunRing(const RingConfig& c) {
  const auto wall_start = std::chrono::steady_clock::now();
  RingResult r;
  r.grid = MakeRingGrid(c);  // validates the configuration
  const GridSpec& g = r.grid;
  const BinLayout lay = MakeBinLayout(c, g);
  r.cells_per_bin_r = lay.per_bin_r;
  r.cells_per_bin_z = lay.per_bin_z;

  const double a = c.sound_speed_m_s, va = c.alfven_speed_m_s;
  r.bz0_T = RingAxialField_T(c);
  r.p0_Pa = RingPressure_Pa(c);
  r.e0_J_m3 = r.p0_Pa / (c.gamma - 1.0) + 0.5 * r.bz0_T * r.bz0_T / c.mu0_H_m;
  r.fast_speed_m_s = std::sqrt(a * a + va * va);
  r.t_end_s = RingEndTime_s(c);

  // Time step from the largest initial signal speed (the hottest point is the
  // ring centre when A > 0; the gas is at rest).  The solver re-checks every
  // step against its own stability bound with the measured speed.
  const double alpha0 = std::sqrt(a * a * std::fmax(1.0, 1.0 + c.amplitude) + va * va);
  const double rate = alpha0 * (1.0 / g.dr_m() + 1.0 / g.dz_m());
  r.steps = c.steps > 0 ? c.steps
                        : static_cast<std::int64_t>(std::ceil(r.t_end_s * rate / c.cfl));
  r.dt_s = r.t_end_s / static_cast<double>(r.steps);
  r.cfl_initial = r.dt_s * rate;

  const UniformAxialField exterior(c.rho0_kg_m3, r.p0_Pa, r.bz0_T);
  const RingPressureField initial(c.rho0_kg_m3, r.p0_Pa, r.bz0_T, c.amplitude,
                                  c.ring_r * c.r0_m, c.ring_z * c.r0_m, c.sigma * c.r0_m);
  Solver solver(g, c.gamma, c.mu0_H_m, exterior, c.gauss_points);

  // Flank monitors.  Interpolated transport always; exact face receipts in
  // addition when the flank happens to coincide with cell faces.
  const double flank_r[2] = {c.flank_inner_r, c.flank_outer_r};
  int interp_id[2] = {-1, -1}, face_id[2] = {-1, -1};
  for (int k = 0; k < 2; ++k) {
    interp_id[k] = solver.AddInterpolatedSurface(flank_r[k] * c.r0_m, c.flank_z_lo * c.r0_m,
                                                 c.flank_z_hi * c.r0_m, c.flank_panels,
                                                 c.flank_gauss_points);
    const double xf = (flank_r[k] - c.r_min) * c.cells_per_r0;
    const double x0 = (c.flank_z_lo - c.z_min) * c.cells_per_r0;
    const double x1 = (c.flank_z_hi - c.z_min) * c.cells_per_r0;
    if (std::fabs(xf - std::round(xf)) <= kAlignmentToleranceCells &&
        std::fabs(x0 - std::round(x0)) <= kAlignmentToleranceCells &&
        std::fabs(x1 - std::round(x1)) <= kAlignmentToleranceCells)
      face_id[k] = solver.AddFaceSurface(static_cast<int>(std::round(xf)),
                                         static_cast<int>(std::round(x0)),
                                         static_cast<int>(std::round(x1)));
  }

  solver.Initialize(initial, 0.0);
  r.totals_initial = solver.Totals();

  // Bin operator check at t = 0: the window integral of p - p0 in closed form.
  // int exp(-(x - x0)^2/(2 s^2)) dx over [a, b] =
  //   s sqrt(pi/2) [erf((b-x0)/(s sqrt 2)) - erf((a-x0)/(s sqrt 2))], and
  // int exp(...) R dR = R_c * (that) - s^2 [exp(-(b-R_c)^2/2s^2) - exp(-(a-R_c)^2/2s^2)].
  {
    const std::vector<RingBin> bins0 = ComputeRingBins(c, solver);
    CompensatedSum sum;
    for (const RingBin& b : bins0) sum.Add(b.integral[kRingPressure]);
    r.initial_window_dp_J = sum.value();
    const double s = c.sigma * c.r0_m, rc = c.ring_r * c.r0_m, zc = c.ring_z * c.r0_m;
    const double ra = c.window_r_lo * c.r0_m, rb = c.window_r_hi * c.r0_m;
    const double za = c.window_z_lo * c.r0_m, zb = c.window_z_hi * c.r0_m;
    const double root = s * std::sqrt(2.0);
    const double gauss_r = s * std::sqrt(kPi / 2.0) *
                           (std::erf((rb - rc) / root) - std::erf((ra - rc) / root));
    const double gauss_z = s * std::sqrt(kPi / 2.0) *
                           (std::erf((zb - zc) / root) - std::erf((za - zc) / root));
    const double weighted_r =
        rc * gauss_r - s * s * (std::exp(-(rb - rc) * (rb - rc) / (2.0 * s * s)) -
                                std::exp(-(ra - rc) * (ra - rc) / (2.0 * s * s)));
    r.initial_window_dp_exact_J = 2.0 * kPi * c.amplitude * r.p0_Pa * weighted_r * gauss_z;
    r.initial_bin_operator_tolerance = kInitialBinOperatorTolerance;
    r.initial_window_dp_rel_error =
        r.initial_window_dp_exact_J != 0.0
            ? std::fabs(r.initial_window_dp_J - r.initial_window_dp_exact_J) /
                  std::fabs(r.initial_window_dp_exact_J)
            : std::fabs(r.initial_window_dp_J);
  }

  r.boundary_tolerance = kBoundaryTolerance;
  r.boundary_max_rel_perturbation =
      BoundaryDeviation(solver, c.rho0_kg_m3, r.e0_J_m3, r.bz0_T, r.fast_speed_m_s);
  for (std::int64_t n = 0; n < r.steps; ++n) {
    solver.Step(r.dt_s);
    r.boundary_max_rel_perturbation =
        std::fmax(r.boundary_max_rel_perturbation,
                  BoundaryDeviation(solver, c.rho0_kg_m3, r.e0_J_m3, r.bz0_T, r.fast_speed_m_s));
    if (c.progress && ((n + 1) % 50 == 0 || n + 1 == r.steps))
      std::fprintf(stderr, "  step %lld / %lld  t = %.9e s\n", static_cast<long long>(n + 1),
                   static_cast<long long>(r.steps), solver.time_s());
  }
  r.t_final_s = solver.time_s();
  r.max_cfl_observed = solver.max_cfl_observed();

  // ---- comparison data ----
  r.bins = ComputeRingBins(c, solver);
  for (int q = 0; q < kRingQuantities; ++q) {
    CompensatedSum sum;
    for (const RingBin& b : r.bins) sum.Add(std::fabs(b.integral[static_cast<std::size_t>(q)]));
    r.norm[static_cast<std::size_t>(q)] = sum.value();
  }
  const double two_pi = 2.0 * kPi;
  RingFlank* flanks[2] = {&r.flank_inner, &r.flank_outer};
  for (int k = 0; k < 2; ++k) {
    RingFlank& f = *flanks[k];
    f.r_m = flank_r[k] * c.r0_m;
    // "Away from the ring": towards -R for a flank inside the ring radius,
    // towards +R outside it.
    f.normal_sign = (flank_r[k] < c.ring_r) ? -1 : +1;
    const SurfaceTransport t = solver.InterpolatedSurfaceTransport(interp_id[k]);
    f.energy_J = f.normal_sign * two_pi * t.energy_J_per_rad;
    f.mass_kg = f.normal_sign * two_pi * t.mass_kg_per_rad;
    f.z_momentum_kg_m_s = f.normal_sign * two_pi * t.z_momentum_kg_m_s_per_rad;
    if (face_id[k] >= 0) {
      const SurfaceTransport tf = solver.FaceSurfaceTransport(face_id[k]);
      f.face_aligned = true;
      f.energy_face_J = f.normal_sign * two_pi * tf.energy_J_per_rad;
      f.mass_face_kg = f.normal_sign * two_pi * tf.mass_kg_per_rad;
      f.z_momentum_face_kg_m_s = f.normal_sign * two_pi * tf.z_momentum_kg_m_s_per_rad;
    }
  }

  // ---- diagnostics ----
  r.max_rel_divergence = solver.MaxRelativeDivergence();
  r.totals_final = solver.Totals();
  r.receipts = solver.BoundaryReceipts();
  // Budgets: change of the interior total minus the boundary receipts (minus
  // the geometric source for the R-momentum), relative to the total mass and
  // energy, and to (total mass) x (fast speed) for the momenta.
  const double m0 = r.totals_initial[kMass], e0 = r.totals_initial[kEnergy];
  const double p_scale = m0 * r.fast_speed_m_s;
  r.mass_budget_rel =
      std::fabs(r.totals_final[kMass] - r.totals_initial[kMass] - r.receipts[kMass]) / m0;
  r.energy_budget_rel =
      std::fabs(r.totals_final[kEnergy] - r.totals_initial[kEnergy] - r.receipts[kEnergy]) / e0;
  r.z_momentum_budget_rel = std::fabs(r.totals_final[kMomentumZ] - r.totals_initial[kMomentumZ] -
                                      r.receipts[kMomentumZ]) / p_scale;
  r.r_momentum_budget_rel =
      std::fabs(r.totals_final[kMomentumR] - r.totals_initial[kMomentumR] -
                r.receipts[kMomentumR] - solver.RadialMomentumSourceIntegral()) / p_scale;
  // Each step adds a few rounding errors of relative size epsilon to every
  // cell and to the receipts; 8 per step bounds their accumulation.
  r.roundoff_tolerance =
      8.0 * static_cast<double>(r.steps) * std::numeric_limits<double>::epsilon();

  // Mirror symmetry z -> 2 z_c - z of the bins (meaningful when window and
  // domain are symmetric about the ring height): even quantities must agree,
  // rho v_z and B_R must be opposite.  Reported as the largest summed
  // asymmetry relative to the norm.
  for (int q = 0; q < kRingQuantities; ++q) {
    const double parity = (q == kRingMomentumZ || q == kRingFieldR) ? -1.0 : 1.0;
    CompensatedSum asym;
    for (int ir = 0; ir < c.bins_r; ++ir)
      for (int iz = 0; iz < c.bins_z; ++iz) {
        const RingBin& b1 = r.bins[static_cast<std::size_t>(ir * c.bins_z + iz)];
        const RingBin& b2 = r.bins[static_cast<std::size_t>(ir * c.bins_z + (c.bins_z - 1 - iz))];
        asym.Add(std::fabs(b1.integral[static_cast<std::size_t>(q)] -
                           parity * b2.integral[static_cast<std::size_t>(q)]));
      }
    const double nq = r.norm[static_cast<std::size_t>(q)];
    if (nq > 0.0) r.z_mirror_asymmetry = std::fmax(r.z_mirror_asymmetry, asym.value() / nq);
  }

  const Solver::CenterValues& cen = solver.EvaluateCenters();
  r.min_density_kg_m3 = std::numeric_limits<double>::infinity();
  r.min_pressure_Pa = std::numeric_limits<double>::infinity();
  for (int i = 0; i < g.nr; ++i)
    for (int j = 0; j < g.nz; ++j) {
      r.min_density_kg_m3 = std::fmin(r.min_density_kg_m3, cen.u[kMass](i, j));
      r.min_pressure_Pa = std::fmin(r.min_pressure_Pa, cen.p(i, j));
      r.max_speed_m_s = std::fmax(r.max_speed_m_s, std::hypot(cen.v_r(i, j), cen.v_z(i, j)));
    }

  // ---- verdicts ----
  auto check = [&r](bool ok, const char* name) {
    if (!ok) r.failed_checks.push_back(name);
  };
  // Differences of neighbouring psi values are exact (Sterbenz), so the net
  // flux is a sum of four exactly known terms: at most a few rounding errors.
  r.divergence_tolerance = 8.0 * std::numeric_limits<double>::epsilon();
  check(r.max_rel_divergence <= r.divergence_tolerance, "max_rel_divergence");
  check(r.mass_budget_rel <= r.roundoff_tolerance, "mass_budget_rel");
  check(r.z_momentum_budget_rel <= r.roundoff_tolerance, "z_momentum_budget_rel");
  check(r.r_momentum_budget_rel <= r.roundoff_tolerance, "r_momentum_budget_rel");
  check(r.energy_budget_rel <= r.roundoff_tolerance, "energy_budget_rel");
  check(r.boundary_max_rel_perturbation <= r.boundary_tolerance,
        "boundary_max_rel_perturbation");
  check(r.initial_window_dp_rel_error <= r.initial_bin_operator_tolerance,
        "initial_window_dp_rel_error");
  check(std::fabs(r.t_final_s - r.t_end_s) <=
            4.0 * static_cast<double>(r.steps) * std::numeric_limits<double>::epsilon() * r.t_end_s,
        "t_final");

  r.wall_time_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_start).count();
  return r;
}

}  // namespace AMPS::MHD::Reference::Cylindrical
