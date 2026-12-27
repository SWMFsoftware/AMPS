// planar_metrics.cpp -- scoring operators for planar columns.
#include "amps_mhd/analysis/planar_metrics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace AMPS::MHD::Analysis {

namespace {

// Conserved densities (per volume) of a primitive state, planar order.
std::array<double, kComponents> Densities(const Primitive& q, double Bx, double gamma, double mu0) {
  return CellIntegrals(q, Bx, 1.0, gamma, mu0);
}

}  // namespace

Result<StepScore> ScoreStep(const PlanarColumn& col, const Planar::StepProblem& prob,
                            const Planar::Units& units, double exclusion_m) {
  const auto& cfg = col.config();
  if (cfg.motion.moving())
    return MakeError(Code::unsupported, "ScoreStep", "the frozen step score is defined on a fixed grid only");
  const int n = cfg.cells;
  const double dx = col.dx();
  const double L = cfg.length_m;
  const double x_origin = cfg.origin_m;  // lab position of the left end
  const double t = col.time();
  const double xj = prob.x0_m + prob.exact_speed_m_s * t;
  const auto scale = units.component_scale();
  const auto UL = Densities(prob.left, prob.Bx_T, cfg.gamma, cfg.mu0);
  const auto UR = Densities(prob.right, prob.Bx_T, cfg.gamma, cfg.mu0);

  StepScore s;
  const double thr = 0.5 * (UL[kMass] + UR[kMass]);
  const bool falling = UL[kMass] > UR[kMass];
  double prev = UL[kMass];
  double position = 0.0;
  bool found = false;
  for (int i = 0; i < n; ++i) {
    // Exact cut-cell fraction of the left state in cell i and its lab
    // center (both reduce bitwise to the frozen fixture's xj/dx - i and
    // (i + 0.5) dx when origin_m = 0).
    const double f = std::clamp((xj - x_origin) / dx - i, 0.0, 1.0);
    const double center = x_origin + (i + 0.5) * dx;
    for (int k = 0; k < kComponents; ++k) {
      const double expected = f * UL[k] + (1.0 - f) * UR[k];
      const double signed_err = (col.cells().q[k][i] / dx - expected) / scale[k];
      const double err = std::fabs(signed_err);
      s.profile_l1 += err * dx / L;
      if (std::fabs(center - xj) > exclusion_m) {
        const bool left = center < xj;
        double& side = left ? s.local_max_left : s.local_max_right;
        side = std::max(side, err);
        if (err > s.local_max) {
          s.local_max = err;
          s.local_cell = i;
          s.local_component = k;
          s.local_x_m = center;
          s.local_signed = signed_err;
          s.local_side = left ? "left" : "right";
        }
      }
    }
    auto prim = col.primitive(i);
    if (!prim.ok()) return prim.error();
    s.contact_pressure_defect =
        std::max(s.contact_pressure_defect, std::fabs(prim.value().p - prob.right.p) / units.p_Pa());
    // Density midpoint crossing (same rule as the frozen fixture: linear
    // interpolation between consecutive cell averages, previous value
    // starting from the left state).
    const double rho = col.cells().q[kMass][i] / dx;
    const bool crosses = falling ? (prev >= thr && rho < thr) : (prev <= thr && rho > thr);
    if (crosses) {
      ++s.midpoint_crossings;
      if (s.midpoint_crossings == 1) {
        position = center - dx + dx * (prev - thr) / (prev - rho);
        found = true;
      }
    }
    prev = rho;
  }
  s.midpoint_cells = found ? std::fabs(position - xj) / dx : std::numeric_limits<double>::infinity();
  for (int k = 0; k < kComponents; ++k) {
    const LedgerRow& row = col.ledger()[k];
    s.conservation_residual = std::max(s.conservation_residual, row.closure_relative());
    const double exact_receipt = prob.exact_speed_m_s * t * (UL[k] - UR[k]);
    s.boundary_error = std::max(s.boundary_error, std::fabs(row.inflow - exact_receipt) / (L * scale[k]));
  }
  return s;
}

std::vector<ProfileRow> StepErrorProfile(const PlanarColumn& col, const Planar::StepProblem& prob,
                                         const Planar::Units& units) {
  const auto& cfg = col.config();
  const double dx = col.dx();
  const double xj = prob.x0_m + prob.exact_speed_m_s * col.time();
  const auto scale = units.component_scale();
  const auto UL = Densities(prob.left, prob.Bx_T, cfg.gamma, cfg.mu0);
  const auto UR = Densities(prob.right, prob.Bx_T, cfg.gamma, cfg.mu0);
  std::vector<ProfileRow> rows(cfg.cells);
  for (int i = 0; i < cfg.cells; ++i) {
    const double f = std::clamp(xj / dx - i, 0.0, 1.0);
    rows[i].x_m = col.cell_center_m(i);
    for (int k = 0; k < kComponents; ++k)
      rows[i].signed_error[k] = (col.cells().q[k][i] / dx - (f * UL[k] + (1.0 - f) * UR[k])) / scale[k];
  }
  return rows;
}

std::vector<std::array<double, kComponents>> SuddenExactCells(const PlanarColumn& col,
                                                              const Planar::PistonProblem& p,
                                                              const SuddenExact& ex) {
  const auto& cfg = col.config();
  const double dx = col.dx();
  const double t = col.time();
  const double xw = col.left_position_m();
  const double xs = ex.shock_speed_m_s * t;  // exact shock position (lab)
  Primitive down;
  down.rho = ex.rho2;
  down.p = ex.p2;
  down.v = {p.U_m_s, 0.0, 0.0};
  down.B = {p.Bn_T, 0.0, 0.0};
  const auto D = Densities(down, p.Bn_T, cfg.gamma, cfg.mu0);
  const auto A = Densities(p.ambient(), p.Bn_T, cfg.gamma, cfg.mu0);
  std::vector<std::array<double, kComponents>> out(cfg.cells);
  for (int i = 0; i < cfg.cells; ++i) {
    const double a = xw + i * dx;
    const double f = std::clamp((xs - a) / dx, 0.0, 1.0);  // downstream fraction
    for (int k = 0; k < kComponents; ++k) out[i][k] = f * D[k] + (1.0 - f) * A[k];
  }
  return out;
}

Result<WallHeating> ScoreWallHeating(const PlanarColumn& col, const Planar::PistonProblem& p,
                                     const SuddenExact& ex, const Planar::Units& units,
                                     double exclusion_m, std::vector<WallHeatingRow>* rows) {
  const auto& cfg = col.config();
  const double dx = col.dx();
  const double L = cfg.length_m;
  const auto scale = units.component_scale();
  const auto exact = SuddenExactCells(col, p, ex);
  const double xs = ex.shock_speed_m_s * col.time();
  const double xw = col.left_position_m();
  WallHeating w;
  if (rows) rows->clear();
  for (int i = 0; i < cfg.cells; ++i) {
    const double center = col.cell_center_m(i);
    auto prim = col.primitive(i);
    if (!prim.ok()) return prim.error();
    const Primitive& q = prim.value();
    WallHeatingRow r;
    r.distance_from_wall_m = center - xw;
    r.density_rel = (q.rho - ex.rho2) / ex.rho2;
    r.pressure_rel = (q.p - ex.p2) / ex.p2;
    r.entropy_proxy = std::log((q.p / ex.p2) * std::pow(ex.rho2 / q.rho, cfg.gamma));
    r.velocity_rel = (q.v.x - p.U_m_s) / p.U_m_s;
    const bool scored = std::fabs(center - xs) > exclusion_m;
    for (int k = 0; k < kComponents; ++k) {
      r.conserved_error[k] = (col.cells().q[k][i] / dx - exact[i][k]) / scale[k];
      if (scored) {
        const double e = std::fabs(r.conserved_error[k]);
        w.integrated_abs += e * dx / L;
        if (e > w.local_max) {
          w.local_max = e;
          w.local_cell = i;
          w.local_component = k;
          w.local_distance_from_wall_m = r.distance_from_wall_m;
        }
      }
    }
    if (i == 0) {
      w.wall_density_rel = r.density_rel;
      w.wall_pressure_rel = r.pressure_rel;
      w.wall_entropy_proxy = r.entropy_proxy;
      w.wall_velocity_rel = r.velocity_rel;
    }
    if (rows && center < xs + exclusion_m) rows->push_back(r);  // downstream and band only
  }
  return w;
}

Result<std::vector<double>> RemapConservative(const std::vector<double>& re, const std::vector<double>& rq,
                                              const std::vector<double>& ce, double outside, int order) {
  if (rq.empty() || re.size() != rq.size() + 1 || ce.size() < 2 || (order != 0 && order != 1) ||
      !std::isfinite(outside))
    return MakeError(Code::invalid_input, "RemapConservative",
                     "need >= 1 reference and candidate cell, edges = cells + 1, order 0 or 1, finite outside value");
  for (const auto* edges : {&re, &ce})
    for (std::size_t j = 0; j < edges->size(); ++j)
      if (!std::isfinite((*edges)[j]) || (j > 0 && !((*edges)[j] > (*edges)[j - 1])))
        return MakeError(Code::invalid_input, "RemapConservative", "edges must be finite and strictly increasing");
  const std::size_t nr = rq.size();
  const std::size_t nc = ce.size() - 1;
  // Per-volume averages and limited slopes of the reference.
  std::vector<double> avg(nr), slope(nr, 0.0);
  for (std::size_t j = 0; j < nr; ++j) avg[j] = rq[j] / (re[j + 1] - re[j]);
  if (order == 1) {
    for (std::size_t j = 1; j + 1 < nr; ++j) {
      const double hl = 0.5 * (re[j + 1] - re[j - 1]);
      const double hr = 0.5 * (re[j + 2] - re[j]);
      const double dl = (avg[j] - avg[j - 1]) / hl;
      const double dr = (avg[j + 1] - avg[j]) / hr;
      slope[j] = (dl * dr <= 0.0) ? 0.0 : (dl > 0 ? std::min(dl, dr) : std::max(dl, dr));
    }
  }
  std::vector<double> out(nc, 0.0);
  std::size_t j0 = 0;
  for (std::size_t i = 0; i < nc; ++i) {
    const double a = ce[i], b = ce[i + 1];
    double integral = 0.0;
    // Portions outside the reference support use the declared exterior value.
    if (a < re.front()) integral += outside * (std::min(b, re.front()) - a);
    if (b > re.back()) integral += outside * (b - std::max(a, re.back()));
    while (j0 < nr && re[j0 + 1] <= a) ++j0;
    for (std::size_t j = j0; j < nr && re[j] < b; ++j) {
      const double lo = std::max(a, re[j]), hi = std::min(b, re[j + 1]);
      if (hi <= lo) continue;
      const double xc = 0.5 * (re[j] + re[j + 1]);
      // Exact integral of avg + slope (x - xc) over [lo, hi].
      integral += avg[j] * (hi - lo) + slope[j] * 0.5 * ((hi - xc) * (hi - xc) - (lo - xc) * (lo - xc));
    }
    out[i] = integral;
  }
  return out;
}

}  // namespace AMPS::MHD::Analysis
