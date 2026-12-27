// amhd-reference-check-piston -- self-verification of an
// amhd-lagrangian-piston output file (proposal v3, Section 9.3 item 1:
// "Verify its sudden-start shock trajectory and integrated work analytically
// before using its smooth solution").
//
// The checker re-reads the file through the strict schema reader and
// recomputes every quantity it can from the per-cell rows, independently of
// the run's own summary:
//   common   geometric consistency x_right - x_left = mass/rho per row;
//            lab mass, momentum and energy budgets from the rows against the
//            recorded boundary impulse/work integrals;
//            front at the final time recomputed with LocateLeadingFront from
//            the row centres (must reproduce the recorded value);
//            causal buffer never exhausted.
//   sudden   front speed (135-180 s) within 0.1 % of the exact M a1 and
//            wall work within 0.1 % of p2 U t (exact SuddenPistonShock).
//   ramp     180 s front located; wall position equals the expected value
//            (analytic and integrated); budgets close to round-off.
//
// Output: one "CHECK <name> <PASS|FAIL> measured=... limit=..." line per
// check and a "SUMMARY pass=N fail=M" line.  Exit 0 if all pass, 1 if any
// FAIL, 2 on an ERROR (unreadable file, missing keys, reference exception).

#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

#include "amps_mhd_reference/lagrangian_piston.hpp"
#include "amps_mhd_reference/planar_jump.hpp"

namespace ref = AMPS::MHD::Reference;

namespace {

/// Section 9.3 item 2 / brief: speed and work must match the exact sudden
/// start within 0.1 %.
constexpr double kSuddenSpeedRelTolerance = 1.0e-3;
constexpr double kSuddenWorkRelTolerance = 1.0e-3;
/// Rows store positions rounded to double; a width recomputed from two rounded
/// positions carries up to 2 ulp(|x|) absolute error.  Allow 4 ulp(|x|)/width
/// on top of the run's own round-off tolerance.
constexpr double kRowPositionUlps = 4.0;
/// The front recomputed from the rows must reproduce the recorded front: the
/// only difference is the rounding of face positions to double (~1e-16
/// relative), so 1e-12 relative is a strict but safe bound.
constexpr double kFrontReproductionRelTolerance = 1.0e-12;
/// Wall position: analytic value against the expectation and RK-integrated
/// face against the analytic value (see amhd_lagrangian_piston.cpp).
constexpr double kWallPositionRelTolerance = 1.0e-12;

int g_pass = 0, g_fail = 0;

void Check(const std::string& name, bool ok, double measured, double limit,
           const std::string& note = "") {
  std::printf("CHECK %-40s %s measured=%.9e limit=%.3e%s%s\n", name.c_str(),
              ok ? "PASS" : "FAIL", measured, limit, note.empty() ? "" : " ",
              note.c_str());
  (ok ? g_pass : g_fail)++;
}

std::string TimeTag(double t) {
  char buf[64];
  if (t == std::floor(t)) {
    std::snprintf(buf, sizeof(buf), "%.0f", t);
    return buf;
  }
  std::snprintf(buf, sizeof(buf), "%.17g", t);
  std::string s = buf;
  for (char& c : s)
    if (c == '.') c = 'p';
  return s;
}

void Usage() {
  std::fprintf(stderr,
               "usage: amhd-reference-check-piston --input FILE --mode sudden|ramp\n"
               "       [--expect-wall-position-m X]\n");
}

}  // namespace

int main(int argc, char** argv) {
  std::string input, mode;
  bool have_expected_wall = false;
  double expected_wall = 0.0;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--input" && i + 1 < argc) {
      input = argv[++i];
    } else if (a == "--mode" && i + 1 < argc) {
      mode = argv[++i];
    } else if (a == "--expect-wall-position-m" && i + 1 < argc) {
      char* end = nullptr;
      expected_wall = std::strtod(argv[++i], &end);
      if (*end != '\0' || !std::isfinite(expected_wall)) {
        Usage();
        return 2;
      }
      have_expected_wall = true;
    } else {
      Usage();
      return 2;
    }
  }
  if (input.empty() || (mode != "sudden" && mode != "ramp")) {
    Usage();
    return 2;
  }

  try {
    const ref::LagrangianPistonFile file = ref::ReadLagrangianPistonFile(input);
    const double gamma = file.GetDouble("gamma");
    const double rho1 = file.GetDouble("rho1_kg_m3");
    const double p1 = file.GetDouble("p1_Pa");
    const double U = file.GetDouble("U_m_s");
    const double ramp = file.GetDouble("ramp_s");
    const double t_end = file.GetDouble("t_final_s");
    const double t1 = file.GetDouble("front_t1_s");
    const double t2 = file.GetDouble("front_t2_s");
    const double steps = file.GetDouble("steps");
    const double cells = file.GetDouble("cells");
    const double dm = file.GetDouble("dm_kg_m2");
    const double W_wall = file.GetDouble("wall_work_J_m2");
    const double I_wall = file.GetDouble("wall_impulse_Pa_s");
    const double I_far = file.GetDouble("far_impulse_Pa_s");
    const double W_far = file.GetDouble("far_work_J_m2");
    const double roundoff = file.GetDouble("roundoff_tolerance");
    const std::string tag1 = "front_" + TimeTag(t1);
    const std::string tag2 = "front_" + TimeTag(t2);

    std::printf("INPUT %s mode=%s cells=%.0f steps=%.0f start=%s\n",
                input.c_str(), mode.c_str(), cells, steps,
                file.Get("start").c_str());

    // ---- Row count and per-row geometry. ----
    Check("row_count_equals_cells",
          static_cast<double>(file.rows.size()) == cells,
          static_cast<double>(file.rows.size()), cells);
    double geom = 0.0, geom_limit_worst = 0.0;
    double worst_position_ratio = 0.0;  // max |x_right| / width over rows
    bool geom_ok = true;
    long double M = 0.0L, P = 0.0L, Pabs = 0.0L, E = 0.0L, lab_mass = 0.0L;
    std::vector<double> xc(file.rows.size()), rho(file.rows.size());
    for (std::size_t j = 0; j < file.rows.size(); ++j) {
      const auto& r = file.rows[j];
      const double width = r[1] - r[0];
      const double ref_width = r[2] / r[5];
      const double rel = std::fabs(width - ref_width) / ref_width;
      const double limit =
          roundoff + kRowPositionUlps * DBL_EPSILON * std::fabs(r[1]) / ref_width;
      worst_position_ratio = std::fmax(worst_position_ratio, std::fabs(r[1]) / ref_width);
      if (rel > limit) geom_ok = false;
      if (rel > geom) {
        geom = rel;
        geom_limit_worst = limit;
      }
      if (j > 0 && r[0] != file.rows[j - 1][1]) geom_ok = false;  // shared faces
      M += r[2];
      P += r[3];
      Pabs += std::fabs(static_cast<long double>(r[3]));
      E += r[4];
      lab_mass += static_cast<long double>(width) * r[5];
      xc[j] = 0.5 * (r[0] + r[1]);
      rho[j] = r[5];
    }
    Check("rows_geometric_consistency", geom_ok, geom,
          geom_limit_worst > 0.0 ? geom_limit_worst : roundoff,
          "(|dx - dm/rho|/(dm/rho), faces shared)");

    // ---- Budgets from rows. ----
    const long double M0 = static_cast<long double>(cells) * dm;
    const double e1 = p1 / ((gamma - 1.0) * rho1);
    const long double E0 = M0 * e1;
    const double mass_rel = static_cast<double>(std::fabs(M - M0) / M0);
    Check("rows_lagrangian_mass", mass_rel <= roundoff, mass_rel, roundoff);
    // Lab mass uses widths of rounded positions: each width carries at most
    // kRowPositionUlps ulp(|x|) absolute error, i.e. a relative error bounded
    // by kRowPositionUlps eps max_j(|x_j|/width_j); the mass-weighted sum
    // cannot exceed the worst cell.
    const double lab_mass_rel = static_cast<double>(std::fabs(lab_mass - M0) / M0);
    const double lab_limit =
        roundoff + kRowPositionUlps * DBL_EPSILON * worst_position_ratio;
    Check("rows_lab_mass", lab_mass_rel <= lab_limit, lab_mass_rel, lab_limit);
    const long double P_scale =
        std::fmax(Pabs, std::fmax(std::fabs((long double)I_wall),
                                  std::fabs((long double)I_far)));
    const double mom_rel = static_cast<double>(
        std::fabs(P - (static_cast<long double>(I_wall) - I_far)) / P_scale);
    // Rows store dm*v rounded once more: +2 eps per row in the sum bound.
    const double row_tol = roundoff + 4.0 * DBL_EPSILON;
    Check("rows_momentum_budget", mom_rel <= row_tol, mom_rel, row_tol,
          "(P - (I_wall - I_far))");
    const long double E_scale =
        std::fmax(E0, std::fmax(E, std::fabs((long double)W_wall)));
    const double en_rel = static_cast<double>(
        std::fabs((E - E0) - (static_cast<long double>(W_wall) - W_far)) / E_scale);
    Check("rows_energy_budget", en_rel <= row_tol, en_rel, row_tol,
          "(E - E0 - (W_wall - W_far))");
    Check("run_energy_budget", file.GetDouble("energy_budget_rel") <= roundoff,
          file.GetDouble("energy_budget_rel"), roundoff);
    Check("run_momentum_budget", file.GetDouble("momentum_budget_rel") <= roundoff,
          file.GetDouble("momentum_budget_rel"), roundoff);
    Check("run_volume_budget", file.GetDouble("volume_budget_rel") <= roundoff,
          file.GetDouble("volume_budget_rel"), roundoff,
          "(sum dm tau vs L0 - x_w exact)");
    Check("causal_buffer_not_exhausted", file.GetDouble("min_far_buffer_cells") > 0,
          file.GetDouble("min_far_buffer_cells"), 0.0, "(cells)");

    // ---- Fronts. ----
    const bool f1_ok = file.Get(tag1 + "_status") == "OK";
    const bool f2_ok = file.Get(tag2 + "_status") == "OK";
    Check(tag1 + "_located", f1_ok, f1_ok ? 1.0 : 0.0, 1.0,
          f1_ok ? "" : file.Get(tag1 + "_status"));
    Check(tag2 + "_located", f2_ok, f2_ok ? 1.0 : 0.0, 1.0,
          f2_ok ? "" : file.Get(tag2 + "_status"));
    if (f2_ok && t2 == t_end) {
      // Recompute with the locator options recorded in the file.
      ref::FrontLocatorOptions opt;
      opt.detection_excess_fraction = file.GetDouble("front_detection_excess_fraction");
      opt.plateau_fraction = file.GetDouble("front_plateau_fraction");
      opt.post_shock_gap_cells =
          static_cast<std::size_t>(file.GetDouble("front_post_shock_gap_cells"));
      opt.post_shock_window_cells =
          static_cast<std::size_t>(file.GetDouble("front_post_shock_window_cells"));
      opt.ambiguity_fraction = file.GetDouble("front_ambiguity_fraction");
      opt.window_linearity_fraction =
          file.GetDouble("front_window_linearity_fraction");
      opt.min_upstream_cells =
          static_cast<std::size_t>(file.GetDouble("front_min_upstream_cells"));
      const ref::LeadingFront lf = ref::LocateLeadingFront(xc, rho, rho1, opt);
      const double recorded = file.GetDouble(tag2 + "_m");
      const double rel = std::fabs(lf.position_m - recorded) / std::fabs(recorded);
      Check(tag2 + "_reproduced_from_rows", rel <= kFrontReproductionRelTolerance,
            rel, kFrontReproductionRelTolerance);
    }

    if (mode == "sudden") {
      Check("start_is_sudden", ramp == 0.0, ramp, 0.0, "(ramp_s)");
      const ref::SuddenPistonSolution ex = ref::SuddenPistonShock(gamma, rho1, p1, U);
      const std::string speed_key = "front_speed_" + TimeTag(t1) + "_" + TimeTag(t2) + "_m_s";
      const double speed = file.GetDouble(speed_key);
      const double speed_rel = std::fabs(speed - ex.shock_speed_m_s) / ex.shock_speed_m_s;
      Check("sudden_front_speed_vs_exact_M_a1", speed_rel <= kSuddenSpeedRelTolerance,
            speed_rel, kSuddenSpeedRelTolerance);
      const double work_exact = ex.WallWork_J_m2(t_end);
      const double work_rel = std::fabs(W_wall - work_exact) / work_exact;
      Check("sudden_wall_work_vs_exact_p2_U_t", work_rel <= kSuddenWorkRelTolerance,
            work_rel, kSuddenWorkRelTolerance);
      std::printf("INFO exact M=%.15g V_s=%.15g m/s p2=%.15g Pa rho2=%.15g kg/m3\n",
                  ex.mach, ex.shock_speed_m_s, ex.p2_Pa, ex.rho2_kg_m3);
      std::printf("INFO measured front speed=%.15g m/s (rel err %.3e); wall work=%.15g "
                  "J/m2 exact=%.15g (rel err %.3e)\n",
                  speed, speed_rel, W_wall, work_exact, work_rel);
      if (f2_ok) {
        const double sep = file.GetDouble(tag2 + "_m") - U * t2;
        std::printf("INFO shock-piston separation at %.6g s: measured %.9e m, exact %.9e m\n",
                    t2, sep, ex.Separation_m(t2));
      }
    } else {
      Check("start_is_ramp", ramp > 0.0, ramp, 0.0, "(ramp_s)");
      const double xw = file.GetDouble("wall_position_m");
      const double xw_formula =
          (t_end >= ramp) ? U * (t_end - 0.5 * ramp) : std::nan("");
      const double expect = have_expected_wall ? expected_wall : xw_formula;
      const double rel_expect = std::fabs(xw - expect) / std::fabs(expect);
      Check("ramp_wall_position_expected", rel_expect <= kWallPositionRelTolerance,
            rel_expect, kWallPositionRelTolerance,
            "(x_w=" + std::to_string(xw) + " m)");
      const double xi = file.GetDouble("wall_position_integrated_m");
      const double rel_int = std::fabs(xi - xw) / std::fabs(xw);
      Check("ramp_wall_face_integrated_vs_analytic",
            rel_int <= kWallPositionRelTolerance, rel_int, kWallPositionRelTolerance);
      if (f2_ok) {
        std::printf("INFO ramp front at %.6g s: %.12e m, distance from wall %.12e m\n",
                    t2, file.GetDouble(tag2 + "_m"),
                    file.GetDouble(tag2 + "_m") - xw);
      }
    }
  } catch (const std::exception& e) {
    std::printf("ERROR %s\n", e.what());
    std::printf("SUMMARY pass=%d fail=%d error=1\n", g_pass, g_fail);
    return 2;
  }
  std::printf("SUMMARY pass=%d fail=%d error=0\n", g_pass, g_fail);
  return g_fail == 0 ? 0 : 1;
}
