// test_production_ladder.cpp -- production runs and qualification of the two
// reference responses (tests (d) and (g); repeats (a) and reports (e)).
//
// Usage: test_production_ladder <output directory>
//
// Writes into the output directory
//   pulse_wind_base.txt     wind,   N = 4751 points
//   pulse_wind_fine.txt     wind,   2 N - 1 = 9501 points
//   pulse_static_base.txt   static, N = 4751 points
//   pulse_static_fine.txt   static, 2 N - 1 = 9501 points
//   qualification.txt       the measured numbers and, per equilibrium, the
//                           word QUALIFIED or NOT QUALIFIED
//
// Gates (fixed by the brief, never changed here):
//   (a) closed form: the largest error of each component of the sound-pulse
//       response on a grid with the production spacing, relative to the
//       largest exact value, is at most 1e-6;
//   (d) refinement: the responses on N and on 2 N - 1 points, compared on the
//       N common points, differ in the volume-weighted L1 norm by at most
//       1e-4 of the L1 norm of the finer one, for each component.
// An equilibrium is QUALIFIED if both gates are met.  Also checked: the
// interpolation error of the evaluator on the production grid (decimation of
// the fine response) is at most 1e-6 of the amplitude, and the written files
// read back bit for bit.

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "amps_mhd_reference_radial/response_file.hpp"
#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

namespace {

/// Full-precision text of a measured number for qualification.txt.
std::string Value(long double v) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.6Le", v);
  return buffer;
}

/// The lines of qualification.txt, collected while the test runs.
std::ostringstream g_summary;

void Line(const std::string& key, const std::string& value) {
  g_summary << key << "=" << value << "\n";
}

struct TimedResponse {
  radial::ResponseProfile profile;
  double seconds = 0.0;
};

TimedResponse TimedRun(const radial::Parameters& q, int points) {
  radial::RunControl control;  // production Courant number and final time
  control.number_of_points = points;
  TimedResponse result;
  const rt::Stopwatch watch;
  result.profile = radial::Response(q, control);
  result.seconds = watch.Seconds();
  return result;
}

bool SameColumns(const radial::ResponseProfile& a, const radial::ResponseProfile& b) {
  return a.r_m == b.r_m && a.d_density_kg_per_m3 == b.d_density_kg_per_m3 &&
         a.d_velocity_m_per_s == b.d_velocity_m_per_s && a.d_pressure_pa == b.d_pressure_pa &&
         a.equilibrium_density_kg_per_m3 == b.equilibrium_density_kg_per_m3 &&
         a.equilibrium_velocity_m_per_s == b.equilibrium_velocity_m_per_s &&
         a.equilibrium_pressure_pa == b.equilibrium_pressure_pa &&
         a.number_of_steps == b.number_of_steps && a.time_step_s == b.time_step_s &&
         a.number_of_points == b.number_of_points;
}

/// Closed-form qualification on the production spacing.  Returns true if
/// gate (a) is met for all three components at both amplitudes.
bool ClosedForm() {
  const int points = rt::UniformPointsWithSpacingOf(radial::kProductionNumberOfPoints);
  rt::Check(points > 0, "(a) the uniform domain has a whole number of production intervals",
            std::to_string(points) + " points");
  if (points == 0) return false;
  const double eps = rt::kClosedFormAmplitude;
  const rt::ClosedFormResult full =
      rt::MeasureClosedForm(points, eps, radial::kProductionCourantNumber);
  const rt::ClosedFormResult half =
      rt::MeasureClosedForm(points, 0.5 * eps, radial::kProductionCourantNumber);
  long double nonlinear[rt::kComponents];
  rt::NonlinearPart(full, half, nonlinear);

  bool pass = full.inner_margin_m > 0.0L && full.outer_margin_m > 0.0L;
  rt::Check(pass, "(a) neither sound pulse has reached an end of the uniform domain");
  for (int j = 0; j < rt::kComponents; ++j) {
    const std::string c = rt::kComponentName[j];
    rt::CheckLE("(a) closed-form gate: max error of " + c + " / max exact, eps = 2e-9",
                full.max_error[j], rt::kClosedFormGate, "(a) closed-form max error of " + c);
    rt::CheckLE("(a) closed-form gate: max error of " + c + " / max exact, eps = 1e-9",
                half.max_error[j], rt::kClosedFormGate, "(a) closed-form max error of " + c);
    rt::CheckLE("(a) nonlinear part of " + c + " at eps = 2e-9 (twice the change on halving eps)",
                nonlinear[j], rt::kClosedFormGate);
    pass = pass && full.max_error[j] <= rt::kClosedFormGate &&
           half.max_error[j] <= rt::kClosedFormGate && nonlinear[j] <= rt::kClosedFormGate;
  }
  rt::Info("(a) closed-form run", std::to_string(points) + " points, " +
                                      std::to_string(full.steps) + " steps to " +
                                      rt::Fix(full.final_time_s, 3) + " s, " +
                                      rt::Fix(full.seconds, 1) + " s wall time");

  Line("closed_form.points", std::to_string(points));
  Line("closed_form.spacing_solar_radii",
       Value(full.spacing_m / radial::UniformParameters().solar_radius_m));
  Line("closed_form.steps", std::to_string(full.steps));
  Line("closed_form.final_time_s", Value(full.final_time_s));
  Line("closed_form.travel_half_widths", Value(rt::kClosedFormTravelHalfWidths));
  Line("closed_form.wall_time_s", Value(full.seconds));
  Line("closed_form.gate", Value(rt::kClosedFormGate));
  for (int j = 0; j < rt::kComponents; ++j) {
    const std::string c = rt::kComponentName[j];
    Line("closed_form.eps_2e-9.max_error." + c, Value(full.max_error[j]));
    Line("closed_form.eps_1e-9.max_error." + c, Value(half.max_error[j]));
    Line("closed_form.eps_2e-9.l1_error." + c, Value(full.l1_error[j]));
    Line("closed_form.nonlinear_part." + c, Value(nonlinear[j]));
  }
  Line("closed_form.status", pass ? "PASS" : "FAIL");
  return pass;
}

/// Production runs of one equilibrium.  Returns true if gate (d) is met.
bool Production(const radial::Parameters& q, const std::string& directory) {
  const std::string name = radial::ToString(q.equilibrium);
  const long double r_sun = q.solar_radius_m;
  const int base_points = radial::kProductionNumberOfPoints;
  const int half_points = (base_points + 1) / 2;
  const int fine_points = 2 * base_points - 1;

  const TimedResponse half = TimedRun(q, half_points);
  const TimedResponse base = TimedRun(q, base_points);
  const TimedResponse fine = TimedRun(q, fine_points);
  rt::Info(name + ": runs",
           std::to_string(half_points) + " points " + std::to_string(half.profile.number_of_steps) +
               " steps " + rt::Fix(half.seconds, 1) + " s; " + std::to_string(base_points) +
               " points " + std::to_string(base.profile.number_of_steps) + " steps " +
               rt::Fix(base.seconds, 1) + " s; " + std::to_string(fine_points) + " points " +
               std::to_string(fine.profile.number_of_steps) + " steps " +
               rt::Fix(fine.seconds, 1) + " s (wall time of the two runs of each response)");

  const bool nested = rt::GridsNest(half.profile, base.profile) &&
                      rt::GridsNest(base.profile, fine.profile);
  rt::Check(nested, name + ": the three grids nest (common points are identical)");
  if (!nested) return false;

  // (d) refinement.
  const rt::RefinementResult base_fine = rt::MeasureRefinement(base.profile, fine.profile);
  const rt::RefinementResult half_base = rt::MeasureRefinement(half.profile, base.profile);
  bool pass = true;
  for (int j = 0; j < rt::kComponents; ++j) {
    const std::string c = rt::kComponentName[j];
    rt::CheckLE(name + ": (d) refinement gate, " + c + ": L1(N - 2N) / L1(2N), N = " +
                    std::to_string(base_points),
                base_fine.ratio[j], rt::kRefinementGate,
                name + ": (d) N against 2N, L1 ratio of " + c);
    pass = pass && base_fine.ratio[j] <= rt::kRefinementGate;
  }
  rt::Info(name + ": the same ratio for N/2 against N (" + std::to_string(half_points) +
               " against " + std::to_string(base_points) + " points)",
           "d_rho " + rt::Sci(half_base.ratio[0]) + ", d_v " + rt::Sci(half_base.ratio[1]) +
               ", d_p " + rt::Sci(half_base.ratio[2]));
  rt::Info(name + ": observed order log2[(N/2 against N) / (N against 2N)]",
           "d_rho " + rt::Fix(std::log2(half_base.ratio[0] / base_fine.ratio[0])) + ", d_v " +
               rt::Fix(std::log2(half_base.ratio[1] / base_fine.ratio[1])) + ", d_p " +
               rt::Fix(std::log2(half_base.ratio[2] / base_fine.ratio[2])));
  rt::Info(name + ": max |N - 2N| / max |2N| on the common points",
           "d_rho " + rt::Sci(base_fine.max_ratio[0]) + ", d_v " +
               rt::Sci(base_fine.max_ratio[1]) + ", d_p " + rt::Sci(base_fine.max_ratio[2]));

  // Interpolation error of the evaluator on the production grid.
  const rt::Amplitudes interpolation = rt::InterpolationErrorByDecimation(fine.profile);
  for (int j = 0; j < rt::kComponents; ++j) {
    rt::CheckLE(name + ": interpolation error of " + rt::kComponentName[j] +
                    " on the production grid / amplitude (fine response, every second point)",
                interpolation.value[j], rt::kInterpolationGate,
                name + ": interpolation error on the production grid");
  }

  // (e) diagnostics.
  radial::Parameters q_half = q;
  q_half.pulse_relative_amplitude = 0.5 * q.pulse_relative_amplitude;
  const TimedResponse half_amplitude = TimedRun(q_half, base_points);
  const rt::RefinementResult nonlinear =
      rt::MeasureNonlinearPart(base.profile, half_amplitude.profile);
  rt::Info(name + ": (e) eps against eps/2, L1(R(eps) - 2 R(eps/2)) / L1(R(eps))",
           "d_rho " + rt::Sci(nonlinear.ratio[0]) + ", d_v " + rt::Sci(nonlinear.ratio[1]) +
               ", d_p " + rt::Sci(nonlinear.ratio[2]));
  const rt::Edges envelope = rt::CharacteristicEnvelope(q, base.profile.final_time_s);
  const rt::Edges edges = rt::MeasureEdges(base.profile, rt::kEdgeThreshold);
  const long double outside = rt::LargestOutside(base.profile, envelope);
  rt::Check(envelope.trailing_m > q.r_min_m && envelope.leading_m < q.r_max_m,
            name + ": (e) the characteristic envelope lies inside the domain",
            "edges at " + rt::Fix(envelope.trailing_m / r_sun, 3) + " and " +
                rt::Fix(envelope.leading_m / r_sun, 3) + " R_sun; margins " +
                rt::Fix((envelope.trailing_m - q.r_min_m) / r_sun, 3) + " and " +
                rt::Fix((q.r_max_m - envelope.leading_m) / r_sun, 3) + " R_sun");
  const rt::NearEnds ends = rt::LargestNearEnds(base.profile, rt::kEndZoneSolarRadii * r_sun);
  rt::Info(name + ": (e) response above 1e-6 of its amplitude",
           "from " + rt::Fix(edges.trailing_m / r_sun, 3) + " to " +
               rt::Fix(edges.leading_m / r_sun, 3) + " R_sun; largest value outside the envelope " +
               rt::Sci(outside) + " of the amplitude; within 2 R_sun of the inner / outer end " +
               rt::Sci(ends.inner) + " / " + rt::Sci(ends.outer));

  // Conservation of mass and total energy by the base response (gated in
  // the test pulse_diagnostics; recorded here with the production files).
  const rt::Invariants invariants = rt::MeasureInvariants(base.profile);
  rt::Info(name + ": (e) conservation by the response",
           "mass defect " + rt::Sci(invariants.mass_defect) + ", energy defect " +
               rt::Sci(invariants.energy_defect));

  // (g) files.
  const std::string base_path = directory + "/pulse_" + name + "_base.txt";
  const std::string fine_path = directory + "/pulse_" + name + "_fine.txt";
  bool files_ok = false;
  std::string detail;
  try {
    radial::WriteResponseFile(base_path, base.profile);
    radial::WriteResponseFile(fine_path, fine.profile);
    files_ok = SameColumns(radial::ReadResponseFile(base_path), base.profile) &&
               SameColumns(radial::ReadResponseFile(fine_path), fine.profile);
  } catch (const std::exception& error) {
    detail = error.what();
  }
  rt::Check(files_ok, name + ": (g) the base and fine files are written and read back bit for bit",
            detail.empty() ? base_path + ", " + fine_path : detail);
  pass = pass && files_ok;

  const std::string p = name + ".";
  Line(p + "points.half", std::to_string(half_points));
  Line(p + "points.base", std::to_string(base_points));
  Line(p + "points.fine", std::to_string(fine_points));
  Line(p + "steps.half", std::to_string(half.profile.number_of_steps));
  Line(p + "steps.base", std::to_string(base.profile.number_of_steps));
  Line(p + "steps.fine", std::to_string(fine.profile.number_of_steps));
  Line(p + "wall_time_s.half", Value(half.seconds));
  Line(p + "wall_time_s.base", Value(base.seconds));
  Line(p + "wall_time_s.fine", Value(fine.seconds));
  Line(p + "refinement.gate", Value(rt::kRefinementGate));
  for (int j = 0; j < rt::kComponents; ++j) {
    const std::string c = rt::kComponentName[j];
    Line(p + "refinement.base_vs_fine.l1_ratio." + c, Value(base_fine.ratio[j]));
    Line(p + "refinement.half_vs_base.l1_ratio." + c, Value(half_base.ratio[j]));
    Line(p + "refinement.base_vs_fine.max_ratio." + c, Value(base_fine.max_ratio[j]));
    Line(p + "interpolation_error_base_grid." + c, Value(interpolation.value[j]));
    Line(p + "eps_vs_half_eps.l1_ratio." + c, Value(nonlinear.ratio[j]));
    Line(p + "eps_vs_half_eps.max_ratio." + c, Value(nonlinear.max_ratio[j]));
  }
  Line(p + "envelope.trailing_edge_solar_radii", Value(envelope.trailing_m / r_sun));
  Line(p + "envelope.leading_edge_solar_radii", Value(envelope.leading_m / r_sun));
  Line(p + "envelope.margin_inner_solar_radii", Value((envelope.trailing_m - q.r_min_m) / r_sun));
  Line(p + "envelope.margin_outer_solar_radii", Value((q.r_max_m - envelope.leading_m) / r_sun));
  Line(p + "measured.trailing_edge_solar_radii", Value(edges.trailing_m / r_sun));
  Line(p + "measured.leading_edge_solar_radii", Value(edges.leading_m / r_sun));
  Line(p + "measured.largest_outside_envelope", Value(outside));
  Line(p + "measured.largest_within_2_solar_radii_of_inner_end", Value(ends.inner));
  Line(p + "measured.largest_within_2_solar_radii_of_outer_end", Value(ends.outer));
  Line(p + "measured.mass_defect", Value(invariants.mass_defect));
  Line(p + "measured.energy_defect", Value(invariants.energy_defect));
  Line(p + "file.base", "pulse_" + name + "_base.txt");
  Line(p + "file.fine", "pulse_" + name + "_fine.txt");
  Line(p + "refinement.status", pass ? "PASS" : "FAIL");
  return pass;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
    return 2;
  }
  const std::string directory = argv[1];
  std::error_code code;
  std::filesystem::create_directories(directory, code);
  rt::Check(std::filesystem::is_directory(directory), "the output directory exists", directory);
  // A summary of an earlier run must not survive a run that does not finish.
  const std::string summary_path = directory + "/qualification.txt";
  std::filesystem::remove(summary_path, code);

  g_summary << "# Radial reference code R1: qualification of the production responses.\n"
            << "# Written by amhd_reference.radial.production_ladder; every number is measured.\n"
            << "# Gate (a): closed-form sound pulse, max error / max exact <= 1e-6.\n"
            << "# Gate (d): N against 2N, volume-weighted L1 difference / L1 norm <= 1e-4.\n";
  Line("method", "primitive variables; fourth-order finite differences; classical Runge-Kutta; "
                 "no filter");
  Line("production.points.base", std::to_string(radial::kProductionNumberOfPoints));
  Line("production.points.fine", std::to_string(2 * radial::kProductionNumberOfPoints - 1));
  Line("production.courant_number", Value(radial::kProductionCourantNumber));
  Line("production.final_time_s", Value(radial::kProductionFinalTimeS));
  Line("production.filter_strength", "0");

  bool closed_form = false, wind = false, stat = false;
  try {
    closed_form = ClosedForm();
    wind = Production(radial::WindParameters(), directory);
    stat = Production(radial::StaticParameters(), directory);
  } catch (const std::exception& error) {
    rt::Check(false, "the production ladder ran to its end", error.what());
  }

  const bool wind_qualified = closed_form && wind;
  const bool static_qualified = closed_form && stat;
  g_summary << "wind: " << (wind_qualified ? "QUALIFIED" : "NOT QUALIFIED") << "\n"
            << "static: " << (static_qualified ? "QUALIFIED" : "NOT QUALIFIED") << "\n";
  rt::Check(wind_qualified,
            std::string("wind: ") + (wind_qualified ? "QUALIFIED" : "NOT QUALIFIED"));
  rt::Check(static_qualified,
            std::string("static: ") + (static_qualified ? "QUALIFIED" : "NOT QUALIFIED"));

  {
    std::ofstream out(summary_path, std::ios::trunc);
    out << g_summary.str();
    out.flush();
    rt::Check(out.good(), "qualification.txt is written", summary_path);
  }
  return rt::Finish("amhd_reference.radial.production_ladder");
}
