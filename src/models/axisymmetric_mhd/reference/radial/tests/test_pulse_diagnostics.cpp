// test_pulse_diagnostics.cpp -- diagnostics of the two production pulses on
// the production grid (test (e)).
//
// Checked (from the characteristic speeds, as the brief asks): at the final
// time the envelope of the response, bounded by the characteristic
// dr/dt = v_q - c_q from the inner edge of the pulse and by dr/dt = v_q + c_q
// from its outer edge, lies inside the domain; and the response found on the
// grid lies inside that envelope.
//
// Also checked, as an oracle that does not depend on this code: the response
// conserves mass and total energy (kinetic, thermal and gravitational).  The
// pulse adds no mass and the energy integral of dp0 / (gamma - 1); both must
// still be there at the final time, because the response has reached neither
// end.  This covers the two production cases, for which no closed form
// exists, with gravity, flow and heating at work.
//
// Reported without a gate:
//   * the distances of the envelope and of the measured edges from the ends;
//   * the largest value of the response outside the envelope (what the
//     centred scheme leaks beyond the domain of dependence) and within
//     2 R_sun of each end of the domain (influence of the boundaries);
//   * the size of the nonlinear part: response to eps against twice the
//     response to eps / 2.  For R(eps) = eps L + eps^2 Q the difference is
//     eps^2 Q / 2, so the quadratic part of the production response is twice
//     the printed ratio.

#include <cmath>
#include <cstddef>
#include <string>

#include "amps_mhd_reference_radial/solver.hpp"
#include "pulse_measures.hpp"
#include "radial_test_support.hpp"

namespace radial = AMPS::MHD::Reference::Radial;
namespace rt = amhd_radial_test;

int main() {
  radial::RunControl control;  // production: 4751 points, Courant number 0.5, 10800 s
  for (const radial::Parameters& q : {radial::WindParameters(), radial::StaticParameters()}) {
    const std::string name = radial::ToString(q.equilibrium);
    const long double r_sun = q.solar_radius_m;
    const long double h = (static_cast<long double>(q.r_max_m) - q.r_min_m) /
                          (control.number_of_points - 1);

    const rt::Stopwatch watch;
    const radial::ResponseProfile full = radial::Response(q, control);
    const double seconds = watch.Seconds();
    radial::Parameters q_half = q;
    q_half.pulse_relative_amplitude = 0.5 * q.pulse_relative_amplitude;
    const radial::ResponseProfile half = radial::Response(q_half, control);

    rt::Info(name + ": production run", std::to_string(full.number_of_points) + " points, " +
                                            std::to_string(full.number_of_steps) + " steps of " +
                                            rt::Fix(full.time_step_s, 4) + " s, " +
                                            rt::Fix(seconds, 1) + " s wall time for the two runs");

    // Envelope from the characteristic speeds.
    const rt::Edges envelope = rt::CharacteristicEnvelope(q, control.final_time_s);
    const rt::Edges coarse_envelope = rt::CharacteristicEnvelope(q, control.final_time_s, 2000);
    rt::CheckLE(name + ": the characteristic integration is converged (20000 against 2000 steps)",
                (std::fabs(envelope.trailing_m - coarse_envelope.trailing_m) +
                 std::fabs(envelope.leading_m - coarse_envelope.leading_m)) /
                    r_sun,
                1.0e-9L);
    rt::Check(envelope.trailing_m > q.r_min_m && envelope.leading_m < q.r_max_m,
              name + ": by 10800 s the pulse has reached neither end (characteristic speeds)",
              "trailing edge at " + rt::Fix(envelope.trailing_m / r_sun, 3) + " R_sun, " +
                  rt::Fix((envelope.trailing_m - q.r_min_m) / r_sun, 3) +
                  " R_sun from the inner end; leading edge at " +
                  rt::Fix(envelope.leading_m / r_sun, 3) + " R_sun, " +
                  rt::Fix((q.r_max_m - envelope.leading_m) / r_sun, 3) +
                  " R_sun from the outer end");

    // Edges found on the grid.
    const rt::Edges edges = rt::MeasureEdges(full, rt::kEdgeThreshold);
    rt::Check(edges.trailing_m >= envelope.trailing_m - h &&
                  edges.leading_m <= envelope.leading_m + h,
              name + ": the response above 1e-6 of its amplitude lies inside the envelope",
              "from " + rt::Fix(edges.trailing_m / r_sun, 3) + " to " +
                  rt::Fix(edges.leading_m / r_sun, 3) + " R_sun; " +
                  rt::Fix((edges.trailing_m - q.r_min_m) / r_sun, 3) +
                  " R_sun from the inner and " +
                  rt::Fix((q.r_max_m - edges.leading_m) / r_sun, 3) + " R_sun from the outer end");
    rt::Info(name + ": largest |response| / amplitude outside the envelope",
             rt::Sci(rt::LargestOutside(full, envelope)));
    const rt::NearEnds ends = rt::LargestNearEnds(full, rt::kEndZoneSolarRadii * r_sun);
    rt::Info(name + ": largest |response| / amplitude within 2 R_sun of the inner / outer end",
             rt::Sci(ends.inner) + " / " + rt::Sci(ends.outer));

    // Conservation of mass and of total energy by the response.
    const rt::Invariants invariants = rt::MeasureInvariants(full);
    rt::CheckLE(name + ": the response carries no net mass, |int d_rho| / int |d_rho|",
                invariants.mass_defect, rt::kInvariantGate, name + ": mass defect of the response");
    rt::CheckLE(name + ": the response carries the energy of the pulse, relative defect",
                invariants.energy_defect, rt::kInvariantGate,
                name + ": energy defect of the response");

    // Amplitudes and the nonlinear part.
    const rt::Amplitudes amplitude = rt::MeasureAmplitudes(full);
    rt::Info(name + ": largest |d_rho| [kg m^-3], |d_v| [m s^-1], |d_p| [Pa]",
             rt::Sci(amplitude.value[0]) + ", " + rt::Sci(amplitude.value[1]) + ", " +
                 rt::Sci(amplitude.value[2]));
    const rt::RefinementResult nonlinear = rt::MeasureNonlinearPart(full, half);
    rt::Info(name + ": eps against eps/2, L1(R(eps) - 2 R(eps/2)) / L1(R(eps))",
             "d_rho " + rt::Sci(nonlinear.ratio[0]) + ", d_v " + rt::Sci(nonlinear.ratio[1]) +
                 ", d_p " + rt::Sci(nonlinear.ratio[2]));
    rt::Info(name + ": eps against eps/2, max |R(eps) - 2 R(eps/2)| / max |R(eps)|",
             "d_rho " + rt::Sci(nonlinear.max_ratio[0]) + ", d_v " +
                 rt::Sci(nonlinear.max_ratio[1]) + ", d_p " + rt::Sci(nonlinear.max_ratio[2]));
  }
  return rt::Finish("amhd_reference.radial.pulse_diagnostics");
}
