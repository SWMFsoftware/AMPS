// test_cap_fluxes.cpp -- the inflow state of the boundary driver, its flux
// densities at r = r0 and the integrals of those fluxes through the inner
// boundary over a band and a time interval.
//
// Oracles:
//   * the inflow state and the flux densities: the formulas of the brief
//     written a second time from the state (rho, v_r, p, B_r);
//   * the flux polynomials in g: the same literal fluxes at random g;
//   * the boundary integrals (excess mass, excess energy with its fluid and
//     gravitational parts, parcel mass): a nested 2-D adaptive quadrature of
//     the literal flux of the literal state at g = W(theta) S(t/T), with
//     theta_c, theta_e and 0, T as breakpoints, on every band of the four
//     theta meshes and on bands and intervals that straddle the breakpoints.
//     Nothing of the library's factorisation into moments enters the
//     reference;
//   * the undriven wind: flux of the literal state at g = 0 times r0^2 times
//     the solid angle (by quadrature) times the duration;
//   * identities: parcel mass = excess mass + undriven mass on the support,
//     potential part = Phi(r0) * mass, other parameter sets.
//
// The excess fluxes.  The literal difference F(g) - F(0) loses a relative
// epsilon/g to cancellation, and a nested quadrature has to evaluate it at
// colatitudes next to theta_e and at times next to 0 and T, where g is as
// small as one likes: with the literal difference the inner integrals do
// not reach their tolerance.  The reference therefore forms the excess from
// the increments of the state (drho = rho0 G g, dv = DU g, dp = p0 G g) by
// the product rule, a b - a0 b0 = da b + a0 db, applied to rho v, to
// (rho v)(v^2/2) and to p v.  That is the same function of g, free of
// cancellation, and it is not the library's route (coefficients of a
// polynomial in g times moments of W and S).  The test checks that it
// equals the literal difference wherever the latter has digits, and it
// checks the driven totals (undriven + excess) against the 2-D quadrature of
// the literal fluxes with no subtraction at all.

#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "adaptive_quadrature.hpp"
#include "amps_mhd_reference_solar/cap_driver.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "reference_model.hpp"
#include "solar_test_support.hpp"

namespace ref = AMPS::MHD::Reference;
namespace sol = AMPS::MHD::Reference::Solar;
namespace st = amhd_solar_test;

namespace {

/// One parameter set and the literal formulas of the brief for it.
struct Case {
  sol::SolarParameters solar;
  sol::CapDriverParameters driver;

  long double Rho0() const { return solar.rho0_kg_m3; }
  long double U0() const { return solar.u0_m_s; }
  long double Gamma() const { return solar.gamma; }
  long double Mu0() const { return solar.mu0_H_m; }
  long double R0() const { return solar.r0_m; }
  long double P0() const { return Rho0() * solar.gm_m3_s2 / (3.0L * R0()); }
  long double B0() const { return std::sqrt(Mu0() * Rho0()) * solar.alfven_speed0_m_s; }
  long double Phi0() const { return -static_cast<long double>(solar.gm_m3_s2) / R0(); }

  // Inflow state of the brief.
  long double Rho(long double g) const { return Rho0() * (1.0L + driver.compression * g); }
  long double V(long double g) const { return U0() + driver.delta_u_m_s * g; }
  long double P(long double g) const { return P0() * (1.0L + driver.compression * g); }
  // Flux densities of the brief, from the state.
  long double Mass(long double g) const { return Rho(g) * V(g); }
  long double Momentum(long double g) const {
    return Rho(g) * V(g) * V(g) + P(g) - B0() * B0() / (2.0L * Mu0());
  }
  long double FluidEnergy(long double g) const {
    return V(g) * (0.5L * Rho(g) * V(g) * V(g) + Gamma() * P(g) / (Gamma() - 1.0L));
  }
  long double PotentialEnergy(long double g) const { return Phi0() * Rho(g) * V(g); }

  // Excess fluxes F(g) - F(0) from the increments of the state.
  long double DRho(long double g) const { return Rho0() * driver.compression * g; }
  long double DV(long double g) const { return driver.delta_u_m_s * g; }
  long double DP(long double g) const { return P0() * driver.compression * g; }
  /// d(rho v) = drho v + rho0 dv.
  long double ExcessMass(long double g) const { return DRho(g) * V(g) + Rho0() * DV(g); }
  /// d[(rho v)(v^2/2)] + gamma/(gamma-1) d[p v], with v^2 - u0^2 = dv (v + u0).
  long double ExcessFluidEnergy(long double g) const {
    const long double kinetic =
        ExcessMass(g) * 0.5L * V(g) * V(g) + Rho0() * U0() * 0.5L * DV(g) * (V(g) + U0());
    const long double enthalpy = DP(g) * V(g) + P0() * DV(g);
    return kinetic + Gamma() / (Gamma() - 1.0L) * enthalpy;
  }
  long double ExcessPotentialEnergy(long double g) const { return Phi0() * ExcessMass(g); }

  // Window, time profile and modulation, as the brief writes them.
  long double Window(long double theta) const {
    const long double tc = driver.theta_core_rad, te = driver.theta_edge_rad;
    if (theta <= tc) return 1.0L;
    if (theta >= te) return 0.0L;
    const long double c = std::cos(st::kTestPi * (theta - tc) / (2.0L * (te - tc)));
    return c * c;
  }
  long double Profile(long double t) const {
    const long double y = t / driver.duration_s;
    if (!(y > 0.0L && y < 1.0L)) return 0.0L;
    const long double s = std::sin(st::kTestPi * y);
    return s * s;
  }
  long double Modulation(long double theta, long double t) const {
    return Window(theta) * Profile(t);
  }
};

void TestInflowState(const Case& c) {
  const sol::DerivedConstants d = sol::Derive(c.solar);
  st::Worst state, flux, polynomial, poynting, excess;
  bool tags = true, fields = true;
  for (int i = 0; i <= 1000; ++i) {
    const long double g = i / 1000.0L;
    const std::string label = "g = " + st::Full(g);
    const sol::InflowState s = sol::CapInflowState(c.solar, c.driver, g);
    state.Add(st::RelErr(s.rho_kg_m3, c.Rho(g)), label);
    state.Add(st::RelErr(s.v_r_m_s, c.V(g)), label);
    state.Add(st::RelErr(s.p_Pa, c.P(g)), label);
    state.Add(st::RelErr(s.b_r_T, c.B0()), label);
    if (s.tag != (g > 0.0L ? 1.0L : 0.0L)) tags = false;
    const sol::BoundaryFluxDensities f = sol::CapFluxDensities(c.solar, c.driver, g);
    flux.Add(st::RelErr(f.mass, c.Mass(g)), label + " mass");
    flux.Add(st::RelErr(f.radial_momentum, c.Momentum(g)), label + " momentum");
    flux.Add(st::RelErr(f.fluid_energy, c.FluidEnergy(g)), label + " fluid energy");
    flux.Add(st::RelErr(f.potential_energy, c.PotentialEnergy(g)), label + " potential energy");
    flux.Add(st::RelErr(f.tagged_mass, g > 0.0L ? c.Mass(g) : 0.0L), label + " tagged mass");
    // Flow along the field: E = -v x B = 0 and no Poynting flux.
    if (f.electric_field[0] != 0.0L || f.electric_field[1] != 0.0L ||
        f.electric_field[2] != 0.0L || f.poynting != 0.0L) {
      fields = false;
    }
    // The radial energy flux of the field in its other form,
    // (B^2 v_r - (v.B) B_r)/mu0, vanishes for the state returned (to
    // rounding: the two products are rounded differently).
    const long double advected = s.b_r_T * s.b_r_T * s.v_r_m_s / c.Mu0();
    const long double tension = (s.v_r_m_s * s.b_r_T) * s.b_r_T / c.Mu0();
    poynting.Add(std::fabs(advected - tension) / advected, label);
    // The excess fluxes from the increments against the literal differences
    // (which lose epsilon/g): compared where g >= 0.05.
    if (g >= 0.05L) {
      excess.Add(st::RelErr(c.ExcessMass(g), c.Mass(g) - c.Mass(0.0L)), label + " mass");
      excess.Add(st::RelErr(c.ExcessFluidEnergy(g), c.FluidEnergy(g) - c.FluidEnergy(0.0L)),
                 label + " fluid energy");
      excess.Add(st::RelErr(c.ExcessPotentialEnergy(g),
                            c.PotentialEnergy(g) - c.PotentialEnergy(0.0L)),
                 label + " potential energy");
    }
  }
  // The polynomials at random g.
  const sol::FluxPolynomials poly = sol::CapFluxPolynomials(c.solar, c.driver);
  st::Random random(2024ULL);
  for (int trial = 0; trial < 2000; ++trial) {
    const long double g = random.Uniform();
    const std::string label = "g = " + st::Full(g);
    const auto horner = [g](const long double* coefficient, int degree) {
      long double s = coefficient[degree];
      for (int k = degree - 1; k >= 0; --k) s = s * g + coefficient[k];
      return s;
    };
    polynomial.Add(st::RelErr(horner(poly.mass, 2), c.Mass(g)), label + " mass");
    polynomial.Add(st::RelErr(horner(poly.radial_momentum, 3), c.Momentum(g)), label + " momentum");
    polynomial.Add(st::RelErr(horner(poly.fluid_energy, 4), c.FluidEnergy(g)),
                   label + " fluid energy");
    polynomial.Add(st::RelErr(horner(poly.potential_energy, 2), c.PotentialEnergy(g)),
                   label + " potential energy");
  }
  st::CheckLE("inflow state rho, v_r, p, B_r at 1001 values of g", state.value, st::kGate,
              "inflow state, relative difference");
  st::CheckLE("flux densities at 1001 values of g (" + flux.where + ")", flux.value, st::kGate,
              "flux densities, relative difference");
  st::CheckLE("flux polynomials at 2000 random g (" + polynomial.where + ")", polynomial.value,
              st::kGate, "flux polynomials, relative difference");
  st::Check(tags, "material tag is 1 for g > 0 and 0 for g = 0");
  st::Check(fields, "electric field and Poynting flux are exactly zero");
  st::CheckLE("(B^2 v_r - (v.B) B_r)/mu0 vanishes relative to B^2 v_r/mu0", poynting.value,
              st::kGate, "flux densities, relative difference");
  st::CheckLE("reference excess fluxes (increments) = literal F(g) - F(0), g >= 0.05 (" +
                  excess.where + ")",
              excess.value, st::kGate, "reference excess fluxes against literal differences");

  // FluxDensities for any radial state, not only the driver's: random rho,
  // v_r (both signs), p and B_r (both signs) against the formulas written
  // from the state.  B_r differs from B0 here, so the magnetic term of the
  // momentum flux is exercised on its own.
  st::Worst general;
  bool general_fields = true;
  for (int trial = 0; trial < 500; ++trial) {
    sol::InflowState s{};
    s.rho_kg_m3 = random.LogUniform(1.0e-16L, 1.0e-12L);
    s.v_r_m_s = random.Uniform(-2.0e6L, 2.0e6L);
    s.p_Pa = random.LogUniform(1.0e-6L, 1.0e-2L);
    s.b_r_T = random.Uniform(-1.0e-4L, 1.0e-4L);
    s.tag = trial % 2 == 0 ? 1.0L : 0.0L;
    const sol::BoundaryFluxDensities f = sol::FluxDensities(c.solar, s);
    const std::string label = "state " + std::to_string(trial);
    const long double mass_flux = s.rho_kg_m3 * s.v_r_m_s;
    general.Add(st::RelErr(f.mass, mass_flux), label + " mass");
    // The three terms have one sign each; relative to their absolute sum.
    const long double ram = s.rho_kg_m3 * s.v_r_m_s * s.v_r_m_s;
    const long double magnetic = s.b_r_T * s.b_r_T / (2.0L * c.Mu0());
    general.Add(std::fabs(f.radial_momentum - (ram + s.p_Pa - magnetic)) /
                    (ram + s.p_Pa + magnetic),
                label + " momentum");
    general.Add(st::RelErr(f.fluid_energy,
                           s.v_r_m_s * (0.5L * ram + c.Gamma() * s.p_Pa / (c.Gamma() - 1.0L))),
                label + " fluid energy");
    general.Add(st::RelErr(f.potential_energy, c.Phi0() * mass_flux), label + " potential");
    general.Add(st::RelErr(f.tagged_mass, s.tag * mass_flux), label + " tagged mass");
    if (f.electric_field[0] != 0.0L || f.electric_field[1] != 0.0L ||
        f.electric_field[2] != 0.0L || f.poynting != 0.0L) {
      general_fields = false;
    }
  }
  st::CheckLE("flux densities of 500 random radial states (" + general.where + ")",
              general.value, st::kGate, "flux densities, relative difference");
  st::Check(general_fields, "E and the Poynting flux are exactly zero for every radial state");

  // Undriven state and peak state.
  const sol::InflowState quiet = sol::CapInflowState(c.solar, c.driver, 0.0L);
  const sol::RadialState wind = sol::WindState(c.solar, c.solar.r0_m);
  st::Check(quiet.rho_kg_m3 == wind.rho_kg_m3 && quiet.v_r_m_s == wind.v_r_m_s &&
                quiet.p_Pa == wind.p_Pa && quiet.b_r_T == wind.b_r_T && quiet.tag == 0.0L,
            "g = 0 is the wind at r0, untagged");
  const sol::InflowState peak = sol::CapInflowState(c.solar, c.driver, 1.0L);
  const long double expected = 1.0L + c.driver.compression;
  bool ratios = sol::CapPeakDensityRatio(c.driver) == expected &&
                sol::CapPeakPressureRatio(c.driver) == expected;
  long double worst_ratio = std::fmax(st::RelErr(peak.rho_kg_m3 / c.Rho0(), expected),
                                      st::RelErr(peak.p_Pa / d.p0_Pa, expected));
  // "For any DU": the ratios must not move when DU changes.
  for (double du : {-3.0e5, 0.0, 1.0e3, 1.4e6, 5.0e7}) {
    sol::CapDriverParameters other = c.driver;
    other.delta_u_m_s = du;
    const sol::InflowState s = sol::CapInflowState(c.solar, other, 1.0L);
    if (s.rho_kg_m3 != peak.rho_kg_m3 || s.p_Pa != peak.p_Pa) ratios = false;
    if (sol::CapPeakDensityRatio(other) != expected) ratios = false;
    worst_ratio = std::fmax(worst_ratio,
                            st::RelErr(s.v_r_m_s, c.U0() + static_cast<long double>(du)));
  }
  st::Check(ratios, "peak ratios rho/rho0 and p/p0 are 1 + G for every DU",
            "1 + G = " + st::Full(expected));
  st::CheckLE("peak state: rho/rho0, p/p0 and v_r = u0 + DU", worst_ratio, st::kGate,
              "inflow state, relative difference");

  // The state at (theta, t) is the state at g = W S.
  st::Worst at;
  for (int trial = 0; trial < 1000; ++trial) {
    const long double theta = random.Uniform(0.0L, 1.0L);
    const long double t = random.Uniform(-0.1L, 1.1L) * c.driver.duration_s;
    const long double g = c.Modulation(theta, t);
    const sol::InflowState s = sol::CapInflowStateAt(c.solar, c.driver, theta, t);
    at.Add(st::RelErr(s.rho_kg_m3, c.Rho(g)), "trial " + std::to_string(trial));
    at.Add(st::RelErr(s.v_r_m_s, c.V(g)), "trial " + std::to_string(trial));
    at.Add(st::RelErr(s.p_Pa, c.P(g)), "trial " + std::to_string(trial));
    if (s.tag != (g > 0.0L ? 1.0L : 0.0L)) tags = false;
  }
  st::CheckLE("inflow state at 1000 random (theta, t)", at.value, st::kGate,
              "inflow state, relative difference");
  st::Check(tags, "tag at (theta, t) is 1 exactly where W S > 0");
}

/// The 2-D references of one band and interval.
struct Reference {
  long double excess_mass, excess_fluid, excess_potential, parcel;
  long double worst_estimate;
};

Reference Integrals2D(const Case& c, long double t1, long double t2, long double ta,
                      long double tb) {
  const long double area = 2.0L * st::kTestPi * c.R0() * c.R0();  // r0^2 dphi
  const std::vector<long double> theta_breaks{c.driver.theta_core_rad, c.driver.theta_edge_rad};
  const std::vector<long double> time_breaks{0.0L, c.driver.duration_s};
  Reference reference{};
  reference.worst_estimate = 0.0L;
  const auto integrate = [&](int which) {
    const st::QuadratureResult q = st::Integrate2D(
        [&](long double theta, long double t) {
          const long double g = c.Modulation(theta, t);
          long double flux = 0.0L;
          switch (which) {
            case 0: flux = c.ExcessMass(g); break;
            case 1: flux = c.ExcessFluidEnergy(g); break;
            case 2: flux = c.ExcessPotentialEnergy(g); break;
            default: flux = g > 0.0L ? c.Mass(g) : 0.0L; break;  // material tag C
          }
          return area * flux * std::sin(theta);
        },
        t1, t2, theta_breaks, ta, tb, time_breaks);
    if (!q.converged) reference.worst_estimate = HUGE_VALL;
    reference.worst_estimate = std::fmax(reference.worst_estimate, q.RelError());
    return q.value;
  };
  reference.excess_mass = integrate(0);
  reference.excess_fluid = integrate(1);
  reference.excess_potential = integrate(2);
  reference.parcel = integrate(3);
  return reference;
}

/// Worst differences of the four boundary integrals over a set of cases.
struct Scores {
  st::Worst mass, fluid, potential, total, parcel;
  long double worst_estimate = 0.0L;
  int count = 0;
};

void Score(const Case& c, long double t1, long double t2, long double ta, long double tb,
           const std::string& label, Scores* scores) {
  const Reference reference = Integrals2D(c, t1, t2, ta, tb);
  scores->worst_estimate = std::fmax(scores->worst_estimate, reference.worst_estimate);
  const sol::EnergyThroughBoundary energy =
      sol::CapExcessEnergy(c.solar, c.driver, t1, t2, ta, tb);
  scores->mass.Add(st::RelErr(sol::CapExcessMass(c.solar, c.driver, t1, t2, ta, tb),
                              reference.excess_mass),
                   label);
  scores->fluid.Add(st::RelErr(energy.fluid_J, reference.excess_fluid), label);
  scores->potential.Add(st::RelErr(energy.potential_J, reference.excess_potential), label);
  scores->total.Add(
      st::RelErr(energy.total_J, reference.excess_fluid + reference.excess_potential), label);
  scores->parcel.Add(st::RelErr(sol::CapParcelMass(c.solar, c.driver, t1, t2, ta, tb),
                                reference.parcel),
                     label);
  ++scores->count;
}

void Report(const std::string& what, const Scores& scores) {
  const std::string n = std::to_string(scores.count);
  st::CheckLE(what + ": excess mass, " + n + " cases (" + scores.mass.where + ")",
              scores.mass.value, st::kGate, "excess mass against 2-D quadrature");
  st::CheckLE(what + ": excess fluid energy (" + scores.fluid.where + ")", scores.fluid.value,
              st::kGate, "excess fluid energy against 2-D quadrature");
  st::CheckLE(what + ": excess gravitational energy (" + scores.potential.where + ")",
              scores.potential.value, st::kGate,
              "excess gravitational energy against 2-D quadrature");
  st::CheckLE(what + ": excess total energy (" + scores.total.where + ")", scores.total.value,
              st::kGate, "excess total energy against 2-D quadrature");
  st::CheckLE(what + ": parcel mass (" + scores.parcel.where + ")", scores.parcel.value,
              st::kGate, "parcel mass against 2-D quadrature");
  st::CheckLE(what + ": quadrature error estimates", scores.worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestBoundaryIntegralsOnMeshes(const Case& c) {
  const long double duration = c.driver.duration_s;
  // Every band of the four theta meshes, for the whole pulse and for an
  // interval that straddles its start.
  Scores scores;
  for (int mesh = 0; mesh < 4; ++mesh) {
    const std::vector<double> t = st::UniformThetaFaces(st::kThetaCells[mesh]);
    for (std::size_t j = 0; j + 1 < t.size(); ++j) {
      const std::string band =
          "N = " + std::to_string(st::kThetaCells[mesh]) + ", band " + std::to_string(j);
      Score(c, t[j], t[j + 1], 0.0L, duration, band + ", [0, T]", &scores);
      Score(c, t[j], t[j + 1], -0.2L * duration, 0.35L * duration, band + ", [-0.2 T, 0.35 T]",
            &scores);
    }
  }
  Report("mesh bands", scores);
}

void TestBoundaryIntegralsSpecial(const Case& c) {
  const long double duration = c.driver.duration_s;
  const long double tc = c.driver.theta_core_rad, te = c.driver.theta_edge_rad;
  const long double degree = st::kTestPi / 180.0L;
  struct Band {
    const char* name;
    long double t1, t2;
  };
  struct Interval {
    const char* name;
    long double ta, tb;
  };
  const Band bands[] = {{"pole to equator", 0.0L, 0.5L * st::kTestPi},
                        {"touching the pole", 0.0L, 10.0L * degree},
                        {"core", 0.0L, tc},
                        {"taper", tc, te},
                        {"straddling theta_c", 20.0L * degree, 30.0L * degree},
                        {"straddling theta_e", 40.0L * degree, 50.0L * degree},
                        {"straddling both", 20.0L * degree, 50.0L * degree},
                        {"outside the window", 50.0L * degree, 80.0L * degree},
                        {"whole sphere", 0.0L, 3.141592653589793L}};
  const Interval intervals[] = {{"[0, T]", 0.0L, duration},
                                {"[0, T/2]", 0.0L, 0.5L * duration},
                                {"[0, 0.1 T]", 0.0L, 0.1L * duration},
                                {"[-T/2, 0.3 T]", -0.5L * duration, 0.3L * duration},
                                {"[0.7 T, 1.5 T]", 0.7L * duration, 1.5L * duration},
                                {"[-T, 2 T]", -duration, 2.0L * duration},
                                {"[0.4 T, 0.45 T]", 0.4L * duration, 0.45L * duration},
                                {"[1.2 T, 1.5 T]", 1.2L * duration, 1.5L * duration}};
  Scores scores;
  for (const Band& band : bands) {
    for (const Interval& interval : intervals) {
      Score(c, band.t1, band.t2, interval.ta, interval.tb,
            std::string(band.name) + ", " + interval.name, &scores);
    }
  }
  // Cumulative integrals [0, t] over the whole cap, as a run would log them.
  for (int i = 1; i <= 20; ++i) {
    Score(c, 0.0L, 0.5L * st::kTestPi, 0.0L, duration * i / 16.0L,
          "pole to equator, [0, " + std::to_string(i) + " T/16]", &scores);
  }
  Report("special bands and intervals", scores);

  // Exact zeros of the excess where the driver is off; parcel mass too.
  const bool zeros =
      sol::CapExcessMass(c.solar, c.driver, 1.0L, 1.4L, 0.0L, duration) == 0.0L &&
      sol::CapExcessMass(c.solar, c.driver, 0.0L, 0.5L, duration, 2.0L * duration) == 0.0L &&
      sol::CapExcessEnergy(c.solar, c.driver, 0.9L, 1.5L, 0.0L, duration).total_J == 0.0L &&
      sol::CapParcelMass(c.solar, c.driver, te, 1.5L, 0.0L, duration) == 0.0L &&
      sol::CapParcelMass(c.solar, c.driver, 0.0L, 0.5L, -duration, 0.0L) == 0.0L &&
      sol::CapExcessMass(c.solar, c.driver, 0.2L, 0.2L, 0.0L, duration) == 0.0L;
  st::Check(zeros, "excess and parcel integrals are exactly 0 outside the window or the pulse");
}

void TestLiteralTotals(const Case& c) {
  // The driven totals with the literal fluxes of the brief, F(g(theta, t))
  // with no subtraction and no increments: (undriven + excess) of the
  // library against the 2-D quadrature.  This is the check of the excess
  // integrals that owes nothing to the product-rule form above; it is
  // sensitive to the excess in proportion to its share of the total, which
  // is printed.
  const long double duration = c.driver.duration_s;
  const long double tc = c.driver.theta_core_rad, te = c.driver.theta_edge_rad;
  const long double degree = st::kTestPi / 180.0L;
  const long double area = 2.0L * st::kTestPi * c.R0() * c.R0();  // r0^2 dphi
  const std::vector<long double> theta_breaks{tc, te};
  const std::vector<long double> time_breaks{0.0L, duration};
  struct Box {
    const char* name;
    long double t1, t2, ta, tb;
  };
  const Box boxes[] = {
      {"pole to equator, [0, T]", 0.0L, 0.5L * st::kTestPi, 0.0L, duration},
      {"core, [0, T]", 0.0L, tc, 0.0L, duration},
      {"taper, [0, T]", tc, te, 0.0L, duration},
      {"touching the pole, [-T, 2 T]", 0.0L, 10.0L * degree, -duration, 2.0L * duration},
      {"straddling theta_c, [0.2 T, 0.7 T]", 20.0L * degree, 30.0L * degree, 0.2L * duration,
       0.7L * duration},
      {"straddling theta_e, [-T/2, 0.3 T]", 40.0L * degree, 50.0L * degree, -0.5L * duration,
       0.3L * duration},
      {"straddling both, [0.7 T, 1.5 T]", 20.0L * degree, 50.0L * degree, 0.7L * duration,
       1.5L * duration},
      {"pole to equator, [0, T/4]", 0.0L, 0.5L * st::kTestPi, 0.0L, 0.25L * duration},
      {"whole sphere, [0, T]", 0.0L, 3.141592653589793L, 0.0L, duration}};
  st::Worst mass, fluid, potential, total;
  long double worst_estimate = 0.0L;
  long double smallest_share = HUGE_VALL, largest_share = 0.0L;
  for (const Box& box : boxes) {
    const auto integrate = [&](int which) {
      const st::QuadratureResult q = st::Integrate2D(
          [&](long double theta, long double t) {
            const long double g = c.Modulation(theta, t);
            const long double flux =
                which == 0 ? c.Mass(g) : which == 1 ? c.FluidEnergy(g) : c.PotentialEnergy(g);
            return area * flux * std::sin(theta);
          },
          box.t1, box.t2, theta_breaks, box.ta, box.tb, time_breaks);
      if (!q.converged) worst_estimate = HUGE_VALL;
      worst_estimate = std::fmax(worst_estimate, q.RelError());
      return q.value;
    };
    const long double excess_mass =
        sol::CapExcessMass(c.solar, c.driver, box.t1, box.t2, box.ta, box.tb);
    const sol::EnergyThroughBoundary excess =
        sol::CapExcessEnergy(c.solar, c.driver, box.t1, box.t2, box.ta, box.tb);
    const sol::EnergyThroughBoundary quiet =
        sol::UndrivenEnergy(c.solar, box.t1, box.t2, box.ta, box.tb);
    const long double quiet_mass = sol::UndrivenMass(c.solar, box.t1, box.t2, box.ta, box.tb);
    const long double literal_fluid = integrate(1), literal_potential = integrate(2);
    mass.Add(st::RelErr(quiet_mass + excess_mass, integrate(0)), box.name);
    fluid.Add(st::RelErr(quiet.fluid_J + excess.fluid_J, literal_fluid), box.name);
    potential.Add(st::RelErr(quiet.potential_J + excess.potential_J, literal_potential),
                  box.name);
    total.Add(st::RelErr(quiet.total_J + excess.total_J, literal_fluid + literal_potential),
              box.name);
    const long double share = std::fabs(excess.fluid_J) / std::fabs(quiet.fluid_J + excess.fluid_J);
    smallest_share = std::fmin(smallest_share, share);
    largest_share = std::fmax(largest_share, share);
  }
  st::Note("literal totals: the excess is between " + st::Sci(smallest_share) + " and " +
           st::Sci(largest_share) + " of the fluid energy through the nine boxes");
  const char* metric = "driven totals against 2-D quadrature of the literal fluxes";
  st::CheckLE("literal totals: mass, undriven + excess (" + mass.where + ")", mass.value,
              st::kGate, metric);
  st::CheckLE("literal totals: fluid energy (" + fluid.where + ")", fluid.value, st::kGate,
              metric);
  st::CheckLE("literal totals: gravitational energy (" + potential.where + ")", potential.value,
              st::kGate, metric);
  st::CheckLE("literal totals: total energy (" + total.where + ")", total.value, st::kGate,
              metric);
  st::CheckLE("literal totals: quadrature error estimates", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
}

void TestUndrivenAndIdentities(const Case& c) {
  const long double duration = c.driver.duration_s;
  const long double te = c.driver.theta_edge_rad;
  st::Random random(808ULL);
  long double worst_estimate = 0.0L;
  st::Worst undriven, identity;
  for (int trial = 0; trial < 200; ++trial) {
    long double t1 = random.Uniform(0.0L, 3.1L), t2 = random.Uniform(0.0L, 3.1L);
    if (t1 > t2) std::swap(t1, t2);
    long double ta = random.Uniform(-1.0L, 2.0L) * duration;
    long double tb = random.Uniform(-1.0L, 2.0L) * duration;
    if (ta > tb) std::swap(ta, tb);
    const std::string label = "trial " + std::to_string(trial);
    // Undriven wind: literal fluxes at g = 0 times r0^2, the solid angle
    // (quadrature of sin) and the duration.
    const st::QuadratureResult band =
        st::Integrate([](long double x) { return std::sin(x); }, t1, t2);
    if (!band.converged) worst_estimate = HUGE_VALL;
    worst_estimate = std::fmax(worst_estimate, band.RelError());
    const long double weight = 2.0L * st::kTestPi * band.value * c.R0() * c.R0() * (tb - ta);
    const sol::EnergyThroughBoundary energy = sol::UndrivenEnergy(c.solar, t1, t2, ta, tb);
    undriven.Add(st::RelErr(sol::UndrivenMass(c.solar, t1, t2, ta, tb), c.Mass(0.0L) * weight),
                 label + " mass");
    undriven.Add(st::RelErr(energy.fluid_J, c.FluidEnergy(0.0L) * weight), label + " fluid");
    undriven.Add(st::RelErr(energy.potential_J, c.PotentialEnergy(0.0L) * weight),
                 label + " potential");
    undriven.Add(st::RelErr(energy.total_J,
                            (c.FluidEnergy(0.0L) + c.PotentialEnergy(0.0L)) * weight),
                 label + " total");
    // Identities between library values.
    const sol::EnergyThroughBoundary excess =
        sol::CapExcessEnergy(c.solar, c.driver, t1, t2, ta, tb);
    const long double excess_mass = sol::CapExcessMass(c.solar, c.driver, t1, t2, ta, tb);
    identity.Add(st::RelErr(excess.potential_J, c.Phi0() * excess_mass), label + " potential");
    identity.Add(st::RelErr(excess.total_J, excess.fluid_J + excess.potential_J),
                 label + " total");
    // Parcel mass = excess mass + undriven mass on the support of the tag.
    const long double support_t1 = std::fmin(t1, te), support_t2 = std::fmin(t2, te);
    const long double support_ta = std::fmin(std::fmax(ta, 0.0L), duration);
    const long double support_tb = std::fmin(std::fmax(tb, 0.0L), duration);
    identity.Add(st::RelErr(sol::CapParcelMass(c.solar, c.driver, t1, t2, ta, tb),
                            excess_mass + sol::UndrivenMass(c.solar, support_t1, support_t2,
                                                            support_ta, support_tb)),
                 label + " parcel");
  }
  st::CheckLE("undriven mass and energy, 200 random bands and intervals (" + undriven.where + ")",
              undriven.value, st::kGate, "undriven wind through the boundary");
  st::CheckLE("identities: potential = Phi(r0) mass, total = fluid + potential, parcel = excess "
              "+ undriven on the support (" + identity.where + ")",
              identity.value, st::kGate, "boundary integrals, identities");
  st::CheckLE("quadrature error estimates of the solid angles", worst_estimate,
              st::kQuadratureAccept, "quadrature, stated relative error");
  // Numbers of the default driver for the record.
  const long double half_pi = 0.5L * st::kTestPi;
  st::Note("default driver, band [0, pi/2], interval [0, T]: excess mass " +
           st::Full(sol::CapExcessMass(c.solar, c.driver, 0.0L, half_pi, 0.0L, duration)) +
           " kg, excess energy " +
           st::Full(sol::CapExcessEnergy(c.solar, c.driver, 0.0L, half_pi, 0.0L, duration)
                        .total_J) +
           " J, parcel mass " +
           st::Full(sol::CapParcelMass(c.solar, c.driver, 0.0L, half_pi, 0.0L, duration)) +
           " kg, undriven mass " +
           st::Full(sol::UndrivenMass(c.solar, 0.0L, half_pi, 0.0L, duration)) +
           " kg, undriven energy " +
           st::Full(sol::UndrivenEnergy(c.solar, 0.0L, half_pi, 0.0L, duration).total_J) + " J");
}

void TestOtherParameters() {
  // Other drivers and another gamma: the factorisation into moments and the
  // polynomial coefficients must hold for any parameters, including a
  // rarefaction (G < 0) and a slowdown (DU < 0).
  struct Variant {
    const char* name;
    double du, big_g, duration, theta_c, theta_e, gamma;
  };
  const Variant variants[] = {
      {"slow, rarefied", -2.0e5, -0.5, 7200.0, 0.2, 0.9, 5.0 / 3.0},
      {"fast, strongly compressed", 3.0e6, 10.0, 600.0, 0.0, 0.3, 1.4},
      {"no compression", 8.0e5, 0.0, 3600.0, 0.6, 1.2, 1.1},
      {"no velocity change", 0.0, 3.0, 1800.0, 1.0, 1.05, 2.0}};
  Scores scores;
  st::Worst polynomial;
  st::Random random(55ULL);
  for (const Variant& variant : variants) {
    Case c;
    c.driver.delta_u_m_s = variant.du;
    c.driver.compression = variant.big_g;
    c.driver.duration_s = variant.duration;
    c.driver.theta_core_rad = variant.theta_c;
    c.driver.theta_edge_rad = variant.theta_e;
    c.solar.gamma = variant.gamma;
    const long double duration = variant.duration;
    Score(c, 0.0L, 0.5L * st::kTestPi, 0.0L, duration, std::string(variant.name) + ", whole",
          &scores);
    Score(c, 0.5L * (variant.theta_c + variant.theta_e), variant.theta_e + 0.1L,
          -0.3L * duration, 0.6L * duration, std::string(variant.name) + ", partial", &scores);
    const sol::FluxPolynomials poly = sol::CapFluxPolynomials(c.solar, c.driver);
    for (int trial = 0; trial < 200; ++trial) {
      const long double g = random.Uniform();
      long double energy = poly.fluid_energy[4], momentum = poly.radial_momentum[3];
      for (int k = 3; k >= 0; --k) energy = energy * g + poly.fluid_energy[k];
      for (int k = 2; k >= 0; --k) momentum = momentum * g + poly.radial_momentum[k];
      // Relative to the positive scale of the terms: with G < 0 or DU < 0
      // the polynomial may pass through small values.
      const long double energy_scale = std::fabs(c.FluidEnergy(0.0L)) + std::fabs(c.FluidEnergy(1.0L));
      const long double momentum_scale = std::fabs(c.Momentum(0.0L)) + std::fabs(c.Momentum(1.0L));
      polynomial.Add(std::fabs(energy - c.FluidEnergy(g)) / energy_scale, variant.name);
      polynomial.Add(std::fabs(momentum - c.Momentum(g)) / momentum_scale, variant.name);
    }
  }
  Report("other parameters", scores);
  st::CheckLE("other parameters: flux polynomials (" + polynomial.where + ")", polynomial.value,
              st::kGate, "flux polynomials, relative difference");
}

void TestRefusals(const Case& c) {
  const auto kind = ref::ErrorKind::kInvalidInput;
  SOLAR_EXPECT_THROW(sol::CapInflowState(c.solar, c.driver, -0.1L), kind, "refuses g < 0");
  SOLAR_EXPECT_THROW(sol::CapFluxDensities(c.solar, c.driver, 1.5L), kind, "refuses g > 1");
  SOLAR_EXPECT_THROW(
      sol::CapInflowState(c.solar, c.driver, std::numeric_limits<long double>::quiet_NaN()), kind,
      "refuses g = NaN");
  SOLAR_EXPECT_THROW(sol::CapExcessMass(c.solar, c.driver, 0.5L, 0.4L, 0.0L, 1.0L), kind,
                     "excess mass refuses an inverted band");
  SOLAR_EXPECT_THROW(sol::CapExcessEnergy(c.solar, c.driver, 0.1L, 0.4L, 5.0L, 1.0L), kind,
                     "excess energy refuses t_a > t_b");
  SOLAR_EXPECT_THROW(sol::CapParcelMass(c.solar, c.driver, 0.1L, 3.5L, 0.0L, 1.0L), kind,
                     "parcel mass refuses theta > pi");
  SOLAR_EXPECT_THROW(sol::UndrivenMass(c.solar, 0.1L, 0.4L, 2.0L, 1.0L), kind,
                     "undriven mass refuses t_a > t_b");
  SOLAR_EXPECT_THROW(sol::UndrivenEnergy(c.solar, -0.1L, 0.4L, 0.0L, 1.0L), kind,
                     "undriven energy refuses theta < 0");
  sol::CapDriverParameters bad = c.driver;
  bad.delta_u_m_s = std::numeric_limits<double>::infinity();
  SOLAR_EXPECT_THROW(sol::CapFluxPolynomials(c.solar, bad), kind, "refuses DU = infinity");
  sol::SolarParameters bad_solar = c.solar;
  bad_solar.gamma = 0.9;
  SOLAR_EXPECT_THROW(sol::CapFluxDensities(bad_solar, c.driver, 0.5L), kind, "refuses gamma < 1");
}

}  // namespace

int main() {
  try {
    const Case defaults;
    TestInflowState(defaults);
    TestBoundaryIntegralsOnMeshes(defaults);
    TestBoundaryIntegralsSpecial(defaults);
    TestLiteralTotals(defaults);
    TestUndrivenAndIdentities(defaults);
    TestOtherParameters();
    TestRefusals(defaults);
  } catch (const std::exception& e) {
    st::Check(false, "unexpected exception", e.what());
  }
  return st::Finish("solar.cap_fluxes");
}
