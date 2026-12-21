// Independent moment and limit checks for the 3D-RAW microscopic sampler.
// Build from the AMPS root with c++ -std=c++17 -O2 -Wall -Wextra -Werror
// -pedantic -Isrc/models/surface srcOrbiter/test/test_raw3d.cpp -o /tmp/test_raw3d
#include "SurfaceRaw3D.h"

#include <cstdlib>
#include <iostream>
#include <random>
#include <string_view>

namespace {
using Surface::Raw3D::Parameters;
using Surface::Raw3D::PanteraThermalization;
using Surface::Raw3D::Status;
using Surface::Raw3D::Vector;

constexpr double AtomicMass = 1.66053906660e-27; // kg
constexpr double OxygenMass = 15.999 * AtomicMass; // kg
constexpr double WallT = 373.15; // K, Jorge et al., Section 3.1
constexpr double ThermalVariance = Surface::Raw3D::Boltzmann * WallT / OxygenMass;

class Random {
  std::mt19937_64 engine{615944213};
public:
  double operator()() {
    // Midpoints of the 52-bit grid keep both endpoints open.
    return (static_cast<double>(engine() >> 12) + 0.5) * 0x1p-52;
  }
};

void Require(bool result, const char* name) {
  if (!result) {
    std::cerr << "FAIL " << name << '\n';
    std::exit(EXIT_FAILURE);
  }
}

void Within(double value, double expected, double tolerance, const char* name) {
  if (!(std::abs(value - expected) <= tolerance)) {
    std::cerr << "FAIL " << name << " observed " << value << " expected " << expected
              << " tolerance " << tolerance << '\n';
    std::exit(EXIT_FAILURE);
  }
}

struct Moments {
  double sum = 0.0;
  double squares = 0.0;
  int count = 0;
  void Add(double x) {
    sum += x;
    squares += x * x;
    ++count;
  }
  void Check(double expected, const char* name) const {
    // Six standard errors plus a small numerical integration allowance.
    const double mean = sum / count;
    const double var = (squares - sum * mean) / (count - 1);
    Within(mean, expected, 6.0 * std::sqrt(var / count) + 2e-6, name);
  }
};

Parameters Make(double A, double B, double alpha, double well_kj_mol) {
  Parameters p;
  Require(Surface::Raw3D::MakeParameters(A, B, alpha, well_kj_mol, p), "resolve parameters");
  return p;
}

void CheckSlopes(Random& rng) {
  // Normal incidence illuminates all local slope directions with equal
  // weighting. Projectile direction therefore leaves the Gaussian intact.
  for (double B : {0.6, 1.0, 1.2}) {
    const double A = 0.8;
    const Parameters p = Make(A, B, 0.0, 0.0);
    Moments magnitude, x_variance, y_variance;
    const double r = std::pow(B, 1.5);
    for (int i = 0; i < 50000; ++i) {
      Vector n{};
      Require(Surface::Raw3D::Detail::SampleCollisionNormal({0.0, 0.0, -1.0}, p, rng, n),
          "normal-incidence microscopic normal");
      const double sx = n[0] / n[2];
      const double sy = n[1] / n[2];
      magnitude.Add(std::hypot(sx, sy));
      x_variance.Add(sx * sx);
      y_variance.Add(sy * sy / (r * r));
    }
    magnitude.Check(A, "Jorge A = mean slope magnitude");
    // Independent quadrature of E[sqrt(cos^2(phi)+r^2*sin^2(phi))].
    // Derive sigma_x without the elliptic integral used by production.
    double angular_integral = 0.0;
    const int points = 10000;
    for (int i = 0; i < points; ++i) {
      const double phi = (i + 0.5) / points * Surface::Raw3D::PiValue / 2.0;
      angular_integral += std::hypot(std::cos(phi), r * std::sin(phi)) / points;
    }
    const double sigma_x = A / (std::sqrt(Surface::Raw3D::PiValue / 2.0) * angular_integral);
    x_variance.Check(sigma_x * sigma_x, "Jorge x slope second moment");
    y_variance.Check(sigma_x * sigma_x, "Jorge B gives the y/x standard deviation ratio");
  }
}

void CheckFluxWeight(Random& rng) {
  const Parameters p = Make(0.65, 0.6, 0.78, 45.0);
  // Test grazing incidence and both directions of macroscopic normal
  // motion. Positive v_z only occurs after a microscopic reflection.
  for (double vz : {-1.0, 0.0, 0.2, 1.5}) {
    const Vector v = {1.5, 0.0, vz};
    double flux = 0.0;
    double first = 0.0;
    double second = 0.0;
    constexpr int Points = 200000;
    // Independently integrate the projected Gaussian over x slopes.
    // The constant Gaussian normalization cancels in the ratios.
    for (int i = 0; i < Points; ++i) {
      const double z = -14.0 + 28.0 * (i + 0.5) / Points;
      const double sx = z * p.slope_std_x;
      const double weight = std::max(0.0, -vz - v[0] * sx) * std::exp(-z * z / 2.0);
      flux += weight;
      first += sx * weight;
      second += sx * sx * weight;
    }
    Moments mean_x, mean_x2, mean_y;
    for (int i = 0; i < 50000; ++i) {
      Vector n{};
      Require(Surface::Raw3D::Detail::SampleCollisionNormal(v, p, rng, n),
          "illuminated microscopic normal");
      Require(v[0] * n[0] + v[2] * n[2] < 0.0, "microscopic incident hemisphere");
      const double sx = n[0] / n[2];
      mean_x.Add(sx);
      mean_x2.Add(sx * sx);
      mean_y.Add(n[1] / n[2]);
    }
    mean_x.Check(first / flux, "flux-weighted slope mean");
    mean_x2.Check(second / flux, "flux-weighted slope second moment");
    mean_y.Check(0.0, "orthogonal slope mean");
    if (vz > 0.0) {
      const double extra_flux = flux * (28.0 / Points) / std::sqrt(2.0 * Surface::Raw3D::PiValue);
      // Positive minus negative projected flux equals v_z. Thus the
      // outward partial first moment is v_z plus the integrated extra flux.
      Within(Surface::Raw3D::Detail::AvoidRecollision(v, p),
          vz / (vz + extra_flux), 2e-8, "probability of reaching well boundary");
    }
  }
}

void CheckSmoothLimit(Random& rng) {
  const Vector incident = {400.0, -90.0, -35.0};
  const auto specular = Surface::Raw3D::ScatterInMaterialFrame(
      incident, Make(0.0, 1.0, 0.0, 45.0), OxygenMass, WallT, 1, rng);
  Require(specular.status == Status::Escaped && specular.collisions == 1 &&
      specular.well_reflections == 0, "specular smooth result");
  Within(specular.velocity[0], incident[0], 0.0, "smooth tangential x");
  Within(specular.velocity[1], incident[1], 0.0, "smooth tangential y");
  Within(specular.velocity[2], -incident[2], 2e-11, "conservative entry and exit well steps");

  // For a smooth local CL wall with full normal accommodation, sampled
  // normal energies inside the well are exponentially distributed. The
  // probability of a single-event escape is exp(-W/kT). Conditional on
  // escape, the outside energy is again exponential by memorylessness.
  const double kT_in_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 1.0, 2.0 * kT_in_kj_mol);
  Moments single_escape, normal_energy;
  for (int i = 0; i < 300000; ++i) {
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 1, rng);
    if (r.status == Status::Escaped) {
      Require(r.well_reflections == 0 && r.velocity[2] > 0.0, "well escape status");
      normal_energy.Add(r.velocity[2] * r.velocity[2] / (2.0 * ThermalVariance));
      single_escape.Add(1.0);
    } else {
      Require(r.status == Status::CollisionLimit && r.well_reflections == 1,
          "well limit is reported without a replacement velocity");
      single_escape.Add(0.0);
    }
  }
  single_escape.Check(std::exp(-2.0), "smooth-wall escape probability");
  normal_energy.Check(1.0, "smooth-wall conditional normal energy after escape");
}

void CheckLiangWellReturn() {
  // Liang, Li and Ye (2018), Sec. 4.2 and Fig. 9. A purely specular
  // round trip can hide equal and opposite errors in the two potential
  // steps. Use partial local accommodation so the outgoing energy also
  // depends on the speed reached on entry. The smooth surface isolates
  // the planar step from stochastic tilts and upward recollisions.
  //
  // Measure speeds in sqrt(2 kT/m) so a squared speed is energy in kT.
  // Incident normal energy 2 plus well depth 2 gives speed 2 inside.
  // With alpha_n = 3/4 the retained speed is 1. The two scripted CL
  // noise vectors are (-1/2,0) and (-2,0) in these speed units.
  // First impact: speed 1/2, energy 1/4, hence one well return.
  // Second impact: speed |1/4 - 2| = 7/4. Climbing the step leaves
  // 49/16 - 2 = 17/16 outside, with both tangential velocities intact.
  const double speed_unit = std::sqrt(2.0 * ThermalVariance);
  const double kT_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 0.75, 2.0 * kT_kj_mol);
  const Vector incident = {300.0, -120.0, -std::sqrt(2.0) * speed_unit};
  // Each Box-Muller coordinate in these units is
  // sqrt(-alpha_n log U) cos(2 pi V). No endpoint draws are needed.
  const std::array<double, 8> draws = {
      std::exp(-1.0/3.0), 0.5, 0.5, 0.25,
      std::exp(-16.0/3.0), 0.5, 0.5, 0.25};
  std::size_t next = 0;
  const auto uniform = [&]() {
    Require(next < draws.size(), "two-impact well draw count");
    return draws[next++];
  };
  const auto r = Surface::Raw3D::ScatterInMaterialFrame(
      incident, p, OxygenMass, WallT, 2, uniform);
  Require(r.status == Status::Escaped && !r.thermalized && r.velocity[2] > 0.0 &&
      r.collisions == 2 && r.well_reflections == 1 && next == draws.size(),
      "Liang return followed by natural escape");
  Require(r.velocity[0] == incident[0] && r.velocity[1] == incident[1],
      "planar well return preserves both tangential components");
  const double vz = r.velocity[2] / speed_unit;
  Within(vz * vz, 17.0/16.0, 1e-13, "two-impact normal energy outside well in kT");
}

void CheckSmoothCollisionBudget(Random& rng) {
  // In the flat, fully accommodated limit, each new microscopic collision
  // has the same escape probability regardless of the incoming normal
  // speed. The probability of remaining in the well after a finite budget
  // therefore follows the survival function of a geometric random variable.
  // The normal energy of an escape is independent of its collision count.
  constexpr double DepthInThermalUnits = 4.0;
  constexpr std::size_t Cap = 64;
  constexpr int Incidents = 200000;
  const double kT_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 1.0, DepthInThermalUnits * kT_kj_mol);
  const Vector incident = {300.0, -120.0, -850.0};
  const double escape_probability = std::exp(-DepthInThermalUnits);
  const auto survival = [escape_probability](std::size_t n) {
    return std::exp(n * std::log1p(-escape_probability));
  };
  Moments survives_eight, survives_thirty_two, survives_cap, early_energy, late_energy;
  for (int i = 0; i < Incidents; ++i) {
    const auto result = Surface::Raw3D::ScatterInMaterialFrame(
        incident, p, OxygenMass, WallT, Cap, rng);
    const bool escaped = result.status == Status::Escaped;
    Require(escaped || result.status == Status::CollisionLimit, "smooth-well history status");
    if (escaped) {
      Require(result.collisions == result.well_reflections + 1,
          "each unsuccessful smooth-wall collision returns once");
      Require(result.velocity[0] == incident[0] && result.velocity[1] == incident[1],
          "well visits conserve flat-wall tangential momentum");
      const double energy = result.velocity[2] * result.velocity[2] / (2.0 * ThermalVariance);
      (result.collisions <= 32 ? early_energy : late_energy).Add(energy);
    } else {
      Require(result.collisions == Cap && result.well_reflections == Cap &&
          result.velocity == Vector{}, "censored history carries no outgoing velocity");
    }
    survives_eight.Add(!escaped || result.collisions > 8);
    survives_thirty_two.Add(!escaped || result.collisions > 32);
    survives_cap.Add(!escaped);
  }
  survives_eight.Check(survival(8), "geometric escape survival at 8 collisions");
  survives_thirty_two.Check(survival(32), "geometric escape survival at 32 collisions");
  survives_cap.Check(survival(Cap), "geometric escape survival at collision cap");
  early_energy.Check(1.0, "early escape conditional normal energy");
  late_energy.Check(1.0, "late escape conditional normal energy");
  std::cout << "PASS smooth-well geometric survival and early/late energy at " << Incidents
            << " incidents, p_escape=" << escape_probability
            << ", unresolved at cap=" << survives_cap.sum / Incidents
            << ", analytic=" << survival(Cap) << '\n';
}

void CheckPanteraThermalization(Random& rng) {
  const PanteraThermalization policy;
  constexpr double DepthInThermalUnits = 4.0;
  const double kT_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 1.0, DepthInThermalUnits * kT_kj_mol);
  const Vector incident = {300.0, -120.0, -850.0};
  const double sigma = std::sqrt(ThermalVariance);

  // Every flat-wall collision uses four uniforms and reaches the well
  // boundary. Force the first 20 collisions below the well depth, then
  // make the 21st capable of escaping. The closure must still take effect
  // at collision 21, before the ordinary escape velocity is installed.
  std::size_t draws = 0;
  const auto scripted_uniform = [&draws, &policy]() {
    const std::size_t draw = draws++;
    if (draw / 4 > policy.collision_threshold || draw % 2 == 1) return 0.5;
    return std::exp(draw / 4 == policy.collision_threshold ? -3.0 : -1.0);
  };
  using Surface::Raw3D::ScatterInMaterialFrame;
  const auto limit = ScatterInMaterialFrame(incident, p, OxygenMass, WallT,
      policy.collision_threshold, scripted_uniform, policy);
  Require(limit.status == Status::CollisionLimit && !limit.thermalized &&
      limit.collisions == policy.collision_threshold, "PANTERA threshold is strict");
  draws = 0;
  const auto natural = ScatterInMaterialFrame(incident, p, OxygenMass, WallT,
      policy.collision_threshold + 1, scripted_uniform);
  Require(natural.status == Status::Escaped && !natural.thermalized &&
      natural.velocity[0] == incident[0] && natural.velocity[1] == incident[1],
      "default retains the natural escape");
  draws = 0;
  const auto diffuse = ScatterInMaterialFrame(incident, p, OxygenMass, WallT,
      policy.collision_threshold + 1, scripted_uniform, policy);
  Require(diffuse.status == Status::Escaped && diffuse.thermalized &&
      diffuse.collisions == policy.collision_threshold + 1 &&
      diffuse.well_reflections == policy.collision_threshold,
      "PANTERA closure takes precedence over potential-step escape");
  const double diffuse_speed = sigma * std::sqrt(2.0 * std::log(2.0));
  // All five uniforms for the replacement velocity are one half.
  Within(diffuse.velocity[0], -diffuse_speed, 1e-11, "diffuse wall-frame x");
  Within(diffuse.velocity[1], -diffuse_speed, 1e-11, "diffuse wall-frame y");
  Within(diffuse.velocity[2], diffuse_speed, 1e-11, "diffuse wall-frame outward speed");

  // A rough facet can send an ascending molecule into a sequence of
  // microscopic contacts. With the same draws the two-impact budget must
  // censor a path that is still ascending at impact two, even with a
  // threshold of one. Continuing that path should eventually replace its
  // velocity when the upward sequence ends.
  const Parameters rough = Make(1.1, 1.1, 0.82, 35.0);
  const Vector grazing = {7000.0, 300.0, -1800.0};
  bool exercised_upward_sequence = false;
  for (int i = 0; i < 2000 && !exercised_upward_sequence; ++i) {
    Random capped_rng = rng;
    const auto full = ScatterInMaterialFrame(grazing, rough, OxygenMass, WallT, 10000, rng,
        PanteraThermalization{1});
    if (full.thermalized && full.collisions > 2) {
      const auto capped = ScatterInMaterialFrame(grazing, rough, OxygenMass, WallT, 2, capped_rng,
          PanteraThermalization{1});
      Require(capped.status == Status::CollisionLimit && !capped.thermalized &&
          capped.collisions == 2, "upward recollisions defer thermalization");
      exercised_upward_sequence = true;
    }
  }
  Require(exercised_upward_sequence, "PANTERA test samples an upward recollision sequence");

  constexpr int Incidents = 100000;
  Moments fraction, x, y, x2, y2, z2;
  for (int i = 0; i < Incidents; ++i) {
    const auto r = ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 64, rng, policy);
    Require(r.status == Status::Escaped && r.velocity[2] > 0.0,
        "PANTERA smooth-well outgoing support");
    fraction.Add(r.thermalized);
    if (r.thermalized) {
      Require(r.collisions == policy.collision_threshold + 1,
          "one impact per smooth-well sequence");
      const double vx = r.velocity[0] / sigma;
      const double vy = r.velocity[1] / sigma;
      const double vz = r.velocity[2] / sigma;
      x.Add(vx);
      y.Add(vy);
      x2.Add(vx * vx);
      y2.Add(vy * vy);
      z2.Add(vz * vz);
    }
  }
  const double expected = std::pow(-std::expm1(-DepthInThermalUnits), policy.collision_threshold);
  fraction.Check(expected, "PANTERA geometric intervention fraction");
  x.Check(0.0, "diffuse thermalization x mean");
  y.Check(0.0, "diffuse thermalization y mean");
  x2.Check(1.0, "diffuse thermalization x thermal moment");
  y2.Check(1.0, "diffuse thermalization y thermal moment");
  z2.Check(2.0, "diffuse thermalization normal thermal moment");
  std::cout << "PASS PANTERA threshold, support and thermal moments at " << Incidents
            << " incidents, re-emitted fraction=" << fraction.sum / Incidents
            << ", analytic=" << expected << '\n';
}

bool ReportMoment(const char* name, const Moments& moments, double expected) {
  const double mean = moments.sum / moments.count;
  const double variance = std::max(0.0,
      (moments.squares - moments.sum * mean) / (moments.count - 1));
  const double standard_error = std::sqrt(variance / moments.count);
  const bool passes = std::abs(mean - expected) <= 6.0 * standard_error + 2e-6;
  std::cout << (passes ? "PASS " : "FAIL ") << name << " observed=" << mean
            << " expected=" << expected << " standard_error=" << standard_error << '\n';
  return passes;
}

bool AuditThermalizationReciprocity(std::optional<PanteraThermalization> policy) {
  // On a smooth wall the incident and reflected equilibrium flux normal
  // energies have unit-exponential laws in kT units. Detailed balance
  // equates each pair of time-reversed event probabilities, here defined
  // by the two normal energy bins with all tangential states integrated.
  // The signed indicator gives the joint sampling variance directly.
  constexpr double LowBoundary = 0.5;
  constexpr double HighBoundary = 1.5;
  constexpr int Incidents = 200000;
  constexpr double DepthInThermalUnits = 4.0;
  const double low_probability = -std::expm1(-LowBoundary);
  const double high_probability = std::exp(-HighBoundary);
  const double kT_kj_mol = Surface::Raw3D::Boltzmann * WallT *
      Surface::Raw3D::Avogadro / 1000.0;
  const Parameters p = Make(0.0, 1.0, 0.15, DepthInThermalUnits * kT_kj_mol);
  const double sigma = std::sqrt(ThermalVariance);
  Random rng;
  Moments output_low, output_high, output_mean, forward_minus_reverse;
  Moments closure_low, closure_high;
  int forward = 0;
  int reverse = 0;
  for (int i = 0; i < Incidents; ++i) {
    const double tangent_speed = sigma * std::sqrt(-2.0 * std::log(rng()));
    const double azimuth = 2.0 * Surface::Raw3D::PiValue * rng();
    const double normal_energy_in = -std::log(rng());
    const Vector incident = {tangent_speed * std::cos(azimuth),
        tangent_speed * std::sin(azimuth), -sigma * std::sqrt(2.0 * normal_energy_in)};
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(
        incident, p, OxygenMass, WallT, 65536, rng, policy);
    Require(r.status == Status::Escaped && r.velocity[2] > 0.0,
        "all reciprocity audit paths have outward velocities");
    const double normal_energy_out = r.velocity[2] * r.velocity[2] / (2.0 * ThermalVariance);
    const bool in_low = normal_energy_in < LowBoundary;
    const bool in_high = normal_energy_in > HighBoundary;
    const bool out_low = normal_energy_out < LowBoundary;
    const bool out_high = normal_energy_out > HighBoundary;
    forward += in_low && out_high;
    reverse += in_high && out_low;
    forward_minus_reverse.Add(static_cast<int>(in_low && out_high) -
        static_cast<int>(in_high && out_low));
    output_low.Add(out_low);
    output_high.Add(out_high);
    output_mean.Add(normal_energy_out);
    if (in_low) closure_low.Add(r.thermalized);
    if (in_high) closure_high.Add(r.thermalized);
  }
  std::cout << (policy ? "PANTERA" : "Explicit chain") << " equilibrium audit at " << Incidents
            << " incidents, forward=" << forward << ", reverse=" << reverse << '\n';
  const double low_thermalized = closure_low.sum / closure_low.count;
  const double high_thermalized = closure_high.sum / closure_high.count;
  std::cout << "Closure fraction given low/high incident energy=" << low_thermalized
            << '/' << high_thermalized << '\n';
  // Natural exits within the count limit preserve path length under
  // reversal. The replacement contribution to the imbalance is the
  // product of the bin probabilities times the two closure probabilities'
  // difference. This predicts the sign and size of the bias independently
  // of the sampled replacement velocities.
  std::cout << "Imbalance predicted from incident-state closure fractions="
            << low_probability * high_probability * (low_thermalized - high_thermalized) << '\n';
  const bool pass_low = ReportMoment("outgoing low-energy bin", output_low, low_probability);
  const bool pass_high = ReportMoment("outgoing high-energy bin", output_high, high_probability);
  const bool pass_energy = ReportMoment("outgoing mean normal energy", output_mean, 1.0);
  const bool pass_reciprocity = ReportMoment("forward minus reverse", forward_minus_reverse, 0.0);
  return pass_low && pass_high && pass_energy && pass_reciprocity;
}

void CheckEquilibrium(Random& rng, const Parameters& p, bool elastic, int incidents = 180000) {
  Moments x, y, z_square, x_square, y_square, polar, speed_square;
  Moments energy_difference;
  std::size_t multiple = 0;
  const double sigma = std::sqrt(ThermalVariance);
  for (int i = 0; i < incidents; ++i) {
    // Sample a Maxwellian incident flux using an independent Box-Muller
    // representation for the tangent pair and an exponential normal energy.
    const double tangent_speed = sigma * std::sqrt(-2.0 * std::log(rng()));
    const double azimuth = 2.0 * Surface::Raw3D::PiValue * rng();
    const Vector incident = {tangent_speed * std::cos(azimuth), tangent_speed * std::sin(azimuth),
        -sigma * std::sqrt(-2.0 * std::log(rng()))};
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 5000, rng);
    if (r.status != Status::Escaped || !(r.velocity[2] > 0.0)) {
      std::cerr << "Equilibrium trajectory " << i << " status=" << static_cast<int>(r.status)
                << " initial=(" << incident[0] << ',' << incident[1] << ',' << incident[2] << ")"
                << " collisions=" << r.collisions << " returns=" << r.well_reflections << '\n';
      Require(false, "equilibrium trajectory escapes");
    }
    const auto& v = r.velocity;
    const double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    multiple += r.collisions > 1;
    if (elastic) {
      const double vi2 = tangent_speed * tangent_speed + incident[2] * incident[2];
      Within(v2, vi2, 4e-12 * vi2, "elastic microscopic chain energy");
    }
    x.Add(v[0] / sigma);
    y.Add(v[1] / sigma);
    z_square.Add(v[2] * v[2] / ThermalVariance);
    x_square.Add(v[0] * v[0] / ThermalVariance);
    y_square.Add(v[1] * v[1] / ThermalVariance);
    // The two contributions in Liang Fig. 8 come from the same incident
    // particle. Use the eventwise difference for its sampling error.
    energy_difference.Add((v[0]*v[0] + v[1]*v[1] - v[2]*v[2]) / (2.0 * ThermalVariance));
    polar.Add(v[2] / std::sqrt(v2));
    speed_square.Add(v2 / ThermalVariance);
  }
  Require(multiple > 0, "equilibrium test exercises microscopic recollisions");
  x.Check(0.0, "equilibrium tangential x mean");
  y.Check(0.0, "equilibrium tangential y mean");
  z_square.Check(2.0, "equilibrium normal second moment");
  x_square.Check(1.0, "equilibrium tangential x second moment");
  y_square.Check(1.0, "equilibrium tangential y second moment");
  polar.Check(2.0 / 3.0, "Jorge Fig. 12 equilibrium mean polar cosine");
  speed_square.Check(4.0, "equilibrium total reflected energy");
  energy_difference.Check(0.0, "equilibrium tangential minus normal energy in kT");
  std::cout << "PASS equilibrium N=" << incidents << " multiple=" << multiple
            << " (Ex+Ey)/kT=" << (x_square.sum + y_square.sum) / (2.0 * incidents)
            << " Ez/kT=" << z_square.sum / (2.0 * incidents) << '\n';
}

void CheckLiangRigidSurface() {
  // Liang et al., Figs. 5 and 8, JCP 352 (2018), pp. 111 and 114.
  // The abscissae are read from Fig. 8. Isotropic slopes (B=1), a rigid
  // local reflection and W=0 leave no dimensional energy scale except
  // kT. Use the existing SI flux fixture and compare normalized energies
  // to the analytic Eq. (14) result, without fitting plotted ordinates.
  // A separate deterministic stream preserves the existing test draws.
  Random rng;
  for (double A : {0.2, 0.5, 1.0, 1.5, 2.0}) {
    std::cout << "Liang Fig. 8 A=" << A << " ";
    CheckEquilibrium(rng, Make(A, 1.0, 0.0, 0.0), true, 1000000);
  }
}

void CheckRotation(Random& rng) {
  const Parameters p = Make(0.6, 0.5, 0.78, 4.0);
  const Parameters rotated = Make(0.6, 2.0, 0.78, 4.0);
  const Vector incident = {300.0, -150.0, -800.0};
  const Vector rotated_incident = {-incident[1], incident[0], incident[2]};
  for (int i = 0; i < 1000; ++i) {
    // A 90 degree azimuthal rotation exchanges the two Gaussian scales.
    // With identical draws it rotates the whole microscopic trajectory.
    Random rotated_rng = rng;
    const auto r = Surface::Raw3D::ScatterInMaterialFrame(incident, p, OxygenMass, WallT, 5000, rng);
    const auto rotated_r = Surface::Raw3D::ScatterInMaterialFrame(
        rotated_incident, rotated, OxygenMass, WallT, 5000, rotated_rng);
    Require(r.status == Status::Escaped && rotated_r.status == Status::Escaped &&
        r.collisions == rotated_r.collisions && r.well_reflections == rotated_r.well_reflections,
        "rotation preserves event counts");
    Within(rotated_r.velocity[0], -r.velocity[1], 1e-9, "rotation changes tangent x");
    Within(rotated_r.velocity[1], r.velocity[0], 1e-9, "rotation changes tangent y");
    Within(rotated_r.velocity[2], r.velocity[2], 1e-9, "rotation preserves normal velocity");
  }
}
}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--audit-pantera-reciprocity") {
    const bool reference = AuditThermalizationReciprocity(std::nullopt);
    const bool experiment = AuditThermalizationReciprocity(PanteraThermalization{});
    return reference && experiment ? EXIT_SUCCESS : EXIT_FAILURE;
  }
  Require(argc == 1, "usage: test_raw3d [--audit-pantera-reciprocity]");
  Random rng;
  Parameters invalid;
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.0, 0.2, 45.0, invalid), "reject empty anisotropy");
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.6, 1.1, 45.0, invalid), "reject invalid alpha");
  Require(!Surface::Raw3D::MakeParameters(0.8, 0.6, 0.2, -1.0, invalid), "reject repulsive well");
  const Parameters p = Make(0.6, 0.5, 0.0, 0.0);
  const auto bad = Surface::Raw3D::ScatterInMaterialFrame(
      {0.0, 0.0, 400.0}, p, OxygenMass, WallT, 1, rng);
  Require(bad.status == Status::InvalidInput, "reject outward initial velocity");
  CheckSlopes(rng);
  CheckFluxWeight(rng);
  CheckSmoothLimit(rng);
  CheckEquilibrium(rng, p, true);
  CheckEquilibrium(rng, Make(0.6, 1.2, 0.82, 5.0), false);
  CheckRotation(rng);
  CheckSmoothCollisionBudget(rng);
  CheckPanteraThermalization(rng);
  CheckLiangWellReturn();
  CheckLiangRigidSurface();
  std::cout << "PASS 3D-RAW slope, projected flux, potential step, equilibrium and material rotation checks\n";
}
