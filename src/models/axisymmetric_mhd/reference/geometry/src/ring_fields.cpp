// ring_fields.cpp -- analytic test fields and their exact fluxes and cell
// integrals (see ring_fields.hpp for the formulas, units and conventions).

#include "amps_mhd_reference/ring_fields.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>

#include "ring_core.hpp"

namespace AMPS::MHD::Reference {

namespace {

constexpr long double kEpsilon = std::numeric_limits<long double>::epsilon();

/// Rounding allowance of DifferentiateRichardson, in units of
/// epsilon * max|g| / (smallest step of the chosen entry).  A central
/// difference of values that carry one rounding error each is uncertain by
/// epsilon |g| / step, and the Neville weights for the step ratio 1.4
/// amplify that by about 9 (2.04 + 1.04 in the first elimination, 1.35 +
/// 0.35 in the second, ...).
constexpr long double kRichardsonRoundoffFactor = 16.0L;

/// Admissible exponents of the compact loop.  m >= 2 keeps B continuous;
/// larger m than 16 only narrows the loop and has no test use.
constexpr int kMinLoopExponent = 2;
constexpr int kMaxLoopExponent = 16;

std::string Fmt(long double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.21Lg", v);
  return buf;
}

/// x^n for a small non-negative integer n by repeated multiplication.
long double IntegerPower(long double x, int n) {
  long double p = 1.0L;
  for (int i = 0; i < n; ++i) p *= x;
  return p;
}

void RequireOffAxis(const MeridianPoint& p, const char* where) {
  if (!(p.R > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "the quotient by 2 pi R is undefined on the axis (R=" + Fmt(p.R) +
                             "); use the analytic polar limit of the field");
  }
}

void ValidateLoop(const CompactFluxLoop& loop, const char* where) {
  if (!std::isfinite(loop.amplitude_Wb) || !std::isfinite(loop.R0_m) ||
      !std::isfinite(loop.z0_m) || !std::isfinite(loop.radius_m) || !(loop.radius_m > 0.0L) ||
      loop.R0_m < 0.0L || loop.exponent < kMinLoopExponent || loop.exponent > kMaxLoopExponent) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "compact loop needs finite parameters, radius_m > 0, R0_m >= 0 and " +
                             std::to_string(kMinLoopExponent) + " <= exponent <= " +
                             std::to_string(kMaxLoopExponent) + ": amplitude=" +
                             Fmt(loop.amplitude_Wb) + " R0=" + Fmt(loop.R0_m) + " z0=" +
                             Fmt(loop.z0_m) + " radius=" + Fmt(loop.radius_m) + " exponent=" +
                             std::to_string(loop.exponent));
  }
}

/// q = 1 - rho^2 of the loop at (R, z); q <= 0 outside the support.
long double LoopQ(const CompactFluxLoop& loop, long double R, long double z) {
  const long double dR = (R - loop.R0_m) / loop.radius_m;
  const long double dz = (z - loop.z0_m) / loop.radius_m;
  return 1.0L - (dR * dR + dz * dz);
}

void ValidateWave(const TorsionalWave& w, const char* where) {
  if (!std::isfinite(w.rho_kg_m3) || !(w.rho_kg_m3 > 0.0L) || !std::isfinite(w.Bz_T) ||
      !std::isfinite(w.epsilon) || !std::isfinite(w.r_max_m) || !(w.r_max_m > 0.0L) ||
      !std::isfinite(w.k_rad_m)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "torsional wave needs finite parameters with rho > 0 and r_max > 0: rho=" +
                             Fmt(w.rho_kg_m3) + " Bz=" + Fmt(w.Bz_T) + " epsilon=" +
                             Fmt(w.epsilon) + " r_max=" + Fmt(w.r_max_m) + " k=" +
                             Fmt(w.k_rad_m));
  }
}

}  // namespace

PoloidalField SphericalFromCylindrical(const MeridianPoint& point, long double B_R,
                                       long double B_z) {
  // r_hat = sin(theta) R_hat + cos(theta) z_hat,
  // theta_hat = cos(theta) R_hat - sin(theta) z_hat.
  PoloidalField b;
  b.B_r = B_R * point.sin_theta + B_z * point.cos_theta;
  b.B_theta = B_R * point.cos_theta - B_z * point.sin_theta;
  return b;
}

// ---------------------------------------------------------------------------
// (a) Uniform axial field
// ---------------------------------------------------------------------------

PoloidalField UniformAxialField(long double Bz_T, const MeridianPoint& point) {
  PoloidalField b;
  b.B_r = Bz_T * point.cos_theta;
  b.B_theta = -Bz_T * point.sin_theta;
  return b;
}

PoloidalField UniformAxialField(long double Bz_T, long double r, long double theta) {
  return UniformAxialField(Bz_T, MakeMeridianPoint(r, theta));
}

long double UniformAxialPsi(long double Bz_T, long double R, long double /*z*/) {
  return kPi * R * R * Bz_T;  // flux of Bz through the disc of radius R
}

// ---------------------------------------------------------------------------
// (b) General flux function
// ---------------------------------------------------------------------------

long double FluxFunctionAtCorner(const FluxFunction& psi, long double r, long double theta) {
  if (!psi) throw ReferenceError(ErrorKind::kInvalidInput, "FluxFunctionAtCorner", "empty Psi");
  const MeridianPoint p = MakeMeridianPoint(r, theta);
  return psi(p.R, p.z);
}

long double RadialFaceFluxFromPsi(const FluxFunction& psi, const RadialFace& face) {
  const char* where = "RadialFaceFluxFromPsi";
  detail::RequirePositiveRadius(face.r, where);
  detail::MakeAngularInterval(face.theta_minus, face.theta_plus, where);  // validation only
  return FluxFunctionAtCorner(psi, face.r, face.theta_plus) -
         FluxFunctionAtCorner(psi, face.r, face.theta_minus);
}

long double AngularFaceFluxFromPsi(const FluxFunction& psi, const AngularFace& face) {
  const char* where = "AngularFaceFluxFromPsi";
  detail::RequireColatitude(face.theta, where);
  detail::RequireRadialInterval(face.r_minus, face.r_plus, where);
  return -(FluxFunctionAtCorner(psi, face.r_plus, face.theta) -
           FluxFunctionAtCorner(psi, face.r_minus, face.theta));
}

PoloidalField PoloidalFieldFromCylindricalGradient(const MeridianPoint& point,
                                                   const FluxGradient& gradient) {
  RequireOffAxis(point, "PoloidalFieldFromCylindricalGradient");
  const long double two_pi_R = kTwoPi * point.R;
  return SphericalFromCylindrical(point, -gradient.dPsi_dz / two_pi_R,
                                  gradient.dPsi_dR / two_pi_R);
}

PoloidalField PoloidalFieldFromSphericalGradient(const MeridianPoint& point,
                                                 long double dPsi_dr,
                                                 long double dPsi_dtheta) {
  RequireOffAxis(point, "PoloidalFieldFromSphericalGradient");
  PoloidalField b;
  b.B_r = dPsi_dtheta / (kTwoPi * point.r * point.r * point.sin_theta);
  b.B_theta = -dPsi_dr / (kTwoPi * point.r * point.sin_theta);
  return b;
}

Estimate DifferentiateRichardson(const Function1D& g, long double x, long double h) {
  const char* where = "DifferentiateRichardson";
  if (!g) throw ReferenceError(ErrorKind::kInvalidInput, where, "empty function");
  if (!std::isfinite(x) || !std::isfinite(h) || !(h > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need finite x and h > 0: x=" + Fmt(x) + " h=" + Fmt(h));
  }
  long double g_scale = 0.0L;  // largest |g| seen: scale of the rounding of the differences
  const auto central = [&](long double step) {
    const long double upper = g(x + step), lower = g(x - step);
    const long double d = (upper - lower) / (2.0L * step);
    if (!std::isfinite(d)) {
      throw ReferenceError(ErrorKind::kNonPhysicalState, where,
                           "non-finite function value near x=" + Fmt(x) + " (step " + Fmt(step) +
                               ")");
    }
    g_scale = std::fmax(g_scale, std::fmax(std::fabs(upper), std::fabs(lower)));
    return d;
  };
  // Neville tableau: a[j][i] is the estimate from steps i-j .. i with the
  // error terms h^2 ... h^(2j) eliminated.  ALL rows are evaluated: stopping
  // at the first entry that agrees with its neighbours (Ridders' rule) was
  // observed to stop on an accidental agreement of three early entries, with
  // an error twelve times the reported one.  After the full tableau the
  // entry with the smallest neighbour difference lies among the converged
  // late entries.
  constexpr std::size_t rows = static_cast<std::size_t>(kRichardsonRows);
  std::array<std::array<long double, rows>, rows> a{};
  std::array<long double, rows> steps{};
  const long double ratio2 = kRichardsonStepRatio * kRichardsonStepRatio;
  steps[0] = h;
  a[0][0] = central(h);
  Estimate best;
  best.value = a[0][0];
  best.abs_error = std::numeric_limits<long double>::infinity();
  long double best_step = h;
  for (std::size_t i = 1; i < rows; ++i) {
    steps[i] = steps[i - 1] / kRichardsonStepRatio;
    a[0][i] = central(steps[i]);
    long double factor = ratio2;
    for (std::size_t j = 1; j <= i; ++j) {
      a[j][i] = (a[j - 1][i] * factor - a[j - 1][i - 1]) / (factor - 1.0L);
      factor *= ratio2;
      const long double err = std::fmax(std::fabs(a[j][i] - a[j - 1][i]),
                                        std::fabs(a[j][i] - a[j - 1][i - 1]));
      if (err <= best.abs_error) {
        best.abs_error = err;
        best.value = a[j][i];
        best_step = steps[i];
      }
    }
  }
  best.abs_error += kRichardsonRoundoffFactor * kEpsilon * g_scale / best_step;
  return best;
}

PoloidalFieldEstimate PoloidalFieldFromPsiNumerical(const FluxFunction& psi,
                                                    const MeridianPoint& point,
                                                    long double step_m) {
  const char* where = "PoloidalFieldFromPsiNumerical";
  if (!psi) throw ReferenceError(ErrorKind::kInvalidInput, where, "empty Psi");
  RequireOffAxis(point, where);
  if (!std::isfinite(step_m) || !(step_m > 0.0L)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where, "step_m=" + Fmt(step_m) + " must be > 0");
  }
  // Keep every sample at R >= R/2 > 0.
  const long double step_R = std::fmin(step_m, 0.5L * point.R);
  const Estimate dR =
      DifferentiateRichardson([&](long double R) { return psi(R, point.z); }, point.R, step_R);
  const Estimate dz =
      DifferentiateRichardson([&](long double z) { return psi(point.R, z); }, point.z, step_m);
  const long double two_pi_R = kTwoPi * point.R;
  const long double B_R = -dz.value / two_pi_R, e_R = dz.abs_error / two_pi_R;
  const long double B_z = dR.value / two_pi_R, e_z = dR.abs_error / two_pi_R;
  const PoloidalField b = SphericalFromCylindrical(point, B_R, B_z);
  PoloidalFieldEstimate out;
  out.B_r.value = b.B_r;
  out.B_r.abs_error = e_R * std::fabs(point.sin_theta) + e_z * std::fabs(point.cos_theta);
  out.B_theta.value = b.B_theta;
  out.B_theta.abs_error = e_R * std::fabs(point.cos_theta) + e_z * std::fabs(point.sin_theta);
  return out;
}

QuadratureResult IntegrateRadialFaceFlux(const RadialFace& face, const PoloidalFieldFunction& B,
                                         const QuadratureControl& control) {
  if (!B) throw ReferenceError(ErrorKind::kInvalidInput, "IntegrateRadialFaceFlux", "empty field");
  // Normal +r_hat: B.n = B_r.
  return IntegrateRadialFace(
      face, PointField([&B](const MeridianPoint& p) { return B(p).B_r; }), control);
}

QuadratureResult IntegrateAngularFaceFlux(const AngularFace& face, const PoloidalFieldFunction& B,
                                          const QuadratureControl& control) {
  if (!B) throw ReferenceError(ErrorKind::kInvalidInput, "IntegrateAngularFaceFlux", "empty field");
  // Normal +theta_hat: B.n = B_theta.
  return IntegrateAngularFace(
      face, PointField([&B](const MeridianPoint& p) { return B(p).B_theta; }), control);
}

long double CompactLoopPsi(const CompactFluxLoop& loop, long double R, long double z) {
  ValidateLoop(loop, "CompactLoopPsi");
  const long double q = LoopQ(loop, R, z);
  if (!(q > 0.0L)) return 0.0L;
  const long double x = R / loop.radius_m;
  return loop.amplitude_Wb * x * x * IntegerPower(q, loop.exponent);
}

FluxGradient CompactLoopGradient(const CompactFluxLoop& loop, long double R, long double z) {
  ValidateLoop(loop, "CompactLoopGradient");
  FluxGradient g;
  const long double q = LoopQ(loop, R, z);
  if (!(q > 0.0L)) return g;  // zero outside the support
  const long double a = loop.radius_m;
  const int m = loop.exponent;
  const long double q_m1 = IntegerPower(q, m - 1);
  // Psi = A (R/a)^2 q^m,  dq/dR = -2 (R - R0)/a^2,  dq/dz = -2 (z - z0)/a^2.
  g.dPsi_dR = loop.amplitude_Wb / (a * a) *
              (2.0L * R * q_m1 * q - 2.0L * m * R * R * (R - loop.R0_m) * q_m1 / (a * a));
  g.dPsi_dz = -2.0L * loop.amplitude_Wb * m * R * R * (z - loop.z0_m) * q_m1 / (a * a * a * a);
  return g;
}

PoloidalField CompactLoopField(const CompactFluxLoop& loop, const MeridianPoint& point) {
  ValidateLoop(loop, "CompactLoopField");
  const long double q = LoopQ(loop, point.R, point.z);
  if (!(q > 0.0L)) return PoloidalField();
  const long double a = loop.radius_m;
  const int m = loop.exponent;
  const long double q_m1 = IntegerPower(q, m - 1);
  // B_z = (dPsi/dR)/(2 pi R) and B_R = -(dPsi/dz)/(2 pi R) with R cancelled.
  const long double B_z = loop.amplitude_Wb / (kPi * a * a) *
                          (q_m1 * q - m * point.R * (point.R - loop.R0_m) * q_m1 / (a * a));
  const long double B_R =
      loop.amplitude_Wb * m * point.R * (point.z - loop.z0_m) * q_m1 / (kPi * a * a * a * a);
  return SphericalFromCylindrical(point, B_R, B_z);
}

CompactFluxLoop TranslateLoop(const CompactFluxLoop& loop, long double vz_m_s, long double t_s) {
  ValidateLoop(loop, "TranslateLoop");
  if (!std::isfinite(vz_m_s) || !std::isfinite(t_s)) {
    throw ReferenceError(ErrorKind::kInvalidInput, "TranslateLoop",
                         "non-finite vz=" + Fmt(vz_m_s) + " or t=" + Fmt(t_s));
  }
  CompactFluxLoop moved = loop;
  moved.z0_m = loop.z0_m + vz_m_s * t_s;
  return moved;
}

// ---------------------------------------------------------------------------
// (c) Linear torsional Alfven wave
// ---------------------------------------------------------------------------

long double TorsionalWaveAlfvenSpeed(const TorsionalWave& wave) {
  ValidateWave(wave, "TorsionalWaveAlfvenSpeed");
  return wave.Bz_T / std::sqrt(kMu0 * wave.rho_kg_m3);
}

long double TorsionalWaveVphi(const TorsionalWave& wave, const MeridianPoint& point,
                              long double t_s) {
  const long double v_a = TorsionalWaveAlfvenSpeed(wave);
  return wave.epsilon * v_a * (point.R / wave.r_max_m) *
         std::cos(wave.k_rad_m * (point.z - v_a * t_s));
}

long double TorsionalWaveVphi(const TorsionalWave& wave, long double r, long double theta,
                              long double t_s) {
  return TorsionalWaveVphi(wave, MakeMeridianPoint(r, theta), t_s);
}

long double TorsionalWaveBphi(const TorsionalWave& wave, const MeridianPoint& point,
                              long double t_s) {
  return -std::sqrt(kMu0 * wave.rho_kg_m3) * TorsionalWaveVphi(wave, point, t_s);
}

long double TorsionalWaveBphi(const TorsionalWave& wave, long double r, long double theta,
                              long double t_s) {
  return TorsionalWaveBphi(wave, MakeMeridianPoint(r, theta), t_s);
}

QuadratureResult TorsionalWaveAngularMomentum(const TorsionalWave& wave, const RingCell& cell,
                                              long double t_s, const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveAngularMomentum");
  return IntegrateCellVolume(
      cell,
      PointField([&](const MeridianPoint& p) {
        return wave.rho_kg_m3 * p.R * TorsionalWaveVphi(wave, p, t_s);
      }),
      control);
}

QuadratureResult TorsionalWaveToroidalFlux(const TorsionalWave& wave, const RingCell& cell,
                                           long double t_s, const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveToroidalFlux");
  return IntegrateMeridianSection(
      cell, PointField([&](const MeridianPoint& p) { return TorsionalWaveBphi(wave, p, t_s); }),
      control);
}

QuadratureResult TorsionalWaveRadialFaceAngularMomentumFlux(const TorsionalWave& wave,
                                                            const RadialFace& face,
                                                            long double t_s,
                                                            const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveRadialFaceAngularMomentumFlux");
  // Maxwell stress T_{phi r} = -B_phi B_r/mu0 with B_r = Bz cos(theta).
  return IntegrateRadialFace(
      face,
      PointField([&](const MeridianPoint& p) {
        return p.R * (-TorsionalWaveBphi(wave, p, t_s) * wave.Bz_T * p.cos_theta / kMu0);
      }),
      control);
}

QuadratureResult TorsionalWaveAngularFaceAngularMomentumFlux(const TorsionalWave& wave,
                                                             const AngularFace& face,
                                                             long double t_s,
                                                             const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveAngularFaceAngularMomentumFlux");
  // Maxwell stress T_{phi theta} = -B_phi B_theta/mu0 with B_theta = -Bz sin(theta).
  return IntegrateAngularFace(
      face,
      PointField([&](const MeridianPoint& p) {
        return p.R * (-TorsionalWaveBphi(wave, p, t_s) * (-wave.Bz_T * p.sin_theta) / kMu0);
      }),
      control);
}

QuadratureResult TorsionalWaveRadialEdgeEmf(const TorsionalWave& wave, const RadialEdge& edge,
                                            long double t_s, const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveRadialEdgeEmf");
  // E = -v x B with v = v_phi phi_hat:  E_r = v_phi B_theta = -v_phi Bz sin(theta).
  return IntegrateRadialEdge(
      edge,
      PointField([&](const MeridianPoint& p) {
        return TorsionalWaveVphi(wave, p, t_s) * (-wave.Bz_T * p.sin_theta);
      }),
      control);
}

QuadratureResult TorsionalWaveAngularEdgeEmf(const TorsionalWave& wave, const AngularEdge& edge,
                                             long double t_s, const QuadratureControl& control) {
  ValidateWave(wave, "TorsionalWaveAngularEdgeEmf");
  // E_theta = -v_phi B_r = -v_phi Bz cos(theta).
  return IntegrateAngularEdge(
      edge,
      PointField([&](const MeridianPoint& p) {
        return -TorsionalWaveVphi(wave, p, t_s) * (wave.Bz_T * p.cos_theta);
      }),
      control);
}

}  // namespace AMPS::MHD::Reference
