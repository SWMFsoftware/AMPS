// Variable-gamma energy transfer (VGET), Endo et al.,
// doi:10.1007/s12567-025-00658-z, Eqs. (2)–(7).
// All velocities are in the stationary wall frame. The caller supplies
// an outward unit normal and the thermal speed sqrt(2 k_B T_wall / m).
#ifndef AMPS_SURFACE_VGET_H
#define AMPS_SURFACE_VGET_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace SurfaceVGET {
constexpr double PiValue = 3.1415926535897932384626433832795;

struct Parameters {
  // Require explicit configuration of the fit and its incidence limits.
  double thermalFractionIntercept = std::numeric_limits<double>::quiet_NaN();
  double thermalFractionSlopePerDeg = std::numeric_limits<double>::quiet_NaN();
  double massRatio = std::numeric_limits<double>::quiet_NaN(); // m_gas / m_surface moiety
  double internalEnergyFraction = std::numeric_limits<double>::quiet_NaN(); // E_int / E_i
  double incidenceMinDeg = std::numeric_limits<double>::quiet_NaN();
  double incidenceMaxDeg = std::numeric_limits<double>::quiet_NaN();
};

inline double ThermalFraction(const Parameters& p, double thetaDeg) {
  return p.thermalFractionIntercept + p.thermalFractionSlopePerDeg * thetaDeg;
}

// Conservation of momentum gives the recoil energy divided by E_i
// as mu * (1 + q^2 - 2 q cos(chi)), with q = v_out / v_in.
// Combining this with E_int / E_i yields a quadratic for q. Its plus
// root is the branch used by Eq. (6) of Endo et al.
inline double SpeedRatio(const Parameters& p, double cosDeflection) {
  const double mu = p.massRatio;
  const double available = 1.0 - mu - p.internalEnergyFraction;
  const double projection = mu * cosDeflection;
  const double disc = projection * projection + (1.0 + mu) * available;
  if (disc < 0.0 || !std::isfinite(disc)) return std::numeric_limits<double>::quiet_NaN();
  const double root = std::sqrt(disc);
  // Rationalize the positive root where the unmodified equation would
  // subtract nearly equal terms on backward deflection.
  if (projection < 0.0 && available > 0.0) return available / (root - projection);
  return (projection + root) / (1.0 + mu);
}

inline bool Check(const Parameters& p, std::string* error = nullptr) {
  auto reject = [error](const char* reason) {
    if (error) *error = reason;
    return false;
  };
  if (!std::isfinite(p.incidenceMinDeg) || !std::isfinite(p.incidenceMaxDeg) ||
      p.incidenceMinDeg < 0.0 || p.incidenceMaxDeg > 90.0 ||
      p.incidenceMinDeg > p.incidenceMaxDeg)
    return reject("VGET incidence bounds must satisfy 0 <= min <= max <= 90 degrees");
  if (!std::isfinite(p.massRatio) || p.massRatio <= 0.0 ||
      !std::isfinite(p.internalEnergyFraction) || p.internalEnergyFraction < 0.0 ||
      p.internalEnergyFraction >= 1.0)
    return reject("VGET requires a positive mass ratio and internal energy fraction in [0,1)");

  for (double theta : {p.incidenceMinDeg, p.incidenceMaxDeg}) {
    const double gamma = ThermalFraction(p, theta);
    if (!(gamma >= 0.0 && gamma <= 1.0))
      return reject("VGET thermal fraction must stay in [0,1] over the incidence interval");
  }

  // cos(chi) = -cos(2 theta_i) increases over the entire interval.
  // The discriminant is quadratic in cos(chi), with its minimum nearest
  // zero. On the positive-root branch q increases with cos(chi) wherever
  // q is positive. Check both phenomena for the declared interval.
  const double kMin = -std::cos(2.0 * p.incidenceMinDeg * (PiValue / 180.0));
  const double kMax = -std::cos(2.0 * p.incidenceMaxDeg * (PiValue / 180.0));
  const double closestToZero = std::max(kMin, std::min(kMax, 0.0));
  for (double k : {kMin, closestToZero, kMax}) {
    const double ratio = SpeedRatio(p, k);
    if (!(ratio > 0.0 && ratio <= 1.0 + 8.0 * std::numeric_limits<double>::epsilon()))
      return reject("VGET impulsive speed root is invalid on the incidence interval");
  }
  if (error) error->clear();
  return true;
}

inline double Dot(const double* a, const double* b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline void Cross(const double* a, const double* b, double* c) {
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

// Check() is called by the configuration reader. Runtime rejects an
// unsupported collision and leaves the incident velocity untouched.
// draw() must return a uniform number in [0,1). Zero is allowed except
// where the logarithm is evaluated, for which we draw again.
template <class Rng>
bool Sample(double* v, const double* normal, const Parameters& p, double thermalSpeed, Rng&& draw) {
  const double incidentSpeed = std::hypot(v[0], v[1], v[2]);
  const double vn = Dot(v, normal);
  if (!(incidentSpeed > 0.0 && std::isfinite(incidentSpeed) && vn < 0.0 &&
        thermalSpeed > 0.0 && std::isfinite(thermalSpeed))) return false;
  if (!(std::abs(Dot(normal, normal) - 1.0) < 64.0 * std::numeric_limits<double>::epsilon()))
    return false;

  // atan2 gives good resolution near normal incidence. Compute the
  // tangential norm via a cross product to avoid cancellation there.
  double incidenceCross[3];
  Cross(v, normal, incidenceCross);
  const double vt = std::hypot(incidenceCross[0], incidenceCross[1], incidenceCross[2]);
  const double thetaDeg = std::atan2(vt, -vn) * (180.0 / PiValue);
  constexpr double angleRoundoffDeg = 64.0 * 90.0 * std::numeric_limits<double>::epsilon();
  if (!(thetaDeg + angleRoundoffDeg >= p.incidenceMinDeg &&
        thetaDeg - angleRoundoffDeg <= p.incidenceMaxDeg)) return false;
  const double boundedTheta = std::max(p.incidenceMinDeg, std::min(p.incidenceMaxDeg, thetaDeg));
  const double gamma = ThermalFraction(p, boundedTheta);
  if (!(gamma >= 0.0 && gamma <= 1.0)) return false;

  double outgoing[3];
  if (draw() < gamma) {
    // For the thermal desorption branch, the outgoing *flux* density
    // has a Rayleigh normal speed and two independent Gaussian tangent
    // velocities. Isotropic Gaussian tangents admit any orthonormal
    // basis. Start with the coordinate axis least aligned with normal.
    int axis = 0;
    for (int k = 1; k < 3; ++k)
      if (std::abs(normal[k]) < std::abs(normal[axis])) axis = k;
    double coordinate[3] = {0.0, 0.0, 0.0};
    coordinate[axis] = 1.0;
    double t1[3], t2[3];
    Cross(normal, coordinate, t1);
    const double norm = std::hypot(t1[0], t1[1], t1[2]);
    for (double& x : t1) x /= norm;
    Cross(normal, t1, t2);
    double rNormal, rTangent;
    do rNormal = draw(); while (rNormal == 0.0);
    do rTangent = draw(); while (rTangent == 0.0);
    const double normalSpeed = thermalSpeed * std::sqrt(-std::log(rNormal));
    const double tangentSpeed = thermalSpeed * std::sqrt(-std::log(rTangent));
    const double phi = 2.0 * PiValue * draw();
    for (int k = 0; k < 3; ++k)
      outgoing[k] = normalSpeed * normal[k] + tangentSpeed * (std::cos(phi) * t1[k] + std::sin(phi) * t2[k]);
  } else {
    // Specular direction with a reduced speed. For this direction the
    // incoming-to-outgoing deflection chi is pi - 2 theta_i.
    const double cosIncidence = -vn / incidentSpeed;
    const double cosDeflection = std::max(-1.0, std::min(1.0, 1.0 - 2.0 * cosIncidence * cosIncidence));
    const double ratio = SpeedRatio(p, cosDeflection);
    if (!(ratio > 0.0 && ratio <= 1.0 + 8.0 * std::numeric_limits<double>::epsilon())) return false;
    for (int k = 0; k < 3; ++k) outgoing[k] = ratio * (v[k] - 2.0 * vn * normal[k]);
  }
  if (!(Dot(outgoing, normal) > 0.0)) return false;
  for (double x : outgoing) if (!std::isfinite(x)) return false;
  std::copy(outgoing, outgoing + 3, v);
  return true;
}
} // namespace SurfaceVGET

#endif
