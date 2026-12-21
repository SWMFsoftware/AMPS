#ifndef AMPS_MODELS_SURFACE_RAW_3D_H
#define AMPS_MODELS_SURFACE_RAW_3D_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

namespace Surface {
namespace Raw3D {

// Jorge et al., J. Phys. Chem. C 129 (2025), DOI 10.1021/acs.jpcc.5c01627.
// All vectors in this interface are in the fixed, orthonormal material frame.
// Its +z direction is the outward macroscopic normal. The +x direction is
// the surface's principal direction, shared by all incidents on that facet.
// In particular, do not set +x from the tangential incident velocity.
using Vector = std::array<double, 3>;

struct Parameters {
  double slope_std_x;
  double slope_std_y;
  double alpha_normal;
  double well_depth_j;
};

constexpr double PiValue = 3.14159265358979323846264338327950;
constexpr double Boltzmann = 1.380649e-23;  // J/K
constexpr double Avogadro = 6.02214076e23;  // mol^-1

// Call once when resolving the material parameters. In Eq. (17) the
// Cartesian slopes are independent zero-mean Gaussians. Their standard
// deviation ratio gamma = B^(3/2) follows Eq. (18) and the definition of B.
// A is E[hypot(slope_x, slope_y)]. In polar coordinates the radius of two
// independent unit Gaussians has mean sqrt(pi/2). The angular mean of the
// anisotropic scale is (2/pi) * sigma_max * E(k) with k^2 =
// 1 - (sigma_min/sigma_max)^2 and E the complete elliptic integral.
// Evaluating this representation of Eq. (19) works on both sides of B=1.
inline bool MakeParameters(double A, double B, double alpha_normal,
    double well_depth_kj_mol, Parameters& parameters) {
  if (!std::isfinite(A) || A < 0.0 || !std::isfinite(B) || B <= 0.0 ||
      !std::isfinite(alpha_normal) || alpha_normal < 0.0 || alpha_normal > 1.0 ||
      !std::isfinite(well_depth_kj_mol) || well_depth_kj_mol < 0.0) {
    return false;
  }
  const double ratio = std::pow(B <= 1.0 ? B : 1.0 / B, 1.5);
  if (!(ratio > 0.0)) return false;
  const double k = std::sqrt((1.0 - ratio) * (1.0 + ratio));
  const double major = A / (std::sqrt(2.0 / PiValue) * std::comp_ellint_2(k));
  const double minor = major * ratio;
  if (!std::isfinite(major) || (A > 0.0 && !(minor > 0.0))) return false;
  parameters = {B <= 1.0 ? major : minor, B <= 1.0 ? minor : major,
      alpha_normal, well_depth_kj_mol * (1000.0 / Avogadro)};
  return true;
}

enum class Status {
  Escaped,
  InvalidInput,
  CollisionLimit,
  SamplingFailure
};

struct Result {
  Status status;
  Vector velocity;  // m/s, meaningful only for Escaped
  std::size_t collisions;
  std::size_t well_reflections;
  bool thermalized = false;
};

// Experimental transfer of the thermalization rule from PANTERA WB_SCATTER
// at ff15336ebd85a440c7e2c17117e08ab0543af071. Keep the 3D-RAW slopes
// and recollision probabilities. The threshold counts microscopic impacts
// on both legs and is tested strictly at the end of an upward sequence.
// A replacement velocity is sampled outside the well at wall temperature.
struct PanteraThermalization {
  std::size_t collision_threshold = 20;
};

namespace Detail {

inline double Dot(const Vector& a, const Vector& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline bool IsFinite(const Vector& a) {
  return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]);
}

// The caller supplies uniform draws strictly in (0,1). Box-Muller avoids a
// shared cache and keeps state entirely with the calling particle/RNG.
template<class UniformOpen>
double Normal(UniformOpen& uniform) {
  const double radius = std::sqrt(-2.0 * std::log(uniform()));
  const double angle = (2.0 * PiValue) * uniform();
  return radius * std::cos(angle);
}

// A velocity v sees microscopic plane normals proportional to (sx,sy,1).
// Multiplying the Gaussian slope density by the projected incoming flux
// weights it by max(-(v_z+v_x sx+v_y sy), 0). The v.n factor divided by
// n_z changes from microscopic area back to macroscopic projected area.
// This is the dimensional form of Jorge's projection in Section 5.1 and
// is also well defined along trajectories with v_z >= 0 inside the surface.
template<class UniformOpen>
bool SampleCollisionNormal(const Vector& v, const Parameters& p,
    UniformOpen& uniform, Vector& normal) {
  const double projection_x = -v[0] * p.slope_std_x;
  const double projection_y = -v[1] * p.slope_std_y;
  const double spread = std::hypot(projection_x, projection_y);
  if (spread == 0.0) {
    if (!(v[2] < 0.0)) return false; // No incident flux for this direction.
    const double sx = p.slope_std_x > 0.0 ? p.slope_std_x * Normal(uniform) : 0.0;
    const double sy = p.slope_std_y > 0.0 ? p.slope_std_y * Normal(uniform) : 0.0;
    const double length = std::hypot(sx, sy, 1.0);
    normal = {sx / length, sy / length, 1.0 / length};
    return true;
  }
  if (!std::isfinite(spread)) return false;

  // Rotate the standardized Gaussian pair so the flux weight is
  // (offset + spread*z)_+. The perpendicular component remains N(0,1).
  const double offset = -v[2];
  double z = 0.0;
  bool accepted = false;
  constexpr int MaxRejectionDraws = 1024;
  for (int draw = 0; draw < MaxRejectionDraws; ++draw) {
    if (offset >= 0.0) {
      // Mixture envelope offset*phi(z) + spread*max(z,0)*phi(z).
      // The second term integrates to spread/sqrt(2*pi). For draws
      // with z>=0 the envelope is exact. For z<0 thin the constant part.
      const double positive_weight = spread / std::sqrt(2.0 * PiValue);
      if (uniform() < positive_weight / (positive_weight + offset)) {
        z = std::sqrt(-2.0 * std::log(uniform()));
      } else {
        z = Normal(uniform);
      }
      accepted = z >= 0.0 || uniform() * offset < offset + spread * z;
    } else {
      // Conditionally on a second impact for v_z>0, z must exceed
      // d=v_z/spread. The excess y=z-d has density proportional to
      // y*exp(-d*y-y^2/2). Use a Rayleigh envelope for d<=1 and a
      // Gamma(shape=2, rate=d) envelope for deep Gaussian tails.
      const double d = v[2] / spread;
      if (!std::isfinite(d)) return false;
      double y;
      if (d <= 1.0) {
        y = std::sqrt(-2.0 * std::log(uniform()));
        accepted = std::log(uniform()) < -d * y;
      } else {
        const double log_first = std::log(uniform());
        const double log_second = std::log(uniform());
        y = -(log_first + log_second) / d;
        accepted = std::log(uniform()) < -0.5 * y * y;
      }
      z = d + y;
    }
    if (accepted) break;
  }
  if (!accepted) return false;

  const double c = projection_x / spread;
  const double s = projection_y / spread;
  const double q = Normal(uniform);
  const double sx = p.slope_std_x * (c * z - s * q);
  const double sy = p.slope_std_y * (s * z + c * q);
  const double length = std::hypot(sx, sy, 1.0);
  normal = {sx / length, sy / length, 1.0 / length};
  return IsFinite(normal) && normal[2] > 0.0 && Dot(v, normal) < 0.0;
}

// Probability that the particle reaches the top of the well without
// hitting another microscopic facet. Liang, Li and Ye (2018), Sec. 4.2,
// DOI 10.1016/j.jcp.2017.08.061, Eqs. (21)-(22). See also Park and Jun,
// DOI 10.1063/5.0276122, Eqs. (10)-(12). For v_z>0 this is
// v_z / E[(v_z + D)_+] with D a centered Gaussian of standard deviation
// b=hypot(v_x*sigma_x,v_y*sigma_y). The ratio uses a truncated Gaussian
// first moment and requires no integration in the collision loop.
inline double AvoidRecollision(const Vector& v, const Parameters& p) {
  if (v[2] <= 0.0) return 0.0;
  const double b = std::hypot(v[0] * p.slope_std_x, v[1] * p.slope_std_y);
  if (b == 0.0) return 1.0;
  const double z = v[2] / b;
  const double ccdf = 0.5 * std::erfc(z / std::sqrt(2.0));
  const double pdf = std::exp(-0.5 * z * z) / std::sqrt(2.0 * PiValue);
  // Write the positive truncated moment as v_z plus the nonnegative
  // opposite-hemisphere flux. This avoids a probability above 1 when
  // rounding erfc and exp close to the limit of no recollisions.
  const double opposite_flux = std::max(0.0, b * pdf - v[2] * ccdf);
  return v[2] / (v[2] + opposite_flux);
}

}  // namespace Detail

// Positive well depth uses a planar square well. The default treats every
// trajectory explicitly. The computational limit applies with either policy
// and leaves an incomplete history. The experimental PANTERA rule returns
// a separate status flag so its replacement velocity can be analyzed.
template<class UniformOpen>
Result ScatterInMaterialFrame(const Vector& incident, const Parameters& p,
    double gas_mass_kg, double wall_temperature_k, std::size_t max_collisions,
    UniformOpen& uniform,
    std::optional<PanteraThermalization> thermalization = std::nullopt) {
  if (!Detail::IsFinite(incident) || !(incident[2] < 0.0) ||
      !(std::isfinite(gas_mass_kg) && gas_mass_kg > 0.0) ||
      !(std::isfinite(wall_temperature_k) && wall_temperature_k > 0.0) ||
      !(std::isfinite(p.alpha_normal) && p.alpha_normal >= 0.0 && p.alpha_normal <= 1.0) ||
      !(std::isfinite(p.well_depth_j) && p.well_depth_j >= 0.0) ||
      !(std::isfinite(p.slope_std_x) && p.slope_std_x >= 0.0) ||
      !(std::isfinite(p.slope_std_y) && p.slope_std_y >= 0.0) ||
      max_collisions == 0) {
    return {Status::InvalidInput, {}, 0, 0};
  }
  // Liang et al., Sec. 4.2, compare m*v_z^2/2 with the well depth W.
  // Adding/removing W joules at the planar boundary therefore changes
  // v_z^2 by 2W/m. The W/(2m) printed in their Fig. 9 entry/exit boxes
  // would transfer just W/4, inconsistent with that escape criterion.
  const double threshold = std::sqrt(2.0 * p.well_depth_j / gas_mass_kg);
  const double thermal = std::sqrt(p.alpha_normal * Boltzmann * wall_temperature_k / gas_mass_kg);
  const double retention = std::sqrt(1.0 - p.alpha_normal);
  Vector v = incident;
  v[2] = -std::hypot(incident[2], threshold);
  if (!std::isfinite(v[2]) || !std::isfinite(thermal)) {
    return {Status::InvalidInput, {}, 0, 0};
  }
  std::size_t well_reflections = 0;
  for (std::size_t i = 0; i < max_collisions; ++i) {
    Vector n;
    if (!Detail::SampleCollisionNormal(v, p, uniform, n)) {
      return {Status::SamplingFailure, {}, i, well_reflections};
    }

    // Local CL with tangential momentum conserved. The outgoing normal
    // speed is the norm of two Gaussian coordinates with a drift in one
    // coordinate. This is the Rice law in Jorge et al., Eq. (6).
    const double vn = Detail::Dot(v, n);
    double outgoing_normal = -vn;
    if (p.alpha_normal > 0.0) {
      const double noise_x = thermal * Detail::Normal(uniform);
      const double noise_y = thermal * Detail::Normal(uniform);
      outgoing_normal = std::hypot(-retention * vn + noise_x, noise_y);
    }
    for (std::size_t dim = 0; dim < v.size(); ++dim) {
      v[dim] += (outgoing_normal - vn) * n[dim];
    }
    if (!Detail::IsFinite(v)) {
      return {Status::SamplingFailure, {}, i + 1, well_reflections};
    }
    const double p_avoid = Detail::AvoidRecollision(v, p);
    if (!std::isfinite(p_avoid) || p_avoid < 0.0 || p_avoid > 1.0) {
      return {Status::SamplingFailure, {}, i + 1, well_reflections};
    }
    // An ascending particle selected for another collision stays inside
    // the upward sequence. Evaluate the optional closure when that
    // sequence has ended by descent or by reaching the well boundary.
    if (v[2] > 0.0 && (p_avoid == 0.0 ||
        (p_avoid < 1.0 && uniform() >= p_avoid))) continue;
    if (thermalization && i + 1 > thermalization->collision_threshold) {
      const double sigma = std::sqrt(Boltzmann * wall_temperature_k / gas_mass_kg);
      const Vector diffuse = {sigma * Detail::Normal(uniform),
          sigma * Detail::Normal(uniform), sigma * std::sqrt(-2.0 * std::log(uniform()))};
      if (!Detail::IsFinite(diffuse) || !(diffuse[2] > 0.0)) {
        return {Status::SamplingFailure, {}, i + 1, well_reflections};
      }
      return {Status::Escaped, diffuse, i + 1, well_reflections, true};
    }
    if (p_avoid == 0.0) continue;

    // The trajectory reaches the well boundary. Only the macroscopic
    // normal kinetic energy is changed by the planar potential step.
    // Use a factored difference of squares near the escape threshold.
    if (v[2] > threshold) {
      v[2] = std::sqrt(v[2] - threshold) * std::sqrt(v[2] + threshold);
      if (v[2] > 0.0 && std::isfinite(v[2])) {
        return {Status::Escaped, v, i + 1, well_reflections};
      }
      return {Status::SamplingFailure, {}, i + 1, well_reflections};
    }
    v[2] = -v[2];
    ++well_reflections;
  }
  return {Status::CollisionLimit, {}, max_collisions, well_reflections};
}

}  // namespace Raw3D
}  // namespace Surface

#endif
