// amps_mhd/state.hpp
//
// SI state types and the closed-form ideal-MHD relations shared by every
// geometry: primitive <-> conserved conversion, characteristic speeds and a
// compensated summation helper for ledgers.
//
// Physics (proposal §4): ideal, non-relativistic, single-fluid MHD with an
// isotropic thermal pressure p and a constant ratio of specific heats gamma.
//   total energy density  E = p/(gamma-1) + rho v^2/2 + B^2/(2 mu0)   [J/m^3]
//   total pressure        P_t = p + B^2/(2 mu0)                       [Pa]
// All quantities are SI.  Magnetic field in tesla, mu0 in H/m.  Vector
// components are Cartesian in whatever orthonormal frame the caller uses;
// the face solver interprets component x as the face normal n and (y, z) as
// the right-handed tangential pair (t1, t2).
#pragma once

#include <array>
#include <cmath>
#include <limits>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// Vacuum permeability used by the AMPS baseline (CODATA 2018), H/m.  The
// value is asserted by the tests; problem packs must not redefine it.
constexpr double kMu0 = 1.25663706212e-6;

struct Vec3 {
  double x = 0.0, y = 0.0, z = 0.0;
};

inline double Dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double Norm2(const Vec3& a) { return Dot(a, a); }

// Primitive state.  B.x is the normal component when the state is used at a
// face; the face solver replaces it by the single shared normal field.
struct Primitive {
  double rho = 0.0;  // mass density, kg m^-3
  double p = 0.0;    // thermal pressure, Pa
  Vec3 v;            // velocity, m s^-1
  Vec3 B;            // magnetic field, T
};

// Conserved densities per unit volume.
struct Conserved {
  double rho = 0.0;  // kg m^-3
  Vec3 m;            // momentum density, kg m^-2 s^-1
  double E = 0.0;    // total energy density (gas + kinetic + magnetic), J m^-3
  Vec3 B;            // magnetic field, T (induction variable)
};

inline bool Finite(double a) { return std::isfinite(a); }
inline bool Finite(const Vec3& a) { return Finite(a.x) && Finite(a.y) && Finite(a.z); }
inline bool Finite(const Primitive& q) {
  return Finite(q.rho) && Finite(q.p) && Finite(q.v) && Finite(q.B);
}

// Admissible primitive state: finite with strictly positive density and
// pressure.  No floors exist anywhere in the library; an inadmissible state
// is reported, never repaired.
inline bool Admissible(const Primitive& q) { return Finite(q) && q.rho > 0.0 && q.p > 0.0; }

inline double MagneticPressure(const Vec3& B, double mu0) { return Norm2(B) / (2.0 * mu0); }

inline Conserved ToConserved(const Primitive& q, double gamma, double mu0) {
  Conserved u;
  u.rho = q.rho;
  u.m = {q.rho * q.v.x, q.rho * q.v.y, q.rho * q.v.z};
  u.E = q.p / (gamma - 1.0) + 0.5 * q.rho * Norm2(q.v) + MagneticPressure(q.B, mu0);
  u.B = q.B;
  return u;
}

// Recover primitives.  The thermal pressure is the residual of three energy
// terms; when they nearly cancel the relative precision of p degrades.  The
// caller receives `internal_fraction` = (p/(gamma-1))/E so ledgers can report
// the minimum ratio of internal to total energy (A2 item 3).
inline Result<Primitive> ToPrimitive(const Conserved& u, double gamma, double mu0,
                                     double* internal_fraction = nullptr) {
  if (!(Finite(u.rho) && Finite(u.m) && Finite(u.E) && Finite(u.B)))
    return MakeError(Code::nonphysical, "ToPrimitive", "non-finite conserved state");
  if (!(u.rho > 0.0))
    return MakeError(Code::nonphysical, "ToPrimitive", "non-positive density");
  Primitive q;
  q.rho = u.rho;
  q.v = {u.m.x / u.rho, u.m.y / u.rho, u.m.z / u.rho};
  q.B = u.B;
  const double kinetic = 0.5 * u.rho * Norm2(q.v);
  const double magnetic = MagneticPressure(u.B, mu0);
  const double internal = u.E - kinetic - magnetic;
  q.p = (gamma - 1.0) * internal;
  if (internal_fraction) *internal_fraction = (u.E > 0.0) ? internal / u.E : 0.0;
  if (!(q.p > 0.0) || !Finite(q.p))
    return MakeError(Code::nonphysical, "ToPrimitive",
                     "non-positive thermal pressure from energy recovery");
  return q;
}

// Fast magnetosonic speed for propagation along the unit normal whose field
// component is Bn (the remaining field is transverse).  With
//   a^2 = gamma p/rho, vA^2 = B^2/(mu0 rho), vAn^2 = Bn^2/(mu0 rho),
//   c_f^2 = [a^2 + vA^2 + sqrt((a^2 - vA^2)^2 + 4 a^2 vAt^2)] / 2,
// where vAt^2 = vA^2 - vAn^2.  The discriminant is written as a sum of two
// non-negative terms (proposal §7) so it never becomes negative by
// cancellation; this is algebraically identical to
// (a^2+vA^2)^2 - 4 a^2 vAn^2.
inline double FastSpeed(double rho, double p, double Bn, double Bt2sq, double gamma, double mu0) {
  const double a2 = gamma * p / rho;
  const double vAn2 = Bn * Bn / (mu0 * rho);
  const double vAt2 = Bt2sq / (mu0 * rho);
  const double vA2 = vAn2 + vAt2;
  const double d = a2 - vA2;
  const double disc = d * d + 4.0 * a2 * vAt2;
  return std::sqrt(0.5 * (a2 + vA2 + std::sqrt(disc)));
}

// Slow magnetosonic speed for the same configuration, written in the
// cancellation-free product form c_s^2 = a^2 vAn^2 / c_f^2.
inline double SlowSpeed(double rho, double p, double Bn, double Bt2sq, double gamma, double mu0) {
  const double cf = FastSpeed(rho, p, Bn, Bt2sq, gamma, mu0);
  const double a2 = gamma * p / rho;
  const double vAn2 = Bn * Bn / (mu0 * rho);
  return std::sqrt(a2 * vAn2) / cf;
}

// Neumaier (improved Kahan) compensated summation.  Ledger closure gates of
// 1e-10..3e-12 relative need summation error far below the operand scale;
// plain summation over ~1e4 steps x ~1e4 cells would not guarantee that.
class CompensatedSum {
 public:
  void Add(double x) {
    const double t = sum_ + x;
    if (std::fabs(sum_) >= std::fabs(x))
      c_ += (sum_ - t) + x;
    else
      c_ += (x - t) + sum_;
    sum_ = t;
    abs_ += std::fabs(x);
  }
  // The same compensated addition of the signed value x, with the absolute
  // scale advanced by `abs_operands` instead of |x|.  Use it when x is itself
  // a sum of signed operands (for example the net inflow through many
  // boundary faces): x is their sum and abs_operands the sum of their
  // absolute values (abs_operands >= |x|).  AbsoluteScale() then remains the
  // sum of the absolute operands and does not collapse to rounding level
  // when the operands cancel, for example by symmetry.
  void AddWithScale(double x, double abs_operands) {
    const double scale_before = abs_;
    Add(x);
    abs_ = scale_before + abs_operands;
  }
  double Value() const { return sum_ + c_; }
  // Sum of absolute operands: the natural scale for a relative residual.
  double AbsoluteScale() const { return abs_; }
  // The three stored words (running sum, compensation, absolute scale), for
  // a restart that must continue the accumulation bit for bit (C5), and the
  // accumulator rebuilt from them.
  std::array<double, 3> Raw() const { return {sum_, c_, abs_}; }
  static CompensatedSum FromRaw(const std::array<double, 3>& raw) {
    CompensatedSum s;
    s.sum_ = raw[0];
    s.c_ = raw[1];
    s.abs_ = raw[2];
    return s;
  }

 private:
  double sum_ = 0.0, c_ = 0.0, abs_ = 0.0;
};

}  // namespace AMPS::MHD
