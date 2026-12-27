// analysis/ideal_jump.cpp -- see amps_mhd/analysis/ideal_jump.hpp.
#include "amps_mhd/analysis/ideal_jump.hpp"

#include <cmath>
#include <limits>
#include <string>

namespace AMPS::MHD::Analysis {
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// The conserved quantities U and their normal fluxes F of one state (header).
struct Operands {
  std::array<double, kJumpQuantities> U{}, F{};
};
Operands OperandsOf(const JumpState& s, double gamma, double mu0) {
  const double b2 = s.Bn * s.Bn + s.Bt * s.Bt + s.Bz * s.Bz;
  const double v2 = s.vn * s.vn + s.vt * s.vt + s.vz * s.vz;
  const double energy = s.p / (gamma - 1.0) + 0.5 * s.rho * v2 + 0.5 * b2 / mu0;
  const double v_dot_b = s.vn * s.Bn + s.vt * s.Bt + s.vz * s.Bz;
  Operands o;
  o.U[kJumpMass] = s.rho;
  o.F[kJumpMass] = s.rho * s.vn;
  o.U[kJumpMomentumN] = s.rho * s.vn;
  o.F[kJumpMomentumN] = s.rho * s.vn * s.vn + s.p + 0.5 * (s.Bt * s.Bt + s.Bz * s.Bz - s.Bn * s.Bn) / mu0;
  o.U[kJumpMomentumT] = s.rho * s.vt;
  o.F[kJumpMomentumT] = s.rho * s.vn * s.vt - s.Bn * s.Bt / mu0;
  o.U[kJumpMomentumZ] = s.rho * s.vz;
  o.F[kJumpMomentumZ] = s.rho * s.vn * s.vz - s.Bn * s.Bz / mu0;
  o.U[kJumpEnergy] = energy;
  o.F[kJumpEnergy] = (energy + s.p + 0.5 * b2 / mu0) * s.vn - s.Bn * v_dot_b / mu0;
  o.U[kJumpInductionT] = s.Bt;
  o.F[kJumpInductionT] = s.vn * s.Bt - s.vt * s.Bn;
  o.U[kJumpInductionZ] = s.Bz;
  o.F[kJumpInductionZ] = s.vn * s.Bz - s.vz * s.Bn;
  return o;
}

// Whether a and b are equal within the relative tolerance (of the larger).
bool Equal(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance * std::fmax(std::fabs(a), std::fabs(b)); }

}  // namespace

bool Physical(const JumpState& s) {
  for (double x : {s.rho, s.p, s.vn, s.vt, s.vz, s.Bn, s.Bt, s.Bz})
    if (!std::isfinite(x)) return false;
  return s.rho > 0.0 && s.p > 0.0;
}

double FastSpeedAlongNormal(const JumpState& s, double gamma, double mu0) {
  if (!Physical(s)) return kNaN;
  const double a2 = gamma * s.p / s.rho;
  const double b2 = (s.Bn * s.Bn + s.Bt * s.Bt + s.Bz * s.Bz) / (mu0 * s.rho);
  const double bn2 = s.Bn * s.Bn / (mu0 * s.rho);
  // The discriminant is (a^2 - b^2)^2 + 4 a^2 (b^2 - b_n^2) >= 0; written so
  // that it cannot become negative by rounding.
  const double discriminant = (a2 - b2) * (a2 - b2) + 4.0 * a2 * (b2 - bn2);
  return std::sqrt(0.5 * (a2 + b2 + std::sqrt(std::fmax(discriminant, 0.0))));
}

double NormalAlfvenSpeed(const JumpState& s, double mu0) {
  if (!Physical(s)) return kNaN;
  return std::fabs(s.Bn) / std::sqrt(mu0 * s.rho);
}

double Obliquity(const JumpState& s) { return std::atan2(std::hypot(s.Bt, s.Bz), std::fabs(s.Bn)); }

double EntropyFunction(const JumpState& s, double gamma) {
  if (!Physical(s)) return kNaN;
  return std::log(s.p) - gamma * std::log(s.rho);
}

const char* JumpQuantityName(int quantity) {
  switch (quantity) {
    case kJumpMass: return "mass";
    case kJumpMomentumN: return "normal momentum";
    case kJumpMomentumT: return "tangential momentum";
    case kJumpMomentumZ: return "azimuthal momentum";
    case kJumpEnergy: return "energy";
    case kJumpInductionT: return "tangential induction";
    case kJumpInductionZ: return "azimuthal induction";
    default: return "?";
  }
}

int JumpEquation(int quantity) {
  switch (quantity) {
    case kJumpMass: return 0;
    case kJumpMomentumN:
    case kJumpMomentumT:
    case kJumpMomentumZ: return 1;
    case kJumpEnergy: return 2;
    default: return 3;  // induction
  }
}

JumpResidual ComputeJumpResidual(const JumpState& upstream, const JumpState& downstream, double V, double gamma, double mu0) {
  const Operands a = OperandsOf(upstream, gamma, mu0), b = OperandsOf(downstream, gamma, mu0);
  constexpr double kInfinity = std::numeric_limits<double>::infinity();
  // |residual| over a scale; a vanishing scale gives 0 only for a vanishing residual.
  const auto quotient = [](double residual, double scale) {
    return scale > 0.0 ? std::fabs(residual) / scale : (residual == 0.0 ? 0.0 : kInfinity);
  };
  JumpResidual r;
  // The scale of an equation on a side: its largest operand over its components.
  double equation_upstream[4] = {0.0, 0.0, 0.0, 0.0}, equation_downstream[4] = {0.0, 0.0, 0.0, 0.0};
  for (int k = 0; k < kJumpQuantities; ++k) {
    r.absolute[k] = (b.F[k] - V * b.U[k]) - (a.F[k] - V * a.U[k]);
    r.component_scale_upstream[k] = std::fmax(std::fabs(a.F[k]), std::fabs(V * a.U[k]));
    r.component_scale_downstream[k] = std::fmax(std::fabs(b.F[k]), std::fabs(V * b.U[k]));
    const int e = JumpEquation(k);
    equation_upstream[e] = std::fmax(equation_upstream[e], r.component_scale_upstream[k]);
    equation_downstream[e] = std::fmax(equation_downstream[e], r.component_scale_downstream[k]);
  }
  for (int k = 0; k < kJumpQuantities; ++k) {
    const int e = JumpEquation(k);
    r.scale_upstream[k] = equation_upstream[e];
    r.scale_downstream[k] = equation_downstream[e];
    // All four operands of the component are exactly zero: the residual is
    // then exactly zero unless a NaN entered; it is checked, not assumed.
    r.vanishes_by_symmetry[k] = r.component_scale_upstream[k] == 0.0 && r.component_scale_downstream[k] == 0.0;
    if (r.vanishes_by_symmetry[k] && r.absolute[k] != 0.0) r.symmetric_exact = false;
    // The larger of the two quotients: divide by the smaller side scale.
    r.normalized[k] = quotient(r.absolute[k], std::fmin(r.scale_upstream[k], r.scale_downstream[k]));
    r.normalized_component[k] =
        quotient(r.absolute[k], std::fmin(r.component_scale_upstream[k], r.component_scale_downstream[k]));
    if (!(r.normalized[k] <= r.worst)) {
      r.worst = r.normalized[k];
      r.worst_quantity = k;
    }
    if (!(r.normalized_component[k] <= r.worst_component)) {
      r.worst_component = r.normalized_component[k];
      r.worst_component_quantity = k;
    }
    r.normalized_either_side[k] = quotient(r.absolute[k], std::fmax(r.scale_upstream[k], r.scale_downstream[k]));
    if (!(r.normalized_either_side[k] <= r.worst_either_side)) {
      r.worst_either_side = r.normalized_either_side[k];
      r.worst_either_side_quantity = k;
    }
  }
  const double b1 = std::sqrt(upstream.Bn * upstream.Bn + upstream.Bt * upstream.Bt + upstream.Bz * upstream.Bz);
  const double b2 = std::sqrt(downstream.Bn * downstream.Bn + downstream.Bt * downstream.Bt + downstream.Bz * downstream.Bz);
  r.normal_field = quotient(downstream.Bn - upstream.Bn, std::fmin(b1, b2));
  return r;
}

FrameResidual ComputeFrameResidual(const JumpState& upstream, const JumpState& downstream, double V, double gamma, double mu0) {
  // The states in the frame of the surface: only the normal velocity changes.
  JumpState a = upstream, b = downstream;
  a.vn -= V;
  b.vn -= V;
  const Operands fa = OperandsOf(a, gamma, mu0), fb = OperandsOf(b, gamma, mu0);
  FrameResidual r;
  double equation[4] = {0.0, 0.0, 0.0, 0.0};
  for (int k = 0; k < kJumpQuantities; ++k) {
    r.absolute[k] = fb.F[k] - fa.F[k];
    const int e = JumpEquation(k);
    equation[e] = std::fmax(equation[e], std::fmax(std::fabs(fa.F[k]), std::fabs(fb.F[k])));
  }
  for (int k = 0; k < kJumpQuantities; ++k) {
    r.scale[k] = equation[JumpEquation(k)];
    r.normalized[k] = r.scale[k] > 0.0 ? std::fabs(r.absolute[k]) / r.scale[k]
                                       : (r.absolute[k] == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
    if (!(r.normalized[k] <= r.worst)) {
      r.worst = r.normalized[k];
      r.worst_quantity = k;
    }
  }
  return r;
}

double MassJumpSpeed(const JumpState& upstream, const JumpState& downstream) {
  const double d = downstream.rho - upstream.rho;
  if (d == 0.0) return kNaN;
  return (downstream.rho * downstream.vn - upstream.rho * upstream.vn) / d;
}

const char* ShockClassName(ShockClass c) {
  switch (c) {
    case ShockClass::fast_shock: return "fast_shock";
    case ShockClass::upstream_not_superfast: return "upstream_not_superfast";
    case ShockClass::downstream_not_subfast: return "downstream_not_subfast";
    case ShockClass::downstream_not_superalfvenic: return "downstream_not_superalfvenic";
    case ShockClass::compression_out_of_range: return "compression_out_of_range";
    case ShockClass::entropy_not_increasing: return "entropy_not_increasing";
    case ShockClass::characteristic_equality: return "characteristic_equality";
    case ShockClass::switch_on_limit: return "switch_on_limit";
    case ShockClass::nonphysical_state: return "nonphysical_state";
  }
  return "unknown";
}

Admission ClassifyFastShock(const JumpState& upstream, const JumpState& downstream, double V, double gamma, double mu0,
                            double tolerance) {
  Admission a;
  if (!Physical(upstream) || !Physical(downstream) || !std::isfinite(V)) return a;  // nonphysical_state
  a.u1 = V - upstream.vn;
  a.u2 = V - downstream.vn;
  a.fast1 = FastSpeedAlongNormal(upstream, gamma, mu0);
  a.fast2 = FastSpeedAlongNormal(downstream, gamma, mu0);
  a.alfven_n1 = NormalAlfvenSpeed(upstream, mu0);
  a.alfven_n2 = NormalAlfvenSpeed(downstream, mu0);
  a.compression = downstream.rho / upstream.rho;
  a.compression_limit = (gamma + 1.0) / (gamma - 1.0);
  a.entropy_jump = EntropyFunction(downstream, gamma) - EntropyFunction(upstream, gamma);

  a.upstream_superfast = a.u1 > a.fast1;
  a.downstream_subfast = a.fast2 > a.u2;
  a.downstream_superalfvenic = a.u2 > a.alfven_n2;
  a.compression_in_range = a.compression > 1.0 && a.compression < a.compression_limit;
  a.entropy_increases = a.entropy_jump > 0.0;

  // Limiting cases.  The speed pairs of the three characteristic
  // inequalities; a pair of two zeros (no normal field and no flow through
  // the surface) is not counted as an equality of characteristics.
  a.characteristic_equality = Equal(a.u1, a.fast1, tolerance) || Equal(a.u2, a.fast2, tolerance) ||
                              (a.alfven_n2 > 0.0 && Equal(a.u2, a.alfven_n2, tolerance));
  const double b1 = std::sqrt(upstream.Bn * upstream.Bn + upstream.Bt * upstream.Bt + upstream.Bz * upstream.Bz);
  const double b2 = std::sqrt(downstream.Bn * downstream.Bn + downstream.Bt * downstream.Bt + downstream.Bz * downstream.Bz);
  const double tangential1 = std::hypot(upstream.Bt, upstream.Bz), tangential2 = std::hypot(downstream.Bt, downstream.Bz);
  a.switch_on = b1 > 0.0 && tangential1 <= tolerance * b1 && tangential2 > tolerance * b2;

  if (a.switch_on) {
    a.shock_class = ShockClass::switch_on_limit;
  } else if (a.characteristic_equality) {
    a.shock_class = ShockClass::characteristic_equality;
  } else if (!a.upstream_superfast) {
    a.shock_class = ShockClass::upstream_not_superfast;
  } else if (!a.downstream_subfast) {
    a.shock_class = ShockClass::downstream_not_subfast;
  } else if (!a.downstream_superalfvenic) {
    a.shock_class = ShockClass::downstream_not_superalfvenic;
  } else if (!a.compression_in_range) {
    a.shock_class = ShockClass::compression_out_of_range;
  } else if (!a.entropy_increases) {
    a.shock_class = ShockClass::entropy_not_increasing;
  } else {
    a.shock_class = ShockClass::fast_shock;
  }
  return a;
}

Result<JumpRoot> SolveFastJump(const JumpState& up, double V, double gamma, double mu0) {
  const char* op = "Analysis::SolveFastJump";
  if (!Physical(up)) return MakeError(Code::nonphysical, op, "the upstream state needs rho > 0, p > 0 and finite components");
  if (!(gamma > 1.0) || !(mu0 > 0.0) || !std::isfinite(V)) return MakeError(Code::invalid_input, op, "needs gamma > 1, mu0 > 0 and a finite speed");
  const double u1 = V - up.vn;
  if (!(u1 > 0.0)) return MakeError(Code::invalid_input, op, "the surface does not overtake the upstream plasma (u_1 <= 0)");
  const double m = up.rho * u1;                 // mass flux through the surface [kg m^-2 s^-1]
  const double bn2 = up.Bn * up.Bn;
  const bool normal_field = bn2 > 0.0;
  const double mach2 = normal_field ? mu0 * up.rho * u1 * u1 / bn2 : std::numeric_limits<double>::infinity();  // M^2

  // The downstream state for a compression X (header).
  const auto state = [&](double X) {
    JumpState d;
    d.rho = up.rho * X;
    d.vn = V - u1 / X;
    d.Bn = up.Bn;
    const double k = normal_field ? X * (mach2 - 1.0) / (mach2 - X) : X;
    d.Bt = k * up.Bt;
    d.Bz = k * up.Bz;
    const double slip = normal_field ? up.Bn / (mu0 * m) : 0.0;
    d.vt = up.vt - slip * (d.Bt - up.Bt);
    d.vz = up.vz - slip * (d.Bz - up.Bz);
    d.p = up.p + m * u1 * (1.0 - 1.0 / X) + 0.5 * (up.Bt * up.Bt + up.Bz * up.Bz - d.Bt * d.Bt - d.Bz * d.Bz) / mu0;
    return d;
  };
  // Energy flux in the frame of the surface: (F - V U) of the energy.
  const auto energy_flux = [&](const JumpState& s) {
    const double b2 = s.Bn * s.Bn + s.Bt * s.Bt + s.Bz * s.Bz, v2 = s.vn * s.vn + s.vt * s.vt + s.vz * s.vz;
    const double energy = s.p / (gamma - 1.0) + 0.5 * s.rho * v2 + 0.5 * b2 / mu0;
    return (energy + s.p + 0.5 * b2 / mu0) * s.vn - s.Bn * (s.vn * s.Bn + s.vt * s.Bt + s.vz * s.Bz) / mu0 - V * energy;
  };
  const double upstream_flux = energy_flux(up);
  // The energy condition with the trivial root X = 1 divided out.
  const auto g = [&](double X) { return (energy_flux(state(X)) - upstream_flux) / (X - 1.0); };

  // Fast branch: 1 < X < min((gamma + 1)/(gamma - 1), M^2).
  const double limit = (gamma + 1.0) / (gamma - 1.0);
  JumpRoot root;
  root.bracket_lo = 1.0 + 1e-9;
  root.bracket_hi = std::fmin(limit, mach2) * (1.0 - 1e-12);
  if (!(root.bracket_hi > root.bracket_lo)) return MakeError(Code::singular, op, "no fast branch: M^2 <= 1 (sub-Alfvenic normal flow)");
  // Scan for sign changes of g; the fast shock is the single one.
  constexpr int kScan = 256;
  int brackets = 0;
  double lo = 0.0, hi = 0.0, g_lo = 0.0;
  double x_prev = root.bracket_lo, g_prev = g(x_prev);
  for (int n = 1; n <= kScan; ++n) {
    const double x = root.bracket_lo + (root.bracket_hi - root.bracket_lo) * (static_cast<double>(n) / kScan);
    const double gx = g(x);
    if (!std::isfinite(gx) || !std::isfinite(g_prev)) return MakeError(Code::singular, op, "the energy condition is not finite on the fast branch");
    if (g_prev == 0.0 || (g_prev < 0.0) != (gx < 0.0)) {
      if (brackets == 0) {
        lo = x_prev;
        hi = x;
        g_lo = g_prev;
      }
      ++brackets;
    }
    x_prev = x;
    g_prev = gx;
  }
  if (brackets == 0) return MakeError(Code::singular, op, "no fast shock exists for this speed (no root of the energy condition)");
  if (brackets > 1) return MakeError(Code::singular, op, "the energy condition has more than one root on the fast branch");
  // Bisection to rounding.
  for (root.iterations = 0; root.iterations < 200; ++root.iterations) {
    const double mid = 0.5 * (lo + hi);
    if (!(mid > lo && mid < hi)) break;
    const double g_mid = g(mid);
    if (g_mid == 0.0) {
      lo = hi = mid;
      break;
    }
    if ((g_mid < 0.0) == (g_lo < 0.0)) {
      lo = mid;
      g_lo = g_mid;
    } else {
      hi = mid;
    }
  }
  root.compression = 0.5 * (lo + hi);
  root.downstream = state(root.compression);
  if (!Physical(root.downstream)) return MakeError(Code::nonphysical, op, "the root gives an unphysical downstream state");
  return root;
}

}  // namespace AMPS::MHD::Analysis
