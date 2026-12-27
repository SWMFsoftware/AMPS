// problems/solar/solar.cpp -- the packs `wind` and `cap`.  Formulas and
// conventions: amps_mhd/problems/solar.hpp.
#include "amps_mhd/problems/solar.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "amps_mhd/meridian_mesh.hpp"

namespace AMPS::MHD::Solar {

namespace {

Error Invalid(const std::string& detail) { return MakeError(Code::invalid_input, "Solar problem", detail); }

bool PositiveFinite(double x) { return std::isfinite(x) && x > 0.0; }

// cos(a) - cos(b) without cancellation: 2 sin((a + b)/2) sin((b - a)/2).
double CosDifference(double a, double b) { return 2.0 * std::sin(0.5 * (a + b)) * std::sin(0.5 * (b - a)); }

// Eight-point Gauss-Legendre rule on [-1, 1] (positive half; symmetric).
const double kGaussX[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
const double kGaussW[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

// Text identity of a set of numbers, for names that must differ whenever a
// parameter differs (%.17g reproduces a binary64 number exactly).
std::string Digits(std::initializer_list<double> values) {
  std::string out;
  char buf[40];
  for (double v : values) {
    std::snprintf(buf, sizeof buf, "%.17g", v);
    if (!out.empty()) out += ',';
    out += buf;
  }
  return out;
}

std::string WindIdentity(const WindParameters& w) {
  return Digits({w.r0_m, w.gm_m3_s2, w.rho0_kg_m3, w.u0_m_s, w.alfven0_m_s, w.gamma, w.mu0});
}

Status ValidatePulse(const PulseParameters& p) {
  if (!std::isfinite(p.epsilon)) return Invalid("the pulse amplitude is not finite");
  if (p.epsilon == 0.0) return Status::Ok();
  if (!(p.epsilon > -1.0)) return Invalid("the pulse amplitude must exceed -1 (the pressure stays positive)");
  if (!PositiveFinite(p.centre_m) || !PositiveFinite(p.half_width_m)) return Invalid("the pulse needs a positive finite centre and half-width");
  return Status::Ok();
}

// ---- pack wind ---------------------------------------------------------------------

// The two ends of the pulse's support: there its fourth derivative jumps, and
// the initial quadrature is split (MeridianProblem::RadialBreakpoints).
std::vector<double> PulseEdges(const PulseParameters& pulse) {
  if (pulse.epsilon == 0.0) return {};
  return {pulse.centre_m - pulse.half_width_m, pulse.centre_m + pulse.half_width_m};
}

class Wind final : public MeridianProblem {
 public:
  explicit Wind(const WindSetup& s) : s_(s) {}
  std::vector<double> RadialBreakpoints() const override { return PulseEdges(s_.pulse); }

  std::string Name() const override {
    const DriverParameters& d = s_.driver;
    std::string name = "solar/wind-1(" + WindIdentity(s_.wind) + ")";
    if (s_.pulse.epsilon != 0.0) name += "+pulse(" + Digits({s_.pulse.epsilon, s_.pulse.centre_m, s_.pulse.half_width_m}) + ")";
    if (d.drive != Drive::none)
      name += std::string("+cap-1(") + DriveName(d.drive) + "," +
              Digits({d.duration_s, d.delta_u_m_s, d.gain, d.core_angle_rad, d.edge_angle_rad}) + ")";
    return name;
  }
  // Smooth data: the wind, a smooth pulse, and a drive that starts from zero.
  bool InitialDataContainJump() const override { return false; }

  Result<MeridianState> State(const MeridianPoint& at) const override {
    const WindParameters& w = s_.wind;
    const RadialProfile q = WindAt(w, at.x1);
    MeridianState s;
    s.rho = q.rho;
    s.p = q.p * (1.0 + PulseAt(s_.pulse, at.x1));
    s.v = {w.u0_m_s, 0.0, 0.0};
    s.B = {q.B_r, 0.0, 0.0};
    if (s_.driver.drive != Drive::none && at.x1 < w.r0_m) {
      // Below the base: the driven state continued along the wind profile
      // (header).  Used for the ghost cells of the inflow boundary.
      const double g = Window(s_.driver, at.x2) * TimeProfile(s_.driver, at.time_s);
      s.v.x = w.u0_m_s + s_.driver.delta_u_m_s * g;
      s.rho *= 1.0 + s_.driver.gain * g;
      s.p *= 1.0 + s_.driver.gain * g;
      s.fraction[0] = g > 0.0 ? 1.0 : 0.0;
    }
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return Psi(at); }
  // Field-parallel inflow: no tangential electric field (§9.4).
  Result<double> BoundaryVoltageV(const MeridianPoint&) const override { return 0.0; }

  // ---- quiet reference: the undriven wind without the pulse ---------------------
  Result<MeridianState> QuietState(const MeridianPoint& at) const override {
    const WindParameters& w = s_.wind;
    const RadialProfile q = WindAt(w, at.x1);
    MeridianState s;
    s.rho = q.rho;
    s.p = q.p;
    s.v = {w.u0_m_s, 0.0, 0.0};
    s.B = {q.B_r, 0.0, 0.0};
    return s;
  }
  Result<double> QuietPsiWb(const MeridianPoint& at) const override { return Psi(at); }
  Result<double> QuietBoundaryVoltageV(const MeridianPoint&) const override { return 0.0; }
  std::string QuietName() const override { return "solar/wind-1(" + WindIdentity(s_.wind) + ")"; }
  // The steady mass flux of the wind: rho u r^2 = rho0 u0 r0^2 at every
  // radius, so a radial face of a given angular extent carries the same
  // number at every radius and the discrete divergence is exactly zero.
  bool HasReferenceMassFlux() const override { return true; }
  Result<double> ReferenceMassFluxKgS(const MeridianFaceBox& face) const override {
    if (!face.radial) return 0.0;
    const WindParameters& w = s_.wind;
    return 2.0 * kPi * w.rho0_kg_m3 * w.u0_m_s * w.r0_m * w.r0_m * CosDifference(face.x2_lo, face.x2_hi);
  }

  // ---- boundary and source data ---------------------------------------------------
  Result<MeridianState> InflowState(const MeridianBoundaryFace& face) const override {
    const WindParameters& w = s_.wind;
    const RadialProfile q = WindAt(w, face.x1);
    MeridianState s;
    s.rho = q.rho;
    s.p = q.p;
    s.v = {w.u0_m_s, 0.0, 0.0};
    s.B = {q.B_r, 0.0, 0.0};
    if (face.quiet || s_.driver.drive == Drive::none || !face.inner) return s;
    // §9.4 at g = W_mean S(t/T); the tag is the solid-angle fraction of the
    // face on which the drive is positive (DECISIONS.md item 31, e and f).
    const double S = TimeProfile(s_.driver, face.time_s);
    const double g = WindowFaceMean(s_.driver, face.x2_lo, face.x2_hi) * S;
    s.v.x = w.u0_m_s + s_.driver.delta_u_m_s * g;
    s.rho = q.rho * (1.0 + s_.driver.gain * g);
    s.p = q.p * (1.0 + s_.driver.gain * g);
    s.fraction[0] = S > 0.0 ? WindowFaceSupport(s_.driver, face.x2_lo, face.x2_hi) : 0.0;
    return s;
  }
  // int Q dV over a cell: Q0 r0^4 (1/a - 1/b) times the solid angle
  // 2 pi (cos(theta_lo) - cos(theta_hi)).
  Result<double> HeatingW(const MeridianCellBox& cell) const override {
    const WindParameters& w = s_.wind;
    const double r04 = w.r0_m * w.r0_m * w.r0_m * w.r0_m;
    const double radial = (cell.x1_hi - cell.x1_lo) / (cell.x1_lo * cell.x1_hi);  // 1/a - 1/b
    return 2.0 * kPi * CosDifference(cell.x2_lo, cell.x2_hi) * w.heating0_W_m3() * r04 * radial;
  }

 private:
  // Psi = 2 pi r0^2 B0 (1 - cos(theta)), with 1 - cos(theta) = 2 sin^2(theta/2).
  double Psi(const MeridianPoint& at) const {
    const WindParameters& w = s_.wind;
    const double sh = std::sin(0.5 * at.x2);
    return 2.0 * kPi * w.r0_m * w.r0_m * w.B0_T() * 2.0 * sh * sh;
  }
  WindSetup s_;
};

// ---- the static control ---------------------------------------------------------------

class Hydrostatic final : public MeridianProblem {
 public:
  explicit Hydrostatic(const HydrostaticSetup& s) : s_(s) {}
  std::vector<double> RadialBreakpoints() const override { return PulseEdges(s_.pulse); }

  std::string Name() const override {
    std::string name = QuietName();
    if (s_.pulse.epsilon != 0.0) name += "+pulse(" + Digits({s_.pulse.epsilon, s_.pulse.centre_m, s_.pulse.half_width_m}) + ")";
    return name;
  }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    MeridianState s = Quiet(at);
    s.p *= 1.0 + PulseAt(s_.pulse, at.x1);
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return Psi(at); }
  Result<MeridianState> QuietState(const MeridianPoint& at) const override { return Quiet(at); }
  Result<double> QuietPsiWb(const MeridianPoint& at) const override { return Psi(at); }
  std::string QuietName() const override {
    return std::string("solar/hydrostatic-1(") + (s_.radial_field ? "radial-field," : "zero-field,") + WindIdentity(s_.wind) + ")";
  }
  // A state at rest: the reference mass flux is zero through every face.
  bool HasReferenceMassFlux() const override { return true; }
  Result<double> ReferenceMassFluxKgS(const MeridianFaceBox&) const override { return 0.0; }

 private:
  MeridianState Quiet(const MeridianPoint& at) const {
    const RadialProfile q = HydrostaticAt(s_.wind, at.x1, s_.radial_field);
    MeridianState s;
    s.rho = q.rho;
    s.p = q.p;
    s.B = {q.B_r, 0.0, 0.0};
    return s;
  }
  double Psi(const MeridianPoint& at) const {
    if (!s_.radial_field) return 0.0;
    const WindParameters& w = s_.wind;
    const double sh = std::sin(0.5 * at.x2);
    return 2.0 * kPi * w.r0_m * w.r0_m * w.B0_T() * 2.0 * sh * sh;
  }
  HydrostaticSetup s_;
};

}  // namespace

// ---- constants ---------------------------------------------------------------------------
double WindParameters::p0_Pa() const { return rho0_kg_m3 * gm_m3_s2 / (3.0 * r0_m); }
double WindParameters::B0_T() const { return std::sqrt(mu0 * rho0_kg_m3) * alfven0_m_s; }
double WindParameters::sound0_m_s() const { return std::sqrt(gamma * p0_Pa() / rho0_kg_m3); }
double WindParameters::heating0_W_m3() const { return (2.0 * gamma - 3.0) / (gamma - 1.0) * u0_m_s * p0_Pa() / r0_m; }
double WindParameters::isothermal2_m2_s2() const { return gm_m3_s2 / (3.0 * r0_m); }

Status Validate(const WindParameters& w) {
  if (!PositiveFinite(w.r0_m) || !PositiveFinite(w.gm_m3_s2) || !PositiveFinite(w.rho0_kg_m3) || !PositiveFinite(w.u0_m_s) ||
      !PositiveFinite(w.alfven0_m_s) || !PositiveFinite(w.mu0))
    return Invalid("the wind needs positive finite r0, GM, rho0, u0, v_A0 and mu0");
  if (!(std::isfinite(w.gamma) && w.gamma > 1.0)) return Invalid("gamma must be finite and exceed 1");
  return Status::Ok();
}

const char* DriveName(Drive d) {
  switch (d) {
    case Drive::none: return "none";
    case Drive::uniform: return "uniform";
    case Drive::localized: return "localized";
  }
  return "unknown";
}

Status Validate(const DriverParameters& d) {
  if (d.drive == Drive::none) return Status::Ok();
  if (!PositiveFinite(d.duration_s)) return Invalid("the pulse duration must be positive and finite");
  if (!std::isfinite(d.delta_u_m_s) || d.delta_u_m_s < 0.0) return Invalid("the velocity increment must be finite and not negative");
  if (!std::isfinite(d.gain) || d.gain < 0.0) return Invalid("the pulse gain must be finite and not negative");
  if (d.drive == Drive::localized) {
    if (!std::isfinite(d.core_angle_rad) || !std::isfinite(d.edge_angle_rad) || d.core_angle_rad < 0.0 ||
        !(d.edge_angle_rad > d.core_angle_rad) || d.edge_angle_rad > kPi)
      return Invalid("the window needs 0 <= core angle < edge angle <= pi");
  }
  return Status::Ok();
}

// ---- driver ----------------------------------------------------------------------------------
double TimeProfile(const DriverParameters& d, double time_s) {
  if (d.drive == Drive::none) return 0.0;
  const double y = time_s / d.duration_s;
  if (!(y > 0.0 && y < 1.0)) return 0.0;
  // In the second half the phase is measured from the end of the pulse:
  // sin(pi y) = sin(pi (T - t)/T).  The difference T - t is exact there, so
  // the profile keeps its relative accuracy where it falls to zero.  The
  // first half is evaluated from y itself, which is accurate near t = 0.
  const double phase = y > 0.5 ? (d.duration_s - time_s) / d.duration_s : y;
  const double s = std::sin(kPi * phase);
  return s * s;
}

double Window(const DriverParameters& d, double theta) {
  if (d.drive == Drive::none) return 0.0;
  if (d.drive == Drive::uniform) return 1.0;
  if (theta <= d.core_angle_rad) return 1.0;
  if (theta >= d.edge_angle_rad) return 0.0;
  const double c = std::cos(0.5 * kPi * (theta - d.core_angle_rad) / (d.edge_angle_rad - d.core_angle_rad));
  return c * c;
}

double WindowFaceMean(const DriverParameters& d, double lo, double hi) {
  if (d.drive == Drive::none) return 0.0;
  if (d.drive == Drive::uniform) return 1.0;
  const double solid = CosDifference(lo, hi);  // int sin(theta) d(theta) over the face
  if (!(solid > 0.0)) return Window(d, 0.5 * (lo + hi));
  double sum = 0.0;
  // Plateau: W = 1.
  const double a1 = lo, b1 = std::min(hi, d.core_angle_rad);
  if (b1 > a1) sum += CosDifference(a1, b1);
  // Taper: a smooth positive integrand, integrated by a composite eight-point
  // Gauss rule.  Every term is positive, so the mean keeps its relative
  // accuracy also where the window is small (a closed form in cosines loses
  // it there by cancellation).  One panel spans at most 1/8 of the taper,
  // which puts the rule's error far below rounding.
  const double a2 = std::max(lo, d.core_angle_rad), b2 = std::min(hi, d.edge_angle_rad);
  if (b2 > a2) {
    const double taper = d.edge_angle_rad - d.core_angle_rad;
    const int panels = std::max(1, static_cast<int>(std::ceil(8.0 * (b2 - a2) / taper)));
    const double h = (b2 - a2) / panels;
    for (int n = 0; n < panels; ++n) {
      const double mid = a2 + (n + 0.5) * h;
      double part = 0.0;
      for (int k = 0; k < 4; ++k)
        for (int sgn = -1; sgn <= 1; sgn += 2) {
          const double th = mid + sgn * 0.5 * h * kGaussX[k];
          part += kGaussW[k] * Window(d, th) * std::sin(th);
        }
      sum += 0.5 * h * part;
    }
  }
  return sum / solid;
}

double WindowFaceSupport(const DriverParameters& d, double lo, double hi) {
  if (d.drive == Drive::none) return 0.0;
  if (d.drive == Drive::uniform) return 1.0;
  if (hi <= d.edge_angle_rad) return 1.0;
  if (lo >= d.edge_angle_rad) return 0.0;
  return CosDifference(lo, d.edge_angle_rad) / CosDifference(lo, hi);
}

// ---- equilibria ---------------------------------------------------------------------------------
RadialProfile WindAt(const WindParameters& w, double r_m) {
  const double x = r_m / w.r0_m, x2 = x * x;
  RadialProfile q;
  q.rho = w.rho0_kg_m3 / x2;
  q.p = w.p0_Pa() / (x2 * x);
  q.B_r = w.B0_T() / x2;
  return q;
}

RadialProfile HydrostaticAt(const WindParameters& w, double r_m, bool radial_field) {
  const double x = r_m / w.r0_m;
  RadialProfile q;
  q.rho = w.rho0_kg_m3 * std::exp(3.0 * (1.0 / x - 1.0));
  q.p = w.isothermal2_m2_s2() * q.rho;
  q.B_r = radial_field ? w.B0_T() / (x * x) : 0.0;
  return q;
}

double PulseAt(const PulseParameters& pulse, double r_m) {
  if (pulse.epsilon == 0.0) return 0.0;
  const double d = r_m - pulse.centre_m;
  if (!(std::fabs(d) < pulse.half_width_m)) return 0.0;
  const double c = std::cos(0.5 * kPi * d / pulse.half_width_m);
  const double c2 = c * c;
  return pulse.epsilon * c2 * c2;
}

// ---- factories ------------------------------------------------------------------------------------
Result<ProblemPtr> MakeWind(const WindSetup& setup) {
  Status st = Validate(setup.wind);
  if (!st.ok()) return st.error();
  st = ValidatePulse(setup.pulse);
  if (!st.ok()) return st.error();
  st = Validate(setup.driver);
  if (!st.ok()) return st.error();
  return ProblemPtr(std::make_shared<Wind>(setup));
}

Result<ProblemPtr> MakeHydrostatic(const HydrostaticSetup& setup) {
  Status st = Validate(setup.wind);
  if (!st.ok()) return st.error();
  st = ValidatePulse(setup.pulse);
  if (!st.ok()) return st.error();
  return ProblemPtr(std::make_shared<Hydrostatic>(setup));
}

const std::vector<std::string>& AllowedProblems() {
  static const std::vector<std::string> names = {"solar-cap-1"};
  return names;
}

Status CheckAllowed(const std::string& problem) {
  const std::vector<std::string>& names = AllowedProblems();
  if (std::find(names.begin(), names.end(), problem) != names.end()) return Status::Ok();
  return MakeError(Code::unsupported, "Solar::CheckAllowed", "problem '" + problem + "' is not an enabled solar profile");
}

}  // namespace AMPS::MHD::Solar
