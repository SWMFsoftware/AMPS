// problems/meridian/meridian.cpp -- the packs `axial_wave` and
// `magnetic_ring`.  Formulas and conventions: amps_mhd/problems/meridian.hpp.
#include "amps_mhd/problems/meridian.hpp"

#include <algorithm>
#include <cmath>

namespace AMPS::MHD::Meridian {

namespace {

Error Invalid(const std::string& detail) { return MakeError(Code::invalid_input, "Meridian problem", detail); }

bool PositiveFinite(double x) { return std::isfinite(x) && x > 0.0; }

// Sine and cosine of the colatitude of a point from its coordinates.  On the
// axis R is exactly 0 (MeridianPoint), so the sine is exactly 0 there.
struct Angle {
  double sin_theta, cos_theta;
};
Angle AngleOf(const MeridianPoint& at) {
  const double r = at.x1;
  return {at.R_m / r, at.z_m / r};
}

// Spherical components of a field given by its cylindrical components.
//   r_hat = sin(theta) R_hat + cos(theta) z_hat,
//   theta_hat = cos(theta) R_hat - sin(theta) z_hat.
Vec3 FromCylindrical(const Angle& a, double f_R, double f_z, double f_phi) {
  return {f_R * a.sin_theta + f_z * a.cos_theta, f_R * a.cos_theta - f_z * a.sin_theta, f_phi};
}

MeridianState BackgroundState(const AxialBackground& b, const MeridianPoint& at, bool with_field) {
  MeridianState s;
  s.rho = b.rho_kg_m3;
  s.p = b.p_Pa();
  if (with_field) s.B = FromCylindrical(AngleOf(at), 0.0, b.Bz_T(), 0.0);
  return s;
}

// Psi = pi R^2 B_z.
double AxialPsi(const AxialBackground& b, double R_m) { return kPi * R_m * R_m * b.Bz_T(); }

// ---- axial_wave ----------------------------------------------------------------

class UniformAxialField final : public MeridianProblem {
 public:
  explicit UniformAxialField(const AxialBackground& b) : b_(b) {}
  std::string Name() const override { return "axial_wave/uniform-axial-field"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override { return BackgroundState(b_, at, true); }
  Result<double> PsiWb(const MeridianPoint& at) const override { return AxialPsi(b_, at.R_m); }

 private:
  AxialBackground b_;
};

class RestGas final : public MeridianProblem {
 public:
  explicit RestGas(const AxialBackground& b) : b_(b) {}
  std::string Name() const override { return "axial_wave/rest-gas"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override { return BackgroundState(b_, at, false); }
  Result<double> PsiWb(const MeridianPoint&) const override { return 0.0; }

 private:
  AxialBackground b_;
};

class TorsionalWave final : public MeridianProblem {
 public:
  explicit TorsionalWave(const TorsionalWaveParameters& p) : p_(p) {}
  std::string Name() const override { return "axial_wave/torsional-wave"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const AxialBackground& b = p_.background;
    MeridianState s = BackgroundState(b, at, true);
    // dv_phi = eps v_A (R / r_max) cos[k (z - v_A t)],  dB_phi = -sqrt(mu0 rho) dv_phi.
    const double phase = p_.wavenumber() * (at.z_m - b.alfven_m_s * at.time_s);
    const double dv = p_.epsilon * b.alfven_m_s * (at.R_m / p_.r_max_m) * std::cos(phase);
    s.v.z = dv;
    s.B.z = -std::sqrt(b.mu0 * b.rho_kg_m3) * dv;
    return s;
  }
  // The poloidal field is the static background: no boundary voltage.
  Result<double> PsiWb(const MeridianPoint& at) const override { return AxialPsi(p_.background, at.R_m); }

 private:
  TorsionalWaveParameters p_;
};

// The loop: Psi_0 and its cylindrical gradient at (R, zeta), zeta = z - v_z t.
struct LoopValue {
  double psi, dpsi_dR, dpsi_dz;
};
LoopValue Loop(const FluxLoopParameters& p, double R, double zeta) {
  const double a = p.radius_m, a2 = a * a;
  const double dR = R - p.R0_m, dz = zeta - p.z0_m;
  const double q = 1.0 - (dR * dR + dz * dz) / a2;
  if (!(q > 0.0)) return {0.0, 0.0, 0.0};
  const int m = p.exponent;
  const double qm1 = std::pow(q, m - 1), qm = qm1 * q;
  const double x2 = R * R / a2;                          // (R/a)^2
  LoopValue v;
  v.psi = p.amplitude_Wb * x2 * qm;
  // d/dR [x2 q^m] = 2 R/a^2 q^m + x2 m q^(m-1) (-2 dR/a^2)
  v.dpsi_dR = p.amplitude_Wb * (2.0 * R / a2 * qm - x2 * m * qm1 * 2.0 * dR / a2);
  // d/dz [x2 q^m] = x2 m q^(m-1) (-2 dz/a^2)
  v.dpsi_dz = -p.amplitude_Wb * x2 * m * qm1 * 2.0 * dz / a2;
  return v;
}

class FluxLoop final : public MeridianProblem {
 public:
  explicit FluxLoop(const FluxLoopParameters& p) : p_(p) {}
  std::string Name() const override { return "axial_wave/flux-loop"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const AxialBackground& b = p_.background;
    const Angle ang = AngleOf(at);
    MeridianState s;
    s.rho = b.rho_kg_m3;
    s.p = b.p_Pa();
    s.v = FromCylindrical(ang, 0.0, p_.vz_m_s, 0.0);
    // B_R = -(dPsi/dz) / (2 pi R),  B_z = (dPsi/dR) / (2 pi R), with the
    // factor 1/R cancelled analytically so that the axis is regular:
    //   B_R = A m q^(m-1) R (zeta - z0) / (pi a^4),
    //   B_z = A / (pi a^2) [ q^m - m q^(m-1) R (R - R0) / a^2 ].
    const double a = p_.radius_m, a2 = a * a;
    const double zeta = at.z_m - p_.vz_m_s * at.time_s;
    const double dR = at.R_m - p_.R0_m, dz = zeta - p_.z0_m;
    const double q = 1.0 - (dR * dR + dz * dz) / a2;
    if (q > 0.0) {
      const int m = p_.exponent;
      const double qm1 = std::pow(q, m - 1), qm = qm1 * q;
      const double B_R = p_.amplitude_Wb * m * qm1 * at.R_m * dz / (kPi * a2 * a2);
      const double B_z = p_.amplitude_Wb / (kPi * a2) * (qm - m * qm1 * at.R_m * dR / a2);
      s.B = FromCylindrical(ang, B_R, B_z, 0.0);
    }
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override {
    return Loop(p_, at.R_m, at.z_m - p_.vz_m_s * at.time_s).psi;
  }
  // Voltage around the ring through the point, along +phi: Faraday's law for
  // the disc bounded by the ring gives  V = -dPsi/dt = v_z dPsi_0/dzeta
  // (equivalently E_phi = -(v x B)_phi = -v_z B_R and V = 2 pi R E_phi).
  Result<double> BoundaryVoltageV(const MeridianPoint& at) const override {
    return p_.vz_m_s * Loop(p_, at.R_m, at.z_m - p_.vz_m_s * at.time_s).dpsi_dz;
  }

 private:
  FluxLoopParameters p_;
};

// ---- magnetic_ring -------------------------------------------------------------

class MagneticRing final : public MeridianProblem {
 public:
  explicit MagneticRing(const MagneticRingParameters& p) : p_(p) {}
  std::string Name() const override { return "magnetic_ring/magnetic-ring-1"; }
  bool InitialDataContainJump() const override { return false; }
  Result<MeridianState> State(const MeridianPoint& at) const override {
    const AxialBackground& b = p_.background;
    MeridianState s = BackgroundState(b, at, true);
    // The exterior state of the radial boundaries is the unperturbed one
    // (B2).  The Gaussian is below 1e-30 of the background there, so the
    // same expression serves both; no time dependence.
    const double dR = at.R_m - p_.centre_R_r0 * b.r0_m, dz = at.z_m - p_.centre_z_r0 * b.r0_m;
    const double sigma = p_.sigma_r0 * b.r0_m;
    s.p *= 1.0 + p_.amplitude * std::exp(-(dR * dR + dz * dz) / (2.0 * sigma * sigma));
    return s;
  }
  Result<double> PsiWb(const MeridianPoint& at) const override { return AxialPsi(p_.background, at.R_m); }

 private:
  MagneticRingParameters p_;
};

}  // namespace

// ---- parameters ------------------------------------------------------------------

double AxialBackground::Bz_T() const { return std::sqrt(mu0 * rho_kg_m3) * alfven_m_s; }
double AxialBackground::p_Pa() const { return rho_kg_m3 * sound_m_s * sound_m_s / gamma; }
double AxialBackground::fast_m_s() const { return std::sqrt(sound_m_s * sound_m_s + alfven_m_s * alfven_m_s); }

Status Validate(const AxialBackground& b) {
  if (!PositiveFinite(b.r0_m) || !PositiveFinite(b.rho_kg_m3) || !PositiveFinite(b.sound_m_s) ||
      !PositiveFinite(b.mu0))
    return Invalid("r0, density, sound speed and mu0 must be positive and finite");
  if (!std::isfinite(b.alfven_m_s) || b.alfven_m_s < 0.0) return Invalid("the Alfven speed must be finite and not negative");
  if (!std::isfinite(b.gamma) || !(b.gamma > 1.0)) return Invalid("gamma must exceed 1");
  return Status::Ok();
}

double TorsionalWaveParameters::wavenumber() const { return k_rad_m != 0.0 ? k_rad_m : 2.0 * kPi / background.r0_m; }
double TorsionalWaveParameters::period_s() const { return 2.0 * kPi / (std::fabs(wavenumber()) * background.alfven_m_s); }

double MagneticRingParameters::stop_s() const { return 0.1 * background.r0_m / background.fast_m_s(); }

double FluxLoopPsiWb(const FluxLoopParameters& p, double R_m, double z_m, double time_s) {
  return Loop(p, R_m, z_m - p.vz_m_s * time_s).psi;
}

// ---- factories ---------------------------------------------------------------------

Result<ProblemPtr> MakeUniformAxialField(const AxialBackground& b) {
  const Status st = Validate(b);
  if (!st.ok()) return st.error();
  return ProblemPtr(std::make_shared<UniformAxialField>(b));
}

Result<ProblemPtr> MakeRestGas(const AxialBackground& b) {
  const Status st = Validate(b);
  if (!st.ok()) return st.error();
  return ProblemPtr(std::make_shared<RestGas>(b));
}

Result<ProblemPtr> MakeTorsionalWave(const TorsionalWaveParameters& p) {
  const Status st = Validate(p.background);
  if (!st.ok()) return st.error();
  if (!(p.background.alfven_m_s > 0.0)) return Invalid("the torsional wave needs a nonzero Alfven speed");
  if (!std::isfinite(p.epsilon)) return Invalid("the wave amplitude must be finite");
  if (!PositiveFinite(p.r_max_m)) return Invalid("r_max must be positive and finite");
  if (!std::isfinite(p.k_rad_m)) return Invalid("the wavenumber must be finite");
  return ProblemPtr(std::make_shared<TorsionalWave>(p));
}

Result<ProblemPtr> MakeFluxLoop(const FluxLoopParameters& p) {
  const Status st = Validate(p.background);
  if (!st.ok()) return st.error();
  if (!std::isfinite(p.amplitude_Wb) || !std::isfinite(p.z0_m) || !std::isfinite(p.vz_m_s))
    return Invalid("loop amplitude, height and speed must be finite");
  if (!std::isfinite(p.R0_m) || p.R0_m < 0.0) return Invalid("the loop centre radius must be finite and not negative");
  if (!PositiveFinite(p.radius_m)) return Invalid("the loop radius must be positive and finite");
  if (p.exponent < 3 || p.exponent > 16) return Invalid("the loop exponent must lie in 3..16");
  return ProblemPtr(std::make_shared<FluxLoop>(p));
}

Result<ProblemPtr> MakeMagneticRing(const MagneticRingParameters& p) {
  const Status st = Validate(p.background);
  if (!st.ok()) return st.error();
  if (!std::isfinite(p.amplitude) || !(p.amplitude > -1.0)) return Invalid("the overpressure must be finite and above -1");
  if (!std::isfinite(p.centre_R_r0) || p.centre_R_r0 < 0.0 || !std::isfinite(p.centre_z_r0))
    return Invalid("the ring centre must be finite with R >= 0");
  if (!PositiveFinite(p.sigma_r0) || !PositiveFinite(p.r_max_r0)) return Invalid("sigma and r_max must be positive and finite");
  return ProblemPtr(std::make_shared<MagneticRing>(p));
}

// ---- registry ------------------------------------------------------------------------

const std::vector<std::string>& AllowedProblems() {
  static const std::vector<std::string> names = {"magnetic-ring-1"};
  return names;
}

Status CheckAllowed(const std::string& problem) {
  const auto& names = AllowedProblems();
  if (std::find(names.begin(), names.end(), problem) != names.end()) return Status::Ok();
  return MakeError(Code::unsupported, "Meridian::CheckAllowed",
                   "problem '" + problem + "' is not enabled (stage A enables magnetic-ring-1)");
}

Result<ProblemPtr> MakeProblem(const std::string& problem) {
  const Status st = CheckAllowed(problem);
  if (!st.ok()) return st.error();
  // magnetic-ring-1: the defaults of MagneticRingParameters are the B2 constants.
  return MakeMagneticRing(MagneticRingParameters{});
}

}  // namespace AMPS::MHD::Meridian
