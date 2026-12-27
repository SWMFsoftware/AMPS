// solver.cpp -- the cylindrical finite-volume ideal-MHD reference solver.
//
// See solver.hpp for the equations and README.md for their derivation.  This
// file documents the discretisation next to the code.
//
// Finite-volume form.  Integrating each conservation law over the ring cell
// (i, j) (per radian of azimuth, volume element R dR dz) gives, for the stored
// average q = (1/(dr dz)) int int U R dR dz,
//
//   dq/dt = -[R_{f+1} Fbar_{f+1} - R_f Fbar_f] / dr
//           -[Gbar_{m+1} - Gbar_m] / dz  +  Sbar ,
//
//   Fbar_f = (1/dz) int F_R(R_f, z) dz            (z-mean on the R-face),
//   Gbar_m = (1/dr) int R F_z(R, z_m) dR          (plain R-mean of R F_z),
//   Sbar   = (1/(dr dz)) int int (S R) dR dz ,
//
// with S = P_t / R for the R-momentum (so S R = P_t: the source is the plain
// area mean of the total pressure) and S = 0 otherwise.  A uniform state at
// rest with a uniform axial field has Fbar = P_t for the R-momentum, hence
// -(R_{f+1} - R_f) P_t / dr + P_t = 0: the geometric balance holds for any
// quadrature that is exact for constants, i.e. to round-off here.
//
// Fourth-order evaluation (all formulas in stencils.hpp):
//   1. cell-centre point values of R U from the averages (deconvolution),
//      divided by R_i; field and pressure at centres from psi;
//   2. on each face, one-sided fifth-order values of the transverse-averaged
//      R U from the cell averages; converted to face-centre point values with
//      the transverse second difference;
//   3. the field at face centres from psi (same value on both sides);
//   4. global Lax-Friedrichs flux at the face centre,
//        F = (F(U_L) + F(U_R))/2 - (alpha/2)(U_R - U_L);
//   5. face-averaged flux from the face-centre fluxes with the transverse
//      second difference.
// Because U_R - U_L = O(h^5) for smooth data the dissipation is a
// sixth-derivative term; the scheme is fourth-order accurate in space.
//
// Index ranges (g = kGhostLayers = 3; cells [-g, n+g), nodes [-g, n+g]):
//   centre values of R U   cells [-2, n+2)   need averages one cell farther
//   centre field, P_t      cells [-1, n+1)   need nodes [-2, n+2]
//   R-face one-sided means faces [0, nr], rows [-2, nz+2), cells f-3..f+2
//   R-face centre fluxes   faces [0, nr], rows [-1, nz+1)
//   z-face: the same with the roles of the directions exchanged
//   nodal velocity         nodes [0, n], from centre values of cells [-2, n+2)
//   nodal psi derivatives  nodes [0, n], from nodes [-3, n+3]

#include "amps_mhd_reference_cylindrical/solver.hpp"

#include <cmath>
#include <string>
#include <utility>

#include "amps_mhd_reference_cylindrical/stencils.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

namespace {

constexpr const char* kWhere = "Cylindrical::Solver";
constexpr int kG = kGhostLayers;

using Stencil::CentralDifference4;
using Stencil::CentralDifference6;
using Stencil::EdgeFromAverages5;
using Stencil::kAverageToPoint;
using Stencil::Midpoint4;
using Stencil::SecondDifference;
using Stencil::SixthDifference;
using Stencil::StaggeredDifference4;

/// Pointwise ideal-MHD flux through a surface of constant R (face normal +R)
/// for the hydrodynamic variables u = (rho, rho v_R, rho v_z, E) and the field
/// (br, bz) [T].  `bad` is set if the density or pressure is not positive.
inline void FluxR(const double u[kNumHydro], double br, double bz, double gamma,
                  double inv_mu0, double f[kNumHydro], bool& bad) {
  const double rho = u[kMass];
  const double inv_rho = 1.0 / rho;
  const double vr = u[kMomentumR] * inv_rho, vz = u[kMomentumZ] * inv_rho;
  const double pmag = 0.5 * (br * br + bz * bz) * inv_mu0;  // |B|^2/(2 mu0)
  const double p =
      (gamma - 1.0) * (u[kEnergy] - 0.5 * (u[kMomentumR] * vr + u[kMomentumZ] * vz) - pmag);
  const double pt = p + pmag;
  f[kMass] = u[kMomentumR];
  f[kMomentumR] = u[kMomentumR] * vr + pt - br * br * inv_mu0;
  f[kMomentumZ] = u[kMomentumZ] * vr - br * bz * inv_mu0;
  f[kEnergy] = (u[kEnergy] + pt) * vr - (vr * br + vz * bz) * br * inv_mu0;
  if (!(rho > 0.0) || !(p > 0.0)) bad = true;
}

/// Pointwise flux through a surface of constant z (face normal +z).
inline void FluxZ(const double u[kNumHydro], double br, double bz, double gamma,
                  double inv_mu0, double f[kNumHydro], bool& bad) {
  const double rho = u[kMass];
  const double inv_rho = 1.0 / rho;
  const double vr = u[kMomentumR] * inv_rho, vz = u[kMomentumZ] * inv_rho;
  const double pmag = 0.5 * (br * br + bz * bz) * inv_mu0;
  const double p =
      (gamma - 1.0) * (u[kEnergy] - 0.5 * (u[kMomentumR] * vr + u[kMomentumZ] * vz) - pmag);
  const double pt = p + pmag;
  f[kMass] = u[kMomentumZ];
  f[kMomentumR] = u[kMomentumR] * vz - bz * br * inv_mu0;
  f[kMomentumZ] = u[kMomentumZ] * vz + pt - bz * bz * inv_mu0;
  f[kEnergy] = (u[kEnergy] + pt) * vz - (vr * br + vz * bz) * bz * inv_mu0;
  if (!(rho > 0.0) || !(p > 0.0)) bad = true;
}

/// y = a + w * b over whole arrays (same shape).
void Combine(const Array2D& a, double w, const Array2D& b, Array2D& y) {
  const std::vector<double>& av = a.raw();
  const std::vector<double>& bv = b.raw();
  std::vector<double>& yv = y.raw();
  const std::size_t n = av.size();
  for (std::size_t k = 0; k < n; ++k) yv[k] = av[k] + w * bv[k];
}

/// y += w * b over whole arrays.
void Accumulate(double w, const Array2D& b, Array2D& y) {
  const std::vector<double>& bv = b.raw();
  std::vector<double>& yv = y.raw();
  const std::size_t n = bv.size();
  for (std::size_t k = 0; k < n; ++k) yv[k] += w * bv[k];
}

}  // namespace

Solver::Solver(const GridSpec& grid, double gamma, double mu0,
               const AnalyticField& exterior, int gauss_points)
    : grid_(grid),
      gamma_(gamma),
      mu0_(mu0),
      exterior_(exterior),
      rule_(MakeGaussLegendreRule(gauss_points)),
      dr_(0.0),
      dz_(0.0) {
  ValidateGrid(grid_);
  if (!(gamma_ > 1.0) || !std::isfinite(gamma_))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "gamma must exceed 1");
  if (!(mu0_ > 0.0) || !std::isfinite(mu0_))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "mu0 must be positive");
  dr_ = grid_.dr_m();
  dz_ = grid_.dz_m();
  const int nr = grid_.nr, nz = grid_.nz;
  rc_.resize(static_cast<std::size_t>(nr + 2 * kG));
  rf_.resize(static_cast<std::size_t>(nr + 2 * kG + 1));
  for (int i = -kG; i < nr + kG; ++i)
    rc_[static_cast<std::size_t>(i + kG)] = grid_.r_center_m(i);
  for (int f = -kG; f <= nr + kG; ++f)
    rf_[static_cast<std::size_t>(f + kG)] = grid_.r_node_m(f);

  AllocateState(u_);
  AllocateState(stage_);
  AllocateState(acc_);
  AllocateState(rate_);
  for (int k = 0; k < kNumHydro; ++k) {
    centers_.u[static_cast<std::size_t>(k)] = Array2D(-2, nr + 2, -2, nz + 2);
    rl_[static_cast<std::size_t>(k)] = Array2D(0, nr + 1, -2, nz + 2);
    rr_[static_cast<std::size_t>(k)] = Array2D(0, nr + 1, -2, nz + 2);
    rflux_[static_cast<std::size_t>(k)] = Array2D(0, nr + 1, -1, nz + 1);
    zl_[static_cast<std::size_t>(k)] = Array2D(-2, nr + 2, 0, nz + 1);
    zr_[static_cast<std::size_t>(k)] = Array2D(-2, nr + 2, 0, nz + 1);
    zflux_[static_cast<std::size_t>(k)] = Array2D(-1, nr + 1, 0, nz + 1);
  }
  centers_.v_r = Array2D(-2, nr + 2, -2, nz + 2);
  centers_.v_z = Array2D(-2, nr + 2, -2, nz + 2);
  centers_.b_r = Array2D(-1, nr + 1, -1, nz + 1);
  centers_.b_z = Array2D(-1, nr + 1, -1, nz + 1);
  centers_.p = Array2D(-1, nr + 1, -1, nz + 1);
  centers_.p_total = Array2D(-1, nr + 1, -1, nz + 1);
  psi_rmid_ = Array2D(-1, nr + 1, -2, nz + 3);
  psi_zmid_ = Array2D(-2, nr + 3, -1, nz + 1);
  vr_node_col_ = Array2D(0, nr + 1, -2, nz + 2);
  vz_node_col_ = Array2D(0, nr + 1, -2, nz + 2);
}

void Solver::AllocateState(State& s) const {
  const int nr = grid_.nr, nz = grid_.nz;
  for (auto& q : s.q) q = Array2D(-kG, nr + kG, -kG, nz + kG);
  s.psi = Array2D(-kG, nr + kG + 1, -kG, nz + kG + 1);
}

// Plain average over the meridional rectangle of cell (i, j) of R * U and, if
// requested, of its time derivative, by tensor Gauss-Legendre quadrature of
// the analytic point state.  U = (rho, rho v_R, rho v_z, E).
void Solver::CellAverage(const AnalyticField& f, int i, int j, double t_s,
                         double value[kNumHydro], double* rate) const {
  const double rcen = rc(i), zcen = grid_.z_center_m(j);
  const double inv_mu0 = 1.0 / mu0_;
  for (int k = 0; k < kNumHydro; ++k) {
    value[k] = 0.0;
    if (rate) rate[k] = 0.0;
  }
  PointState w, dw;
  const std::size_t n = rule_.x.size();
  for (std::size_t a = 0; a < n; ++a) {
    const double r = rcen + rule_.x[a] * dr_;
    for (std::size_t b = 0; b < n; ++b) {
      const double z = zcen + rule_.x[b] * dz_;
      f.Evaluate(r, z, t_s, w, rate ? &dw : nullptr);
      const double weight = rule_.w[a] * rule_.w[b] * r;  // R-weighted measure
      const double v2 = w.v_r * w.v_r + w.v_z * w.v_z;
      const double b2 = w.b_r * w.b_r + w.b_z * w.b_z;
      value[kMass] += weight * w.rho;
      value[kMomentumR] += weight * w.rho * w.v_r;
      value[kMomentumZ] += weight * w.rho * w.v_z;
      value[kEnergy] +=
          weight * (w.p / (gamma_ - 1.0) + 0.5 * w.rho * v2 + 0.5 * b2 * inv_mu0);
      if (rate) {
        // Chain rule on the conserved variables.
        rate[kMass] += weight * dw.rho;
        rate[kMomentumR] += weight * (dw.rho * w.v_r + w.rho * dw.v_r);
        rate[kMomentumZ] += weight * (dw.rho * w.v_z + w.rho * dw.v_z);
        rate[kEnergy] +=
            weight * (dw.p / (gamma_ - 1.0) + 0.5 * dw.rho * v2 +
                      w.rho * (w.v_r * dw.v_r + w.v_z * dw.v_z) +
                      (w.b_r * dw.b_r + w.b_z * dw.b_z) * inv_mu0);
      }
    }
  }
}

void Solver::Initialize(const AnalyticField& initial, double t0_s) {
  const int nr = grid_.nr, nz = grid_.nz;
  double value[kNumHydro];
  for (int i = -kG; i < nr + kG; ++i) {
    for (int j = -kG; j < nz + kG; ++j) {
      const bool interior = i >= 0 && i < nr && j >= 0 && j < nz;
      CellAverage(interior ? initial : exterior_, i, j, t0_s, value, nullptr);
      for (int k = 0; k < kNumHydro; ++k)
        u_.q[static_cast<std::size_t>(k)](i, j) = value[k];
    }
  }
  PointState w;
  for (int f = -kG; f <= nr + kG; ++f) {
    for (int m = -kG; m <= nz + kG; ++m) {
      // Nodes of interior cells (boundary nodes included) are evolved by the
      // scheme and start from the initial field.
      const bool evolved = f >= 0 && f <= nr && m >= 0 && m <= nz;
      (evolved ? initial : exterior_).Evaluate(rf(f), grid_.z_node_m(m), t0_s, w, nullptr);
      u_.psi(f, m) = w.psi;
    }
  }
  for (auto& q : rate_.q) q.Fill(0.0);
  rate_.psi.Fill(0.0);
  time_ = t0_s;
  steps_ = 0;
  last_alpha_ = 0.0;
  max_cfl_ = 0.0;
  for (auto& r : receipts_acc_) r = CompensatedSum();
  source_r_acc_ = CompensatedSum();
  for (auto& s : interpolated_) s.acc = SurfaceTransport();
  for (auto& s : faces_) s.acc = SurfaceTransport();
  // Fail early on a non-physical initial state.
  ComputeCenters(u_, centers_);
}

// Step 1 of the scheme: fourth-order cell-centre point values.
void Solver::ComputeCenters(const State& u, CenterValues& c) {
  const int nr = grid_.nr, nz = grid_.nz;
  const double inv_mu0 = 1.0 / mu0_;
  bool bad = false;
  int bad_i = 0, bad_j = 0;
  double bad_rho = 0.0, bad_p = 0.0;

  // (a) R U at the centre = average - (1/24) (second differences in R and z),
  //     then divide by the centre radius.  Velocities follow.
  for (int i = -2; i < nr + 2; ++i) {
    const double inv_r = 1.0 / rc(i);
    for (int j = -2; j < nz + 2; ++j) {
      for (int k = 0; k < kNumHydro; ++k) {
        const Array2D& q = u.q[static_cast<std::size_t>(k)];
        const double q0 = q(i, j);
        const double lap = SecondDifference(q(i - 1, j), q0, q(i + 1, j)) +
                           SecondDifference(q(i, j - 1), q0, q(i, j + 1));
        c.u[static_cast<std::size_t>(k)](i, j) = (q0 - kAverageToPoint * lap) * inv_r;
      }
      const double rho = c.u[kMass](i, j);
      if (!(rho > 0.0) && !bad) {
        bad = true;
        bad_i = i;
        bad_j = j;
        bad_rho = rho;
        bad_p = std::nan("");
      }
      c.v_r(i, j) = c.u[kMomentumR](i, j) / rho;
      c.v_z(i, j) = c.u[kMomentumZ](i, j) / rho;
    }
  }

  // (b) psi interpolated to the R- and z-midpoints of the node lattice.
  for (int i = -1; i < nr + 1; ++i)
    for (int n = -2; n < nz + 3; ++n)
      psi_rmid_(i, n) =
          Midpoint4(u.psi(i - 1, n), u.psi(i, n), u.psi(i + 1, n), u.psi(i + 2, n));
  for (int m = -2; m < nr + 3; ++m)
    for (int j = -1; j < nz + 1; ++j)
      psi_zmid_(m, j) =
          Midpoint4(u.psi(m, j - 1), u.psi(m, j), u.psi(m, j + 1), u.psi(m, j + 2));

  // (c) Field at the centre: B_R = -(1/R) dpsi/dz, B_z = (1/R) dpsi/dR with
  //     staggered differences of the midpoint values; pressures; signal speed.
  double alpha = 0.0;
  for (int i = -1; i < nr + 1; ++i) {
    const double inv_r = 1.0 / rc(i);
    for (int j = -1; j < nz + 1; ++j) {
      const double br = -StaggeredDifference4(psi_rmid_(i, j - 1), psi_rmid_(i, j),
                                              psi_rmid_(i, j + 1), psi_rmid_(i, j + 2)) *
                        inv_r / dz_;
      const double bz = StaggeredDifference4(psi_zmid_(i - 1, j), psi_zmid_(i, j),
                                             psi_zmid_(i + 1, j), psi_zmid_(i + 2, j)) *
                        inv_r / dr_;
      const double rho = c.u[kMass](i, j);
      const double vr = c.v_r(i, j), vz = c.v_z(i, j);
      const double pmag = 0.5 * (br * br + bz * bz) * inv_mu0;
      const double p =
          (gamma_ - 1.0) * (c.u[kEnergy](i, j) - 0.5 * rho * (vr * vr + vz * vz) - pmag);
      if (!(p > 0.0) && !bad) {
        bad = true;
        bad_i = i;
        bad_j = j;
        bad_rho = rho;
        bad_p = p;
      }
      c.b_r(i, j) = br;
      c.b_z(i, j) = bz;
      c.p(i, j) = p;
      c.p_total(i, j) = p + pmag;
      // Upper bound of every MHD signal speed in any direction:
      // |v| + sqrt(a^2 + vA^2) (the perpendicular fast speed).
      const double speed =
          std::sqrt(vr * vr + vz * vz) + std::sqrt((gamma_ * p + 2.0 * pmag) / rho);
      if (speed > alpha) alpha = speed;
    }
  }
  if (bad || !std::isfinite(alpha))
    throw ReferenceError(
        ErrorKind::kNonPhysicalState, kWhere,
        "non-positive or non-finite density/pressure at cell (" +
            std::to_string(bad_i) + ", " + std::to_string(bad_j) + "): rho=" +
            std::to_string(bad_rho) + " p=" + std::to_string(bad_p) +
            " at t=" + std::to_string(time_) + " s");
  c.max_signal_speed_m_s = alpha;
}

const Solver::CenterValues& Solver::EvaluateCenters() {
  ComputeCenters(u_, centers_);
  return centers_;
}

// Analytic time derivative of the exterior cells and nodes.
void Solver::ExteriorRate(double t_s, State& d) const {
  const int nr = grid_.nr, nz = grid_.nz;
  double value[kNumHydro], rate[kNumHydro];
  for (int i = -kG; i < nr + kG; ++i) {
    for (int j = -kG; j < nz + kG; ++j) {
      if (i >= 0 && i < nr && j >= 0 && j < nz) continue;
      CellAverage(exterior_, i, j, t_s, value, rate);
      for (int k = 0; k < kNumHydro; ++k)
        d.q[static_cast<std::size_t>(k)](i, j) = rate[k];
    }
  }
  PointState w, dw;
  for (int f = -kG; f <= nr + kG; ++f) {
    for (int m = -kG; m <= nz + kG; ++m) {
      if (f >= 0 && f <= nr && m >= 0 && m <= nz) continue;
      exterior_.Evaluate(rf(f), grid_.z_node_m(m), t_s, w, &dw);
      d.psi(f, m) = dw.psi;
    }
  }
}

void Solver::Rhs(const State& u, double t_s, State& d, StageRates& rates) {
  const int nr = grid_.nr, nz = grid_.nz;
  const double inv_mu0 = 1.0 / mu0_;
  ComputeCenters(u, centers_);
  const CenterValues& c = centers_;
  const double alpha = c.max_signal_speed_m_s;
  bool bad = false;

  rates.boundary_inflow = Hydro4{};
  rates.interpolated.assign(interpolated_.size(), SurfaceTransport());
  rates.faces.assign(faces_.size(), SurfaceTransport());

  // ---- geometric source: plain area mean of P_t (point -> average) --------
  CompensatedSum source_total;
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nz; ++j) {
      const double pt = c.p_total(i, j);
      const double lap = SecondDifference(c.p_total(i - 1, j), pt, c.p_total(i + 1, j)) +
                         SecondDifference(c.p_total(i, j - 1), pt, c.p_total(i, j + 1));
      const double mean = pt + kAverageToPoint * lap;
      d.q[kMass](i, j) = 0.0;
      d.q[kMomentumR](i, j) = mean;
      d.q[kMomentumZ](i, j) = 0.0;
      d.q[kEnergy](i, j) = 0.0;
      source_total.Add(mean);
    }
  }
  rates.source_r = source_total.value() * dr_ * dz_;

  // ---- R-faces ------------------------------------------------------------
  // One-sided z-means of U at R_f: reconstruct the plain averages of R U
  // along R (this is the R-weighted primitive-function reconstruction) and
  // divide by the face radius.
  for (int f = 0; f <= nr; ++f) {
    const double inv_r = 1.0 / rf(f);
    for (int k = 0; k < kNumHydro; ++k) {
      const Array2D& q = u.q[static_cast<std::size_t>(k)];
      Array2D& left = rl_[static_cast<std::size_t>(k)];
      Array2D& right = rr_[static_cast<std::size_t>(k)];
      for (int j = -2; j < nz + 2; ++j) {
        left(f, j) = EdgeFromAverages5(q(f - 3, j), q(f - 2, j), q(f - 1, j), q(f, j),
                                       q(f + 1, j)) * inv_r;
        right(f, j) = EdgeFromAverages5(q(f + 2, j), q(f + 1, j), q(f, j), q(f - 1, j),
                                        q(f - 2, j)) * inv_r;
      }
    }
  }
  // Face-centre states, face-centre field, Lax-Friedrichs point flux.
  for (int f = 0; f <= nr; ++f) {
    const double inv_r = 1.0 / rf(f);
    for (int j = -1; j < nz + 1; ++j) {
      double ul[kNumHydro], ur[kNumHydro], fl[kNumHydro], fr[kNumHydro];
      for (int k = 0; k < kNumHydro; ++k) {
        const Array2D& left = rl_[static_cast<std::size_t>(k)];
        const Array2D& right = rr_[static_cast<std::size_t>(k)];
        ul[k] = left(f, j) - kAverageToPoint *
                                 SecondDifference(left(f, j - 1), left(f, j), left(f, j + 1));
        ur[k] = right(f, j) - kAverageToPoint * SecondDifference(right(f, j - 1), right(f, j),
                                                                 right(f, j + 1));
      }
      // Normal field from the nodes of this face column; tangential field
      // from the central R-difference of the z-midpoint values.
      const double br = -StaggeredDifference4(u.psi(f, j - 1), u.psi(f, j), u.psi(f, j + 1),
                                              u.psi(f, j + 2)) * inv_r / dz_;
      const double bz = CentralDifference4(psi_zmid_(f - 2, j), psi_zmid_(f - 1, j),
                                           psi_zmid_(f + 1, j), psi_zmid_(f + 2, j)) *
                        inv_r / dr_;
      FluxR(ul, br, bz, gamma_, inv_mu0, fl, bad);
      FluxR(ur, br, bz, gamma_, inv_mu0, fr, bad);
      for (int k = 0; k < kNumHydro; ++k)
        rflux_[static_cast<std::size_t>(k)](f, j) =
            0.5 * (fl[k] + fr[k]) - 0.5 * alpha * (ur[k] - ul[k]);
    }
  }
  // Face-averaged fluxes and their divergence.
  for (int f = 0; f <= nr; ++f) {
    const double r = rf(f);
    for (int k = 0; k < kNumHydro; ++k) {
      const Array2D& flux = rflux_[static_cast<std::size_t>(k)];
      Array2D& dq = d.q[static_cast<std::size_t>(k)];
      CompensatedSum through;  // sum over the boundary column, if any
      for (int j = 0; j < nz; ++j) {
        const double fbar = flux(f, j) + kAverageToPoint * SecondDifference(
                                                               flux(f, j - 1), flux(f, j),
                                                               flux(f, j + 1));
        const double rf_fbar = r * fbar;
        if (f >= 1) dq(f - 1, j) -= rf_fbar / dr_;
        if (f < nr) dq(f, j) += rf_fbar / dr_;
        if (f == 0 || f == nr) through.Add(rf_fbar);
      }
      if (f == 0) rates.boundary_inflow[static_cast<std::size_t>(k)] += through.value() * dz_;
      if (f == nr) rates.boundary_inflow[static_cast<std::size_t>(k)] -= through.value() * dz_;
    }
  }
  // Face-surface monitors: the same face-averaged fluxes, summed over the
  // monitored rows (per radian: R_f * Fbar * dz).
  for (std::size_t s = 0; s < faces_.size(); ++s) {
    const FaceSurface& fs = faces_[s];
    const double r = rf(fs.face);
    double sum[kNumHydro] = {0.0, 0.0, 0.0, 0.0};
    for (int k = 0; k < kNumHydro; ++k) {
      const Array2D& flux = rflux_[static_cast<std::size_t>(k)];
      CompensatedSum through;
      for (int j = fs.j_lo; j < fs.j_hi; ++j)
        through.Add(r * (flux(fs.face, j) +
                         kAverageToPoint * SecondDifference(flux(fs.face, j - 1),
                                                            flux(fs.face, j),
                                                            flux(fs.face, j + 1))));
      sum[k] = through.value() * dz_;
    }
    rates.faces[s].mass_kg_per_rad = sum[kMass];
    rates.faces[s].z_momentum_kg_m_s_per_rad = sum[kMomentumZ];
    rates.faces[s].energy_J_per_rad = sum[kEnergy];
  }

  // ---- z-faces ------------------------------------------------------------
  // One-sided plain R-means of R U at z_m.
  for (int k = 0; k < kNumHydro; ++k) {
    const Array2D& q = u.q[static_cast<std::size_t>(k)];
    Array2D& left = zl_[static_cast<std::size_t>(k)];
    Array2D& right = zr_[static_cast<std::size_t>(k)];
    for (int i = -2; i < nr + 2; ++i) {
      for (int m = 0; m <= nz; ++m) {
        left(i, m) = EdgeFromAverages5(q(i, m - 3), q(i, m - 2), q(i, m - 1), q(i, m),
                                       q(i, m + 1));
        right(i, m) = EdgeFromAverages5(q(i, m + 2), q(i, m + 1), q(i, m), q(i, m - 1),
                                        q(i, m - 2));
      }
    }
  }
  // Face-centre states (divide by the centre radius), field, R * point flux.
  for (int i = -1; i < nr + 1; ++i) {
    const double r = rc(i);
    const double inv_r = 1.0 / r;
    for (int m = 0; m <= nz; ++m) {
      double ul[kNumHydro], ur[kNumHydro], gl[kNumHydro], gr[kNumHydro];
      for (int k = 0; k < kNumHydro; ++k) {
        const Array2D& left = zl_[static_cast<std::size_t>(k)];
        const Array2D& right = zr_[static_cast<std::size_t>(k)];
        ul[k] = (left(i, m) - kAverageToPoint * SecondDifference(left(i - 1, m), left(i, m),
                                                                 left(i + 1, m))) * inv_r;
        ur[k] = (right(i, m) - kAverageToPoint * SecondDifference(right(i - 1, m), right(i, m),
                                                                  right(i + 1, m))) * inv_r;
      }
      const double bz = StaggeredDifference4(u.psi(i - 1, m), u.psi(i, m), u.psi(i + 1, m),
                                             u.psi(i + 2, m)) * inv_r / dr_;
      const double br = -CentralDifference4(psi_rmid_(i, m - 2), psi_rmid_(i, m - 1),
                                            psi_rmid_(i, m + 1), psi_rmid_(i, m + 2)) *
                        inv_r / dz_;
      FluxZ(ul, br, bz, gamma_, inv_mu0, gl, bad);
      FluxZ(ur, br, bz, gamma_, inv_mu0, gr, bad);
      for (int k = 0; k < kNumHydro; ++k)
        zflux_[static_cast<std::size_t>(k)](i, m) =
            r * (0.5 * (gl[k] + gr[k]) - 0.5 * alpha * (ur[k] - ul[k]));
    }
  }
  // Face-averaged R F_z and its divergence.
  for (int k = 0; k < kNumHydro; ++k) {
    const Array2D& flux = zflux_[static_cast<std::size_t>(k)];
    Array2D& dq = d.q[static_cast<std::size_t>(k)];
    CompensatedSum bottom, top;
    for (int i = 0; i < nr; ++i) {
      for (int m = 0; m <= nz; ++m) {
        const double gbar = flux(i, m) + kAverageToPoint * SecondDifference(
                                                               flux(i - 1, m), flux(i, m),
                                                               flux(i + 1, m));
        if (m >= 1) dq(i, m - 1) -= gbar / dz_;
        if (m < nz) dq(i, m) += gbar / dz_;
        if (m == 0) bottom.Add(gbar);
        if (m == nz) top.Add(gbar);
      }
    }
    rates.boundary_inflow[static_cast<std::size_t>(k)] += (bottom.value() - top.value()) * dr_;
  }
  if (bad)
    throw ReferenceError(ErrorKind::kNonPhysicalState, kWhere,
                         "non-positive density or pressure in a face state at t=" +
                             std::to_string(t_s) + " s");

  // ---- induction: d psi/dt = -v . grad psi at the nodes --------------------
  // Velocity at the node by 4 x 4 point interpolation of the centre values
  // (first along R, then along z); central sixth-order derivatives of psi;
  // Lax-Friedrichs dissipation (alpha/2)(D+ - D-) psi per direction, where
  // D+ - D- of the two fifth-order one-sided derivatives equals the sixth
  // undivided difference divided by 30 h.
  for (int f = 0; f <= nr; ++f) {
    for (int j = -2; j < nz + 2; ++j) {
      vr_node_col_(f, j) =
          Midpoint4(c.v_r(f - 2, j), c.v_r(f - 1, j), c.v_r(f, j), c.v_r(f + 1, j));
      vz_node_col_(f, j) =
          Midpoint4(c.v_z(f - 2, j), c.v_z(f - 1, j), c.v_z(f, j), c.v_z(f + 1, j));
    }
  }
  const Array2D& psi = u.psi;
  for (int f = 0; f <= nr; ++f) {
    for (int m = 0; m <= nz; ++m) {
      const double vr = Midpoint4(vr_node_col_(f, m - 2), vr_node_col_(f, m - 1),
                                  vr_node_col_(f, m), vr_node_col_(f, m + 1));
      const double vz = Midpoint4(vz_node_col_(f, m - 2), vz_node_col_(f, m - 1),
                                  vz_node_col_(f, m), vz_node_col_(f, m + 1));
      const double dpsi_dr = CentralDifference6(psi(f - 3, m), psi(f - 2, m), psi(f - 1, m),
                                                psi(f + 1, m), psi(f + 2, m), psi(f + 3, m)) /
                             dr_;
      const double dpsi_dz = CentralDifference6(psi(f, m - 3), psi(f, m - 2), psi(f, m - 1),
                                                psi(f, m + 1), psi(f, m + 2), psi(f, m + 3)) /
                             dz_;
      const double d6r = SixthDifference(psi(f - 3, m), psi(f - 2, m), psi(f - 1, m),
                                         psi(f, m), psi(f + 1, m), psi(f + 2, m),
                                         psi(f + 3, m));
      const double d6z = SixthDifference(psi(f, m - 3), psi(f, m - 2), psi(f, m - 1),
                                         psi(f, m), psi(f, m + 1), psi(f, m + 2),
                                         psi(f, m + 3));
      d.psi(f, m) = -(vr * dpsi_dr + vz * dpsi_dz) +
                    alpha * (1.0 / 60.0) * (d6r / dr_ + d6z / dz_);
    }
  }

  // ---- exterior -------------------------------------------------------------
  if (!exterior_.IsStationary()) ExteriorRate(t_s, d);

  // ---- interpolated surface monitors ----------------------------------------
  for (std::size_t s = 0; s < interpolated_.size(); ++s) {
    const InterpolatedSurface& surf = interpolated_[s];
    double sum_mass = 0.0, sum_mz = 0.0, sum_e = 0.0;
    for (std::size_t q = 0; q < surf.weight_m.size(); ++q) {
      double fm = 0.0, fz = 0.0, fe = 0.0;
      for (int b = 0; b < 6; ++b) {
        const int j = surf.j0[q] + b;
        double gm = 0.0, gz = 0.0, ge = 0.0;
        for (int a = 0; a < 6; ++a) {
          const int i = surf.i0 + a;
          const double vr = c.v_r(i, j), vz = c.v_z(i, j);
          const double br = c.b_r(i, j), bz = c.b_z(i, j);
          // Pointwise R-direction fluxes of mass, z-momentum and energy.
          gm += surf.wr[a] * c.u[kMomentumR](i, j);
          gz += surf.wr[a] * (c.u[kMomentumZ](i, j) * vr - br * bz * inv_mu0);
          ge += surf.wr[a] * ((c.u[kEnergy](i, j) + c.p_total(i, j)) * vr -
                              (vr * br + vz * bz) * br * inv_mu0);
        }
        fm += surf.wz[q][static_cast<std::size_t>(b)] * gm;
        fz += surf.wz[q][static_cast<std::size_t>(b)] * gz;
        fe += surf.wz[q][static_cast<std::size_t>(b)] * ge;
      }
      sum_mass += surf.weight_m[q] * fm;
      sum_mz += surf.weight_m[q] * fz;
      sum_e += surf.weight_m[q] * fe;
    }
    rates.interpolated[s].mass_kg_per_rad = surf.r_m * sum_mass;
    rates.interpolated[s].z_momentum_kg_m_s_per_rad = surf.r_m * sum_mz;
    rates.interpolated[s].energy_J_per_rad = surf.r_m * sum_e;
  }
}

void Solver::AccumulateRates(const StageRates& r, double w) {
  for (int k = 0; k < kNumHydro; ++k)
    receipts_acc_[static_cast<std::size_t>(k)].Add(w * r.boundary_inflow[static_cast<std::size_t>(k)]);
  source_r_acc_.Add(w * r.source_r);
  for (std::size_t s = 0; s < interpolated_.size(); ++s) {
    interpolated_[s].acc.mass_kg_per_rad += w * r.interpolated[s].mass_kg_per_rad;
    interpolated_[s].acc.z_momentum_kg_m_s_per_rad +=
        w * r.interpolated[s].z_momentum_kg_m_s_per_rad;
    interpolated_[s].acc.energy_J_per_rad += w * r.interpolated[s].energy_J_per_rad;
  }
  for (std::size_t s = 0; s < faces_.size(); ++s) {
    faces_[s].acc.mass_kg_per_rad += w * r.faces[s].mass_kg_per_rad;
    faces_[s].acc.z_momentum_kg_m_s_per_rad += w * r.faces[s].z_momentum_kg_m_s_per_rad;
    faces_[s].acc.energy_J_per_rad += w * r.faces[s].energy_J_per_rad;
  }
}

// Classical Runge-Kutta: k1 = L(u), k2 = L(u + dt/2 k1), k3 = L(u + dt/2 k2),
// k4 = L(u + dt k3), u_new = u + dt (k1 + 2 k2 + 2 k3 + k4)/6, with stage times
// t, t + dt/2, t + dt/2, t + dt.  Boundary receipts and surface monitors are
// advanced with the same weights, i.e. as additional unknowns dI/dt = rate(u),
// so they are fourth-order accurate time integrals and the discrete budgets
// telescope.
void Solver::Step(double dt_s) {
  if (!(dt_s > 0.0) || !std::isfinite(dt_s))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "time step must be positive");
  const double stage_weight[4] = {dt_s / 6.0, dt_s / 3.0, dt_s / 3.0, dt_s / 6.0};
  const double stage_advance[3] = {0.5 * dt_s, 0.5 * dt_s, dt_s};
  const double stage_time[4] = {time_, time_ + 0.5 * dt_s, time_ + 0.5 * dt_s, time_ + dt_s};
  StageRates rates;
  for (int s = 0; s < 4; ++s) {
    const State& in = (s == 0) ? u_ : stage_;
    Rhs(in, stage_time[s], rate_, rates);
    if (s == 0) {
      last_alpha_ = centers_.max_signal_speed_m_s;
      const double cfl = dt_s * last_alpha_ * (1.0 / dr_ + 1.0 / dz_);
      if (cfl > max_cfl_) max_cfl_ = cfl;
      if (!(cfl <= cfl_limit_))
        throw ReferenceError(
            ErrorKind::kConvergenceFailure, kWhere,
            "time step beyond the declared stability bound: dt*alpha*(1/dr+1/dz)=" +
                std::to_string(cfl) + " > " + std::to_string(cfl_limit_) + " at t=" +
                std::to_string(time_) + " s");
    }
    AccumulateRates(rates, stage_weight[s]);
    for (int k = 0; k < kNumHydro; ++k) {
      const std::size_t kk = static_cast<std::size_t>(k);
      if (s == 0)
        Combine(u_.q[kk], stage_weight[s], rate_.q[kk], acc_.q[kk]);
      else
        Accumulate(stage_weight[s], rate_.q[kk], acc_.q[kk]);
      if (s < 3) Combine(u_.q[kk], stage_advance[s], rate_.q[kk], stage_.q[kk]);
    }
    if (s == 0)
      Combine(u_.psi, stage_weight[s], rate_.psi, acc_.psi);
    else
      Accumulate(stage_weight[s], rate_.psi, acc_.psi);
    if (s < 3) Combine(u_.psi, stage_advance[s], rate_.psi, stage_.psi);
  }
  std::swap(u_, acc_);
  time_ += dt_s;
  ++steps_;
}

Hydro4 Solver::Totals() const {
  Hydro4 out{};
  for (int k = 0; k < kNumHydro; ++k) {
    CompensatedSum sum;
    const Array2D& q = u_.q[static_cast<std::size_t>(k)];
    for (int i = 0; i < grid_.nr; ++i)
      for (int j = 0; j < grid_.nz; ++j) sum.Add(q(i, j));
    out[static_cast<std::size_t>(k)] = sum.value() * dr_ * dz_;
  }
  return out;
}

Hydro4 Solver::BoundaryReceipts() const {
  Hydro4 out{};
  for (int k = 0; k < kNumHydro; ++k)
    out[static_cast<std::size_t>(k)] = receipts_acc_[static_cast<std::size_t>(k)].value();
  return out;
}

// Magnetic flux per radian through the faces of cell (i, j) follows from
// Stokes' theorem applied to B = curl(A_phi e_phi), psi = R A_phi:
//   outward through R-face f = i+1 :  -(psi(i+1, j+1) - psi(i+1, j))
//   outward through R-face f = i   :  +(psi(i,   j+1) - psi(i,   j))
//   outward through z-face m = j+1 :  +(psi(i+1, j+1) - psi(i,   j+1))
//   outward through z-face m = j   :  -(psi(i+1, j)   - psi(i,   j))
// The four terms cancel identically in exact arithmetic.
double Solver::MaxRelativeDivergence() const {
  double worst = 0.0;
  const Array2D& psi = u_.psi;
  for (int i = 0; i < grid_.nr; ++i) {
    for (int j = 0; j < grid_.nz; ++j) {
      const double outer = -(psi(i + 1, j + 1) - psi(i + 1, j));
      const double inner = psi(i, j + 1) - psi(i, j);
      const double top = psi(i + 1, j + 1) - psi(i, j + 1);
      const double bottom = -(psi(i + 1, j) - psi(i, j));
      const double net = (outer + inner) + (top + bottom);
      const double scale =
          std::fabs(outer) + std::fabs(inner) + std::fabs(top) + std::fabs(bottom);
      if (scale > 0.0) {
        const double rel = std::fabs(net) / scale;
        if (rel > worst) worst = rel;
      } else if (net != 0.0) {
        worst = 1.0;
      }
    }
  }
  return worst;
}

int Solver::AddInterpolatedSurface(double r_m, double z_lo_m, double z_hi_m,
                                   int panels, int gauss_points) {
  const char* where = "Cylindrical::Solver::AddInterpolatedSurface";
  const int nr = grid_.nr, nz = grid_.nz;
  if (!(z_hi_m > z_lo_m) || panels < 1)
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need z_hi > z_lo and at least one panel");
  // The 6 x 6 interpolation stencil must consist of cells for which the
  // centre field is available (cells [-1, n+1)); three cells of clearance
  // from every boundary guarantees interior cells only.
  if (!(r_m - grid_.r_min_m >= 3.0 * dr_) || !(grid_.r_max_m - r_m >= 3.0 * dr_) ||
      !(z_lo_m - grid_.z_min_m >= 3.0 * dz_) || !(grid_.z_max_m - z_hi_m >= 3.0 * dz_))
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "surface must lie at least three cells inside the domain");
  InterpolatedSurface s;
  s.r_m = r_m;
  // Position in units of dr relative to the centre of cell column 0.
  const double x = (r_m - grid_.r_min_m) / dr_ - 0.5;
  s.i0 = static_cast<int>(std::floor(x)) - 2;
  Stencil::Lagrange6(x - s.i0, s.wr);
  const GaussLegendreRule rule = MakeGaussLegendreRule(gauss_points);
  const double panel_len = (z_hi_m - z_lo_m) / panels;
  for (int p = 0; p < panels; ++p) {
    const double z_mid = z_lo_m + (p + 0.5) * panel_len;
    for (std::size_t a = 0; a < rule.x.size(); ++a) {
      const double z = z_mid + rule.x[a] * panel_len;
      const double y = (z - grid_.z_min_m) / dz_ - 0.5;
      const int j0 = static_cast<int>(std::floor(y)) - 2;
      std::array<double, 6> wz{};
      Stencil::Lagrange6(y - j0, wz.data());
      s.j0.push_back(j0);
      s.wz.push_back(wz);
      s.weight_m.push_back(rule.w[a] * panel_len);
      if (j0 < 0 || j0 + 5 >= nz)
        throw ReferenceError(ErrorKind::kInternalConsistency, where,
                             "interpolation stencil left the interior");
    }
  }
  if (s.i0 < 0 || s.i0 + 5 >= nr)
    throw ReferenceError(ErrorKind::kInternalConsistency, where,
                         "interpolation stencil left the interior");
  interpolated_.push_back(s);
  return static_cast<int>(interpolated_.size()) - 1;
}

SurfaceTransport Solver::InterpolatedSurfaceTransport(int index) const {
  if (index < 0 || static_cast<std::size_t>(index) >= interpolated_.size())
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "no such interpolated surface");
  return interpolated_[static_cast<std::size_t>(index)].acc;
}

int Solver::AddFaceSurface(int face, int j_lo, int j_hi) {
  if (face < 0 || face > grid_.nr || j_lo < 0 || j_hi > grid_.nz || j_hi <= j_lo)
    throw ReferenceError(ErrorKind::kInvalidInput, "Cylindrical::Solver::AddFaceSurface",
                         "face surface outside the mesh");
  FaceSurface s;
  s.face = face;
  s.j_lo = j_lo;
  s.j_hi = j_hi;
  faces_.push_back(s);
  return static_cast<int>(faces_.size()) - 1;
}

SurfaceTransport Solver::FaceSurfaceTransport(int index) const {
  if (index < 0 || static_cast<std::size_t>(index) >= faces_.size())
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "no such face surface");
  return faces_[static_cast<std::size_t>(index)].acc;
}

}  // namespace AMPS::MHD::Reference::Cylindrical
