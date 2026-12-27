// amps_mhd_reference_cylindrical/solver.hpp
//
// Independent axisymmetric cylindrical finite-volume ideal-MHD solver used as
// the reference ("oracle") of the magnetic-ring-1 verification problem
// (proposal v3, Section 12 item 2 and Appendix B2).  It is deliberately a
// different numerical method from the solver under test (spherical cells,
// HLLD, upwind constrained transport, limited linear reconstruction of
// primitives, SSP-RK2):
//
//   mesh            uniform cylindrical (R, z) cells, axis excluded
//   unknowns        plain cell averages of R*U, U = (rho, rho v_R, rho v_z, E),
//                   and the poloidal flux function psi = R A_phi at the nodes
//   reconstruction  unlimited fifth-order upwind-biased, of the conserved
//                   variables, through the R-weighted primitive function
//   face flux       global Lax-Friedrichs at face centres, fourth-order
//                   transverse corrections (average <-> point conversions)
//   geometric term  total pressure P_t / R in the R-momentum equation,
//                   integrated over the cell with the same fourth-order rule
//   induction       d psi/dt = -v . grad psi at the nodes, sixth-order central
//                   derivative plus Lax-Friedrichs sixth-difference
//                   dissipation; B is always the discrete curl of psi, so the
//                   face fluxes of B are divergence free to round-off
//   time            classical four-stage fourth-order Runge-Kutta
//   exterior        analytic state, advanced with its analytic time derivative
//
// The azimuthal components v_phi and B_phi are NOT stored: they are zero
// initially in every problem of this package and stay zero by symmetry.
//
// Equations (SI; derivation in README.md).  With
//   P_t = p + |B|^2/(2 mu0),  E = p/(gamma-1) + rho |v|^2/2 + |B|^2/(2 mu0):
//   d(rho)/dt     + (1/R) d(R rho v_R)/dR + d(rho v_z)/dz = 0
//   d(rho v_R)/dt + (1/R) d(R [rho v_R^2 + P_t - B_R^2/mu0])/dR
//                 + d(rho v_R v_z - B_R B_z/mu0)/dz = P_t / R
//   d(rho v_z)/dt + (1/R) d(R [rho v_R v_z - B_R B_z/mu0])/dR
//                 + d(rho v_z^2 + P_t - B_z^2/mu0)/dz = 0
//   dE/dt         + (1/R) d(R [(E + P_t) v_R - (v.B) B_R/mu0])/dR
//                 + d((E + P_t) v_z - (v.B) B_z/mu0)/dz = 0
//   d(psi)/dt     = -v_R dpsi/dR - v_z dpsi/dz,
//   B_R = -(1/R) dpsi/dz,  B_z = (1/R) dpsi/dR.
//
// Failure behaviour: no clipping, floors or fallbacks.  A non-positive or
// non-finite density or pressure, a time step beyond the declared stability
// bound, or invalid input throws ReferenceError; the caller must then treat
// the reference as unavailable.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_SOLVER_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_SOLVER_HPP

#include <array>
#include <cstdint>
#include <vector>

#include "amps_mhd_reference_cylindrical/analytic_fields.hpp"
#include "amps_mhd_reference_cylindrical/grid.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

/// Number of hydrodynamic unknowns per cell and their order.
inline constexpr int kNumHydro = 4;
enum HydroIndex { kMass = 0, kMomentumR = 1, kMomentumZ = 2, kEnergy = 3 };

/// Evolved unknowns.  q[k](i, j) is the plain average over the cell's
/// meridional rectangle of R*U_k, i.e.
///   q[k](i,j) = (1/(dr dz)) * integral integral U_k R dR dz ,
/// so the integral of U_k over the cell's full ring volume is
///   2 pi dr dz q[k](i,j).
/// Units: q[kMass] kg m^-2, q[kMomentum*] kg m^-1 s^-1, q[kEnergy] J m^-2.
/// psi(f, m) is the flux function per radian [T m^2] at node (f, m).
/// Both include kGhostLayers exterior layers.
struct State {
  std::array<Array2D, kNumHydro> q;
  Array2D psi;
};

/// Four hydrodynamic quantities per radian of azimuth:
/// [kg, kg m s^-1, kg m s^-1, J] per radian (or their time integrals/rates).
using Hydro4 = std::array<double, kNumHydro>;

/// Time-integrated flux of mass, z-momentum and energy through a surface,
/// per radian of azimuth, counted positive towards +R.
struct SurfaceTransport {
  double mass_kg_per_rad = 0.0;
  double z_momentum_kg_m_s_per_rad = 0.0;
  double energy_J_per_rad = 0.0;
};

/// Neumaier-compensated accumulator (sums of many terms of mixed sign).
class CompensatedSum {
 public:
  void Add(double x) {
    const double t = sum_ + x;
    if ((sum_ >= 0 ? sum_ : -sum_) >= (x >= 0 ? x : -x))
      comp_ += (sum_ - t) + x;
    else
      comp_ += (x - t) + sum_;
    sum_ = t;
  }
  double value() const { return sum_ + comp_; }

 private:
  double sum_ = 0.0, comp_ = 0.0;
};

class Solver {
 public:
  /// @param grid      mesh (validated)
  /// @param gamma     adiabatic index, > 1
  /// @param mu0       magnetic permeability [H m^-1], > 0
  /// @param exterior  analytic state outside the domain; must outlive the
  ///                  solver.  At Initialize() the exterior cells and nodes
  ///                  are set from it; afterwards they are advanced with its
  ///                  analytic time derivative (zero for a stationary field).
  /// @param gauss_points  points per direction of the Gauss-Legendre rule
  ///                  used for cell integrals of analytic fields (default 6:
  ///                  exact for polynomials of degree <= 11 per direction)
  Solver(const GridSpec& grid, double gamma, double mu0,
         const AnalyticField& exterior, int gauss_points = 6);

  /// Set the interior from `initial` and the exterior from the exterior field,
  /// both at time t0, and reset every accumulator.
  void Initialize(const AnalyticField& initial, double t0_s);

  /// Advance by one classical RK4 step.  Throws
  /// ReferenceError(kConvergenceFailure) if dt * alpha * (1/dr + 1/dz), with
  /// alpha the largest |v| + sqrt(a^2 + vA^2) over the mesh at the first
  /// stage, exceeds cfl_limit(); ReferenceError(kNonPhysicalState) if a
  /// density or pressure becomes non-positive or non-finite.
  void Step(double dt_s);

  /// Largest admissible value of dt * alpha * (1/dr + 1/dz).  Default 1.2
  /// (the linear stability bound of this discretisation is about 1.4: see
  /// README.md, "Time step").
  void set_cfl_limit(double limit) { cfl_limit_ = limit; }
  double cfl_limit() const { return cfl_limit_; }

  // ---- state and derived point values -----------------------------------
  const GridSpec& grid() const { return grid_; }
  double gamma() const { return gamma_; }
  double mu0() const { return mu0_; }
  double time_s() const { return time_; }
  std::int64_t steps() const { return steps_; }
  const State& state() const { return u_; }
  /// Mutable access for tests that inject faults or special initial data.
  State& mutable_state() { return u_; }

  /// Cell-centre point values derived from a state (fourth-order accurate):
  /// conserved variables for cells [-2, n+2), field and pressures for cells
  /// [-1, n+1) in each direction.
  struct CenterValues {
    std::array<Array2D, kNumHydro> u;  ///< rho, rho v_R, rho v_z, E
    Array2D v_r, v_z;                  ///< velocities [m s^-1]
    Array2D b_r, b_z;                  ///< field [T]
    Array2D p;                         ///< thermal pressure [Pa]
    Array2D p_total;                   ///< p + |B|^2/(2 mu0) [Pa]
    double max_signal_speed_m_s = 0.0; ///< max(|v| + sqrt(a^2 + vA^2))
  };
  /// Recompute and return the centre values of the current state.
  const CenterValues& EvaluateCenters();

  // ---- diagnostics -------------------------------------------------------
  /// Integrals of rho, rho v_R, rho v_z, E over the interior, per radian.
  Hydro4 Totals() const;
  /// Time-integrated net inflow through the four domain boundaries, per
  /// radian, accumulated with the Runge-Kutta weights (the "receipts").
  Hydro4 BoundaryReceipts() const;
  /// Time-integrated geometric source of R-momentum (integral of P_t dR dz),
  /// per radian [kg m s^-1].
  double RadialMomentumSourceIntegral() const { return source_r_acc_.value(); }
  /// max over interior cells of |net magnetic flux out of the cell| divided
  /// by the sum of the four absolute face fluxes (0 if all four vanish).
  double MaxRelativeDivergence() const;
  /// alpha of the first stage of the most recent step [m s^-1].
  double last_signal_speed_m_s() const { return last_alpha_; }
  /// Largest dt * alpha * (1/dr + 1/dz) over all steps so far.
  double max_cfl_observed() const { return max_cfl_; }

  // ---- surface transport monitors ---------------------------------------
  /// Monitor the transport through the cylindrical surface R = r_m,
  /// z_lo <= z <= z_hi, by interpolation: the pointwise fluxes at cell
  /// centres are interpolated to the surface with a 6 x 6 point Lagrange
  /// interpolant and integrated along z with a composite Gauss-Legendre rule
  /// (`panels` panels of `gauss_points` points).  The surface need not
  /// coincide with cell faces but must lie at least three cells inside the
  /// domain.  Returns the monitor index.
  int AddInterpolatedSurface(double r_m, double z_lo_m, double z_hi_m,
                             int panels, int gauss_points);
  SurfaceTransport InterpolatedSurfaceTransport(int index) const;
  /// Monitor the transport through the R-face column `face` (R = r_node(face))
  /// over the cell rows [j_lo, j_hi): the exact time integral of the scheme's
  /// own face-averaged numerical fluxes.  Returns the monitor index.
  int AddFaceSurface(int face, int j_lo, int j_hi);
  SurfaceTransport FaceSurfaceTransport(int index) const;

 private:
  struct StageRates {
    Hydro4 boundary_inflow{};   // per radian, per second
    double source_r = 0.0;      // integral of P_t dR dz [N per radian]
    std::vector<SurfaceTransport> interpolated;
    std::vector<SurfaceTransport> faces;
  };
  struct InterpolatedSurface {
    double r_m = 0.0;
    int i0 = 0;                     // first of the six cell columns
    double wr[6] = {0, 0, 0, 0, 0, 0};
    std::vector<int> j0;            // first of the six cell rows, per point
    std::vector<std::array<double, 6>> wz;
    std::vector<double> weight_m;   // quadrature weight times panel length
    SurfaceTransport acc;
  };
  struct FaceSurface {
    int face = 0, j_lo = 0, j_hi = 0;
    SurfaceTransport acc;
  };

  void ComputeCenters(const State& u, CenterValues& c);
  void Rhs(const State& u, double t_s, State& dudt, StageRates& rates);
  void ExteriorRate(double t_s, State& dudt) const;
  void CellAverage(const AnalyticField& f, int i, int j, double t_s,
                   double value[kNumHydro], double* rate) const;
  void AllocateState(State& s) const;
  void AccumulateRates(const StageRates& r, double weight_s);

  GridSpec grid_;
  double gamma_, mu0_;
  const AnalyticField& exterior_;
  GaussLegendreRule rule_;
  double dr_, dz_;
  std::vector<double> rc_, rf_;   // radii of cell centres / nodes, offset by ghost

  double rc(int i) const { return rc_[static_cast<std::size_t>(i + kGhostLayers)]; }
  double rf(int f) const { return rf_[static_cast<std::size_t>(f + kGhostLayers)]; }

  State u_, stage_, acc_, rate_;
  CenterValues centers_;
  // Work arrays of Rhs (allocated once).
  Array2D psi_rmid_, psi_zmid_;
  std::array<Array2D, kNumHydro> rl_, rr_, rflux_;  // R-face states and fluxes
  std::array<Array2D, kNumHydro> zl_, zr_, zflux_;  // z-face states and fluxes
  Array2D vr_node_col_, vz_node_col_;

  double time_ = 0.0;
  std::int64_t steps_ = 0;
  double cfl_limit_ = 1.2;
  double last_alpha_ = 0.0;
  double max_cfl_ = 0.0;
  std::array<CompensatedSum, kNumHydro> receipts_acc_;
  CompensatedSum source_r_acc_;
  std::vector<InterpolatedSurface> interpolated_;
  std::vector<FaceSurface> faces_;
};

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_SOLVER_HPP
