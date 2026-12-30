// amps_mhd/meridian_solver.hpp
//
// Unsplit second-order finite-volume ideal-MHD update on the meridian mesh
// with constrained transport (proposal draft 3.1, §§4-7 and Appendix A;
// stage A of owner decision DECISIONS.md item 20).
//
// STATUS: EXPERIMENTAL.  Stage A: see STATUS.md (receipt with six accepted
// limitations).  Stage B additions (gravity, heating, the quiet reference, the
// boundary kinds inflow / outflow / reflect, column mode, lockstep, the two
// ledgers and the boundary audit; DECISIONS.md items 30 and 31): written, not
// verified until the rows of the group `solar` exist.
//
// Equations (SI, single fluid, ideal gas; gravity and heating are optional and
// described under "Stage B additions" below)
// -------------------------------------------------------------------------
//   d(rho)/dt + div(rho v) = 0
//   d(rho v)/dt + div(rho v v + P_tot I - B B / mu0) = 0,  P_tot = p + B^2/(2 mu0)
//   dE/dt + div((E + P_tot) v - B (v.B)/mu0) = 0,  E = p/(gamma-1) + rho v^2/2 + B^2/(2 mu0)
//   dB/dt + curl(E_el) = 0,  E_el = -v x B,  div B = 0
// in axisymmetry about the polar axis, with components along the right-handed
// orthonormal basis (r, theta, phi).  With T = rho v v + P_tot I - B B/mu0 the
// meridional momentum equations carry the geometric sources of §5,
//   radial:  (T_thth + T_phph)/r,     polar:  (T_phph cot(theta) - T_rth)/r,
// and the axial angular momentum R rho v_phi has none.
//
// Stored unknowns (A2)
// --------------------
// Per cell, volume integrals: mass [kg], radial and polar momentum [kg m/s],
// axial angular momentum [kg m^2/s], total energy [J], tag masses [kg].
// Magnetic field: face fluxes flux_r, flux_theta [Wb] and the toroidal flux
// through one meridian section flux_phi [Wb] (amps_mhd/meridian_induction.hpp).
// No cell-centred poloidal field is evolved.
//
// One step (A4)
// -------------
//   K0 = L(U, t);  Y = U + dt K0;  K1 = L(Y, t + dt);  U' = (U + Y + dt K1)/2
// (two-stage strong-stability-preserving Runge-Kutta).  The spatial operator L
//   1. recovers cell primitives (rho, v_r, v_theta, omega = v_phi/R, p, B_r,
//      B_theta, beta = B_phi/R, tag fractions); the magnetic energy uses the
//      constrained-transport fields and no pressure floor exists: a cell with
//      rho <= 0 or p <= 0 rejects the stage;
//   2. fills two layers of ghost cells from the boundary rules;
//   3. reconstructs every primitive linearly in (r, theta) about the volume
//      centroid with the monotonized-central limiter (order 2) or uses the
//      cell value (order 1).  A conical face is evaluated at its own radial
//      centroid, which on the sphere lies below the cell's; a tag fraction
//      is the one exception and is taken there without that radial offset,
//      so that its face value stays between the two cells that share the
//      face and the fraction stays in [0, 1] (DECISIONS.md item 31,
//      reading o);
//   4. solves one Riemann problem per face with the registered face solver
//      (SolveFace), the shared face-normal field on both sides;
//   5. builds ONE voltage per edge from the face solutions with the upwind
//      constrained-transport composition of Mignone & Del Zanna (2021), using
//      each face solver's own coefficients (face_solver.hpp, UctCoefficients);
//   6. differences the face fluxes, adds the geometric sources with the exact
//      cell integrals of 1/r and cot(theta)/r, and curls the edge voltages.
// The time step is planned as  dt = cfl * min_cells 2 V / sum_faces(A_f alpha_f)
// with the face speeds of the accepted state (§7).  The bound is rechecked
// with the speeds of the second stage: the stage is rejected when its
// cellwise Courant number  dt sum(A alpha) / (2 V)  exceeds the forward-Euler
// admissibility limit (1 for order 1, 1/2 for order 2), the rule of the
// qualified planar column.  A stage that fails is discarded whole: the step is
// retried from the unmodified parent with half the time step, at most
// `max_halvings` times (§7, "Rejection is atomic").  Nothing is clipped,
// floored or repaired.
//
// Boundaries
// ----------
//   axis      a theta boundary that lies on the polar axis: collapsed faces
//             carry no flux, axis edges exactly zero voltage, ghost cells are
//             the mirror image (v_theta, B_theta odd; everything else, and
//             the regular variables omega and beta, even);
//   exterior  ghost cells, ghost faces and boundary-edge voltages come from
//             the problem's analytic exterior solution (incoming waves are
//             thereby set by the Riemann problem at the boundary face);
//   copy      zero-gradient continuation (verification on the slab);
//   periodic  wrap-around (slab only);
//   inflow    (radial boundaries) prescribed inflow faster than the fast
//             speed: the face flux is the physical flux of the state that the
//             problem prescribes for the face (MeridianProblem::InflowState),
//             the boundary-edge voltages are the problem's, ghost cells come
//             from the problem's state.  A prescribed state that is not faster
//             than the fast speed along the normal is refused
//             (Code::unsupported), at creation and at every stage;
//   outflow   (radial boundaries) outgoing flow faster than the fast speed:
//             the face flux is the physical flux of the interior face state,
//             ghost cells are a zero-gradient continuation.  If a
//             characteristic enters through a face of the boundary the
//             attempt is refused with Code::missing_coverage and the accepted
//             state is kept: no external data exist for it (v3 §8);
//   reflect   (angular boundaries off the axis; the equatorial plane) mirror
//             symmetry with v_theta and B_theta odd and every other component
//             even.  The face carries the normal momentum flux of the mirror
//             Riemann problem and nothing else (exactly no mass, energy,
//             tangential momentum or magnetic flux), and its edges carry
//             exactly zero voltage.  The normal magnetic flux through the
//             boundary faces must be exactly zero.
//
// Stage B additions (v3 §§4, 8, 9.4, 2; A2 items 3 and 5; design A, N11)
// ----------------------------------------------------------------------
//   Gravity.  A point mass at the origin, potential Phi = -GM/r
//   (MeridianOptions::gm_m3_s2 > 0; spherical mesh only).  The stored energy
//   is then the COMBINED energy  E + rho Phi  (gas, kinetic, magnetic and
//   potential).  Each face adds  Phi_f * (mass flux)  to its energy flux, with
//   Phi_f the exact area mean of Phi over the face; recovery uses
//   E_i = stored_i - M_i Phi_i  with Phi_i the exact volume mean over the
//   cell.  No gravitational work is applied as a source: gravity enters the
//   energy once.  The radial momentum receives  -M_i <GM/r^2>_i.  Without
//   gravity the stored energy is E, as in stage A.
//   Heating.  A prescribed heating rate Q [W m^-3] independent of the state:
//   the problem supplies its integral over each cell (HeatingW), which is
//   added to the energy rate.
//   Quiet reference (equilibrium subtraction, MeridianOptions::
//   subtract_equilibrium).  The problem supplies a quiet state apart from the
//   initial state (QuietState, QuietPsiWb; by default the initial state).  Its
//   operator is evaluated once.  The rate of every conserved quantity is then
//   formed from FACE differences of  (live flux) - (quiet counterpart), plus,
//   for mass and tags only, a reference mass flux with zero discrete
//   divergence that the problem supplies (ReferenceMassFluxKgS).  Sources
//   enter as S(U) - S(U_quiet); the heating is the same in both and drops
//   out.  The flux of a tag is the fraction of the donor cell, chosen by the
//   sign of that EFFECTIVE mass flux, times the effective mass flux; tags are
//   never subtracted.  Where a live face uses the two-wave substitute (a
//   fallback of the face solver), its quiet counterpart is the two-wave flux
//   of the quiet state, and the edges it touches use the two-wave voltage of
//   the quiet state.  This replaces the cell-by-cell subtraction of a stored
//   rate used until 20 December 2026; the two are never combined.
//   Two ledgers.  Ledger() books what was applied (effective boundary fluxes
//   and applied sources; its equilibrium term is zero).  RawLedger() books
//   the unsubtracted operator and carries the difference as its own term
//   (A2 item 5).  Both must recover the same inventory.
//   Column mode (MeridianTransport::columns, v3 §2).  The same operator with
//   every exchange across conical faces, the polar and azimuthal velocity and
//   field, the induction and the whole polar momentum equation suppressed;
//   the radial curvature force with the transverse diagonal stresses is kept.
//   Lockstep (StepLockstep).  Several solver objects take the common smallest
//   step, and all retry when any one rejects.
//
// Reconstruction detail and deviations from the proposal's wording, recorded
// for the owner's review (DECISIONS.md):
//   * slopes are taken in (r, theta) about the volume centroid (§7, [5]),
//     not in the volume coordinates (r^3/3, -cos theta) that A2 item 1 also
//     names: v_theta and B_theta vanish linearly in theta on the axis and are
//     not smooth functions of cos(theta) there;
//   * on a non-uniform centroid spacing the limiter bounds the slope by the
//     one-sided differences scaled to the face (Mignone 2014), which equals
//     "twice the divided difference" on a uniform mesh;
//   * spherical components are reconstructed directly; uniform Cartesian
//     fields are therefore held to second order, not to rounding (the
//     equilibrium-preserving mode subtracts the operator of a stored state).
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_induction.hpp"
#include "amps_mhd/meridian_layout.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/process_group.hpp"
#include "amps_mhd/riemann.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

constexpr int kMeridianMaxTags = 4;  // inert passive tags carried with the mass flux

enum class MeridianBoundary { axis, exterior, copy, periodic, inflow, outflow, reflect };
const char* MeridianBoundaryName(MeridianBoundary b);

// What is transported (v3 §2).  `columns` is the matched radial control.
enum class MeridianTransport { full, columns };
const char* MeridianTransportName(MeridianTransport t);

// Shock-front switch (DECISIONS.md items 34 and 35; MeridianOptions::
// shock_switch).  `none`: every face that poses a Riemann problem uses the
// configured face solver.  `pressure_jump_1`: a sensor marks the cells of a
// strong shock at every evaluation of the live state, and a face of a marked
// cell takes the flux of the registered two-wave solver ("hll") instead.
// The names of the deck are "none" and "pressure-jump-1".
enum class MeridianShockSwitch { none, pressure_jump_1 };
const char* MeridianShockSwitchName(MeridianShockSwitch s);

// A point of the meridian plane at a time.
struct MeridianPoint {
  double time_s = 0.0;
  double x1 = 0.0;   // r [m]; x [m] on the slab
  double x2 = 0.0;   // theta [rad]; y [m] on the slab
  double R_m = 0.0;  // lever arm r sin(theta) [m]; exactly 0 on the axis; 1 on the slab
  double z_m = 0.0;  // axial coordinate r cos(theta) [m]; 0 on the slab
};

// Point values of the fluid and the field, components along (r, theta, phi)
// (along (x, y, z) on the slab).  SI units.
struct MeridianState {
  double rho = 0.0;  // kg m^-3
  double p = 0.0;    // Pa
  Vec3 v;            // m s^-1
  Vec3 B;            // T
  std::array<double, kMeridianMaxTags> fraction{};  // tag mass fractions, each in [0, 1]
};

// A face of a radial boundary, for boundary data given as a state of the
// whole face (MeridianProblem::InflowState).
struct MeridianBoundaryFace {
  double time_s = 0.0;
  bool inner = true;          // true: the face lies on r = r_min; false: on r = r_max
  double x1 = 0.0;            // r of the face [m] (x on the slab)
  double x2_lo = 0.0;         // lower theta of the face [rad] (y [m] on the slab)
  double x2_hi = 0.0;         // upper theta of the face
  double x2_centroid = 0.0;   // area centroid of the face in theta
  bool quiet = false;         // true: the unforced data of the quiet state are requested
};

// A cell as a coordinate box (for integrals that the problem knows in closed
// form) and a face as a degenerate box.
struct MeridianCellBox {
  double x1_lo = 0.0, x1_hi = 0.0;  // r range [m]
  double x2_lo = 0.0, x2_hi = 0.0;  // theta range [rad]
};
struct MeridianFaceBox {
  bool radial = true;               // true: r = x1_lo = x1_hi; false: theta = x2_lo = x2_hi
  double x1_lo = 0.0, x1_hi = 0.0;
  double x2_lo = 0.0, x2_hi = 0.0;
};

// A problem pack: analytic data only.  Callbacks are pure and may be called
// any number of times, also for rejected attempts.
class MeridianProblem {
 public:
  virtual ~MeridianProblem() = default;
  virtual std::string Name() const = 0;
  // Whether the initial data contain a shock jump.  The scope rule of owner
  // decision DECISIONS.md item 20 (term 5) is enforced in software: a run
  // manifest records this answer, and a run that starts from a jump carries
  // the limitation label of DECISIONS.md item 19.  Every pack must answer; no
  // default exists.
  virtual bool InitialDataContainJump() const = 0;
  // State at a point and time: the initial data (at the start time) and the
  // exterior solution used for ghost cells of `exterior` boundaries.
  virtual Result<MeridianState> State(const MeridianPoint& at) const = 0;
  // Flux function [Wb]: on the sphere the magnetic flux between the axis and
  // the ring through the point, positive toward +r, so that flux_r is the
  // theta-difference and flux_theta minus the r-difference of its corner
  // values; on the slab the z component of the vector potential times the
  // unit depth (B_x = dA/dy, B_y = -dA/dx).  Used at the start time.
  virtual Result<double> PsiWb(const MeridianPoint& at) const = 0;
  // Voltage [V] around the edge ring through a point of an `exterior`
  // boundary (E_phi times the ring length; -dPsi/dt for a prescribed exterior
  // field).  Zero for a static exterior field.
  virtual Result<double> BoundaryVoltageV(const MeridianPoint& /*at*/) const { return 0.0; }

  // ---- stage B: the quiet reference (design A, N11) --------------------------
  // The quiet state is the stationary state whose discrete operator is
  // subtracted in the equilibrium-preserving mode.  It is given apart from
  // the initial state, so that an initial perturbation or a driven boundary is
  // never part of the reference.  The defaults make the initial state the
  // quiet state, which is the stage A behaviour.  `at.time_s` is the start
  // time of the run; a quiet state does not depend on time.
  virtual Result<MeridianState> QuietState(const MeridianPoint& at) const { return State(at); }
  virtual Result<double> QuietPsiWb(const MeridianPoint& at) const { return PsiWb(at); }
  virtual Result<double> QuietBoundaryVoltageV(const MeridianPoint& at) const { return BoundaryVoltageV(at); }
  // Identity of the quiet state for the restart record: two runs whose quiet
  // states differ must return different strings.
  virtual std::string QuietName() const { return Name(); }
  // Reference mass flux [kg/s] through a face, toward +r for a radial face
  // and toward +theta for a conical one.  It must have exactly zero discrete
  // divergence in every cell (the solver checks this bit for bit and refuses
  // the run otherwise).  For a steady radial wind it is the exact steady mass
  // flux of the face.  A problem without one cannot carry tags in the
  // equilibrium-preserving mode: that run is refused.
  virtual bool HasReferenceMassFlux() const { return false; }
  virtual Result<double> ReferenceMassFluxKgS(const MeridianFaceBox& /*face*/) const { return 0.0; }

  // ---- stage B: boundary and source data ----------------------------------------
  // State of a face of an `inflow` boundary: the face flux is the physical
  // flux of this state.  The default is the point state at the face centroid.
  // v.z and B.z are the azimuthal components at the root-mean-square lever arm
  // of the face.
  virtual Result<MeridianState> InflowState(const MeridianBoundaryFace& face) const;
  // Integral of the prescribed heating rate over a cell [W], all of phi.
  // Called once per cell when MeridianOptions::heating is set.
  virtual Result<double> HeatingW(const MeridianCellBox& /*cell*/) const { return 0.0; }
  // Radii [m] (x [m] on the slab) at which the initial data, the quiet state
  // or one of their derivatives is not smooth: the edge of a perturbation of
  // compact support, a material interface.  The Gauss quadrature of the
  // initial cell integrals is then applied separately on each side of such a
  // radius inside a cell, so that the integrals keep the accuracy of the
  // rule.  Every value must be finite; order and repetition do not matter.
  // Default: none, and the quadrature of every cell is one panel, with the
  // same operations as before this hook existed.
  virtual std::vector<double> RadialBreakpoints() const { return {}; }
};

// Deliberate defects for the fault controls of §11 and E4.  Tests only: a run
// with a fault is never a qualification result.
enum class MeridianFault {
  none,
  omit_curvature,   // drop the geometric momentum sources
  omit_tension,     // drop the -B B/mu0 part of the stress in the geometric sources
  reversed_face,    // one interior radial face adds to both of its cells
  wrong_emf_sign,   // edge voltage with the opposite sign
  doubled_edge,     // one face counts one of its edge voltages twice
  no_lever_arm,     // angular-momentum flux without the face lever arm
  radial_only,      // no transport and no force across conical faces
  stale_cell_field, // the poloidal cell field is kept from the start state instead of
                    // being derived from the current staggered fluxes (E4:
                    // "independently updated poloidal cell field")
  // ---- stage B (DECISIONS.md item 30, fault rows) ------------------------------
  quiet_from_perturbed,   // the reference operator is taken from the initial state
                          // instead of the quiet state (a pulse becomes part of it)
  gravity_twice,          // the gravitational work is added to the energy as a source
                          // in addition to the potential flux of the faces
  mass_correction_twice,  // the quiet mass rate is removed at the faces and once more
                          // cell by cell
  donor_by_numerical_flux,// the tag donor is chosen by the sign of the numerical mass
                          // flux instead of the effective one
  boundary_face_omitted,  // one inner boundary face is left out of the update and of
                          // the ledger alike
  equator_parity,         // a `reflect` boundary mirrors v_theta with the wrong parity
  column_polar_source     // column mode keeps the polar geometric source
};

struct MeridianOptions {
  SolverOptions face;                 // face solver, gamma, mu0
  int order = 2;                      // 1: piecewise constant; 2: limited linear
  double cfl = 0.35;                  // §7
  int max_halvings = 8;               // §7
  MeridianBoundary inner = MeridianBoundary::exterior;  // r = r_min (x = x_min)
  MeridianBoundary outer = MeridianBoundary::exterior;  // r = r_max
  MeridianBoundary lower = MeridianBoundary::axis;      // theta = theta_min (y = y_min)
  MeridianBoundary upper = MeridianBoundary::axis;      // theta = theta_max
  int tags = 0;                       // number of passive tags, 0..kMeridianMaxTags
  // Equilibrium-preserving mode (A2 item 5; design A, N11): the operator of
  // the problem's quiet state is evaluated once and removed face by face,
  // F(U) - F(U_quiet), see "Stage B additions" in the header comment.  By
  // default the quiet state is the initial state.
  bool subtract_equilibrium = false;
  // ---- stage B -------------------------------------------------------------------
  // Point-mass gravity: GM [m^3 s^-2] of a mass at the origin; 0 disables
  // gravity and keeps the stage A energy variable.  Spherical mesh only.
  double gm_m3_s2 = 0.0;
  // Prescribed heating: the problem's HeatingW is added to the energy rate.
  bool heating = false;
  // Full transport or matched radial columns (v3 §2).
  MeridianTransport transport = MeridianTransport::full;
  // Gauss points per direction for the cell integrals of the initial and of
  // the quiet state: 3 (the stage A rule) or 5.
  int quadrature_points = 3;
  // A second ledger over the fixed sector made of the first `sector_cells`
  // angular cells (whole cells from theta_min; 0: none).  §16.
  int sector_cells = 0;
  // Independent audit of the boundary transfers (amps_mhd/meridian_audit.hpp):
  // every transfer through a boundary face is rebuilt by separate code and
  // compared entry by entry with what the cell update consumed.  It does not
  // change the update.
  bool audit_boundary = false;
  // Keeps the time-integrated face fluxes of the last accepted step
  // (MeridianSolver::LastStepFluxes; the work-form check of the energy).  It
  // does not change the update.
  bool record_step_fluxes = false;
  // TEST FIXTURE HOOK (null value -1 in every production use): the radial
  // face with this index (MeridianMesh::radial_face) uses the two-wave flux
  // and is flagged as a fallback of the face solver, so that tests can
  // exercise the fallback path of the update, of the edge voltages and of the
  // quiet counterpart.  It does not exist for boundary faces of kind inflow or
  // outflow, which solve no Riemann problem.
  std::int64_t force_two_wave_radial_face = -1;
  // ---- shock-front switch (DECISIONS.md items 34 and 35) --------------------------
  // WHY.  A strong shock that lies along the mesh is unstable with a face
  // solver that resolves the contact and the Alfven waves exactly (the
  // odd-even or carbuncle instability; Quirk 1994, Int. J. Numer. Methods
  // Fluids 18, 555): the front alternates from column to column.  The
  // two-wave flux does not have the instability.  With `pressure_jump_1`
  // the faces of the cells inside a strong shock take the two-wave flux, and
  // every other face keeps the configured solver.
  //
  // THE SENSOR is the criterion of Mignone et al. (2012, ApJS 198, 7,
  // Appendix B, eq. B1).  A cell (i, j) is marked when BOTH hold:
  //   sigma = |p(i+1,j) - p(i-1,j)| / min(p(i+1,j), p(i-1,j))
  //         + |p(i,j+1) - p(i,j-1)| / min(p(i,j+1), p(i,j-1))  >  threshold,
  //   div v < 0,
  // with p the gas pressure [Pa] of the recovered cell primitives (a
  // neighbour beyond a boundary is the ghost cell of the evaluation), and
  //   div v = [A_r(i+1,j) vr+ - A_r(i,j) vr- + A_th(i,j+1) vt+ - A_th(i,j) vt-] / V
  // [1/s], where the velocity on a face is the mean of the two cells that
  // share it, A the face areas [m^2] and V the cell volume [m^3].  sigma is
  // dimensionless; the differences are those of the two neighbours, not
  // halved.  In column mode (MeridianTransport::columns) the second term of
  // sigma and the two conical faces of the divergence are left out.  The
  // sensor has no memory: it is evaluated from the state of every stage of
  // every attempt, so a rejected attempt leaves nothing and a restart is
  // unchanged.  The quiet pass of the equilibrium-preserving mode is never
  // switched.
  //
  // THE FACE RULE.  A face takes the two-wave flux when at least one of the
  // two cells it separates is marked.  A face of an `exterior` or `copy`
  // boundary follows its one interior cell; a periodic face follows its two
  // cells.  NEVER switched: a collapsed face on the axis, a face of an
  // `inflow` or `outflow` boundary (no Riemann problem is posed there), a
  // face of a `reflect` boundary (its two sides are mirror images), and in
  // column mode every conical face (none carries a flux).
  //
  // WHAT FOLLOWS A SWITCHED FACE, by the paths that serve a fallback of the
  // face solver: an edge that touches it is rebuilt as a two-wave stencil
  // (A4; counted in compatible_hll_edges), and in the equilibrium-preserving
  // mode the face subtracts the two-wave flux of the quiet state and the edge
  // the two-wave voltage of the quiet state.  The time step is unchanged:
  // both solvers report the same bounding speeds.  A switched face is NOT a
  // fallback of the face solver: it is counted in shock_faces and reported
  // in OperatorSample::radial_switched / conical_switched, never in
  // face_fallbacks.
  //
  // With `none` (the default) the update is the one without this option, bit
  // for bit.  Refused at creation (Code::invalid_input unless stated):
  //   with pressure_jump_1  a threshold that is not finite or not positive;
  //                         the face solver "hll" (nothing to switch to);
  //                         the boundary audit on a mesh with an `exterior`,
  //                         `copy` or periodic boundary, because the audit
  //                         does not rebuild a switched boundary face
  //                         (Code::unsupported);
  //   with none             a threshold other than zero, or a test list.
  MeridianShockSwitch shock_switch = MeridianShockSwitch::none;
  // Threshold of sigma (dimensionless).  The paper's default is 5; this
  // library has none: a caller that turns the switch on states the number.
  double shock_switch_threshold = 0.0;
  // TEST FIXTURE HOOK (null in every production use): the cells with these
  // indices (MeridianMesh::cell) are marked IN PLACE OF the sensor's result,
  // so that tests can exercise the face rule, the edge rule and the quiet
  // counterpart on chosen cells.  Needs pressure_jump_1 (the threshold is
  // then unused but must still be valid).  An index that is not a cell of
  // the mesh is refused.  Like `stage_fault` it is not part of the restart
  // identity.
  std::shared_ptr<const std::vector<std::size_t>> shock_switch_test_cells;
  // Where the stresses of the POLAR geometric source, (T_pp cot(theta) -
  // T_r_theta)/r, are evaluated.  false (stage A, the default): at the
  // volume centroid of the cell.  true (the solar runs of stage B): at the
  // radius of the centroid of the cell's conical faces, from the cell value
  // and its limited radial slope.  The integral of the source carries the
  // weight r dr, like the area of a conical face, so the second choice is
  // exact for stresses linear in r; and for data that do not depend on theta
  // the source then cancels the difference of the two conical-face momentum
  // fluxes to rounding, so that spherically symmetric data stay spherically
  // symmetric (v3 §2, the null of the matched columns).  With the first
  // choice the two differ by O(dr^2) of the pressure when it varies with r.
  // DECISIONS.md item 31, reading k.
  bool polar_source_at_face_centroid = false;
  // Kinematic induction test (§12): the fluid integrals are held fixed and
  // only the magnetic fluxes evolve.
  bool freeze_fluid = false;
  MeridianFault fault = MeridianFault::none;
  // TEST FIXTURE HOOK (rejection tests of §7 and E4; null in every production
  // use).  Called once per attempt, after the second stage has been evaluated
  // into the trial arrays, with the attempt number (0 is the planned step) and
  // the attempted step [s].  Returning true rejects that attempt exactly as a
  // failed stage does (Code::retry_step, "injected fault"), so tests can check
  // atomic rejection, halving, exhaustion and the unchanged parent through the
  // real advancement path.  It cannot alter any physical value.
  std::function<bool(int, double)> stage_fault;
};

// The accepted state.
struct MeridianSolution {
  std::vector<double> mass, pr, ptheta, lz, etot;                 // per cell, index mesh.cell(i, j)
  std::array<std::vector<double>, kMeridianMaxTags> tag_mass;     // per cell, the first `tags` used
  MeridianFluxes fluxes;                                          // Wb
  double time_s = 0.0;
  std::uint64_t generation = 0;  // number of accepted steps
};

// Cell primitives recovered from a solution (for analysis and output).
struct MeridianPrimitives {
  std::vector<double> rho, p, v_r, v_theta, omega, B_r, B_theta, beta;  // per cell
  // omega = v_phi / R [rad/s] and beta = B_phi / R [T/m] are the regular
  // variables; the values at the centroid are omega <R> and beta <R>.
  std::array<std::vector<double>, kMeridianMaxTags> fraction;
};

struct MeridianCounters {
  std::uint64_t steps = 0;                 // accepted steps
  std::uint64_t halvings = 0;              // rejected attempts (each halves dt), counted when rejected
  std::string last_rejection;              // reason of the last rejected attempt ("" if none)
  std::uint64_t face_solves = 0;           // Riemann problems of accepted steps
  std::uint64_t face_fallbacks = 0;        // of those, flagged substitutes (HLLD -> HLL)
  std::uint64_t degenerate_limits = 0;     // documented analytic limits used
  std::uint64_t compatible_hll_edges = 0;  // edges rebuilt with two-wave coefficients (A4)
  // Shock-front switch (MeridianOptions::shock_switch): cells the sensor
  // marked and faces that took the two-wave flux for that reason, summed
  // over the two stage evaluations of every accepted step.  Both stay zero
  // without the switch.  A switched face is not a face_fallback.
  std::uint64_t shock_cells = 0;
  std::uint64_t shock_faces = 0;
  std::uint64_t slope_reductions = 0;      // cells whose slopes were dropped for positivity
  double min_rho = 0.0, min_p = 0.0;       // smallest accepted cell values
  double min_internal_fraction = 1.0;      // smallest internal / total energy of a cell
  // Largest |signed flux sum| / (sum of |face flux|) of a cell after any
  // step: the "local fraction" of proposal section 11.  It is reported and
  // not gated: in a cell that a compact field has left, the remaining fluxes
  // are rounding residue of earlier values and the fraction is of order one.
  double max_flux_imbalance = 0.0;
  // Largest drift of a cell's signed flux sum after any step, by the
  // normalization of proposal section 11: |sum now - sum at the start| over
  // the local scale, which is the cell's initial sum of |face flux| plus the
  // cumulative absolute time-integrated voltage of its four edges, each
  // counted twice (every edge enters two faces of the cell).  A cell whose
  // local scale is exactly zero must have an exactly unchanged sum; if it
  // does not, the value 1 is recorded (the largest possible ratio).  A change
  // below the smallest normal binary64 number (2.2e-308, read as Wb) is
  // counted as zero: subnormal numbers carry no relative precision.
  // DECISIONS.md item 26.
  double max_flux_drift = 0.0;
  double last_dt_s = 0.0;
};

// One line of the conservation ledger (compensated sums).  The scheme's
// algebraic identity is
//   current = initial + boundary + source + equilibrium,
// and `residual` is the difference, to be compared with `scale`, the sum of
// the absolute operands.  The operands are the individual terms that the
// update adds: the integral of every cell at the start and now, the
// time-integrated flux through every non-axis boundary face, the
// time-integrated source of every cell and the time-integrated subtracted
// rate of every cell, each with its Runge-Kutta weight and taken by absolute
// value before it is summed.  A term that vanishes in total by symmetry (the
// polar momentum of a state that is symmetric about the equator) therefore
// keeps a scale of the size of its operands.  Until 20 December 2026 the
// scale summed the absolute values of the totals and of each step's net
// increment, which collapses to rounding level for such a term
// (DECISIONS.md item 25).
//
// Stage B: two ledgers exist (design A, N11).  The EFFECTIVE ledger
// (MeridianSolver::Ledger) books what the update applied: `boundary` is the
// effective boundary flux (live minus quiet counterpart, plus the reference
// mass flux for mass; the donor fraction times the effective mass flux for a
// tag), `source` the applied sources, and `equilibrium` is zero by
// construction (a nonzero value is an error).  The RAW ledger
// (MeridianSolver::RawLedger) books the unsubtracted operator: `boundary` and
// `source` are those of the live state alone (the source includes the
// heating), and `equilibrium` is the correction term, the time integral of
// (applied rate - unsubtracted rate) summed over the cells.  Without
// subtraction the two ledgers coincide.  A tag has only the effective form:
// its raw line repeats the effective one.
struct MeridianLedgerLine {
  double initial = 0.0, current = 0.0;
  double boundary = 0.0;     // time-integrated inflow through non-axis boundaries
  double source = 0.0;       // time-integrated sources (geometric, gravity, heating)
  double equilibrium = 0.0;  // effective ledger: zero; raw ledger: the correction term
  double residual = 0.0, scale = 0.0;
};
struct MeridianLedger {
  MeridianLedgerLine mass, pr, ptheta, lz, etot, flux_phi;
  std::array<MeridianLedgerLine, kMeridianMaxTags> tag;
};

// Number of ledger quantities: mass, radial and polar momentum, axial angular
// momentum, energy, toroidal flux, then the tags.
constexpr int kMeridianLedgerQuantities = 6 + kMeridianMaxTags;

// Time-integrated inflow through each of the four boundaries, per ledger
// quantity in the order above (mass [kg], momenta [kg m/s], angular momentum
// [kg m^2/s], energy [J], toroidal flux [Wb], tags [kg]).  `effective` is
// what the update applied, `raw` the flux of the live state alone (for the
// energy both include the potential flux when gravity is on).  Sides: 0 inner
// (r_min), 1 outer (r_max), 2 lower (theta_min), 3 upper (theta_max).
// `heating_J` is the time integral of the prescribed heating over the domain,
// booked whether or not it is applied (it drops out of the subtracted mode).
struct MeridianBoundaryTotals {
  std::array<std::array<double, kMeridianLedgerQuantities>, 4> effective{}, raw{};
  double heating_J = 0.0;
};

// Time-integrated face transfers of the last accepted step (stage weights
// 1/2, 1/2), toward +r on radial faces and +theta on conical faces, indexed
// like the mesh's faces.  Filled when MeridianOptions::record_step_fluxes is
// set.  `mass_*` is the mass flux the update applied [kg] (the effective flux
// in the subtracted mode); `reference_mass_*` the part of it that is the
// problem's reference flux [kg] (zero without subtraction); `fluid_energy_*`
// the applied flux of the fluid and magnetic energy WITHOUT the potential
// part [J] (live minus quiet counterpart in the subtracted mode);
// `heating_J` the heating applied to each cell [J] (zero in the subtracted
// mode).  With the cell and face potential moments these give the work form
// of the energy update (design A, N11).  For a cell i, with every flux taken
// outward through the faces f of the cell,
//   change of the recovered fluid energy (stored_i - M_i Phi_i)
//     = - sum_f fluid_energy_f
//       - sum_f (mass_f - reference_mass_f) (Phi_f - Phi_i)
//       + heating_i,
// which is the potential flux of the faces rewritten as work; it holds
// because the reference flux has zero divergence.  The solver applies the
// flux form; a test evaluates this form independently.
struct MeridianStepFluxes {
  double dt_s = 0.0;
  std::uint64_t generation = 0;  // generation of the state the step produced
  std::vector<double> mass_r, mass_theta;
  std::vector<double> reference_mass_r, reference_mass_theta;
  std::vector<double> fluid_energy_r, fluid_energy_theta;
  std::vector<double> heating_J;
};

// Result of the boundary audit (amps_mhd/meridian_audit.hpp), per ledger
// quantity.  An entry is one quantity through one boundary face at one stage
// of one accepted step.  `mismatch` is the sum over all entries of
// |applied - expected| times the stage weight, `expected_abs` the same sum of
// |expected|, and `aggregate` the accumulated |sum of expected entries of a
// step - boundary increment of the effective ledger|.
struct MeridianAuditReport {
  bool enabled = false;
  std::uint64_t entries = 0;  // entries compared (all quantities)
  std::array<double, kMeridianLedgerQuantities> mismatch{}, expected_abs{}, aggregate{};
  // The same weighted sum over the entries of the absolute OPERANDS of each
  // rebuilt transfer: |live| + |quiet counterpart| + |reference| + |potential
  // part|.  A diagnostic without a gate: in the equilibrium-preserving mode a
  // transfer is a difference of large numbers, so `expected_abs` can be
  // arbitrarily small where the boundary state is quiet to rounding, while
  // the rounding of the difference scales with this sum.
  std::array<double, kMeridianLedgerQuantities> operand_abs{};
  // The largest single discrepancy seen, with where it occurred: |applied -
  // expected| of one entry divided by the largest |expected| of the same
  // quantity among the boundary entries of the same stage (dimensionless; the
  // largest binary64 number if that reference magnitude is zero).
  double worst = 0.0;
  std::uint64_t worst_generation = 0;
  int worst_stage = 0, worst_side = 0, worst_index = 0, worst_quantity = 0;
};

// The complete accepted generation (C5, "Durable restart"): everything a new
// solver object needs to continue the run bit for bit.  It is taken only from
// an accepted step; a rejected candidate never appears in it, but its reason
// is kept in `counters.last_rejection`.
//
// The identity block is compared field by field on Restore: a changed mesh,
// physical parameter, boundary kind, scheme option or problem is refused
// (Code::generation_conflict).  The stored equilibrium operator is not part
// of the snapshot: it is rebuilt from the problem's data at `start_s`, which
// is a pure function of the identity.
//
// Bytes on disk and the integrity digest are the business of
// amps_mhd/meridian_restart.hpp; this structure is the in-memory form.
struct MeridianRestart {
  // ---- identity ------------------------------------------------------------
  bool spherical = true;
  std::vector<double> r_face_m, theta_face_rad;  // every face coordinate, bit for bit
  std::string problem;                           // MeridianProblem::Name()
  std::string face_solver;                       // registered name of the face solver
  double gamma = 0.0, mu0 = 0.0;
  int order = 0, max_halvings = 0, tags = 0;
  double cfl = 0.0;
  int inner = 0, outer = 0, lower = 0, upper = 0;  // MeridianBoundary as integers
  bool subtract_equilibrium = false, freeze_fluid = false;
  int fault = 0;                                 // MeridianFault as an integer
  double start_s = 0.0;                          // start time of the run
  // Stage B identity.  `energy_convention` names the stored energy: 0 the
  // fluid energy E (no gravity), 1 the combined energy E + rho Phi.  The cell
  // potential moments [J/kg] are recorded and compared bit for bit, as are the
  // totals of the quiet state: a record made with another convention, another
  // potential or another quiet state is refused.
  double gm_m3_s2 = 0.0;
  int energy_convention = 0;
  bool heating = false;
  int transport = 0;                             // MeridianTransport as an integer
  int quadrature_points = 3;
  int sector_cells = 0;
  bool audit_boundary = false;
  std::int64_t force_two_wave_radial_face = -1;
  bool polar_source_at_face_centroid = false;
  // Shock-front switch: MeridianShockSwitch as an integer and its threshold.
  // Both zero without the switch.  The test list is not part of the identity.
  int shock_switch = 0;
  double shock_switch_threshold = 0.0;
  std::string quiet;                             // MeridianProblem::QuietName()
  std::vector<double> potential_cell_J_kg;       // one value per radial cell (empty without gravity)
  std::array<double, kMeridianLedgerQuantities> quiet_total{};
  // ---- accepted state --------------------------------------------------------
  MeridianSolution solution;                     // integrals, fluxes, unrounded clock, generation
  // Ledger accumulators (sum, compensation, absolute scale) and the initial
  // totals.  `boundary`, `source` and `equilibrium` belong to the effective
  // ledger; `raw_boundary`, `raw_source` and `correction` to the raw one.
  std::array<std::array<double, 3>, kMeridianLedgerQuantities> boundary{}, source{}, equilibrium{};
  std::array<std::array<double, 3>, kMeridianLedgerQuantities> raw_boundary{}, raw_source{}, correction{};
  // The same for the fixed sector (effective ledger of the sector).
  std::array<std::array<double, 3>, kMeridianLedgerQuantities> sector_boundary{}, sector_source{};
  std::array<double, kMeridianLedgerQuantities> sector_initial_total{};
  // Per-side boundary totals (effective, raw), the heating integral and the
  // accumulators of the boundary audit.
  std::array<std::array<std::array<double, 3>, kMeridianLedgerQuantities>, 4> side_effective{}, side_raw{};
  std::array<double, 3> heating_acc{};
  std::array<std::array<double, 3>, kMeridianLedgerQuantities> audit_mismatch{}, audit_expected{}, audit_aggregate{};
  std::array<std::array<double, 3>, kMeridianLedgerQuantities> audit_operand{};
  std::uint64_t audit_entries = 0;
  double audit_worst = 0.0;
  std::uint64_t audit_worst_generation = 0;
  std::array<int, 4> audit_worst_where{};        // stage, side, index, quantity
  std::array<double, kMeridianLedgerQuantities> initial_total{};
  // Scale of the constrained-transport drift (proposal section 11): for every
  // edge, the sum over the accepted steps of the absolute time-integrated
  // voltage, 0.5 dt (|V_stage1| + |V_stage2|) [Wb].
  std::vector<double> edge_abs_Wb;
  MeridianCounters counters;                     // includes the rejection history
};

class MeridianSolver {
 public:
  // Builds the initial state from the problem at `start_s`: cell integrals by
  // Gauss quadrature in the volume coordinates with
  // MeridianOptions::quadrature_points points per direction (3 or 5), face
  // fluxes from corner values of the flux function, the toroidal flux by
  // quadrature, and the
  // total energy from the mean pressure and the discrete kinetic and magnetic
  // energies (so that recovery returns that pressure).  Refuses inadmissible
  // data, boundary kinds that do not fit the mesh, and a flux function that
  // varies along the axis.
  //
  // `layout` cuts the mesh into pieces (amps_mhd/meridian_layout.hpp;
  // EXPERIMENTAL, PARALLELIZATION_PROPOSAL_v1.md steps MP2a to MP3;
  // DECISIONS.md items 71, 75 and 79), in radius, in angle or in both.
  // Without it the solver has one piece, which is the solver that every formal
  // run uses.  The state, the counters, the errors and all arrays that the
  // calls below return have the bits of the solver in one piece; the
  // accumulated boundary, source and correction terms of the ledgers may
  // differ in their last digits.  Refused: a layout made for another mesh size
  // (Code::invalid_input), and a cut of a direction whose boundaries are
  // periodic (Code::unsupported).
  //
  // `processes` are the processes that share the solver
  // (amps_mhd/process_group.hpp).  Without them all pieces live in this
  // process and are advanced one after the other: a cut mesh is not faster.
  // With them, piece n of the layout lives in process n, and the pieces are
  // advanced at the same time.  See "Several processes" below.
  static Result<MeridianSolver> Create(MeridianMesh mesh, std::shared_ptr<const MeridianProblem> problem,
                                       MeridianOptions options, double start_s, const MeridianLayout& layout = MeridianLayout(),
                                       std::shared_ptr<ProcessGroup> processes = nullptr);
  // ---- several processes ---------------------------------------------------------
  // A solver made with a group of processes is one solver, of which every
  // process holds a part.
  //
  // * Creation, restoring, every call that steps, and the calls marked
  //   COLLECTIVE below are made by all processes of the group, in the same
  //   order and with the same arguments.  Mesh, options, start time, layout and
  //   target times are compared; a difference is refused on every process with
  //   Code::invalid_input.  The problems must be the same functions: their
  //   names are compared, their values cannot be.  The lockstep calls compare
  //   which solvers they are given as well.  What no comparison can find is a
  //   call that one process does not make, or a lockstep call that has an
  //   empty list, or a first solver that is null or of another group, on one
  //   process only: the others then wait.
  // * Every call returns the same Status on every process.  A failure is the
  //   one that the solver in one piece reports: code, index and text.
  // * There may be more processes than pieces.  A process without a piece
  //   takes part in every collective call and holds no arrays.  Fewer
  //   processes than pieces are refused.
  // * Calls that are not marked are answered by each process for itself.  They
  //   have the same answer everywhere, but for solution(), quiet_solution()
  //   and heating_W(), which return what this process holds.
  // * What a call marked ROOT returns, only process 0 receives.  On the others
  //   it returns Code::unsupported, "on the root process only".
  // * Several solvers may share one group (lockstep).
  // * The solver keeps the group alive.  It sends no message when it ends,
  //   unless it is the last owner of the group, whose end is collective
  //   (amps_mhd/mpi_process_group.hpp).
  // * An exception (memory that is not there) leaves this process out of step
  //   with the others, which wait for it.  The application has to end them all,
  //   e.g. by MPI_Abort.
  //
  // Without a group nothing of this applies: every call is answered at once
  // and for the whole mesh.
  //
  // With or without a group, one thread at a time uses a solver.  That holds
  // for the const calls too: several of them keep what they form.
  const std::shared_ptr<ProcessGroup>& processes() const;

  ~MeridianSolver();
  MeridianSolver(MeridianSolver&&) noexcept;
  MeridianSolver& operator=(MeridianSolver&&) noexcept;

  // Advances to exactly `time_s` (not earlier than now).  On an error the
  // last accepted state is kept: Code::exhausted after `max_halvings`
  // rejected attempts of one step, the original code for invalid input.
  Status AdvanceTo(double time_s);
  // One step of at most `dt_max_s` (and at most the CFL bound).
  Status Step(double dt_max_s);
  // One step toward `time_s` (later than now): at most the CFL bound, and
  // exactly onto `time_s` when that is within reach.  AdvanceTo is a loop of
  // this call; a caller that needs the state after every accepted step (a
  // time-integrated diagnostic) uses it directly.
  Status StepToward(double time_s);

  // ---- lockstep (v3 §2: matched columns) ----------------------------------------
  // One step of several solver objects with the common smallest time step:
  // every arm plans its own bound, the smallest is tried by all, and if any
  // arm rejects the attempt all arms discard it and retry with half the step
  // (each arm counts the rejection).  All arms must stand at the same time
  // and have the same layout and the same processes.
  // `land_s` as in StepToward: the step lands exactly on it when it is within
  // reach.  On an error no arm has advanced.
  static Status StepLockstep(const std::vector<MeridianSolver*>& arms, double land_s);
  // AdvanceTo for several arms in lockstep.
  static Status AdvanceLockstep(const std::vector<MeridianSolver*>& arms, double time_s);

  const MeridianMesh& mesh() const;
  const MeridianOptions& options() const;
  const MeridianLayout& layout() const;
  // The time of the accepted state [s] and the number of accepted steps that
  // led to it.
  double time_s() const;
  std::uint64_t generation() const;
  // The accepted state that this process holds: without a group, that of the
  // whole mesh.  With one piece the reference is to the solver's own state and
  // follows it from step to step.  With several pieces it is to a copy that
  // this call brings up to date: call it again after a step.
  // With a group it is the state of this process's piece, whose cells are
  // those of layout() at the number of the process: its arrays have the shapes
  // of a mesh of that size, and the fluxes of a seam are held by both pieces.
  // A process without a piece holds empty arrays; the clock is right there too.
  const MeridianSolution& solution() const;
  // The accepted state of the whole mesh.  COLLECTIVE, ROOT.  The pointer is
  // never null and holds until the next step or the end of the solver.
  // Without a group it is solution().
  Result<const MeridianSolution*> WholeSolution() const;
  const MeridianCounters& counters() const;
  // The effective ledger: what the update applied (see MeridianLedgerLine).
  // The ledgers are COLLECTIVE (they sum over the cells of the whole mesh),
  // and every process receives them.
  MeridianLedger Ledger() const;
  // The raw ledger: the unsubtracted operator plus the correction term.
  MeridianLedger RawLedger() const;
  // The effective ledger of the fixed sector (MeridianOptions::sector_cells);
  // its boundary term includes the conical face that closes the sector.
  // Code::unsupported when no sector was requested.
  Result<MeridianLedger> SectorLedger() const;
  // Time-integrated boundary inflow per side and the heating integral.
  MeridianBoundaryTotals BoundaryTotals() const;
  // The quiet state (cell integrals and magnetic fluxes).  Equal to the
  // initial state when the problem supplies no separate quiet state.
  const MeridianSolution& quiet_solution() const;
  // Potential moments [J/kg]: the exact volume mean of -GM/r over the cells of
  // radial index i, and the exact area means over a radial face and over the
  // conical faces of radial index i.  All zero without gravity.
  double cell_potential_J_kg(int i) const;
  double radial_face_potential_J_kg(int i_face) const;
  double conical_face_potential_J_kg(int i) const;
  // Integral of the prescribed heating over each cell [W] that this process
  // holds, as solution() does (empty when MeridianOptions::heating is off);
  // and over each cell of the whole mesh: ROOT, without a message (the root
  // has it since the creation of the solver).
  const std::vector<double>& heating_W() const;
  Result<const std::vector<double>*> WholeHeating_W() const;
  // Face transfers of the last accepted step (MeridianOptions::
  // record_step_fluxes); Code::unsupported when not recorded.
  // COLLECTIVE, ROOT.
  Result<MeridianStepFluxes> LastStepFluxes() const;
  // The boundary audit so far (MeridianOptions::audit_boundary).
  MeridianAuditReport AuditReport() const;
  Result<MeridianPrimitives> Primitives() const;         // of the accepted state; COLLECTIVE, ROOT
  FluxImbalance Imbalance() const;                       // of the accepted fluxes; COLLECTIVE
  // The spatial operator of the accepted state: rates of change of the five
  // fluid integrals per cell and the edge voltages [V] (for the unsubtracted
  // residual test of §11 and for diagnostics).  Equilibrium subtraction is
  // not applied to the rates, the voltages or the five face fluxes; the
  // applied mass and tag fluxes are given apart, at the end.
  struct OperatorSample {
    std::vector<double> dmass, dpr, dptheta, dlz, detot;  // per cell, per second
    std::vector<double> emf_V;                            // per edge
    std::vector<double> dflux_phi;                        // per cell, Wb/s
    double dt_cfl_s = 0.0;                                // cfl * min 2V / sum(A alpha)
    // Per face (index mesh.radial_face / mesh.conical_face), for the
    // degeneracy replay of §7 and for diagnostics: the face-integrated
    // fluxes toward +r (+theta) of mass [kg/s], radial momentum, polar
    // momentum [N], axial angular momentum [N m] and energy [W], in this
    // order (the energy of fluid and field: with gravity the potential part,
    // the face potential times the mass flux, is not included); the flux
    // density of B_phi across the face as its mean along
    // the meridian trace of the face [T m/s] (the face solver's value times
    // line / rms of the lever arms, DECISIONS.md item 27; times the meridian
    // length it is the face's share of d(toroidal flux)/dt); and what the
    // face solver reported: its Branch, its FallbackReason (both as
    // integers) and whether a documented analytic limit was used.  A
    // collapsed axis face carries zeros and Branch::unclassified.
    std::array<std::vector<double>, 5> radial_flux, conical_flux;
    std::vector<double> radial_induction_phi, conical_induction_phi;
    std::vector<std::uint8_t> radial_branch, conical_branch;
    std::vector<std::uint8_t> radial_fallback, conical_fallback;
    std::vector<std::uint8_t> radial_degenerate, conical_degenerate;
    // Shock-front switch (MeridianOptions::shock_switch), of this
    // evaluation: per cell (index mesh.cell) 1 where the cell is marked, and
    // per face 1 where the face took the two-wave flux because a cell it
    // separates is marked.  All zero without the switch.  A switched face
    // has no entry in radial_fallback / conical_fallback: those report what
    // the face solver itself did.
    std::vector<std::uint8_t> shock_cell;
    std::vector<std::uint8_t> radial_switched, conical_switched;
    // What the update applies to the mass and to the tags (stage B): the
    // effective mass flux of every face [kg/s], which is the flux above
    // minus its quiet counterpart plus the reference flux in the
    // equilibrium-preserving mode and the flux above otherwise; and the flux
    // of every tag [kg/s], the fraction of the donor side chosen by the sign
    // of the effective mass flux, times that flux.
    std::vector<double> radial_effective_mass, conical_effective_mass;
    std::array<std::vector<double>, kMeridianMaxTags> radial_tag_flux, conical_tag_flux;
  };
  Result<OperatorSample> SampleOperator() const;         // COLLECTIVE, ROOT

  // ---- restart (C5) ----------------------------------------------------------
  // The complete accepted generation of this run, for the whole mesh.
  // COLLECTIVE, ROOT: on another process the record is empty (made by
  // MeridianRestart()), and WriteRestartPayload refuses it.
  MeridianRestart Snapshot() const;
  // A solver that continues the run of `snapshot`.  `mesh`, `problem` and
  // `options` must be the ones of the original run: every identity field is
  // compared and a difference is refused with Code::generation_conflict.
  // Arrays of the wrong size, a non-finite clock or an inadmissible state are
  // refused with Code::corrupt.  With identical inputs the continued run is
  // bitwise identical to the uninterrupted one (one process, fixed order of
  // operations).  The test hook `stage_fault` is not part of the identity.
  // Neither is the layout: a snapshot holds the whole mesh, and a run may be
  // continued with another `layout`, on another number of `processes`, than
  // the one that wrote it.  Its state is then the uninterrupted one bit for
  // bit; its ledgers are, up to their last digits.
  // With `processes` the call is collective, and the record is the one that
  // the root passes; what the others pass is not read.
  static Result<MeridianSolver> Restore(MeridianMesh mesh, std::shared_ptr<const MeridianProblem> problem,
                                        MeridianOptions options, const MeridianRestart& snapshot,
                                        const MeridianLayout& layout = MeridianLayout(),
                                        std::shared_ptr<ProcessGroup> processes = nullptr);

 private:
  struct Impl;
  explicit MeridianSolver(std::unique_ptr<Impl> impl);
  std::unique_ptr<Impl> impl_;
};

}  // namespace AMPS::MHD
