// amps_mhd/face_solver.hpp
//
// Extensible face-solver interface: approximate Riemann solvers are objects
// selected by name, not branches of a hard-wired switch.  The owner's
// instruction of 18 December 2026 reads "do not hardwire the Riemann solver --
// the design should allow adding other solvers in the future".
//
// Division of labour
//   SolveFace (riemann.hpp) is the single front end that every caller uses:
//   the planar column, the moving-wall boundary, the tests and any future
//   application.  The front end
//     1. validates the request (solver present; gamma finite and > 1; mu0
//        finite and > 0; both states admissible; normal field and face speed
//        finite);
//     2. reduces it to a STATIONARY face in the face rest frame, with the
//        magnetic field in Heaviside units b = B / sqrt(mu0) (units sqrt(Pa));
//     3. calls FaceSolver::Solve on that reduced problem;
//     4. checks the answer (finite flux, finite ordered outer speeds);
//     5. maps the face-frame flux back to the inertial flux through the
//        MOVING face, G = F(U) - w U (Galilean transform, proposal A3), and
//        converts the induction flux to SI.
//   A FaceSolver therefore implements only the Riemann problem of a
//   stationary face.  It never sees SI field units, the face speed or the
//   grid.  Galilean covariance, the moving-wall mirror state (SolveMovingWall),
//   unit conversion and input validation are implemented once, in the front
//   end, and hold for every solver.
//
// Adding a solver
//   1. Derive a class from FaceSolver and implement Name(), Description() and
//      Solve().  The helpers below (exact physical flux, conserved vector,
//      fast speed, Davis bounds and the HLL fan) are available, so a new HLL-
//      family solver needs only its own intermediate states.
//   2. Either pass a std::shared_ptr to it directly (SolverOptions::solver,
//      PlanarConfig::solver), or register it under its name with
//      FaceSolverRegistry::Global().Register(...).  Register before any
//      configuration is parsed: the `solver=` key of amhd-run accepts exactly
//      the names registered when its schema is built.
//   3. tests/test_solver_registry.cpp runs the generic solver contract
//      (consistency, mirror symmetry, finiteness, uniform-state preservation
//      in the column) on EVERY registered solver.  A built-in solver is
//      therefore tested as soon as it is registered in BuiltinFaceSolvers().
//      Solver-specific closed forms belong in a test of their own, as for HLL
//      and HLLD in tests/test_face_kernel.cpp.
//   Built-in solvers: "hll" (Harten, Lax & van Leer 1983, Davis bounds) and
//   "hlld" (Miyoshi & Kusano 2005, JCP 208, 315).  The default is "hlld".
//
// Contract of FaceSolver::Solve
//   Input, guaranteed by the front end: both states admissible (rho > 0,
//     p > 0, every component finite); bn finite; gamma finite and > 1.
//   Output on success:
//     * flux: finite 7-component face-frame flux, component order below.
//       Consistency is required: for equal states the flux is the exact
//       physical flux F(U) to rounding (checked for every registered solver).
//     * S_left <= S_right: finite outer signal speeds of the fan in the face
//       frame, m/s; they must bound every wave the solver's flux represents.
//       max(|S_left|, |S_right|) is the face signal speed that the column
//       uses to RE-CHECK each stage against the forward-Euler admissibility
//       limit (stage Courant number), and the round-off scale of the wall
//       boundary.  The planned timestep itself comes from the states
//       (proposal §7), so an underestimate here is caught only by that
//       re-check: never report speeds smaller than the fan's.
//     * S_contact: finite; the solver's contact speed, or 0 if it has none.
//     * branch: which part of the fan supplied the flux; Branch::unclassified
//       if the solver does not classify.
//     * fallback: FallbackReason::none, or the reason the solver answered
//       with its DOCUMENTED substitute flux (HLLD -> HLL).  A substitution
//       must never be silent; the column counts it with its first location.
//     * degenerate_limit: true if a documented analytic limit was used.
//   Failure: return an Error.  Code::nonphysical means the problem has no
//     admissible answer from this solver (the column turns it into a halved
//     and retried step); Code::singular for a vanished denominator without
//     a documented limit.  Never floor, clip or otherwise repair a state.
//   Thread safety: Solve is const and must be reentrant (no mutable state,
//     no hidden caches).  Solvers are shared as shared_ptr<const FaceSolver>.
#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// Which part of the wave fan supplied the flux.  Exact branch reporting is
// required by the §7 degeneracy exercise.  The HLL and HLLD branches are
// listed explicitly; a solver with a different fan structure reports the
// exterior branches where they apply and `unclassified` otherwise.
enum class Branch : std::uint8_t {
  left_exterior = 0,    // S_L >= 0: upwind left state
  hll_fan = 1,          // HLL single intermediate state
  left_star = 2,        // HLLD U*_L  (S_L < 0 <= S*_L)
  left_double_star = 3, // HLLD U**_L (S*_L < 0 <= S_M)
  right_double_star = 4,// HLLD U**_R (S_M < 0 <= S*_R)
  right_star = 5,       // HLLD U*_R  (S*_R < 0 < S_R)
  right_exterior = 6,   // S_R <= 0: upwind right state
  zero_bn_left_star = 7,  // HLLD with Bn == 0, U*_L (S_L < 0 <= S_M)
  zero_bn_right_star = 8, // HLLD with Bn == 0, U*_R (S_M < 0 < S_R)
  unclassified = 9        // a solver that does not classify its fan
};
constexpr int kBranchCount = 10;
const char* BranchName(Branch b);

// Reason a solver answered with its documented substitute flux.  The first
// five reasons are those of HLLD (substitute: HLL with the same bounds).
// `other` is reserved for a future solver whose reason is none of these;
// such a solver must document its reason in Description().
enum class FallbackReason : std::uint8_t {
  none = 0,
  singular_contact = 1,   // A_R - A_L ~ 0 (S_M undefined)
  unordered_waves = 2,    // S_L <= S*_L <= S_M <= S*_R <= S_R violated
  nonpositive_star = 3,   // rho* <= 0 or star gas pressure <= 0
  nonfinite = 4,          // non-finite intermediate quantity
  pressure_mismatch = 5,  // two evaluations of P* disagree beyond tolerance
  other = 6               // solver-specific documented substitution
};
constexpr int kFallbackReasonCount = 7;
const char* FallbackName(FallbackReason r);

// ---------------------------------------------------------------------------
// The reduced (stationary, Heaviside) face problem
// ---------------------------------------------------------------------------

// Face-rest-frame state.  Components along the face frame (n, t1, t2); the
// field is in Heaviside units b = B / sqrt(mu0), so magnetic pressure is b^2/2.
struct FaceFrameState {
  double rho = 0.0;   // mass density, kg m^-3
  double u = 0.0;     // normal velocity relative to the face, m s^-1
  double v1 = 0.0;    // tangential velocity along t1, m s^-1
  double v2 = 0.0;    // tangential velocity along t2, m s^-1
  double p = 0.0;     // gas pressure, Pa
  double b1 = 0.0;    // tangential field along t1, sqrt(Pa)
  double b2 = 0.0;    // tangential field along t2, sqrt(Pa)
};

// Face-frame conserved or flux vector.  Component order:
//   0 rho, 1 m_n, 2 m_t1, 3 m_t2, 4 E, 5 b_t1, 6 b_t2.
// Units of a conserved vector: kg m^-3, kg m^-2 s^-1 (x3), J m^-3, sqrt(Pa)
// (x2); a flux vector carries one extra factor m s^-1.
using FaceFrameVector = std::array<double, 7>;

struct FaceFrameProblem {
  FaceFrameState minus;   // state on the -n side
  FaceFrameState plus;    // state on the +n side
  double bn = 0.0;        // shared normal field, sqrt(Pa)
  double gamma = 5.0 / 3.0;
};

// Upwind constrained-transport (UCT) coefficients of a face fan (proposal
// draft 3.1, §6 and A4; Mignone & Del Zanna 2021, J. Comput. Phys. 424,
// 109748, their flux form for a tangential field component).
//
// For either tangential component c the face-frame induction flux of a fan
// can be written
//
//   F[b_c] = a_minus F_minus + a_plus F_plus - (d_plus b_c,plus - d_minus b_c,minus),
//   F_side = u_side b_c,side - bn v_c,side,          a_minus + a_plus = 1,
//
// with dimensionless upwind weights a and dissipation speeds d [m/s] that
// depend only on the normal structure of the fan (wave speeds, densities,
// normal field), not on the tangential data.  A shared edge voltage is built
// from these coefficients (amps_mhd/meridian_solver.hpp), so that in a
// one-dimensional limit the edge voltage equals the face flux of the same
// fan, including its sign and its dissipation.
//
// Contract for a solver:
//  * A solver that sets `provided` guarantees the identity above for its own
//    flux components 5 and 6, to rounding, in every branch it returns.
//  * A solver that leaves `provided` false gets the two-wave (HLL) values of
//    its outer speeds from SolveFace.  That is conservative and keeps the
//    divergence constraint, but the edge voltage then carries HLL dissipation
//    even where the solver's face flux is sharper.
// The coefficients refer to the face frame (normal velocities relative to
// the face).  The meridian mesh is static, so that is the inertial frame.
struct UctCoefficients {
  double a_minus = 0.5;  // weight of the -n side, 1
  double a_plus = 0.5;   // weight of the +n side, 1
  double d_minus = 0.0;  // dissipation speed multiplying the -n side field, m s^-1
  double d_plus = 0.0;   // dissipation speed multiplying the +n side field, m s^-1
  bool provided = false; // set by the solver that computed them
};

// Two-wave (HLL) coefficients for outer speeds S_left <= S_right:
//   s+ = max(0, S_right), s- = max(0, -S_left),
//   a_minus = s+/(s+ + s-), a_plus = s-/(s+ + s-), d_minus = d_plus = s+ s-/(s+ + s-).
// A fan entirely on one side gives the upwind state (a = 1 or 0, d = 0).
// Both speeds exactly zero (a static, pressureless limit that an admissible
// state cannot reach) gives the centred values a = 1/2, d = 0.
UctCoefficients HllUctCoefficients(double S_left, double S_right);

struct FaceFrameFlux {
  FaceFrameVector flux{};
  double S_left = 0.0, S_right = 0.0, S_contact = 0.0;  // m s^-1, face frame
  Branch branch = Branch::unclassified;
  FallbackReason fallback = FallbackReason::none;
  bool degenerate_limit = false;
  UctCoefficients uct;  // see UctCoefficients; `provided` false if the solver left them out
};

// ---------------------------------------------------------------------------
// Exact face-frame physics, shared by all solvers (no approximation).
// ---------------------------------------------------------------------------
// Total pressure p + (bn^2 + b_t^2)/2, Pa.
double FaceFrameTotalPressure(const FaceFrameState& s, double bn);
// Total energy density p/(gamma-1) + rho v^2/2 + (bn^2 + b_t^2)/2, J m^-3.
double FaceFrameEnergy(const FaceFrameState& s, double bn, double gamma);
FaceFrameVector FaceFrameConserved(const FaceFrameState& s, double bn, double gamma);
// Ideal-MHD flux through a stationary face (A3):
//   F = (rho u, rho u v + P n - bn b, (E + P) u - bn v.b, u b_t - bn v_t).
FaceFrameVector FaceFramePhysicalFlux(const FaceFrameState& s, double bn, double gamma);
// Fast magnetosonic speed, m s^-1.
double FaceFrameFastSpeed(const FaceFrameState& s, double bn, double gamma);

// Davis outer bounds S_L = min(u_L - c_fL, u_R - c_fR),
// S_R = max(u_L + c_fL, u_R + c_fR).  Returns Code::nonphysical
// ("singular HLL fan (S_R <= S_L)") unless both are finite and S_R > S_L.
struct WaveBounds {
  double S_left = 0.0, S_right = 0.0;
};
Result<WaveBounds> DavisBounds(const FaceFrameProblem& p);

// HLL flux for the given outer bounds (precondition: finite, S_left < S_right).
// Used by the "hll" solver, as the documented HLLD substitute, and available
// to any future HLL-family solver.
FaceFrameFlux HllFaceFrameFlux(const FaceFrameProblem& p, const WaveBounds& b);

// ---------------------------------------------------------------------------
// The solver interface
// ---------------------------------------------------------------------------
class FaceSolver {
 public:
  virtual ~FaceSolver() = default;
  // Registry key: 1 to 64 characters, starting with a lower-case letter,
  // then lower-case letters, digits, '_', '-' or '.'.  The key is a
  // configuration token (amhd-run `solver=`) and part of the test scheme
  // names "<solver><order>" (for example hlld2).
  virtual std::string Name() const = 0;
  // One line: the method, its reference and any documented substitution.
  virtual std::string Description() const = 0;
  // Solve the reduced problem; see the contract at the top of this file.
  virtual Result<FaceFrameFlux> Solve(const FaceFrameProblem& problem) const = 0;
};
using FaceSolverPtr = std::shared_ptr<const FaceSolver>;

// The built-in solvers, in registration order ("hll", "hlld").  The same
// instances are returned on every call.
std::vector<FaceSolverPtr> BuiltinFaceSolvers();
// The built-in default, "hlld".
FaceSolverPtr DefaultFaceSolver();
// True if `name` satisfies the registry key rule above.
bool IsValidFaceSolverName(const std::string& name);

// Name -> solver map.  Every registry starts with the built-ins; further
// solvers are added at run time.  All member functions are thread safe.
class FaceSolverRegistry {
 public:
  // A registry holding only the built-in solvers (tests and applications
  // that want an isolated set).
  FaceSolverRegistry();
  // The process-wide registry used by FindFaceSolver and amhd-run, created
  // with the built-ins on first use.
  static FaceSolverRegistry& Global();
  // Adds a solver under solver->Name().  Code::invalid_input for a null
  // pointer, an invalid name or a name that is already registered (a solver
  // is never silently replaced).
  Status Register(FaceSolverPtr solver);
  // Code::invalid_input for an unknown name; the message lists the
  // registered names.
  Result<FaceSolverPtr> Find(const std::string& name) const;
  // Registered names in lexicographic order.
  std::vector<std::string> Names() const;

 private:
  mutable std::mutex mutex_;
  std::map<std::string, FaceSolverPtr> solvers_;
};

// Lookup in FaceSolverRegistry::Global().
Result<FaceSolverPtr> FindFaceSolver(const std::string& name);

}  // namespace AMPS::MHD
