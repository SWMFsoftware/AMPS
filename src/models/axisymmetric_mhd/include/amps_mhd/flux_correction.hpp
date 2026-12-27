// amps_mhd/flux_correction.hpp
//
// Stage-flux corrections: optional, named plug-ins that may modify the face
// fluxes of one grid line after the face solver has produced them and before
// the conservative difference is taken.
//
// Why this is a separate interface and not a face solver
//   A FaceSolver (face_solver.hpp) sees the two states at ONE face.  Some
//   defects of shock-capturing schemes cannot be seen at one face: they are
//   properties of a group of neighbouring cells (a captured shock layer).  A
//   FluxCorrection therefore receives the whole line: every cell state and
//   every face flux.
//
// Contract of every correction (enforced for the built-in one by
// tests/test_flux_correction.cpp)
//   * Conservative.  A correction only replaces face fluxes; each interior
//     face still carries ONE flux shared by its two cells, so every domain
//     integral changes only through the two end faces.
//   * End faces are never modified (faces 0 and n).  Boundary receipts, wall
//     work and the impermeable-wall mass flux are therefore untouched.
//   * Frame independent.  The result must be covariant under a Galilean boost
//     along the line and under the reflection x -> -x.
//   * Inactive means bitwise inactive.  A face that is not corrected keeps
//     the solver's flux bit for bit.
//   * No hidden state.  Apply() is const and thread safe; the same input
//     always gives the same output.
//   * No floors and no smoothing of the state: only fluxes are changed.
//
// Selecting a correction
//   PlanarConfig::flux_correction holds a FluxCorrectionPtr; null means
//   "none" and is the default.  Corrections are looked up by name in
//   FluxCorrectionRegistry (same rules as FaceSolverRegistry).  The reserved
//   name "none" maps to the null pointer.
//
// Built-in: "shock-layer"  (jump-condition-consistent flux in captured fast
// shock layers; see the algorithm description below and
// REPAIR_INVESTIGATION.md §4.D for the defect it removes).
#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "amps_mhd/components.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// One flux (or conserved) vector in the order of components.hpp.
using LineVector = std::array<double, kComponents>;

// Read-only description of one grid line at one stage.
//   cells[i], i = 0..n-1  cell-average primitive states, LABORATORY frame,
//                         x = line direction (B.x is ignored; Bn_T is used).
//   Face f (0..n) lies between cells f-1 and f; all faces move with the same
//   speed face_speed_m_s along x.
struct FluxLine {
  const Primitive* cells = nullptr;
  int n = 0;
  double Bn_T = 0.0;            // uniform normal field, T
  double face_speed_m_s = 0.0;  // speed of every face in the laboratory frame
  double gamma = 5.0 / 3.0;
  double mu0 = kMu0;
};

// Counters filled by a correction (accumulated by the caller over stages).
// A "layer" is one group of consecutive faces treated together.
struct FluxCorrectionStats {
  std::uint64_t calls = 0;             // Apply() invocations
  std::uint64_t seed_faces = 0;        // faces that passed the compression sensor
  std::uint64_t layers_found = 0;      // layers examined
  std::uint64_t layers_corrected = 0;  // layers that received a nonzero weight
  std::uint64_t faces_corrected = 0;   // faces whose flux was changed
  // Layers left untouched, by the first reason that applied:
  std::uint64_t rejected_length = 0;           // not compact: jump outside the stencil
  std::uint64_t rejected_at_line_end = 0;      // no end cell: the layer is too close to a line end
  std::uint64_t rejected_jump_conditions = 0;  // end states violate the jump conditions
  std::uint64_t rejected_wave_family = 0;      // not a fast shock (Lax conditions)
  std::uint64_t rejected_weak = 0;             // weight zero: too weak
  std::uint64_t rejected_slow_in_grid = 0;     // (nearly) stationary relative to the faces
  std::uint64_t rejected_degenerate = 0;       // singular eigenvector or projection
  double max_weight = 0.0;             // largest weight applied (0..1)
  double max_accepted_residual = 0.0;  // largest jump-condition residual of a corrected layer
  int longest_layer_faces = 0;         // longest corrected layer
  void Add(const FluxCorrectionStats& o);
};

class FluxCorrection {
 public:
  virtual ~FluxCorrection() = default;
  // Registry key; same rule as face solvers (IsValidFluxCorrectionName).
  virtual std::string Name() const = 0;
  // One line: the method and what it changes.
  virtual std::string Description() const = 0;
  // `flux` holds line.n + 1 face fluxes in the order of components.hpp.  They
  // are the RELATIVE fluxes of LABORATORY-frame conserved quantities through
  // the moving faces, G = F(U) - face_speed U (what SolveFace returns).
  // Interior faces 1..n-1 may be modified in place; faces 0 and n must not.
  // An error rejects the stage (Code::nonphysical is mapped to a retried
  // step by the column); the built-in correction never returns one.
  virtual Status Apply(const FluxLine& line, LineVector* flux, FluxCorrectionStats* stats) const = 0;
};
using FluxCorrectionPtr = std::shared_ptr<const FluxCorrection>;

// ---------------------------------------------------------------------------
// Built-in "shock-layer" correction
// ---------------------------------------------------------------------------
// Defect removed.  Inside a captured shock the cells hold mixtures
// U(theta) = U_d + theta (U_u - U_d) of the downstream (d) and upstream (u)
// states.  When those obey the jump conditions F_u - F_d = s (U_u - U_d),
// the exact time-averaged flux through any face crossed by the shock lies on
// the line  F_d + g (F_u - F_d),  0 <= g <= 1.  The flux of a mixed state
// does not, because F is nonlinear.  The off-line part is deposited behind
// the shock (the start-up entropy wave of the frozen §10 benchmark).
//
// Premise.  The correction is valid only where the picture above holds: two
// locally uniform states joined by a compact layer.  It therefore acts on a
// shock that is compact when it is first seen (a discontinuity in the initial
// data, for example) and keeps it compact.  It does NOT convert a shock that
// already has the base scheme's profile with its oscillation train, a shock
// that is still forming from a smooth compression, or a shock next to another
// feature or to a line end: converting a developed profile releases the
// difference between the two discrete profiles as a pulse of the size of the
// original defect.
//
// Algorithm, each stage (every weight is continuous in the data):
//   1. Seeds.  A face is a seed if the normal velocity drops across it by
//      more than `seed_compression` times the mean fast speed of its cells.
//      No seed: nothing else is evaluated and no flux is touched.
//   2. Peak.  The jump of a face is a dimensionless, frame-independent sum of
//      primitive differences, each in units of the largest density, pressure
//      and fast speed within `neighbourhood_faces`.  A seed is a peak if its
//      jump exceeds that of every other face within 2 h + 1 faces
//      (h = `half_width_faces`); adjacent faces with exactly equal jump form
//      one peak.  Seeds on the flank of a larger feature are not peaks.
//   3. Compactness.  X = (jump outside the stencil) / (jump inside it), the
//      outside part summed over the neighbourhood with a tapered window.
//      Weight factor: 1 for X <= `outside_full`, falling logarithmically to
//      0 at `outside_zero`.
//   4. Layer.  The stencil: the peak and h faces on either side.
//   5. End states.  d and u are the cells `pad_cells` beyond the two ends of
//      the layer.  A layer without room for them (next to a line end) is
//      left alone.
//   6. Layer frame.  Everything below is evaluated in the frame moving with
//      the mean normal velocity of the two end states, in units of their
//      mean density and largest fast speed.  This makes every number
//      independent of the laboratory frame and of the unit system.
//   7. Jump conditions.  s, the speed of the discontinuity relative to the
//      faces, is the least-squares solution of dF = s dU in the layer frame.
//      The residual is |dF - s dU| / (c0 |dU|).  Weight factor: 1 below
//      `residual_full`, falling logarithmically to 0 at `residual_zero`.
//   8. Wave family.  Only fast shocks are treated: the Lax conditions select
//      the direction and the downstream end.  Slow and intermediate shocks,
//      contacts and rotations are left to the base scheme.
//   9. Measuring covector.  l is the left eigenvector of the fast family that
//      runs INTO the shock from its downstream side, evaluated analytically
//      at the downstream end state.  With it the layer coordinate
//      g = l.(F - F_d) / l.(F_u - F_d) obeys a scalar law whose downstream
//      end is compressive, so no tail is left behind the shock.
//  10. Correction.  F <- F + weight [F_d + g (F_u - F_d) - F] at every face
//      of the layer.  The weight is the product of the factors of steps 3
//      and 7 and of
//        strength   0 at seed_compression, 1 at twice that (largest face
//                   compression of the layer);
//        motion     0 below `min_grid_speed` (shock speed relative to the
//                   faces, in fast speeds), 1 at twice that.
//      A hard on/off switch would release a pulse of the size of the original
//      defect at every toggle, so there is none.  Two events remain discrete
//      and are rare: a layer gaining room at a line end, and a weaker shock
//      losing its peak to a stronger one within 2 h + 1 faces.
struct ShockLayerParameters {
  double seed_compression = 0.05;   // step 1, in fast speeds per face
  int half_width_faces = 2;         // steps 2 and 4: the layer is the peak +/- this many faces
  int pad_cells = 2;                // step 5: end cells this far beyond the layer
  int neighbourhood_faces = 16;     // steps 2-3: reach of the scales and of the outside sum
  // Step 3, compactness factor.  Measured with the defaults (MC + HLLD):
  // at most 0.015 for a corrected shock at every sub-cell position and mesh
  // tested; at least 0.13 for a developed base-scheme shock that moves slowly
  // through the grid.  The window sits between the two.
  double outside_full = 0.03;
  double outside_zero = 0.07;
  // Step 7, residual factor.  A corrected shock has a residual of 1e-4 to
  // 1e-3; the window is far above it.
  double residual_full = 1e-2;
  double residual_zero = 1e-1;
  double min_grid_speed = 1e-2;     // step 10, motion factor
  // Empty string if the set is usable, otherwise the reason.
  std::string Validate() const;
};

// The built-in instance uses the default parameters, which are frozen.  A
// variant with other parameters (parameter studies, other applications) is
// created here under a different name; registering it is the caller's choice.
// Code::invalid_input for an invalid name, the reserved names "none" and
// "shock-layer", or unusable parameters.
Result<FluxCorrectionPtr> MakeShockLayerCorrection(const std::string& name,
                                                   const ShockLayerParameters& parameters);

// Closed-form pieces of the shock-layer correction, exposed so that the tests
// can check each against an independent evaluation.
namespace ShockLayer {
// Conserved densities of `q` with the normal field Bn (components.hpp order).
LineVector ConservedDensities(const Primitive& q, double Bn, double gamma, double mu0);
// Exact ideal-MHD flux of the conserved quantities of `q` through a face
// moving with `face_speed` along x:  F(U) - face_speed U.
LineVector RelativeFlux(const Primitive& q, double Bn, double face_speed, double gamma, double mu0);
// Left eigenvector (covector on conserved densities) of the flux Jacobian of
// state `q` for the fast family with eigenvalue v_x + sign c_f (sign = +1 or
// -1).  Returned unnormalized; `ok` is false when it degenerates (the fast
// and Alfven speeds coincide with no transverse field).
LineVector FastLeftEigenvector(const Primitive& q, double Bn, int sign, double gamma, double mu0,
                               bool* ok);
// Map a flux of laboratory-frame quantities to the flux of the quantities
// seen from a frame moving with speed V along x, through the same faces
// (m' = m - rho V, E' = E - m_x V + rho V^2/2).  ToFrame(V) and ToFrame(-V)
// are inverse maps.
LineVector ToFrame(const LineVector& flux, double V);
}  // namespace ShockLayer

// ---------------------------------------------------------------------------
// Registry
// ---------------------------------------------------------------------------
// The built-in corrections in registration order ("shock-layer").
std::vector<FluxCorrectionPtr> BuiltinFluxCorrections();
// Same key rule as face solvers; additionally "none" is reserved.
bool IsValidFluxCorrectionName(const std::string& name);

class FluxCorrectionRegistry {
 public:
  FluxCorrectionRegistry();                 // built-ins only
  static FluxCorrectionRegistry& Global();  // process-wide, created on first use
  // Code::invalid_input for a null pointer, an invalid or reserved name, or a
  // name already registered (a correction is never silently replaced).
  Status Register(FluxCorrectionPtr correction);
  // "none" returns the null pointer (no correction).  Code::invalid_input
  // for an unknown name; the message lists the registered names.
  Result<FluxCorrectionPtr> Find(const std::string& name) const;
  // "none" followed by the registered names in lexicographic order.
  std::vector<std::string> Names() const;

 private:
  mutable std::mutex mutex_;
  std::map<std::string, FluxCorrectionPtr> corrections_;
};

// Lookup in FluxCorrectionRegistry::Global().
Result<FluxCorrectionPtr> FindFluxCorrection(const std::string& name);

}  // namespace AMPS::MHD
