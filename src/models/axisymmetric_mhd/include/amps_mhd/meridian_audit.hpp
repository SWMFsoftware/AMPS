// amps_mhd/meridian_audit.hpp
//
// Independent audit of the boundary transfers of the meridian solver
// (design A draft 5.1, section 7, "Independent boundary audit"; phase DP1a;
// DECISIONS.md item 30, row `quiet.audit.boundary_entries`).
//
// STATUS: stage B, EXPERIMENTAL.
//
// What is compared
// ----------------
// An ENTRY is one conserved quantity through one boundary face at one stage
// of one accepted step.  Two streams are compared entry by entry:
//   applied   the transfer the cell update actually consumed from that face,
//             tapped in the solver's cell loop (rate into the domain);
//   expected  the same transfer rebuilt here, upstream of the solver's flux
//             arrays: from the stage's primitive cell data and limited
//             slopes, the stage's face magnetic fluxes, the problem's
//             declared boundary data and reference mass flux, and the
//             potential moments.  The boundary faces are enumerated from the
//             mesh, never from a flux array, so a face that is missing from
//             both the update and the ledger is still expected here.
// For every quantity the audit accumulates, with the stage weights (1/2, 1/2)
// of the accepted step,
//   X = sum over entries of |applied - expected| * weight * dt,
//   T = sum over entries of |expected| * weight * dt,
// and, per accepted step, the absolute difference between the signed sum of
// the expected entries and the boundary increment of the effective ledger.
// It also accumulates, as a diagnostic without a gate, the same weighted sum
// of the absolute OPERANDS of every expected entry (live transfer, quiet
// counterpart, reference flux, potential part): the rounding error of an
// entry scales with its operands, not with the entry, once the quiet
// counterpart has been subtracted.
// Nothing is stored per entry (streaming); a trial that is rejected leaves no
// trace, because the comparison is made only when the step is committed.
//
// How independent the rebuilt stream is, by boundary kind
// -------------------------------------------------------
//   inflow    the problem's prescribed state is requested again and its flux
//             is evaluated with the ideal-MHD flux formulas written in
//             src/meridian_audit.cpp (not the face kernel);
//   outflow   the interior face state is formed again from the cell value and
//             its slope, and its flux evaluated with the same own formulas;
//   axis      every transfer is expected to be exactly zero;
//   reflect   every transfer except the normal momentum is expected to be
//             exactly zero; the normal momentum is rebuilt by forming the
//             mirror pair here and calling the face kernel (SolveFace): the
//             assembly is independent, the kernel is shared;
//   exterior, copy, periodic
//             the two face states are formed again from the padded cell data
//             (the ghost values are read from the stage, they are not
//             rebuilt) and the face kernel is called: assembly independent,
//             kernel and ghost fill shared.
// In the subtracted mode the quiet counterpart is rebuilt the same way from
// the quiet state's cell data, the reference mass flux is requested from the
// problem again, the potential part of the energy flux is formed here, and
// the tag transfer is the donor fraction by the sign of the rebuilt effective
// mass flux times that flux.  In column mode the transverse transfers are
// expected to be exactly zero.
//
// The audit does not change the update, and it is not a substitute for the
// physical quadrature of the boundary input (v3 §11), which is a separate
// check.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/meridian_window.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// Order of the primitive variables of a cell in the padded work arrays that
// the solver hands to the audit (the solver's own order; it asserts equality).
namespace MeridianPrimitiveIndex {
constexpr int rho = 0;      // kg m^-3
constexpr int v_r = 1;      // m s^-1
constexpr int v_theta = 2;  // m s^-1
constexpr int omega = 3;    // v_phi / R, s^-1
constexpr int p = 4;        // Pa
constexpr int B_r = 5;      // T
constexpr int B_theta = 6;  // T
constexpr int beta = 7;     // B_phi / R, T m^-1
constexpr int first_tag = 8;
}  // namespace MeridianPrimitiveIndex

// One stage of one piece of the mesh as the audit sees it.  `window` names
// the piece (the whole mesh for a solver in one piece), and nr and ntheta
// below are the window's.  All arrays, and the face indices of the two sets
// of fluxes, are those of the piece.  The pointers are valid during the call
// only.  Padded cell arrays hold `nv` values per cell for cells
// (i, j), i = -ghost .. nr + ghost - 1, j = -ghost .. ntheta + ghost - 1, at
// offset ((i + ghost) * (ntheta + 2 ghost) + (j + ghost)) * nv.  Padded
// coordinates: rf[i_face + ghost], rc[i + ghost] (cell centroid),
// rcf[i + ghost] (centroid of a conical face), tf[j_face + ghost],
// tc[j + ghost].
struct MeridianAuditStage {
  MeridianWindow window;
  const MeridianProblem* problem = nullptr;
  const MeridianOptions* options = nullptr;
  double time_s = 0.0;   // time of the stage
  double start_s = 0.0;  // start time of the run (time of the quiet data)
  int ghost = 0, nv = 0, tags = 0;
  const double* W = nullptr;    // primitives of the stage
  const double* Sr = nullptr;   // limited radial slopes
  const double* St = nullptr;   // limited angular slopes
  const double* Wq = nullptr;   // the same of the quiet state; null without a quiet reference
  const double* Srq = nullptr;
  const double* Stq = nullptr;
  const MeridianFluxes* fluxes = nullptr;        // magnetic fluxes of the stage
  const MeridianFluxes* quiet_fluxes = nullptr;  // of the quiet state
  const double* rf = nullptr;
  const double* rc = nullptr;
  const double* rcf = nullptr;
  const double* tf = nullptr;
  const double* tc = nullptr;
  const double* phi_rface = nullptr;  // potential moment of the radial faces [J/kg], index i_face
  const double* phi_cface = nullptr;  // of the conical faces of radial index i
};

class MeridianBoundaryAudit {
 public:
  // Transfer rates into the domain, [side][quantity][position along the
  // side]; sides 0 inner, 1 outer (position j), 2 lower, 3 upper (position i).
  // Positions are those of the mesh.
  using Entries = std::array<std::array<std::vector<double>, kMeridianLedgerQuantities>, 4>;

  // Sizes the audit and clears every accumulator.
  void Reset(int nr, int ntheta, int tags, bool enabled);
  // Rebuilds the expected transfers of stage 0 or 1 of a trial step through
  // those boundary faces of the mesh that belong to the piece of `view`; one
  // call per piece makes the stage complete.  The transfers are kept
  // provisionally; a later call for the same stage replaces them.  On a
  // failure `*position`, if given, is the place of the face in the order in
  // which one call for the whole mesh visits the boundary.
  Status Stage(int stage, const MeridianAuditStage& view, std::int64_t* position = nullptr);
  // The rebuilt transfers of a stage and the sums of their absolute operands,
  // at their places in the mesh.  A solver on several processes calls Stage
  // for its own piece only, and completes both sets with what the other
  // processes rebuilt before it calls Commit.
  std::array<Entries*, 2> StageEntries(int stage) { return {&expected_[stage], &operands_[stage]}; }
  // The trial was accepted: compares both stages entry by entry with the
  // applied transfers of the whole boundary and adds to the accumulators.
  void Commit(double dt_s, std::uint64_t generation, const Entries& applied0, const Entries& applied1,
              const std::array<double, kMeridianLedgerQuantities>& ledger_boundary_increment);
  MeridianAuditReport Report() const;
  // Restart: the accumulators continue bit for bit.
  void Save(MeridianRestart* record) const;
  void Load(const MeridianRestart& record);

 private:
  bool enabled_ = false;
  int nr_ = 0, nt_ = 0, tags_ = 0;
  Entries expected_[2];
  Entries operands_[2];  // sum of the absolute operands of each expected entry
  std::array<CompensatedSum, kMeridianLedgerQuantities> mismatch_, expected_abs_, aggregate_, operand_abs_;
  std::uint64_t entries_ = 0;
  double worst_ = 0.0;
  std::uint64_t worst_generation_ = 0;
  std::array<int, 4> worst_where_{};  // stage, side, index, quantity
};

}  // namespace AMPS::MHD
