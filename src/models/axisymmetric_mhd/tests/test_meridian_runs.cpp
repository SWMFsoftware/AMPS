// tests/test_meridian_runs.cpp -- evolution tests of the spherical-meridian
// update, part 2 stage A: balance, the torsional Alfven wave, the kinematic
// flux loop and the magnetic ring (proposal draft 3.1, sections 5, 11, 12,
// Appendix B2; DECISIONS.md items 20-22).
//
// STATUS OF THE GATES: proposed by the implementer in DECISIONS.md item 21
// and approved by the owner on 20 December 2026, before this file was first
// run.  A change of any number or choice needs a versioned decision.
// This file was written and compiled before the solver had produced any
// result (term 4 of item 20): every mesh, duration, norm and number below
// was fixed then.
//
// Production path.  The runs use the production problem packs
// (amps_mhd/problems/meridian.hpp: rest gas, uniform axial field, torsional
// wave, flux loop, and the allowlisted profile "magnetic-ring-1"), the
// production mesh and MeridianSolver with its default scheme: face solver
// "hlld", limited linear reconstruction, two-stage Runge-Kutta, planning CFL
// 0.35, at most eight halvings, exterior radial boundaries, two axes.  Every
// exact solution, norm and remap is coded in this file and calls no pack
// function.
//
// Fixture (section 12, B2; SI): r0 = 1 m, shell r0 <= r <= 2 r0 with both
// poles, rho = 1 kg m^-3, vA = 1 m/s, a = 1.5 m/s, gamma = 5/3,
// B_z = sqrt(mu0 rho) vA, p = rho a^2 / gamma, fast speed across the field
// c_f = sqrt(a^2 + vA^2).  Uniform radial and angular spacing.
//
// ROWS (names frozen in tests/expected/meridian.txt)
//
// balance.constant_pressure, .ledger            mesh 32 x 64
//   Gas at rest without a field, the plain operator, ten sound crossings of
//   the shell thickness (item 21, choice of duration).  Oracle: the exact
//   stationary state.  Gate: density, pressure and velocity change by at
//   most 1e-10 of rho, p and the sound speed at every one of ten equally
//   spaced times; the field stays exactly zero.  Ledger: closure 1e-10.
// balance.axial_field_preserving, .ct_drift     mesh 32 x 64
//   Uniform axial field at rest in the equilibrium-preserving mode (the
//   operator of the stored equilibrium is subtracted, A2 item 5), ten fast
//   crossings.  Gate: the same 1e-10 with the field scale B_z and the speed
//   scale c_f.  Induction: flux imbalance 1e-12 of the local scale and 1e-10
//   of the mesh scale; every ledger 1e-10.
// balance.axial_field_residual_order            meshes 32x64, 64x128, 128x256
//   The plain operator applied to the uniform axial field at rest.  Oracle:
//   the continuum residual is zero.  Measure: the momentum residual
//     R_h = sum_cells (|d p_r/dt| + |d p_theta/dt|) / (V_total P_ref / r0),
//     P_ref = p + B_z^2 / (2 mu0),
//   a volume-weighted L1 norm.  Gate: order log2(R_h / R_{h/2}) >= 1.8 on
//   both refinement pairs.
// balance.fault.omit_curvature
//   The constant-pressure run without the geometric source terms, 20 steps:
//   the change must exceed 1e-10 (and the run without the defect must not).
// balance.fault.omit_tension
//   The residual study without magnetic tension in the geometric sources:
//   an order below 1.8 on at least one pair (and the clean study above it).
//
// wave.torsional.*      meshes 64x128, 128x256, 256x512; one period T = 1 s
//   delta v_phi = eps vA (R / r_max) cos[k (z - vA t)], delta B_phi =
//   -sqrt(mu0 rho) delta v_phi, k = 2 pi / r0, eps = +-1e-4 and +-5e-5.  The
//   exterior states are the analytic wave.  The response is the
//   antisymmetric part per unit amplitude, A = [U(+eps) - U(-eps)] / (2 eps),
//   of the cell integrals of axial angular momentum and toroidal flux.
//   Oracle: the exact linear wave, integrated over every cell by a 6 x 6
//   Gauss rule in this file.  Error norm (scaled by the imposed amplitude):
//     e = sum_c |A_Lz - Lz_exact| / (rho vA r_max V_total)
//       + sum_c |A_Fphi - Fphi_exact| / (sqrt(mu0 rho) vA A_total).
//   .order                   log2(e_h / e_{h/2}) >= 1.8 on both pairs.
//                            Recorded with it for every mesh, no vote
//                            (section 12: "compare phase, amplitude, polar
//                            regularity"): amplitude and phase lead of the
//                            response from a least-squares fit of the exact
//                            pattern and its quarter-wave shift, and the
//                            error of B_phi / R in the two cell columns next
//                            to each pole relative to its mean over the mesh;
//   .polar_regularity        the last of those records as a scored row
//                            (DECISIONS.md item 29; added after the defect
//                            of item 27 was found through it).  Per cell the
//                            error of the regular variable B_phi / R is
//                              q_c = |A_Fphi - Fphi_exact| / (<R> A_phi),
//                            with <R> the mean lever arm and A_phi the
//                            meridian section of the cell.  Measure: the mean
//                            of q_c over the two cell columns next to each
//                            pole divided by its mean over the whole mesh,
//                            the largest of the three meshes.  Gate: at most
//                            1, that is, next to the axis the wave is no
//                            worse than over the mesh.  Oracle: the same
//                            exact wave.  The gate was set AFTER the values
//                            were known (0.29, 0.27, 0.26; and 7, 20, 58 on
//                            the source before item 27): the row guards that
//                            correction, it is not an independent proof;
//   .nonlinear_contamination the same norm of A(eps) - A(eps/2), divided by
//                            e, at most 0.1 on every mesh;
//   .angular_momentum        finest mesh, times T/4, T/2, 3T/4, T: the total
//                            axial angular momentum and the time-integrated
//                            boundary torque (antisymmetric part per unit
//                            amplitude) against the exact linear wave,
//                            J_exact(t) = L_exact(t) - L_exact(0); both
//                            within 1e-3 of the largest |J_exact| over the
//                            period (section 11: independent boundary
//                            quadrature within 0.1 per cent; choice of
//                            normalisation recorded in item 21);
//   .ledger, .ct_drift       every run: 1e-10; 1e-12 and 1e-10;
//   .temporal.*              128x256 at CFL 0.35 and 0.175: e, no vote.
// wave.loop.order.{plus,minus}, wave.loop.ct_drift, wave.loop.temporal.*
//   Kinematic induction (the fluid is held fixed, uniform velocity
//   v_z = +-vA): a compact smooth flux loop that touches the axis,
//     Psi_0 = A (R/a)^2 (1 - s^2)^4,  s^2 = [(R - R0)^2 + (z - z0)^2] / a^2,
//   R0 = a = 0.35 r0, carried from z0 = 1.4 r0 to 1.6 r0 (plus) or back
//   (minus) in 0.2 r0 / vA.  The amplitude makes the field 1e-3 of B_z, a
//   passive field.  Oracle: face fluxes from corner differences of the
//   translated Psi_0, coded here.  Error: sum over all faces of |F - F_exact|
//   divided by the sum of |F_exact|.  Gate: order >= 1.8 on both pairs, each
//   sign; the induction gates in every run.
// wave.fault.wrong_emf_sign, wave.fault.no_lever_arm
//   The loop with the opposite sign of the edge voltage, the torsional wave
//   with the angular-momentum flux lacking its lever arm, each on the pair
//   64x128, 128x256: the order must fall below 1.8 (or the run must be
//   refused), and the clean order on that pair must not.
// wave.fault.independent_cell_field
//   Primitive consistency (E4): the poloidal cell field that the solver
//   reports must be the volume mean implied by the staggered fluxes of the
//   same state (A2 item 2: r^2 B_r linear in r; sin(theta) B_theta linear in
//   -cos(theta)), written out in this file.  Every loop run without a defect
//   must agree within 1e-12 of the loop's field scale A / (pi a^2); the
//   64x128 run whose cell field is kept from the start state must not.
//
// ring.*      meshes 128x256, 256x512, 512x1024; t = 0.1 r0 / c_f
//   Profile "magnetic-ring-1".  Oracle: the independent cylindrical
//   calculation (reference/cylindrical), read from its result files.
//   .reference_qualified   refinement (512 against 1024 cells per r0) below
//                          1 per cent and domain change below 0.1 per cent of
//                          every reference norm; otherwise the rows that use
//                          the reference are SKIP;
//   .512x1024.{pressure,momentum_R,momentum_z,B_R,B_z}
//                          bin integrals in 32 x 32 bins of 1.15 <= R <= 1.65,
//                          0.25 <= z <= 0.75: sum |I - I_ref| / sum |I_ref|
//                          plus the reference refinement difference of that
//                          quantity below 0.03;
//   .trend.*               the same sums on the two coarser meshes, no vote;
//   .flank_energy_flux.*   time-integrated energy flux through R = 1.34 and
//                          R = 1.46 over 0.4 <= z <= 0.6, normals away from
//                          the ring: nonzero, with the reference sign;
//   .mutant_radial_only    the 512x1024 run without transport and force
//                          across conical faces must miss a 3 per cent gate
//                          (and the run without the defect must miss none);
//   .ledger, .ct_drift     the three runs: 1e-10; 1e-12 and 1e-10;
//   .solar_disabled_build  the digest of the complete 128x256 result equals
//                          the one written by this same program built with
//                          the solar packs disabled (-DAMHD_SOLAR=OFF; the
//                          file of --ring-digest-expect, which must itself
//                          state solar_enabled=0); SKIP when none is given.
//   Remap to the bins: every cell is cut into 16 x 16 parts of equal volume;
//   pressure, momentum density and field are continued linearly inside the
//   cell with central differences of the neighbouring cell values, rotated
//   to cylindrical components at the part's centre and added to the bin
//   that contains it.  The sensitivity to 8 x 8 parts and to piecewise
//   constant data is recorded with each row.  (Checked before any run on an
//   analytic Gaussian disturbance of the ring's initial width: the remap
//   error on 512x1024 is recorded in DECISIONS.md item 21.)
//
// Options: --only balance|torsional|loop|ring selects one family (the other
// rows are then not written); --expected-fail ROW[,ROW...] names the rows
// that a versioned owner decision records as FAIL (accepted limitations,
// DECISIONS.md item 29): the rows are written as FAIL as before, and the
// program then exits 0 only when the FAIL rows are exactly the named ones
// and no row is SKIP or ERROR; --ring-reference, --ring-reference-coarse,
// --ring-reference-domain name the three reference files;
// --digest-only FILE runs the 128x256 ring alone, writes its digest and the
// build's solar setting to FILE and writes no row (used by the solar-disabled
// build, tests/ring_solar_off_digest.sh).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/meridian.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/sha256.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

#ifndef AMHD_SOLAR_ENABLED
#define AMHD_SOLAR_ENABLED -1  // not told by the build
#endif

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace Pack = AMPS::MHD::Meridian;
using Clock = std::chrono::steady_clock;

namespace {

// ---------------------------------------------------------------------------
// Gates of DECISIONS.md item 21 (proposed; not approved)
// ---------------------------------------------------------------------------
constexpr double kBalanceGate = 1e-10;   // change of density, pressure, field, velocity / their scales
constexpr double kLedgerGate = 1e-10;    // ledger closure / summed absolute operands
constexpr double kDriftGate = 1e-12;     // flux imbalance of a cell / its sum of unsigned fluxes
constexpr double kInstantGate = 1e-10;   // flux imbalance / largest sum of unsigned fluxes of the mesh
constexpr double kOrderGate = 1.8;       // volume-weighted L1 order
constexpr double kContaminationGate = 0.1;  // nonlinear contamination / discretization error
constexpr double kPolarGate = 1.0;       // error of B_phi / R next to the poles / its mean over the mesh (item 29)
constexpr double kTorqueGate = 1e-3;     // boundary quadrature (section 11: 0.1 per cent)
constexpr double kConsistencyGate = 1e-12;  // reported cell field against the face fluxes / field scale
constexpr double kRingGate = 0.03;       // summed absolute bin difference / reference norm
constexpr double kReferenceRefinementGate = 0.01;
constexpr double kReferenceDomainGate = 0.001;

// ---------------------------------------------------------------------------
// The fixture of section 12 and B2 (SI), written here independently
// ---------------------------------------------------------------------------
constexpr double kR0 = 1.0, kRmax = 2.0;   // m
constexpr double kRho = 1.0;               // kg m^-3
constexpr double kVa = 1.0, kSound = 1.5;  // m s^-1
constexpr double kGamma = 5.0 / 3.0;
const double kAxialB = std::sqrt(kMu0 * kRho) * kVa;                 // T
const double kP = kRho * kSound * kSound / kGamma;               // Pa
const double kFast = std::sqrt(kSound * kSound + kVa * kVa);     // m s^-1
const double kTwoPi = 2.0 * kPi;

Pack::AxialBackground Background() {
  Pack::AxialBackground b;
  b.r0_m = kR0;
  b.rho_kg_m3 = kRho;
  b.alfven_m_s = kVa;
  b.sound_m_s = kSound;
  b.gamma = kGamma;
  b.mu0 = kMu0;
  return b;
}

MeridianMesh Shell(int nr, int nt) {
  MeridianMeshSpec spec;
  spec.r_min_m = kR0;
  spec.r_max_m = kRmax;
  spec.nr = nr;
  spec.ntheta = nt;
  return Take(MeridianMesh::Create(spec), "shell mesh");
}

// The default scheme of the candidate (B1): nothing is changed per test
// except what the row states.
MeridianOptions Scheme() {
  MeridianOptions o;
  o.face.solver = Take(FindFaceSolver("hlld"), "face solver");
  o.face.gamma = kGamma;
  o.face.mu0 = kMu0;
  o.order = 2;
  o.cfl = 0.35;
  o.max_halvings = 8;
  o.inner = o.outer = MeridianBoundary::exterior;
  o.lower = o.upper = MeridianBoundary::axis;
  return o;
}

std::string MeshName(int nr, int nt) { return std::to_string(nr) + "x" + std::to_string(nt); }

// ---------------------------------------------------------------------------
// What every evolution run records
// ---------------------------------------------------------------------------
double Closure(const MeridianLedgerLine& l) { return l.scale > 0.0 ? std::fabs(l.residual) / l.scale : std::fabs(l.residual); }

struct RunInfo {
  double ledger = 0.0;        // largest closure residual of any ledger line
  std::string ledger_where;
  double drift = 0.0;         // largest drift of a cell's flux sum / local scale of section 11 after any step
  double local_fraction = 0.0;  // largest cell imbalance / the cell's own unsigned flux sum (reported, not gated)
  double instant = 0.0;       // largest cell imbalance / mesh scale at the observed times
  std::uint64_t steps = 0, halvings = 0, fallbacks = 0, slope_reductions = 0;
  void Observe(const MeridianSolver& s, const std::string& tag) {
    const MeridianLedger l = s.Ledger();
    const std::pair<const char*, const MeridianLedgerLine*> lines[] = {
        {"mass", &l.mass}, {"radial momentum", &l.pr}, {"polar momentum", &l.ptheta},
        {"axial angular momentum", &l.lz}, {"energy", &l.etot}, {"toroidal flux", &l.flux_phi}};
    for (const auto& line : lines) {
      const double c = Closure(*line.second);
      if (!(c <= ledger)) {
        ledger = c;
        ledger_where = tag + " " + line.first;
      }
    }
    const FluxImbalance m = s.Imbalance();
    const double inst = m.max_unsigned_Wb > 0.0 ? m.max_abs_Wb / m.max_unsigned_Wb : (m.max_abs_Wb == 0.0 ? 0.0 : 1.0);
    if (!(inst <= instant)) instant = inst;
    // DECISIONS.md item 26: the gated drift is the solver's section 11
    // measure.  Until 20 December 2026 this line read max_flux_imbalance,
    // the local fraction, which section 11 asks to report.
    if (!(s.counters().max_flux_drift <= drift)) drift = s.counters().max_flux_drift;
    if (!(s.counters().max_flux_imbalance <= local_fraction)) local_fraction = s.counters().max_flux_imbalance;
    steps = s.counters().steps;
    halvings = s.counters().halvings;
    fallbacks = s.counters().face_fallbacks;
    slope_reductions = s.counters().slope_reductions;
  }
  void Merge(const RunInfo& o) {
    if (!(o.ledger <= ledger)) {
      ledger = o.ledger;
      ledger_where = o.ledger_where;
    }
    if (!(o.drift <= drift)) drift = o.drift;
    if (!(o.local_fraction <= local_fraction)) local_fraction = o.local_fraction;
    if (!(o.instant <= instant)) instant = o.instant;
    steps += o.steps;
    halvings += o.halvings;
    fallbacks += o.fallbacks;
    slope_reductions += o.slope_reductions;
  }
  Extra Counters() const {
    return {{"steps", static_cast<double>(steps)},
            {"rejected_attempts", static_cast<double>(halvings)},
            {"faces_with_hll_substitute", static_cast<double>(fallbacks)},
            {"slope_reductions", static_cast<double>(slope_reductions)}};
  }
};

void LedgerRow(Rows& rows, const std::string& name, const RunInfo& info, double elapsed) {
  Extra extra = info.Counters();
  rows.Judge(name, info.ledger <= kLedgerGate, info.ledger, kLedgerGate, "<=", "summed absolute operands of the ledger line",
             "algebraic identity current = initial + boundary + source + equilibrium",
             "every conservation ledger of these runs closes", info.ledger_where, elapsed, std::move(extra));
}
void InductionRow(Rows& rows, const std::string& name, const RunInfo& info, double elapsed, bool also_ledger) {
  const bool met = info.drift <= kDriftGate && info.instant <= kInstantGate && (!also_ledger || info.ledger <= kLedgerGate);
  Extra extra = info.Counters();
  extra.push_back({"imbalance_over_mesh_scale", info.instant});
  extra.push_back({"mesh_scale_gate", kInstantGate});
  extra.push_back({"ledger_closure_max", info.ledger});
  extra.push_back({"local_fraction_max_reported", info.local_fraction});
  rows.Judge(name, met, info.drift, kDriftGate, "<=",
             "local scale of section 11: initial unsigned face fluxes of the cell plus cumulative absolute edge contributions",
             "identity: the staggered update keeps the signed flux sum of every cell",
             also_ledger ? "flux imbalance within both induction gates in every step; every ledger closes"
                         : "flux imbalance within both induction gates in every step",
             "", elapsed, std::move(extra));
}

// ---------------------------------------------------------------------------
// Balance
// ---------------------------------------------------------------------------
struct Scales {
  double rho, p, speed, field;  // field == 0: the field must stay exactly zero
};

// Largest change of the cell primitives against the initial ones, each in
// units of its scale.  `field_broken` is set if a field appears where the
// scale is zero.
double ScaledChange(const MeridianMesh& m, const MeridianPrimitives& now, const MeridianPrimitives& ini, const Scales& sc,
                    std::string* where, bool* field_broken) {
  Worst w;
  for (int i = 0; i < m.nr(); ++i)
    for (int j = 0; j < m.ntheta(); ++j) {
      const std::size_t c = m.cell(i, j);
      const double lever = m.mean_lever_arm_m(i, j);
      const auto at = [&](const char* what) {
        return [&, what] { return std::string(what) + " cell (" + std::to_string(i) + "," + std::to_string(j) + ")"; };
      };
      w.Add(std::fabs(now.rho[c] - ini.rho[c]) / sc.rho, at("density"));
      w.Add(std::fabs(now.p[c] - ini.p[c]) / sc.p, at("pressure"));
      w.Add(std::fabs(now.v_r[c] - ini.v_r[c]) / sc.speed, at("radial velocity"));
      w.Add(std::fabs(now.v_theta[c] - ini.v_theta[c]) / sc.speed, at("polar velocity"));
      w.Add(std::fabs(now.omega[c] - ini.omega[c]) * lever / sc.speed, at("azimuthal velocity"));
      const double db[3] = {now.B_r[c] - ini.B_r[c], now.B_theta[c] - ini.B_theta[c], (now.beta[c] - ini.beta[c]) * lever};
      const char* names[3] = {"radial field", "polar field", "azimuthal field"};
      for (int k = 0; k < 3; ++k) {
        if (sc.field > 0.0)
          w.Add(std::fabs(db[k]) / sc.field, at(names[k]));
        else if (db[k] != 0.0)
          *field_broken = true;
      }
    }
  *where = w.where;
  return w.value;
}

struct StaticRun {
  double change = 0.0;
  std::string where;
  bool field_broken = false;
  bool completed = true;
  std::string error;
  RunInfo info;
};

// A static state advanced to `duration` and compared with its start at
// `samples` equally spaced times (steps > 0: that many steps instead).
StaticRun RunStatic(const Pack::ProblemPtr& problem, int nr, int nt, MeridianOptions opt, const Scales& sc, double duration,
                    int samples, int steps) {
  const MeridianMesh mesh = Shell(nr, nt);
  MeridianSolver s = Take(MeridianSolver::Create(mesh, problem, std::move(opt), 0.0), "static run");
  const MeridianPrimitives ini = Take(s.Primitives(), "initial primitives");
  StaticRun out;
  const auto look = [&](const std::string& tag) {
    const auto now = s.Primitives();
    if (!now.ok()) {
      out.completed = false;
      out.error = now.error().Describe();
      return;
    }
    std::string where;
    const double c = ScaledChange(mesh, now.value(), ini, sc, &where, &out.field_broken);
    if (!(c <= out.change)) {
      out.change = c;
      out.where = tag + " " + where;
    }
    out.info.Observe(s, tag);
  };
  if (steps > 0) {
    for (int k = 0; k < steps && out.completed; ++k) {
      const Status st = s.Step(1e300);
      if (!st.ok()) {
        out.completed = false;
        out.error = st.error().Describe();
        break;
      }
      look("step " + std::to_string(k + 1));
    }
    return out;
  }
  for (int k = 1; k <= samples && out.completed; ++k) {
    const double t = k == samples ? duration : duration * k / samples;
    const Status st = s.AdvanceTo(t);
    if (!st.ok()) {
      out.completed = false;
      out.error = st.error().Describe();
      break;
    }
    look("sample " + std::to_string(k) + " of " + std::to_string(samples));
  }
  return out;
}

// Momentum residual of the plain operator on the uniform axial field.
double MomentumResidual(int nr, int nt, MeridianFault fault) {
  const MeridianMesh mesh = Shell(nr, nt);
  MeridianOptions o = Scheme();
  o.fault = fault;
  const MeridianSolver s = Take(MeridianSolver::Create(mesh, Take(Pack::MakeUniformAxialField(Background()), "axial field"), o, 0.0),
                                "residual study");
  const MeridianSolver::OperatorSample op = Take(s.SampleOperator(), "sample");
  double sum = 0.0, volume = 0.0;
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = mesh.cell(i, j);
      sum += std::fabs(op.dpr[c]) + std::fabs(op.dptheta[c]);
      volume += mesh.volume_m3(i, j);
    }
  const double p_ref = kP + kAxialB * kAxialB / (2.0 * kMu0);
  return sum / (volume * p_ref / kR0);
}

void Balance(Rows& rows) {
  const Pack::AxialBackground b = Background();
  const int nr = 32, nt = 64, samples = 10;
  // ---- constant pressure ---------------------------------------------------
  const Scales gas{kRho, kP, kSound, 0.0};
  double clean_change = 0.0;
  {
    const auto t0 = Clock::now();
    const StaticRun r = RunStatic(Take(Pack::MakeRestGas(b), "rest gas"), nr, nt, Scheme(), gas, 10.0 * (kRmax - kR0) / kSound, samples, 0);
    if (!r.completed) throw std::runtime_error("constant-pressure run: " + r.error);
    clean_change = r.change;
    Extra extra = r.info.Counters();
    extra.push_back({"field_exactly_zero", r.field_broken ? 0.0 : 1.0});
    rows.Judge("balance.constant_pressure", r.change <= kBalanceGate && !r.field_broken, r.change, kBalanceGate, "<=",
               "rho, p and the sound speed", "exact stationary state",
               "gas at rest stays at rest through both poles with the plain operator", r.where, Since(t0), std::move(extra));
    LedgerRow(rows, "balance.constant_pressure.ledger", r.info, Since(t0));
  }
  // ---- uniform axial field, equilibrium-preserving mode ------------------------
  {
    const auto t0 = Clock::now();
    MeridianOptions o = Scheme();
    o.subtract_equilibrium = true;
    const Scales field{kRho, kP, kFast, kAxialB};
    const StaticRun r = RunStatic(Take(Pack::MakeUniformAxialField(b), "axial field"), nr, nt, o, field, 10.0 * (kRmax - kR0) / kFast, samples, 0);
    if (!r.completed) throw std::runtime_error("equilibrium-preserving run: " + r.error);
    rows.Judge("balance.axial_field_preserving", r.change <= kBalanceGate, r.change, kBalanceGate, "<=",
               "rho, p, B_z and the fast speed", "exact stationary state",
               "the uniform axial field at rest is kept by the equilibrium-preserving run", r.where, Since(t0), r.info.Counters());
    InductionRow(rows, "balance.axial_field_preserving.ct_drift", r.info, Since(t0), true);
  }
  // ---- residual of the plain operator: convergence ------------------------------
  const int levels[3][2] = {{32, 64}, {64, 128}, {128, 256}};
  double clean_min = 0.0;
  {
    const auto t0 = Clock::now();
    double res[3];
    for (int k = 0; k < 3; ++k) res[k] = MomentumResidual(levels[k][0], levels[k][1], MeridianFault::none);
    const double p1 = std::log2(res[0] / res[1]), p2 = std::log2(res[1] / res[2]);
    clean_min = std::min(p1, p2);
    rows.Judge("balance.axial_field_residual_order", clean_min >= kOrderGate, clean_min, kOrderGate, ">=", "order of the L1 momentum residual",
               "the continuum residual of the uniform axial field is zero",
               "the unsubtracted residual converges on both refinement pairs", clean_min == p1 ? "32x64 to 64x128" : "64x128 to 128x256",
               Since(t0),
               {{"residual_32x64", res[0]}, {"residual_64x128", res[1]}, {"residual_128x256", res[2]}, {"order_coarse_pair", p1}, {"order_fine_pair", p2}});
  }
  // ---- fault controls -----------------------------------------------------------
  {
    const auto t0 = Clock::now();
    MeridianOptions o = Scheme();
    o.fault = MeridianFault::omit_curvature;
    const StaticRun r = RunStatic(Take(Pack::MakeRestGas(b), "rest gas"), nr, nt, o, gas, 0.0, 0, 20);
    // A run that is refused has left the stationary state as well.
    const bool tripped = !r.completed || r.change > kBalanceGate;
    rows.Judge("balance.fault.omit_curvature", tripped && clean_change <= kBalanceGate, r.completed ? r.change : 1.0, kBalanceGate, ">",
               "rho, p and the sound speed", "the constant-pressure balance gate",
               "without the geometric source terms the gas at rest does not stay at rest; with them it does", r.where, Since(t0),
               {{"change_without_fault", clean_change}, {"faulted_run_completed", r.completed ? 1.0 : 0.0}});
  }
  {
    const auto t0 = Clock::now();
    double res[3];
    for (int k = 0; k < 3; ++k) res[k] = MomentumResidual(levels[k][0], levels[k][1], MeridianFault::omit_tension);
    const double p1 = std::log2(res[0] / res[1]), p2 = std::log2(res[1] / res[2]);
    const double worst = std::min(p1, p2);
    rows.Judge("balance.fault.omit_tension", worst < kOrderGate && clean_min >= kOrderGate, worst, kOrderGate, "<", "order of the L1 momentum residual",
               "the convergence gate of the unsubtracted axial field",
               "without magnetic tension in the geometric sources the residual does not converge; with it it does", "", Since(t0),
               {{"residual_32x64", res[0]}, {"residual_64x128", res[1]}, {"residual_128x256", res[2]}, {"order_coarse_pair", p1},
                {"order_fine_pair", p2}, {"order_without_fault", clean_min}});
  }
}

// ---------------------------------------------------------------------------
// Six-point Gauss-Legendre rule on [-1, 1] (Abramowitz & Stegun table 25.4)
// ---------------------------------------------------------------------------
const double kG6x[6] = {-0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
                        0.2386191860831969,  0.6612093864662645,  0.9324695142031521};
const double kG6w[6] = {0.1713244923791704, 0.3607615730481386, 0.4679139345726910,
                        0.4679139345726910, 0.3607615730481386, 0.1713244923791704};

// ---------------------------------------------------------------------------
// Torsional wave
// ---------------------------------------------------------------------------
const double kWaveK = kTwoPi / kR0;             // rad m^-1
const double kWaveT = kTwoPi / (kWaveK * kVa);  // one period, s

// Cell integrals of the exact linear wave per unit amplitude at time t:
// axial angular momentum  int rho R v_phi dV  and toroidal flux
// int B_phi dA_phi, with dV = 2 pi r^2 sin(theta) dr dtheta, dA_phi = r dr dtheta.
void ExactTorsional(const MeridianMesh& m, double t, std::vector<double>* lz, std::vector<double>* fphi) {
  const std::vector<double>& r = m.r_face_m();
  const std::vector<double>& th = m.theta_face_rad();
  lz->assign(m.cells(), 0.0);
  fphi->assign(m.cells(), 0.0);
  const double root = std::sqrt(kMu0 * kRho);
  for (int i = 0; i < m.nr(); ++i)
    for (int j = 0; j < m.ntheta(); ++j) {
      const double hr = 0.5 * (r[i + 1] - r[i]), ht = 0.5 * (th[j + 1] - th[j]);
      double a = 0.0, f = 0.0;
      for (int p = 0; p < 6; ++p)
        for (int q = 0; q < 6; ++q) {
          const double rr = r[i] + hr * (1.0 + kG6x[p]), tt = th[j] + ht * (1.0 + kG6x[q]);
          const double R = rr * std::sin(tt), z = rr * std::cos(tt);
          const double v = kVa * (R / kRmax) * std::cos(kWaveK * (z - kVa * t));
          const double w = kG6w[p] * kG6w[q] * hr * ht;
          a += w * kRho * R * v * kTwoPi * rr * rr * std::sin(tt);
          f += w * (-root * v) * rr;
        }
      (*lz)[m.cell(i, j)] = a;
      (*fphi)[m.cell(i, j)] = f;
    }
}

struct WaveRun {
  std::vector<double> lz, fphi;         // cell integrals at t = T
  std::array<double, 4> total{}, torque{};  // at T/4, T/2, 3T/4, T
  RunInfo info;
  bool completed = true;
  std::string error;
};

WaveRun RunTorsional(int nr, int nt, double eps, double cfl, MeridianFault fault) {
  Pack::TorsionalWaveParameters p;
  p.background = Background();
  p.epsilon = eps;
  p.r_max_m = kRmax;
  p.k_rad_m = kWaveK;
  MeridianOptions o = Scheme();
  o.cfl = cfl;
  o.fault = fault;
  WaveRun out;
  auto made = MeridianSolver::Create(Shell(nr, nt), Take(Pack::MakeTorsionalWave(p), "torsional wave"), o, 0.0);
  if (!made.ok()) {
    out.completed = false;
    out.error = made.error().Describe();
    return out;
  }
  MeridianSolver s = std::move(made).value();
  const std::string tag = "torsional " + MeshName(nr, nt) + " eps " + Fmt(eps);
  for (int k = 1; k <= 4; ++k) {
    const Status st = s.AdvanceTo(k == 4 ? kWaveT : 0.25 * k * kWaveT);
    if (!st.ok()) {
      out.completed = false;
      out.error = st.error().Describe();
      return out;
    }
    const MeridianLedger l = s.Ledger();
    out.total[k - 1] = l.lz.current;
    out.torque[k - 1] = l.lz.boundary;
    out.info.Observe(s, tag + " quarter " + std::to_string(k));
  }
  out.lz = s.solution().lz;
  out.fphi = s.solution().fluxes.flux_phi;
  return out;
}

// The error norm of the header comment for a response per unit amplitude.
struct WaveNorm {
  double volume = 0.0, section = 0.0;
  explicit WaveNorm(const MeridianMesh& m) {
    for (int i = 0; i < m.nr(); ++i)
      for (int j = 0; j < m.ntheta(); ++j) {
        volume += m.volume_m3(i, j);
        section += m.area_phi_m2(i, j);
      }
  }
  double Of(const std::vector<double>& dlz, const std::vector<double>& dfphi) const {
    double a = 0.0, f = 0.0;
    for (double x : dlz) a += std::fabs(x);
    for (double x : dfphi) f += std::fabs(x);
    return a / (kRho * kVa * kRmax * volume) + f / (std::sqrt(kMu0 * kRho) * kVa * section);
  }
};

std::vector<double> Antisymmetric(const std::vector<double>& plus, const std::vector<double>& minus, double eps) {
  std::vector<double> out(plus.size());
  for (std::size_t k = 0; k < plus.size(); ++k) out[k] = (plus[k] - minus[k]) / (2.0 * eps);
  return out;
}
std::vector<double> Minus(const std::vector<double>& a, const std::vector<double>& b) {
  std::vector<double> out(a.size());
  for (std::size_t k = 0; k < a.size(); ++k) out[k] = a[k] - b[k];
  return out;
}

// Discretization error of one mesh from the pair of runs +-eps.
struct WaveLevel {
  double error = 0.0;          // e of the header comment at eps
  double contamination = 0.0;  // norm of A(eps) - A(eps/2)
  double amplitude = 0.0;      // fitted amplitude of the response / exact amplitude
  double phase_lead_rad = 0.0; // fitted phase lead of the response (positive: ahead, toward +z)
  double polar_ratio = 0.0;    // error of B_phi / R next to the poles / its mean over the mesh
  std::array<double, 4> total{}, torque{};  // antisymmetric part per unit amplitude at the quarter times
  RunInfo info;
};

double WaveError(const MeridianMesh& mesh, const WaveRun& plus, const WaveRun& minus, double eps, std::vector<double>* a_lz,
                 std::vector<double>* a_fphi) {
  std::vector<double> lz_exact, fphi_exact;
  ExactTorsional(mesh, kWaveT, &lz_exact, &fphi_exact);
  *a_lz = Antisymmetric(plus.lz, minus.lz, eps);
  *a_fphi = Antisymmetric(plus.fphi, minus.fphi, eps);
  return WaveNorm(mesh).Of(Minus(*a_lz, lz_exact), Minus(*a_fphi, fphi_exact));
}

WaveLevel TorsionalLevel(int nr, int nt) {
  const double eps = 1e-4;
  const MeridianMesh mesh = Shell(nr, nt);
  WaveLevel out;
  const WaveRun p1 = RunTorsional(nr, nt, eps, 0.35, MeridianFault::none), m1 = RunTorsional(nr, nt, -eps, 0.35, MeridianFault::none);
  const WaveRun p2 = RunTorsional(nr, nt, 0.5 * eps, 0.35, MeridianFault::none), m2 = RunTorsional(nr, nt, -0.5 * eps, 0.35, MeridianFault::none);
  for (const WaveRun* r : {&p1, &m1, &p2, &m2}) {
    if (!r->completed) throw std::runtime_error("torsional run " + MeshName(nr, nt) + ": " + r->error);
    out.info.Merge(r->info);
  }
  std::vector<double> a_lz, a_fphi, b_lz, b_fphi;
  out.error = WaveError(mesh, p1, m1, eps, &a_lz, &a_fphi);
  WaveError(mesh, p2, m2, 0.5 * eps, &b_lz, &b_fphi);
  out.contamination = WaveNorm(mesh).Of(Minus(a_lz, b_lz), Minus(a_fphi, b_fphi));
  // ---- phase and amplitude (no vote) --------------------------------------------
  // Least-squares fit A_Lz ~ alpha f1 + beta f2 with f1 the exact pattern at
  // t = T (cos kz) and f2 the pattern a quarter wave ahead (sin kz):
  // cos(kz - phi) = cos(phi) cos(kz) + sin(phi) sin(kz).
  {
    std::vector<double> f1, f2, unused;
    ExactTorsional(mesh, kWaveT, &f1, &unused);
    ExactTorsional(mesh, kWaveT + 0.25 * kWaveT, &f2, &unused);
    double s11 = 0.0, s12 = 0.0, s22 = 0.0, b1 = 0.0, b2 = 0.0;
    for (std::size_t c = 0; c < f1.size(); ++c) {
      s11 += f1[c] * f1[c];
      s12 += f1[c] * f2[c];
      s22 += f2[c] * f2[c];
      b1 += f1[c] * a_lz[c];
      b2 += f2[c] * a_lz[c];
    }
    const double det = s11 * s22 - s12 * s12;
    const double alpha = (b1 * s22 - b2 * s12) / det, beta = (b2 * s11 - b1 * s12) / det;
    out.amplitude = std::hypot(alpha, beta);
    out.phase_lead_rad = std::atan2(beta, alpha);
  }
  // ---- polar regularity (no vote) -------------------------------------------------
  // Error of the regular variable B_phi / R, cell by cell: |Fphi - exact| /
  // (<R> A_phi); its mean over the two cell columns next to each pole
  // divided by its mean over the mesh.
  {
    std::vector<double> unused, f_exact;
    ExactTorsional(mesh, kWaveT, &unused, &f_exact);
    double polar = 0.0, all = 0.0;
    long n_polar = 0, n_all = 0;
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nt; ++j) {
        const std::size_t c = mesh.cell(i, j);
        const double e = std::fabs(a_fphi[c] - f_exact[c]) / (mesh.mean_lever_arm_m(i, j) * mesh.area_phi_m2(i, j));
        all += e;
        ++n_all;
        if (j < 2 || j >= nt - 2) {
          polar += e;
          ++n_polar;
        }
      }
    out.polar_ratio = (polar / n_polar) / (all / n_all);
  }
  for (int k = 0; k < 4; ++k) {
    out.total[k] = (p1.total[k] - m1.total[k]) / (2.0 * eps);
    out.torque[k] = (p1.torque[k] - m1.torque[k]) / (2.0 * eps);
  }
  return out;
}

// Error of one mesh from the pair +-1e-4 only (fault controls, temporal study).
// Returns a negative number if a run was refused.
double TorsionalError(int nr, int nt, double cfl, MeridianFault fault) {
  const double eps = 1e-4;
  const WaveRun p = RunTorsional(nr, nt, eps, cfl, fault), m = RunTorsional(nr, nt, -eps, cfl, fault);
  if (!p.completed || !m.completed) return -1.0;
  std::vector<double> a_lz, a_fphi;
  return WaveError(Shell(nr, nt), p, m, eps, &a_lz, &a_fphi);
}

void Torsional(Rows& rows) {
  const auto t0 = Clock::now();
  const int levels[3][2] = {{64, 128}, {128, 256}, {256, 512}};
  WaveLevel lv[3];
  RunInfo all;
  for (int k = 0; k < 3; ++k) {
    lv[k] = TorsionalLevel(levels[k][0], levels[k][1]);
    all.Merge(lv[k].info);
  }
  const double p1 = std::log2(lv[0].error / lv[1].error), p2 = std::log2(lv[1].error / lv[2].error);
  const double order = std::min(p1, p2);
  rows.Judge("wave.torsional.order", order >= kOrderGate, order, kOrderGate, ">=", "order of the amplitude-scaled L1 error",
             "exact linear torsional wave after one period, integrated over every cell in this test",
             "the antisymmetric response converges on both refinement pairs", order == p1 ? "64x128 to 128x256" : "128x256 to 256x512",
             Since(t0),
             {{"error_64x128", lv[0].error}, {"error_128x256", lv[1].error}, {"error_256x512", lv[2].error}, {"order_coarse_pair", p1},
              {"order_fine_pair", p2},
              {"amplitude_64x128", lv[0].amplitude}, {"amplitude_128x256", lv[1].amplitude}, {"amplitude_256x512", lv[2].amplitude},
              {"phase_lead_rad_64x128", lv[0].phase_lead_rad}, {"phase_lead_rad_128x256", lv[1].phase_lead_rad},
              {"phase_lead_rad_256x512", lv[2].phase_lead_rad},
              {"polar_error_ratio_64x128", lv[0].polar_ratio}, {"polar_error_ratio_128x256", lv[1].polar_ratio},
              {"polar_error_ratio_256x512", lv[2].polar_ratio}});
  {
    // Polar regularity (DECISIONS.md item 29).  The measure is the record
    // that TorsionalLevel has always computed (WaveLevel::polar_ratio); only
    // the vote is new.  A ratio that grows under refinement, as it did
    // before item 27 (7, 20, 58), means that the cell columns next to the
    // axis do not converge with the rest of the mesh.
    Worst ratio;
    for (int k = 0; k < 3; ++k) ratio.Add(lv[k].polar_ratio, [&] { return MeshName(levels[k][0], levels[k][1]); });
    rows.Judge("wave.torsional.polar_regularity", ratio.value <= kPolarGate, ratio.value, kPolarGate, "<=",
               "mean error of B_phi / R over the mesh", "exact linear torsional wave after one period, integrated over every cell in this test",
               "in the two cell columns next to each pole the error of B_phi / R does not exceed its mean over the mesh", ratio.where,
               Since(t0),
               {{"polar_error_ratio_64x128", lv[0].polar_ratio}, {"polar_error_ratio_128x256", lv[1].polar_ratio},
                {"polar_error_ratio_256x512", lv[2].polar_ratio}});
  }
  {
    Worst ratio;
    for (int k = 0; k < 3; ++k)
      ratio.Add(lv[k].contamination / lv[k].error, [&] { return MeshName(levels[k][0], levels[k][1]); });
    rows.Judge("wave.torsional.nonlinear_contamination", ratio.value <= kContaminationGate, ratio.value, kContaminationGate, "<=",
               "discretization error of the same mesh", "the antisymmetric response at half the amplitude",
               "the response per unit amplitude does not depend on the amplitude beyond a tenth of the discretization error",
               ratio.where, Since(t0),
               {{"contamination_64x128", lv[0].contamination}, {"contamination_128x256", lv[1].contamination},
                {"contamination_256x512", lv[2].contamination}});
  }
  {
    // Exact total angular momentum per unit amplitude at time t, by the same
    // quadrature on the coarsest mesh (the domain integral does not depend
    // on the mesh; the rule is accurate to rounding for this integrand).
    const MeridianMesh coarse = Shell(levels[0][0], levels[0][1]);
    const auto exact_total = [&](double t) {
      std::vector<double> lz, fphi;
      ExactTorsional(coarse, t, &lz, &fphi);
      double sum = 0.0;
      for (double x : lz) sum += x;
      return sum;
    };
    const double l0 = exact_total(0.0);
    double amplitude = 0.0;
    for (int k = 1; k <= 64; ++k) amplitude = std::max(amplitude, std::fabs(exact_total(kWaveT * k / 64.0) - l0));
    Worst w;
    for (int k = 0; k < 4; ++k) {
      const double t = k == 3 ? kWaveT : 0.25 * (k + 1) * kWaveT;
      const double lt = exact_total(t);
      w.Add(std::fabs(lv[2].torque[k] - (lt - l0)) / amplitude, [&] { return "boundary torque at quarter " + std::to_string(k + 1); });
      w.Add(std::fabs(lv[2].total[k] - lt) / amplitude, [&] { return "total angular momentum at quarter " + std::to_string(k + 1); });
    }
    rows.Judge("wave.torsional.angular_momentum", w.value <= kTorqueGate, w.value, kTorqueGate, "<=",
               "largest change of the exact angular momentum over the period",
               "exact linear wave: J(t) = L(t) - L(0), integrated in this test",
               "total axial angular momentum and time-integrated boundary torque on 256x512 follow the exact wave", w.where, Since(t0),
               {{"exact_amplitude_per_unit_eps", amplitude}, {"exact_initial_per_unit_eps", l0}});
  }
  LedgerRow(rows, "wave.torsional.ledger", all, Since(t0));
  InductionRow(rows, "wave.torsional.ct_drift", all, Since(t0), false);
  // ---- temporal refinement, no vote ---------------------------------------------
  {
    const auto t1 = Clock::now();
    const double half = TorsionalError(128, 256, 0.175, MeridianFault::none);
    rows.Diagnostic("wave.torsional.temporal.128x256.cfl0.35", lv[1].error, "amplitude-scaled L1 error", "planning CFL 0.35 (the release value)", Since(t1));
    rows.Diagnostic("wave.torsional.temporal.128x256.cfl0.175", half, "amplitude-scaled L1 error",
                    half < 0.0 ? "the run was refused" : "planning CFL 0.175: half the time step on the same mesh", Since(t1));
  }
  // ---- fault control: angular-momentum flux without its lever arm -----------------
  {
    const auto t1 = Clock::now();
    const double e0 = TorsionalError(64, 128, 0.35, MeridianFault::no_lever_arm), e1 = TorsionalError(128, 256, 0.35, MeridianFault::no_lever_arm);
    const bool refused = e0 < 0.0 || e1 < 0.0;
    const double faulted = refused ? 0.0 : std::log2(e0 / e1);
    rows.Judge("wave.fault.no_lever_arm", (refused || faulted < kOrderGate) && p1 >= kOrderGate, faulted, kOrderGate, "<",
               "order of the amplitude-scaled L1 error on 64x128 to 128x256", "the torsional order gate (axial torque)",
               "without the lever arm in the angular-momentum flux the wave does not converge; with it it does", "", Since(t1),
               {{"error_64x128", e0}, {"error_128x256", e1}, {"order_without_fault", p1}, {"faulted_run_refused", refused ? 1.0 : 0.0}});
  }
}

// ---------------------------------------------------------------------------
// Kinematic flux loop
// ---------------------------------------------------------------------------
struct Loop {
  double amplitude_Wb, R0, z0, a;
  int m;
  double vz;
};
// Flux function of the translated loop [Wb] (written here from the formula
// in the header comment; the pack's own function is not called).
double LoopPsi(const Loop& L, double R, double z, double t) {
  const double zeta = z - L.vz * t;
  const double s2 = ((R - L.R0) * (R - L.R0) + (zeta - L.z0) * (zeta - L.z0)) / (L.a * L.a);
  if (!(s2 < 1.0)) return 0.0;
  double f = 1.0;
  for (int k = 0; k < L.m; ++k) f *= 1.0 - s2;
  return L.amplitude_Wb * (R / L.a) * (R / L.a) * f;
}
Loop LoopOf(double sign) {
  Loop L;
  L.a = 0.35 * kR0;
  L.R0 = 0.35 * kR0;
  L.m = 4;
  L.vz = sign * kVa;
  L.z0 = (sign > 0.0 ? 1.4 : 1.6) * kR0;
  // Peak field about 1e-3 B_z: the scale of B is A / (pi a^2).
  L.amplitude_Wb = 1e-3 * kAxialB * kPi * L.a * L.a;
  return L;
}
const double kLoopTime = 0.2 * kR0 / kVa;  // s

struct LoopRun {
  double error = -1.0;  // negative: the run was refused
  double consistency = 0.0;  // reported poloidal cell field against the face fluxes / field scale
  std::string consistency_where;
  std::string refusal;
  RunInfo info;
};

// x - sin(x) without cancellation for small x (series to x^11; the direct
// difference is accurate once x exceeds 0.2).
double XMinusSin(double x) {
  if (std::fabs(x) > 0.2) return x - std::sin(x);
  const double x2 = x * x;
  return x * x2 / 6.0 * (1.0 - x2 / 20.0 * (1.0 - x2 / 42.0 * (1.0 - x2 / 72.0 * (1.0 - x2 / 110.0))));
}

// Largest difference between the poloidal cell field reported by the solver
// and the volume mean implied by the staggered fluxes of the same state, in
// units of `scale` [T].  The means are written out here (A2 item 2):
//   <B_r> = dr (F_minus + F_plus) / (2 V)                 (r^2 B_r linear in r);
//   <B_theta> = int H dtheta / (cos th_m - cos th_p), where H = sin(theta)
//   B_theta = F_theta / (pi D(r^2)) is linear in -cos(theta) between the two
//   conical faces th_m < th_p:
//     int H dtheta = (H_m I_m + H_p I_p) / (cos th_m - cos th_p),
//     I_m = int (cos th - cos th_p) dth = 2 sin th_p sin^2(d/2) - cos th_p (d - sin d),
//     I_p = int (cos th_m - cos th) dth = 2 sin th_m sin^2(d/2) + cos th_m (d - sin d),
//     cos th_m - cos th_p = (sin th_m + sin th_p) tan(d/2),      d = th_p - th_m.
// These forms have no cancellation next to a pole (every difference of
// nearly equal numbers is replaced by a product), so the comparison can be
// made at the 1e-12 level on every mesh.
double PrimitiveConsistency(const MeridianMesh& m, const MeridianFluxes& f, const MeridianPrimitives& w, double scale, std::string* where) {
  const std::vector<double>& r = m.r_face_m();
  const std::vector<double>& th = m.theta_face_rad();
  Worst worst;
  for (int i = 0; i < m.nr(); ++i)
    for (int j = 0; j < m.ntheta(); ++j) {
      const std::size_t c = m.cell(i, j);
      const double br = (r[i + 1] - r[i]) * (f.flux_r[m.radial_face(i, j)] + f.flux_r[m.radial_face(i + 1, j)]) / (2.0 * m.volume_m3(i, j));
      const double ring = kPi * (r[i + 1] - r[i]) * (r[i + 1] + r[i]);  // pi D(r^2)
      const double hm = f.flux_theta[m.conical_face(i, j)] / ring, hp = f.flux_theta[m.conical_face(i, j + 1)] / ring;
      const double d = th[j + 1] - th[j], half = std::sin(0.5 * d);
      const double sm = m.sin_face(j), sp = m.sin_face(j + 1), cm = m.cos_face(j), cp = m.cos_face(j + 1);
      const double dcos = (sm + sp) * std::tan(0.5 * d);
      const double im = 2.0 * sp * half * half - cp * XMinusSin(d), ip = 2.0 * sm * half * half + cm * XMinusSin(d);
      const double bt = (hm * im + hp * ip) / (dcos * dcos);
      const auto at = [&](const char* what) {
        return [&, what] { return std::string(what) + " cell (" + std::to_string(i) + "," + std::to_string(j) + ")"; };
      };
      worst.Add(std::fabs(w.B_r[c] - br) / scale, at("B_r"));
      worst.Add(std::fabs(w.B_theta[c] - bt) / scale, at("B_theta"));
    }
  *where = worst.where;
  return worst.value;
}

LoopRun RunLoop(int nr, int nt, double sign, double cfl, MeridianFault fault) {
  const Loop L = LoopOf(sign);
  Pack::FluxLoopParameters p;
  p.background = Background();
  p.amplitude_Wb = L.amplitude_Wb;
  p.R0_m = L.R0;
  p.z0_m = L.z0;
  p.radius_m = L.a;
  p.exponent = L.m;
  p.vz_m_s = L.vz;
  MeridianOptions o = Scheme();
  o.freeze_fluid = true;
  o.cfl = cfl;
  o.fault = fault;
  const MeridianMesh mesh = Shell(nr, nt);
  LoopRun out;
  auto made = MeridianSolver::Create(mesh, Take(Pack::MakeFluxLoop(p), "flux loop"), o, 0.0);
  if (!made.ok()) {
    out.refusal = made.error().Describe();
    return out;
  }
  MeridianSolver s = std::move(made).value();
  const Status st = s.AdvanceTo(kLoopTime);
  if (!st.ok()) {
    out.refusal = st.error().Describe();
    return out;
  }
  out.info.Observe(s, "loop " + MeshName(nr, nt) + (sign > 0.0 ? " plus" : " minus"));
  {
    const auto w = s.Primitives();
    if (!w.ok()) {
      out.refusal = w.error().Describe();
      return out;
    }
    out.consistency = PrimitiveConsistency(mesh, s.solution().fluxes, w.value(), L.amplitude_Wb / (kPi * L.a * L.a), &out.consistency_where);
  }
  // Exact face fluxes from corner values of the translated flux function.
  const std::vector<double>& r = mesh.r_face_m();
  std::vector<double> psi(mesh.edges());
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j <= nt; ++j) psi[mesh.edge(i, j)] = LoopPsi(L, r[i] * mesh.sin_face(j), r[i] * mesh.cos_face(j), kLoopTime);
  const MeridianFluxes& f = s.solution().fluxes;
  double diff = 0.0, norm = 0.0;
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const double exact = psi[mesh.edge(i, j + 1)] - psi[mesh.edge(i, j)];
      diff += std::fabs(f.flux_r[mesh.radial_face(i, j)] - exact);
      norm += std::fabs(exact);
    }
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j <= nt; ++j) {
      const double exact = -(psi[mesh.edge(i + 1, j)] - psi[mesh.edge(i, j)]);
      diff += std::fabs(f.flux_theta[mesh.conical_face(i, j)] - exact);
      norm += std::fabs(exact);
    }
  out.error = diff / norm;
  return out;
}

void FluxLoop(Rows& rows) {
  const int levels[3][2] = {{64, 128}, {128, 256}, {256, 512}};
  RunInfo all;
  double clean_coarse_order = 0.0, middle_plus = 0.0;
  Worst clean_consistency;  // over every loop run without a defect
  for (const double sign : {1.0, -1.0}) {
    const auto t0 = Clock::now();
    double e[3];
    for (int k = 0; k < 3; ++k) {
      const LoopRun r = RunLoop(levels[k][0], levels[k][1], sign, 0.35, MeridianFault::none);
      if (r.error < 0.0) throw std::runtime_error("loop run " + MeshName(levels[k][0], levels[k][1]) + ": " + r.refusal);
      e[k] = r.error;
      all.Merge(r.info);
      clean_consistency.Add(r.consistency, [&] {
        return MeshName(levels[k][0], levels[k][1]) + (sign > 0.0 ? " plus " : " minus ") + r.consistency_where;
      });
    }
    const double p1 = std::log2(e[0] / e[1]), p2 = std::log2(e[1] / e[2]);
    const double order = std::min(p1, p2);
    if (sign > 0.0) {
      clean_coarse_order = p1;
      middle_plus = e[1];
    }
    rows.Judge(std::string("wave.loop.order.") + (sign > 0.0 ? "plus" : "minus"), order >= kOrderGate, order, kOrderGate, ">=",
               "order of the L1 error of the face fluxes", "face fluxes of the exactly translated flux function, coded in this test",
               "a flux loop that touches the axis is carried along it with second-order accuracy",
               order == p1 ? "64x128 to 128x256" : "128x256 to 256x512", Since(t0),
               {{"error_64x128", e[0]}, {"error_128x256", e[1]}, {"error_256x512", e[2]}, {"order_coarse_pair", p1}, {"order_fine_pair", p2}});
  }
  {
    const auto t0 = Clock::now();
    InductionRow(rows, "wave.loop.ct_drift", all, Since(t0), true);
    const LoopRun half = RunLoop(128, 256, 1.0, 0.175, MeridianFault::none);
    rows.Diagnostic("wave.loop.temporal.128x256.cfl0.35", middle_plus, "L1 error of the face fluxes", "planning CFL 0.35 (the release value)", Since(t0));
    rows.Diagnostic("wave.loop.temporal.128x256.cfl0.175", half.error, "L1 error of the face fluxes",
                    half.error < 0.0 ? "the run was refused: " + half.refusal : "planning CFL 0.175: half the time step on the same mesh",
                    Since(t0));
  }
  {
    const auto t0 = Clock::now();
    const LoopRun a = RunLoop(64, 128, 1.0, 0.35, MeridianFault::wrong_emf_sign), b = RunLoop(128, 256, 1.0, 0.35, MeridianFault::wrong_emf_sign);
    const bool refused = a.error < 0.0 || b.error < 0.0;
    const double faulted = refused ? 0.0 : std::log2(a.error / b.error);
    rows.Judge("wave.fault.wrong_emf_sign", (refused || faulted < kOrderGate) && clean_coarse_order >= kOrderGate, faulted, kOrderGate, "<",
               "order of the L1 error of the face fluxes on 64x128 to 128x256", "the loop order gate (analytic loop motion)",
               "with the opposite sign of the edge voltage the loop does not follow the flow; with the right sign it does", "", Since(t0),
               {{"error_64x128", a.error}, {"error_128x256", b.error}, {"order_without_fault", clean_coarse_order},
                {"faulted_run_refused", refused ? 1.0 : 0.0}});
  }
  {
    const auto t0 = Clock::now();
    const LoopRun bad = RunLoop(64, 128, 1.0, 0.35, MeridianFault::stale_cell_field);
    const bool refused = bad.error < 0.0;
    rows.Judge("wave.fault.independent_cell_field", (refused || bad.consistency > kConsistencyGate) && clean_consistency.value <= kConsistencyGate,
               refused ? 1.0 : bad.consistency, kConsistencyGate, ">", "field scale of the loop, A / (pi a^2)",
               "primitive consistency: the reported cell field is the volume mean implied by the staggered fluxes",
               "a cell field kept apart from the staggered fluxes is detected; every run without the defect is consistent",
               refused ? bad.refusal : bad.consistency_where, Since(t0),
               {{"consistency_without_fault", clean_consistency.value}, {"clean_runs_checked", static_cast<double>(clean_consistency.count)},
                {"faulted_run_refused", refused ? 1.0 : 0.0}});
  }
}

// ---------------------------------------------------------------------------
// Magnetic ring
// ---------------------------------------------------------------------------
constexpr int kBins = 32;
constexpr int kRemapParts = 16;  // parts per direction of a cell in the remap to the bins
constexpr double kWinR0 = 1.15, kWinR1 = 1.65, kWinZ0 = 0.25, kWinZ1 = 0.75;  // units of r0
constexpr double kFlankInner = 1.34, kFlankOuter = 1.46, kFlankZ0 = 0.4, kFlankZ1 = 0.6;
const double kRingStop = 0.1 * kR0 / kFast;  // s
const char* const kRingNames[5] = {"pressure", "momentum_R", "momentum_z", "B_R", "B_z"};
const char* const kRingColumns[5] = {"int_dp_Pa_m3", "int_rho_vR_kg_m_s", "int_rho_vz_kg_m_s", "int_BR_T_m3", "int_dBz_T_m3"};

using Bins = std::array<std::vector<double>, 5>;  // index iR * kBins + iz

// One result file of reference/cylindrical (schema amhd-ring-reference-1).
struct RingReference {
  Bins bins;
  double flank_inner_J = 0.0, flank_outer_J = 0.0;
  std::map<std::string, std::string> header;
};

RingReference ReadReference(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open the reference file " + path);
  RingReference ref;
  for (auto& b : ref.bins) b.assign(kBins * kBins, 0.0);
  std::vector<std::string> columns;
  std::string line;
  long rows_read = 0;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    if (line[0] == '#') {
      const std::size_t eq = line.find('=');
      if (eq != std::string::npos && line.size() > 2) ref.header[line.substr(2, eq - 2)] = line.substr(eq + 1);
      continue;
    }
    std::istringstream is(line);
    if (columns.empty()) {
      std::string name;
      while (is >> name) columns.push_back(name);
      continue;
    }
    std::vector<double> v;
    double x;
    while (is >> x) v.push_back(x);
    if (v.size() != columns.size()) throw std::runtime_error("a data row of " + path + " does not match its header");
    const auto col = [&](const std::string& name) {
      const auto it = std::find(columns.begin(), columns.end(), name);
      if (it == columns.end()) throw std::runtime_error("column " + name + " is missing in " + path);
      return v[static_cast<std::size_t>(it - columns.begin())];
    };
    const int iR = static_cast<int>(col("iR")), iz = static_cast<int>(col("iz"));
    if (iR < 0 || iR >= kBins || iz < 0 || iz >= kBins) throw std::runtime_error("bin index out of range in " + path);
    for (int q = 0; q < 5; ++q) ref.bins[q][iR * kBins + iz] = col(kRingColumns[q]);
    ++rows_read;
  }
  if (rows_read != kBins * kBins) throw std::runtime_error(path + " does not hold 32 x 32 bins");
  const auto key = [&](const std::string& k) {
    const auto it = ref.header.find(k);
    if (it == ref.header.end()) throw std::runtime_error("header key " + k + " is missing in " + path);
    return it->second;
  };
  const auto number = [&](const std::string& k) { return std::stod(key(k)); };
  // The file must describe the frozen comparison of B2.
  if (key("schema") != "amhd-ring-reference-1" || key("problem") != "magnetic-ring-1")
    throw std::runtime_error(path + " is not a magnetic-ring-1 reference");
  const double tol = 1e-12;
  const bool same = std::fabs(number("window_r_lo_m") - kWinR0 * kR0) < tol && std::fabs(number("window_r_hi_m") - kWinR1 * kR0) < tol &&
                    std::fabs(number("window_z_lo_m") - kWinZ0 * kR0) < tol && std::fabs(number("window_z_hi_m") - kWinZ1 * kR0) < tol &&
                    static_cast<int>(number("bins_r")) == kBins && static_cast<int>(number("bins_z")) == kBins &&
                    std::fabs(number("flank_inner_R_m") - kFlankInner * kR0) < tol && std::fabs(number("flank_outer_R_m") - kFlankOuter * kR0) < tol &&
                    std::fabs(number("flank_z_lo_m") - kFlankZ0 * kR0) < tol && std::fabs(number("flank_z_hi_m") - kFlankZ1 * kR0) < tol &&
                    std::fabs(number("t_end_s") - kRingStop) < tol && key("flank_inner_normal") == "-R" && key("flank_outer_normal") == "+R";
  if (!same) throw std::runtime_error(path + " was computed for a different window, flank or time");
  ref.flank_inner_J = number("flank_inner_energy_J");
  ref.flank_outer_J = number("flank_outer_energy_J");
  return ref;
}

// sum |a - b| / sum |norm| for one quantity.
double BinDifference(const std::vector<double>& a, const std::vector<double>& b, const std::vector<double>& norm) {
  double d = 0.0, n = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    d += std::fabs(a[k] - b[k]);
    n += std::fabs(norm[k]);
  }
  return d / n;
}

// Bin integrals of the perturbation of a solver state (header comment,
// "Remap to the bins").  `parts`: subdivisions per direction; `linear`:
// continue the cell data linearly (false: piecewise constant).
Bins BinState(const MeridianMesh& m, const MeridianSolution& u, const MeridianPrimitives& w, int parts, bool linear) {
  const int nr = m.nr(), nt = m.ntheta();
  const std::vector<double>& r = m.r_face_m();
  const std::vector<double>& th = m.theta_face_rad();
  // Cell data: pressure, the two momentum densities, the two field components.
  std::array<std::vector<double>, 5> q;
  for (auto& v : q) v.resize(m.cells());
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = m.cell(i, j);
      const double V = m.volume_m3(i, j);
      q[0][c] = w.p[c];
      q[1][c] = u.pr[c] / V;
      q[2][c] = u.ptheta[c] / V;
      q[3][c] = w.B_r[c];
      q[4][c] = w.B_theta[c];
    }
  Bins bins;
  for (auto& b : bins) b.assign(kBins * kBins, 0.0);
  const double dR = (kWinR1 - kWinR0) * kR0 / kBins, dz = (kWinZ1 - kWinZ0) * kR0 / kBins;
  // Spherical bounds of the window, to skip cells that cannot reach it.
  const double r_lo = std::sqrt(kWinR0 * kWinR0 + kWinZ0 * kWinZ0) * kR0, r_hi = std::sqrt(kWinR1 * kWinR1 + kWinZ1 * kWinZ1) * kR0;
  const double t_lo = std::atan2(kWinR0, kWinZ1), t_hi = std::atan2(kWinR1, kWinZ0);
  for (int i = 1; i + 1 < nr; ++i) {
    if (r[i + 1] < r_lo || r[i] > r_hi) continue;
    for (int j = 1; j + 1 < nt; ++j) {
      if (th[j + 1] < t_lo || th[j] > t_hi) continue;
      const std::size_t c = m.cell(i, j);
      const double rc = m.centroid_r_m(i), tc = m.centroid_theta_rad(j);
      double sr[5] = {0, 0, 0, 0, 0}, st[5] = {0, 0, 0, 0, 0};
      if (linear)
        for (int k = 0; k < 5; ++k) {
          sr[k] = (q[k][m.cell(i + 1, j)] - q[k][m.cell(i - 1, j)]) / (m.centroid_r_m(i + 1) - m.centroid_r_m(i - 1));
          st[k] = (q[k][m.cell(i, j + 1)] - q[k][m.cell(i, j - 1)]) / (m.centroid_theta_rad(j + 1) - m.centroid_theta_rad(j - 1));
        }
      const double part_volume = m.volume_m3(i, j) / (parts * parts);
      const double r3_lo = r[i] * r[i] * r[i], r3_hi = r[i + 1] * r[i + 1] * r[i + 1];
      const double c_lo = std::cos(th[j]), c_hi = std::cos(th[j + 1]);
      for (int a = 0; a < parts; ++a)
        for (int b = 0; b < parts; ++b) {
          // Centre of the part in the volume coordinates r^3 and cos(theta).
          const double rr = std::cbrt(r3_lo + (a + 0.5) / parts * (r3_hi - r3_lo));
          const double cs = c_lo + (b + 0.5) / parts * (c_hi - c_lo);
          const double tt = std::acos(cs), sn = std::sin(tt);
          const double R = rr * sn, z = rr * cs;
          const int iR = static_cast<int>(std::floor((R - kWinR0 * kR0) / dR)), iz = static_cast<int>(std::floor((z - kWinZ0 * kR0) / dz));
          if (iR < 0 || iR >= kBins || iz < 0 || iz >= kBins) continue;
          double v[5];
          for (int k = 0; k < 5; ++k) v[k] = q[k][c] + sr[k] * (rr - rc) + st[k] * (tt - tc);
          const std::size_t bin = static_cast<std::size_t>(iR) * kBins + iz;
          bins[0][bin] += part_volume * (v[0] - kP);
          bins[1][bin] += part_volume * (v[1] * sn + v[2] * cs);
          bins[2][bin] += part_volume * (v[1] * cs - v[2] * sn);
          bins[3][bin] += part_volume * (v[3] * sn + v[4] * cs);
          bins[4][bin] += part_volume * (v[3] * cs - v[4] * sn - kAxialB);
        }
    }
  }
  return bins;
}

// Sample points of one flank cylinder R = R_f, z in [z0, z1]: the cell that
// contains each point, the trigonometric factors and the surface element.
struct Flank {
  std::vector<std::size_t> cell;
  std::vector<double> sn, cs;
  double R = 0.0, element = 0.0;  // lever arm [m]; 2 pi R dz per point [m^2]
};
Flank MakeFlank(const MeridianMesh& m, double R_f) {
  const int points = 256;
  const std::vector<double>& r = m.r_face_m();
  const std::vector<double>& th = m.theta_face_rad();
  Flank f;
  f.R = R_f;
  f.element = kTwoPi * R_f * (kFlankZ1 - kFlankZ0) * kR0 / points;
  for (int k = 0; k < points; ++k) {
    const double z = (kFlankZ0 + (k + 0.5) / points * (kFlankZ1 - kFlankZ0)) * kR0;
    const double rr = std::sqrt(R_f * R_f + z * z), tt = std::atan2(R_f, z);
    const int i = static_cast<int>(std::upper_bound(r.begin(), r.end(), rr) - r.begin()) - 1;
    const int j = static_cast<int>(std::upper_bound(th.begin(), th.end(), tt) - th.begin()) - 1;
    Require(i >= 0 && i < m.nr() && j >= 0 && j < m.ntheta(), "a flank point lies outside the mesh");
    f.cell.push_back(m.cell(i, j));
    f.sn.push_back(R_f / rr);
    f.cs.push_back(z / rr);
  }
  return f;
}
// Energy flux through the flank along +R [W]:
//   int [(E + P_tot) v_R - (v.B) B_R / mu0] dA  with the cell values at the points.
double FlankPower(const Flank& f, const MeridianPrimitives& w) {
  double sum = 0.0;
  for (std::size_t k = 0; k < f.cell.size(); ++k) {
    const std::size_t c = f.cell[k];
    const double vphi = w.omega[c] * f.R, bphi = w.beta[c] * f.R;
    const double vR = w.v_r[c] * f.sn[k] + w.v_theta[c] * f.cs[k], bR = w.B_r[c] * f.sn[k] + w.B_theta[c] * f.cs[k];
    const double v2 = w.v_r[c] * w.v_r[c] + w.v_theta[c] * w.v_theta[c] + vphi * vphi;
    const double b2 = w.B_r[c] * w.B_r[c] + w.B_theta[c] * w.B_theta[c] + bphi * bphi;
    const double vb = w.v_r[c] * w.B_r[c] + w.v_theta[c] * w.B_theta[c] + vphi * bphi;
    const double ptot = w.p[c] + b2 / (2.0 * kMu0);
    const double e = w.p[c] / (kGamma - 1.0) + 0.5 * w.rho[c] * v2 + b2 / (2.0 * kMu0);
    sum += (e + ptot) * vR - vb * bR / kMu0;
  }
  return sum * f.element;
}

struct RingRun {
  bool completed = false;
  std::string refusal;
  Bins bins, bins_coarse_parts, bins_constant;
  double flank_inner_J = 0.0, flank_outer_J = 0.0;  // along the normals away from the ring
  std::string digest;
  RunInfo info;
};

RingRun RunRing(int nr, int nt, MeridianFault fault) {
  RingRun out;
  const MeridianMesh mesh = Shell(nr, nt);
  MeridianOptions o = Scheme();
  o.fault = fault;
  auto made = MeridianSolver::Create(mesh, Take(Pack::MakeProblem("magnetic-ring-1"), "profile magnetic-ring-1"), o, 0.0);
  if (!made.ok()) {
    out.refusal = made.error().Describe();
    return out;
  }
  MeridianSolver s = std::move(made).value();
  const Flank inner = MakeFlank(mesh, kFlankInner * kR0), outer = MakeFlank(mesh, kFlankOuter * kR0);
  // Trapezoidal rule in time over the accepted steps; the initial state is at rest.
  double t_prev = 0.0, p_in_prev = 0.0, p_out_prev = 0.0;
  const std::string tag = "ring " + MeshName(nr, nt);
  while (s.solution().time_s < kRingStop) {
    const Status st = s.StepToward(kRingStop);
    if (!st.ok()) {
      out.refusal = st.error().Describe();
      return out;
    }
    const auto w = s.Primitives();
    if (!w.ok()) {
      out.refusal = w.error().Describe();
      return out;
    }
    const double t = s.solution().time_s;
    const double p_in = -FlankPower(inner, w.value()), p_out = FlankPower(outer, w.value());
    out.flank_inner_J += 0.5 * (p_in_prev + p_in) * (t - t_prev);
    out.flank_outer_J += 0.5 * (p_out_prev + p_out) * (t - t_prev);
    t_prev = t;
    p_in_prev = p_in;
    p_out_prev = p_out;
  }
  out.info.Observe(s, tag);
  const MeridianPrimitives w = Take(s.Primitives(), "final primitives");
  out.bins = BinState(mesh, s.solution(), w, kRemapParts, true);
  out.bins_coarse_parts = BinState(mesh, s.solution(), w, kRemapParts / 2, true);
  out.bins_constant = BinState(mesh, s.solution(), w, kRemapParts, false);
  // Digest of the complete final state (for the solar-disabled comparison).
  Sha256 h;
  const MeridianSolution& u = s.solution();
  for (const std::vector<double>* v : {&u.mass, &u.pr, &u.ptheta, &u.lz, &u.etot, &u.fluxes.flux_r, &u.fluxes.flux_theta, &u.fluxes.flux_phi})
    h.Update(v->data(), v->size() * sizeof(double));
  h.Update(&u.time_s, sizeof(double));
  out.digest = DigestHex(h.Finish());
  out.completed = true;
  return out;
}

struct RingOptions {
  std::string reference, coarse, domain, digest_expect;
};

// The 128x256 ring alone: its digest and the solar setting of this build,
// written to `path` as two "key=value" lines.  No row is written.
int RingDigestOnly(const std::string& path) {
  try {
    const RingRun r = RunRing(128, 256, MeridianFault::none);
    if (!r.completed) throw std::runtime_error("ring run 128x256: " + r.refusal);
    std::ofstream f(path, std::ios::trunc);
    f << "solar_enabled=" << AMHD_SOLAR_ENABLED << '\n' << "digest=" << r.digest << '\n';
    f.close();
    if (!f) throw std::runtime_error("cannot write " + path);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << '\n';
    return 2;
  }
  return 0;
}

void Ring(Rows& rows, const RingOptions& opt) {
  const std::string kQualified = "ring.reference_qualified";
  // ---- the reference and its qualification ------------------------------------
  bool have_reference = false;
  RingReference ref, ref_coarse;
  double refinement[5] = {0, 0, 0, 0, 0};
  std::string unavailable;
  {
    const auto t0 = Clock::now();
    try {
      if (opt.reference.empty() || opt.coarse.empty() || opt.domain.empty())
        throw std::runtime_error("the three reference files were not named (--ring-reference, --ring-reference-coarse, --ring-reference-domain)");
      ref = ReadReference(opt.reference);
      ref_coarse = ReadReference(opt.coarse);
      const RingReference ref_domain = ReadReference(opt.domain);
      const auto cells = [](const RingReference& r) { return std::stod(r.header.at("cells_per_r0")); };
      if (cells(ref) != 2.0 * cells(ref_coarse) || cells(ref_domain) != cells(ref_coarse))
        throw std::runtime_error("the reference files are not a refinement pair and a domain pair");
      double worst_refinement = 0.0, worst_domain = 0.0;
      for (int q = 0; q < 5; ++q) {
        refinement[q] = BinDifference(ref.bins[q], ref_coarse.bins[q], ref.bins[q]);
        worst_refinement = std::max(worst_refinement, refinement[q]);
        worst_domain = std::max(worst_domain, BinDifference(ref_coarse.bins[q], ref_domain.bins[q], ref_coarse.bins[q]));
      }
      have_reference = worst_refinement < kReferenceRefinementGate && worst_domain < kReferenceDomainGate;
      if (!have_reference) unavailable = "the independent reference does not meet its own refinement and domain limits";
      rows.Judge(kQualified, have_reference, worst_refinement, kReferenceRefinementGate, "<", "reference perturbation norm",
                 "its own refinement (twice the cells per r0) and domain study",
                 "the independent cylindrical calculation is converged below 1 per cent and insensitive to its boundaries below 0.1 per cent",
                 "", Since(t0),
                 {{"domain_change", worst_domain}, {"domain_gate", kReferenceDomainGate}, {"cells_per_r0", cells(ref)},
                  {"refinement_pressure", refinement[0]}, {"refinement_momentum_R", refinement[1]}, {"refinement_momentum_z", refinement[2]},
                  {"refinement_B_R", refinement[3]}, {"refinement_B_z", refinement[4]}});
    } catch (const std::exception& e) {
      unavailable = e.what();
      rows.Skip(kQualified, std::string("the independent reference is unavailable: ") + e.what());
    }
  }
  // ---- the three runs ------------------------------------------------------------
  const int levels[3][2] = {{128, 256}, {256, 512}, {512, 1024}};
  RingRun run[3];
  RunInfo all;
  const auto t_runs = Clock::now();
  for (int k = 0; k < 3; ++k) {
    run[k] = RunRing(levels[k][0], levels[k][1], MeridianFault::none);
    if (!run[k].completed) throw std::runtime_error("ring run " + MeshName(levels[k][0], levels[k][1]) + ": " + run[k].refusal);
    all.Merge(run[k].info);
  }
  LedgerRow(rows, "ring.ledger", all, Since(t_runs));
  InductionRow(rows, "ring.ct_drift", all, Since(t_runs), false);
  // ---- solar-disabled build ------------------------------------------------------
  if (opt.digest_expect.empty()) {
    rows.Skip("ring.solar_disabled_build", "no digest of a solar-disabled build was supplied (--ring-digest-expect)");
  } else {
    std::ifstream f(opt.digest_expect);
    std::string solar, other;
    std::getline(f, solar);
    std::getline(f, other);
    if (!f || other.compare(0, 7, "digest=") != 0)
      throw std::runtime_error("cannot read the digest of the solar-disabled build from " + opt.digest_expect);
    // The other build must really have had the solar packs disabled.
    if (solar != "solar_enabled=0")
      throw std::runtime_error(opt.digest_expect + " was not written by a solar-disabled build (" + solar + ")");
    other = other.substr(7);
    rows.Judge("ring.solar_disabled_build", other == run[0].digest, other == run[0].digest ? 0.0 : 1.0, 0.0, "==",
               "differing digests of the 128x256 ring result", "the same run by a build with the solar packs disabled",
               "the non-solar ring runs unchanged without the solar packs", "", 0.0,
               {{"this_build_solar_enabled", static_cast<double>(AMHD_SOLAR_ENABLED)}});
  }
  // ---- comparison with the reference ---------------------------------------------
  const std::vector<std::string> needs = {"ring.512x1024.pressure", "ring.512x1024.momentum_R", "ring.512x1024.momentum_z", "ring.512x1024.B_R",
                                          "ring.512x1024.B_z", "ring.flank_energy_flux.inner", "ring.flank_energy_flux.outer",
                                          "ring.mutant_radial_only"};
  if (!have_reference) {
    for (const std::string& n : needs) rows.Skip(n, "the independent reference is unavailable: " + unavailable, kQualified);
    // The trend rows are diagnostics of the same comparison: recorded as
    // unavailable, never invented.
    rows.Diagnostic("ring.trend.unavailable", std::nan(""), "", "the independent reference is unavailable: " + unavailable, 0.0);
    return;
  }
  const RingRun& fine = run[2];
  for (int q = 0; q < 5; ++q) {
    const double diff = BinDifference(fine.bins[q], ref.bins[q], ref.bins[q]);
    const double measured = diff + refinement[q];
    rows.Judge(std::string("ring.512x1024.") + kRingNames[q], measured < kRingGate, measured, kRingGate, "<", "reference perturbation norm",
               "independent cylindrical calculation (reference/cylindrical), 1024 cells per r0",
               "summed absolute bin difference including the reference refinement difference", "", Since(t_runs),
               {{"bin_difference", diff},
                {"reference_refinement", refinement[q]},
                {"remap_8x8_against_16x16_parts", BinDifference(fine.bins_coarse_parts[q], fine.bins[q], ref.bins[q])},
                {"remap_constant_against_linear", BinDifference(fine.bins_constant[q], fine.bins[q], ref.bins[q])}});
    for (int k = 0; k < 2; ++k)
      rows.Diagnostic(std::string("ring.trend.") + MeshName(levels[k][0], levels[k][1]) + "." + kRingNames[q],
                      BinDifference(run[k].bins[q], ref.bins[q], ref.bins[q]), "reference perturbation norm",
                      "summed absolute bin difference on a coarser mesh (trend only; the gate applies to 512x1024)", Since(t_runs));
  }
  const auto flank = [&](const char* name, double got, double want) {
    const bool met = got != 0.0 && want != 0.0 && (got > 0.0) == (want > 0.0);
    rows.Judge(name, met, got, 0.0, "sign", "J, along the normal that points away from the ring",
               "independent cylindrical calculation: time-integrated energy flux through the flank",
               "the lateral energy flux is nonzero and has the reference sign", "", Since(t_runs),
               {{"reference_J", want}, {"ratio_to_reference", want != 0.0 ? got / want : std::nan("")}});
  };
  flank("ring.flank_energy_flux.inner", fine.flank_inner_J, ref.flank_inner_J);
  flank("ring.flank_energy_flux.outer", fine.flank_outer_J, ref.flank_outer_J);
  // ---- the radial-only mutant ----------------------------------------------------
  {
    const auto t0 = Clock::now();
    const RingRun mutant = RunRing(levels[2][0], levels[2][1], MeridianFault::radial_only);
    int missed = 0, missed_clean = 0;
    double worst = 0.0;
    Extra extra;
    for (int q = 0; q < 5; ++q) {
      const double clean = BinDifference(fine.bins[q], ref.bins[q], ref.bins[q]) + refinement[q];
      if (!(clean < kRingGate)) ++missed_clean;
      if (!mutant.completed) continue;
      const double m = BinDifference(mutant.bins[q], ref.bins[q], ref.bins[q]) + refinement[q];
      if (!(m < kRingGate)) ++missed;
      worst = std::max(worst, m);
      extra.push_back({std::string("mutant_") + kRingNames[q], m});
    }
    extra.push_back({"gates_missed_by_the_mutant", static_cast<double>(missed)});
    extra.push_back({"gates_missed_without_the_defect", static_cast<double>(missed_clean)});
    extra.push_back({"mutant_run_completed", mutant.completed ? 1.0 : 0.0});
    // A mutant run that is refused has missed every gate.
    rows.Judge("ring.mutant_radial_only", (!mutant.completed || missed >= 1) && missed_clean == 0, mutant.completed ? worst : 1.0, kRingGate, ">=",
               "reference perturbation norm (largest of the five sums)", "the 3 per cent ring gates",
               "an update without transport and force across conical faces misses at least one ring gate; the update without the defect misses none",
               "", Since(t0), std::move(extra));
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv,
                          {"group-dir", "group", "test-name", "only", "ring-reference", "ring-reference-coarse", "ring-reference-domain",
                           "digest-only", "ring-digest-expect", "expected-fail"},
                          {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  if (!a.get("digest-only").empty()) return RingDigestOnly(a.get("digest-only"));
  const std::string only = a.get("only");
  if (!only.empty() && only != "balance" && only != "torsional" && only != "loop" && only != "ring") {
    std::cerr << "--only must be balance, torsional, loop or ring\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", only.empty() ? "runs" : only));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  const auto wanted = [&](const char* family) { return only.empty() || only == family; };
  if (wanted("balance"))
    RunFamily(rows,
              {"balance.constant_pressure", "balance.constant_pressure.ledger", "balance.axial_field_preserving",
               "balance.axial_field_preserving.ct_drift", "balance.axial_field_residual_order", "balance.fault.omit_curvature",
               "balance.fault.omit_tension"},
              [&] { Balance(rows); });
  if (wanted("torsional"))
    RunFamily(rows,
              {"wave.torsional.order", "wave.torsional.polar_regularity", "wave.torsional.nonlinear_contamination",
               "wave.torsional.angular_momentum", "wave.torsional.ledger", "wave.torsional.ct_drift", "wave.fault.no_lever_arm"},
              [&] { Torsional(rows); });
  if (wanted("loop"))
    RunFamily(rows,
              {"wave.loop.order.plus", "wave.loop.order.minus", "wave.loop.ct_drift", "wave.fault.wrong_emf_sign",
               "wave.fault.independent_cell_field"},
              [&] { FluxLoop(rows); });
  if (wanted("ring")) {
    RingOptions ro;
    ro.reference = a.get("ring-reference");
    ro.coarse = a.get("ring-reference-coarse");
    ro.domain = a.get("ring-reference-domain");
    ro.digest_expect = a.get("ring-digest-expect");
    RunFamily(rows,
              {"ring.reference_qualified", "ring.512x1024.pressure", "ring.512x1024.momentum_R", "ring.512x1024.momentum_z", "ring.512x1024.B_R",
               "ring.512x1024.B_z", "ring.flank_energy_flux.inner", "ring.flank_energy_flux.outer", "ring.mutant_radial_only", "ring.ledger",
               "ring.ct_drift", "ring.solar_disabled_build"},
              [&] { Ring(rows, ro); });
  }
  // --expected-fail ROW[,ROW...]: rows recorded as FAIL by a versioned owner
  // decision (accepted limitations of stage A, DECISIONS.md item 29).  They
  // are written as FAIL exactly as without the option.  The exit status is
  // then 0 only when the set of FAIL rows is EXACTLY the named one and no
  // row is SKIP or ERROR: an expected row that no longer fails, or any other
  // row that is not PASS or DIAGNOSTIC, gives exit 1.  The group receipt
  // checks the same statuses independently against its inventory.
  if (a.has("expected-fail")) {
    std::vector<std::string> expected = a.list("expected-fail");
    std::vector<std::string> failed = ctx.value().names("FAIL");
    std::sort(expected.begin(), expected.end());
    std::sort(failed.begin(), failed.end());
    const bool exact = failed == expected;
    // not_pass counts every row that is neither PASS nor DIAGNOSTIC and
    // every row that could not be written; beyond the FAIL rows that leaves
    // SKIP, ERROR and write failures.
    const long others = static_cast<long>(rows.not_pass) - static_cast<long>(failed.size());
    if (!exact) {
      std::cerr << "FAIL rows differ from --expected-fail: written {";
      for (const auto& n : failed) std::cerr << ' ' << n;
      std::cerr << " }, expected {";
      for (const auto& n : expected) std::cerr << ' ' << n;
      std::cerr << " }\n";
    } else if (!failed.empty()) {
      std::cout << "expected FAIL rows present (recorded as FAIL, no change of status):";
      for (const auto& n : failed) std::cout << ' ' << n;
      std::cout << '\n';
    }
    if (others != 0) std::cerr << others << " row(s) are SKIP or ERROR, or could not be written\n";
    return (exact && others == 0) ? 0 : 1;
  }
  return rows.not_pass ? 1 : 0;
}
