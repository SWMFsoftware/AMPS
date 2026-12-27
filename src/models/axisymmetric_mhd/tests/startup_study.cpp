// tests/startup_study.cpp -- amhd-startup-study: DIAGNOSTIC investigation of
// the §10 start-up defect (proposal §10 "Diagnose before choosing a repair"
// and §10A).  It writes no result rows, belongs to no receipt group and has
// no release vote.
//
// Question
//   The frozen §10 local gate fails for hlld2 on PMHD01/02 because a density
//   deficit travels with the downstream plasma (STATUS.md).  The hypothesis
//   tested here is a conservation identity:
//
//     A discrete shock that forms from the exact step must build its own
//     numerical profile.  Relative to the exact step at the exact position,
//     that profile holds an excess P of every conserved quantity.  Total
//     conservation (exact boundary fluxes, no wave reaches a boundary)
//     forces the rest of the domain to hold -P.  For a Lax fast shock the
//     seven-dimensional excess decomposes uniquely into a shift of the shock
//     position along the jump J = U_L - U_R and the six characteristic
//     families that leave the shock downstream (fast-, Alfven-, slow-,
//     entropy, slow+, Alfven+); fast+ enters the shock from downstream.
//     Hence the emitted downstream content of family k equals -beta_k, the
//     k-th component of the profile excess, and its size is fixed by the
//     scheme's discrete shock profile, not by the detailed start-up history.
//
//   If the identity holds, (a) the emitted entropy content is proportional
//   to dx (profile width ~ a few cells), (b) the scored peak is that content
//   divided by the width the scheme's numerical diffusion gives the wave,
//   and (c) starting the scheme from its own discrete profile instead of the
//   step removes the emission (the --transplant experiment, a mechanism
//   test that changes the initial data and therefore is NOT a repair).
//
// What it measures (per output time t, exact shock at x_s = x0 + V t)
//   * e_j = numerical cell integral - exact cell integral of the translated
//     step (exact cut-cell average), per conserved component;
//   * region sums: P over the shock window |x_c - x_s| <= W (W = 12 cells),
//     D over the downstream region x_c < x_s - W, Up over x_c > x_s + W;
//     closure P + D + Up (equals the ledger residual plus any boundary
//     contribution; a check of the bookkeeping);
//   * characteristic content: a = M e with M the linear map from a
//     conserved perturbation at the downstream state U_L to the seven
//     characteristic amplitudes of analysis/characteristics.hpp (scaled
//     primitive units), M built by central differences of the production
//     projection; content units: amplitude x Mm;
//   * decomposition of P: P = dx_s J + sum_{k<=5} beta_k r_k  (from M P);
//   * the entropy content behind the shock core (x_c < x_s - 3 dx), which
//     shows the generation during start-up before the wave leaves the window;
//   * the entropy-amplitude profile downstream: peak, its position, and the
//     equivalent width (content / peak) in cells;
//   * the §10 local metric of analysis/planar_metrics.hpp (same exclusion
//     1.6e8 m) for comparison with the release rows.
//   For PMHD02 (B_n = 0) the characteristic basis is irregular (Alfven, slow
//   and entropy coincide); only the conserved-component sums are reported.
//
// Start-up trace: after every accepted step while t <= --trace-s, the region
//   sums of mass and energy and the entropy content are written.
//
// Usage
//   amhd-startup-study --case PMHD01|PMHD02|PMHD03 --cells N --scheme <solver><order>
//       [--cfl 0.35] [--times 0.5,1,2,5,15,45,90,135,180] [--trace-s 2]
//       [--transplant-from-s T0] --out DIR
//   --scheme accepts every registered face solver (hll1, hlld2, ...) and,
//   registered by this tool for the study only, "rusanov" (local
//   Lax-Friedrichs), e.g. rusanov2, and the candidate "noh-hll"/"noh-hlld"
//   (base solver plus Noh's artificial heat flux; coefficients
//   --noh-c1 [0.5] and --noh-c2 [1.0]), e.g. noh-hlld2.
//   DIR must not exist.  Files: summary.tsv (one row per output time),
//   startup.tsv (trace), profile_final.tsv (per-cell entropy amplitude and
//   density error at the last time), run.txt (configuration).
//
// Exit status: 0 completed; 2 invalid input; 3 file-system error; 1 the
// evolution stopped (state up to that point written).
#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/analysis/characteristics.hpp"
#include "amps_mhd/analysis/planar_metrics.hpp"
#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

// Frozen §10 constants (identical to tests/planar_benchmark.cpp).
constexpr double kLengthM = 2e9;
constexpr double kJumpM = 7e8;
constexpr double kGamma = 5.0 / 3.0;
constexpr double kExclusionM = 1.6e8;
constexpr int kWindowCells = 12;  // half-width of the shock window, cells
using V7 = std::array<double, 7>;

// Rusanov (local Lax-Friedrichs) solver, registered for this study only.
class StudyRusanov final : public FaceSolver {
 public:
  std::string Name() const override { return "rusanov"; }
  std::string Description() const override { return "Rusanov (local Lax-Friedrichs); startup study only"; }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    const FaceFrameVector FL = FaceFramePhysicalFlux(p.minus, p.bn, p.gamma);
    const FaceFrameVector FR = FaceFramePhysicalFlux(p.plus, p.bn, p.gamma);
    const FaceFrameVector UL = FaceFrameConserved(p.minus, p.bn, p.gamma);
    const FaceFrameVector UR = FaceFrameConserved(p.plus, p.bn, p.gamma);
    const double s = std::fmax(std::fabs(p.minus.u) + FaceFrameFastSpeed(p.minus, p.bn, p.gamma),
                               std::fabs(p.plus.u) + FaceFrameFastSpeed(p.plus, p.bn, p.gamma));
    FaceFrameFlux f;
    for (int k = 0; k < 7; ++k) f.flux[k] = 0.5 * (FL[k] + FR[k]) - 0.5 * s * (UR[k] - UL[k]);
    f.S_left = -s;
    f.S_right = s;
    return f;
  }
};

// Candidate repair, DIAGNOSTIC ONLY: Noh (1987, J. Comput. Phys. 72, 78)
// artificial heat flux at compressive faces, as a decorator around a base
// solver.  With e = p / ((gamma - 1) rho) the specific internal energy, the
// face states' mean density rho_bar, the larger sound speed a and the
// normal-velocity jump du = u_+ - u_- (face frame):
//   H = -rho_bar (c1 a + c2 |du|) (e_+ - e_-)   if du < 0, else 0,
// i.e. a conductive flux kappa grad(e) with kappa = rho l (c1 a + c2 l|div u|)
// and l = dx, so dx cancels in the face form.  H is added to the face-frame
// energy flux only; it is Galilean invariant, vanishes for equal states
// (consistency) and changes sign under reflection (mirror symmetry), and it
// conserves energy (a flux).  The coefficients are scan parameters of this
// study; an adopted repair would need values fixed before the §10 rows are
// run (no tuning on the benchmark).
class NohHeatFlux final : public FaceSolver {
 public:
  NohHeatFlux(FaceSolverPtr base, double c1, double c2) : base_(std::move(base)), c1_(c1), c2_(c2) {}
  std::string Name() const override { return "noh-" + base_->Name(); }
  std::string Description() const override {
    std::ostringstream o;
    o << base_->Name() << " plus Noh artificial heat flux at compressive faces, c1=" << c1_ << " c2=" << c2_
      << " (startup study only)";
    return o.str();
  }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    auto r = base_->Solve(p);
    if (!r.ok()) return r;
    FaceFrameFlux f = r.value();
    const double du = p.plus.u - p.minus.u;
    if (du < 0.0) {
      const double eL = p.minus.p / ((p.gamma - 1.0) * p.minus.rho);
      const double eR = p.plus.p / ((p.gamma - 1.0) * p.plus.rho);
      const double a = std::sqrt(std::fmax(p.gamma * p.minus.p / p.minus.rho, p.gamma * p.plus.p / p.plus.rho));
      const double rho_bar = 0.5 * (p.minus.rho + p.plus.rho);
      f.flux[4] += -rho_bar * (c1_ * a + c2_ * std::fabs(du)) * (eR - eL);
    }
    return f;
  }

 private:
  FaceSolverPtr base_;
  double c1_, c2_;
};

int Fail(int code, const std::string& m) {
  std::cerr << "amhd-startup-study: " << m << '\n';
  return code;
}

std::vector<double> ParseList(const std::string& s) {
  std::vector<double> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, ',')) out.push_back(std::atof(item.c_str()));
  return out;
}

// Cell integrals (per area, column component order) of a uniform state.
V7 Integrals(const Primitive& q, double Bx, double dx) {
  const auto I = CellIntegrals(q, Bx, dx, kGamma, kMu0);
  V7 v;
  for (int k = 0; k < 7; ++k) v[k] = I[k];
  return v;
}

// Linear map M: conserved perturbation per volume (column component order:
// mass, mx, my, mz, By, Bz, E) about the base state -> 7 characteristic
// amplitudes, by central differences of the production projection.
struct Projector {
  bool regular = false;
  std::string reason;
  double M[7][7] = {};
  V7 speed{};
};

Projector BuildProjector(const Primitive& base, double Bx, const Planar::Units& units) {
  Projector P;
  const Conserved U0 = ToConserved(base, kGamma, kMu0);
  const auto probe = Analysis::ProjectCharacteristics(base, base, Bx, kGamma, kMu0, units);
  P.regular = probe.regular;
  P.reason = probe.reason;
  P.speed = probe.speed_m_s;
  if (!P.regular) return P;
  const double scale[7] = {units.d_kg_m3,
                           units.d_kg_m3 * units.u_m_s,
                           units.d_kg_m3 * units.u_m_s,
                           units.d_kg_m3 * units.u_m_s,
                           units.B_T(),
                           units.B_T(),
                           units.p_Pa()};
  for (int i = 0; i < 7; ++i) {
    const double h = 1e-7 * scale[i];
    V7 col{};
    for (int sgn : {+1, -1}) {
      Conserved U = U0;
      const double d = sgn * h;
      switch (i) {
        case 0: U.rho += d; break;
        case 1: U.m.x += d; break;
        case 2: U.m.y += d; break;
        case 3: U.m.z += d; break;
        case 4: U.B.y += d; break;
        case 5: U.B.z += d; break;
        case 6: U.E += d; break;
      }
      const auto q = ToPrimitive(U, kGamma, kMu0);
      if (!q.ok()) {
        P.regular = false;
        P.reason = "perturbed state inadmissible";
        return P;
      }
      const auto a = Analysis::ProjectCharacteristics(base, q.value(), Bx, kGamma, kMu0, units);
      for (int k = 0; k < 7; ++k) col[k] += sgn * a.amplitude[k];
    }
    for (int k = 0; k < 7; ++k) P.M[k][i] = col[k] / (2.0 * h);
  }
  return P;
}

V7 Apply(const Projector& P, const V7& e) {
  V7 a{};
  for (int k = 0; k < 7; ++k)
    for (int i = 0; i < 7; ++i) a[k] += P.M[k][i] * e[i];
  return a;
}

struct Snapshot {
  double t = 0.0, x_s = 0.0;
  V7 P{}, D{}, Up{};          // region sums of e_j (per area)
  V7 aP{}, aD{};              // characteristic content (amplitude x Mm)
  double shift_cells = 0.0;   // dx_s / dx from the decomposition of P
  V7 beta{};                  // beta_k (amplitude x Mm), k <= 5; [6] unused
  double peak = 0.0, peak_x = 0.0, width_cells = 0.0;  // entropy amplitude downstream
  double density_peak = 0.0, density_content = 0.0;      // downstream Δρ/d peak, ∫Δρ/d dx (Mm)
  double local = 0.0, local_x = 0.0;
  std::string local_component;
  double l1 = 0.0, midpoint_cells = 0.0;  // §10 profile L1 and density-midpoint offset
  // Entropy content of every cell behind the shock core (x_c < x_s - 3 dx),
  // amplitude x Mm: during start-up, before the emitted wave has left the
  // window, this shows when and how fast the content is generated.
  double behind_core_entropy = 0.0;
};

struct Study {
  Planar::StepProblem p;
  Planar::Units units;
  Projector proj;
  V7 IL{}, IR{};   // exact cell integrals of the downstream and upstream states
  V7 J{};          // jump per unit length: (IL - IR) / dx
  double dx = 0.0;
};

Snapshot Measure(const Study& S, const PlanarColumn& C, std::vector<std::array<double, 3>>* profile) {
  Snapshot s;
  s.t = C.time();
  s.x_s = S.p.x0_m + S.p.exact_speed_m_s * s.t;
  const int n = C.cells().size();
  const double dx = S.dx;
  const double mm = 1e-6;  // m -> Mm
  const int comp[7] = {kMass, kMomX, kMomY, kMomZ, kBy, kBz, kEnergy};
  double peak = 0.0, peak_x = 0.0, content = 0.0;
  for (int j = 0; j < n; ++j) {
    const double a = C.left_position_m() + j * dx;
    const double xc = a + 0.5 * dx;
    const double f = std::min(1.0, std::max(0.0, (s.x_s - a) / dx));  // fraction left of the jump
    V7 e;
    for (int k = 0; k < 7; ++k) e[k] = C.cells().q[comp[k]][j] - (f * S.IL[k] + (1.0 - f) * S.IR[k]);
    if (S.proj.regular && xc < s.x_s - 3.0 * dx) {
      V7 per_volume;
      for (int k = 0; k < 7; ++k) per_volume[k] = e[k] / dx;
      s.behind_core_entropy += Apply(S.proj, per_volume)[3] * dx * mm;
    }
    const bool down = xc < s.x_s - kWindowCells * dx;
    const bool up = xc > s.x_s + kWindowCells * dx;
    V7& region = down ? s.D : (up ? s.Up : s.P);
    for (int k = 0; k < 7; ++k) region[k] += e[k];
    if (!down) continue;
    const double drho = e[0] / dx / S.units.d_kg_m3;
    s.density_content += drho * dx * mm;
    if (std::fabs(drho) > std::fabs(s.density_peak)) s.density_peak = drho;
    double amp3 = 0.0;
    if (S.proj.regular) {
      V7 per_volume;
      for (int k = 0; k < 7; ++k) per_volume[k] = e[k] / dx;
      amp3 = Apply(S.proj, per_volume)[3];
      content += amp3 * dx * mm;
      if (std::fabs(amp3) > std::fabs(peak)) {
        peak = amp3;
        peak_x = xc;
      }
    }
    if (profile) profile->push_back({xc, amp3, drho});
  }
  if (S.proj.regular) {
    const V7 MP = Apply(S.proj, s.P), MD = Apply(S.proj, s.D), MJ = Apply(S.proj, S.J);
    for (int k = 0; k < 7; ++k) {
      s.aP[k] = MP[k] * mm;
      s.aD[k] = MD[k] * mm;
    }
    // P = dx_s J + sum_{k<=5} beta_k r_k: fast+ (k = 6) only sees the shift.
    const double shift_m = MP[6] / MJ[6];
    s.shift_cells = shift_m / dx;
    for (int k = 0; k < 6; ++k) s.beta[k] = (MP[k] - shift_m * MJ[k]) * mm;
    s.peak = peak;
    s.peak_x = peak_x;
    s.width_cells = (peak != 0.0) ? content / peak / (dx * mm) : 0.0;
  }
  const auto sc = Analysis::ScoreStep(C, S.p, S.units, kExclusionM);
  if (sc.ok()) {
    s.local = sc.value().local_max;
    s.local_x = sc.value().local_x_m;
    s.local_component = sc.value().local_component >= 0 ? ComponentName(sc.value().local_component) : "-";
    s.l1 = sc.value().profile_l1;
    s.midpoint_cells = sc.value().midpoint_cells;
  }
  return s;
}

std::string Row(const Snapshot& s, const Study& S) {
  std::ostringstream o;
  o.precision(10);
  o << s.t << '\t' << s.x_s / 1e6;
  for (int k = 0; k < 7; ++k) o << '\t' << s.aD[k];
  for (int k = 0; k < 6; ++k) o << '\t' << s.beta[k];
  o << '\t' << s.shift_cells << '\t' << s.peak << '\t' << s.peak_x / 1e6 << '\t' << s.width_cells << '\t'
    << s.density_peak << '\t' << s.density_content << '\t' << (s.P[0] + s.D[0] + s.Up[0]) / S.units.d_kg_m3 / 1e6
    << '\t' << s.Up[0] / S.units.d_kg_m3 / 1e6 << '\t' << s.local << '\t' << s.local_x / 1e6 << '\t'
    << s.local_component << '\t' << s.l1 << '\t' << s.midpoint_cells;
  return o.str();
}

std::string Header() {
  std::string h = "t_s\tx_shock_Mm";
  for (int k = 0; k < 7; ++k) h += std::string("\temitted_") + Analysis::FamilyName(k) + "_ampMm";
  for (int k = 0; k < 6; ++k) h += std::string("\tprofile_beta_") + Analysis::FamilyName(k) + "_ampMm";
  h += "\tprofile_shift_cells\tentropy_peak\tentropy_peak_x_Mm\tentropy_width_cells\tdensity_peak_d\t"
       "density_content_dMm\tclosure_mass_dMm\tupstream_mass_dMm\tlocal_metric\tlocal_x_Mm\tlocal_component\t"
       "profile_l1\tmidpoint_cells";
  return h;
}

}  // namespace

int main(int argc, char** argv) {
  std::map<std::string, std::string> a;
  for (int i = 1; i + 1 < argc; i += 2) {
    std::string k = argv[i];
    if (k.rfind("--", 0) != 0) return Fail(2, "expected --key value pairs");
    a[k.substr(2)] = argv[i + 1];
  }
  if (argc % 2 != 1) return Fail(2, "expected --key value pairs");
  for (const char* req : {"case", "cells", "scheme", "out"})
    if (!a.count(req)) return Fail(2, std::string("missing --") + req);
  const std::string id = a["case"];
  if (id != "PMHD01" && id != "PMHD02" && id != "PMHD03") return Fail(2, "--case must be PMHD01, PMHD02 or PMHD03");
  const int n = std::atoi(a["cells"].c_str());
  if (n < 100 || n > 1000000) return Fail(2, "--cells must lie in [100, 1e6]");
  const double cfl = a.count("cfl") ? std::atof(a["cfl"].c_str()) : 0.35;
  const std::vector<double> times = ParseList(a.count("times") ? a["times"] : "0.5,1,2,5,15,45,90,135,180");
  const double trace_s = a.count("trace-s") ? std::atof(a["trace-s"].c_str()) : 2.0;
  const double t0 = a.count("transplant-from-s") ? std::atof(a["transplant-from-s"].c_str()) : 0.0;
  const std::string out = a["out"];
  for (std::size_t i = 0; i < times.size(); ++i)
    if (!(times[i] > 0.0) || (i && !(times[i] > times[i - 1]))) return Fail(2, "--times must increase from > 0");

  (void)FaceSolverRegistry::Global().Register(std::make_shared<StudyRusanov>());
  const double noh_c1 = a.count("noh-c1") ? std::atof(a["noh-c1"].c_str()) : 0.5;
  const double noh_c2 = a.count("noh-c2") ? std::atof(a["noh-c2"].c_str()) : 1.0;
  if (!(noh_c1 >= 0.0 && noh_c2 >= 0.0)) return Fail(2, "--noh-c1 and --noh-c2 must be >= 0");
  for (const char* base : {"hll", "hlld"})
    (void)FaceSolverRegistry::Global().Register(
        std::make_shared<NohHeatFlux>(FindFaceSolver(base).value(), noh_c1, noh_c2));
  // Parameter study: --variant <name>:<key>=<value>,... registers a
  // shock-layer variant selectable as "<solver><order>+<name>".
  if (a.count("variant")) {
    Status vs = RegisterShockLayerVariant(a["variant"]);
    if (!vs.ok()) return Fail(2, vs.error().Describe());
  }
  auto scheme = SchemeByName(a["scheme"]);
  if (!scheme.ok()) return Fail(2, scheme.error().Describe());

  Study S;
  // PMHD03 is the §10 contact (side-effect check for candidates); the
  // characteristic decomposition then refers to its left state.
  auto jump = (id == "PMHD03") ? Result<ExactJump>(ContactOracle(S.units))
                               : FastShockOracle(S.units, id == "PMHD01" ? 0.57 : 0.0, kGamma);
  if (!jump.ok()) return Fail(2, jump.error().Describe());
  S.p.left = jump.value().left;
  S.p.right = jump.value().right;
  S.p.Bx_T = jump.value().Bx_T;
  S.p.x0_m = kJumpM;
  S.p.length_m = kLengthM;
  S.p.exact_speed_m_s = jump.value().speed_m_s;
  S.dx = kLengthM / n;
  S.IL = Integrals(S.p.left, S.p.Bx_T, S.dx);
  S.IR = Integrals(S.p.right, S.p.Bx_T, S.dx);
  for (int k = 0; k < 7; ++k) S.J[k] = (S.IL[k] - S.IR[k]) / S.dx;
  S.proj = BuildProjector(S.p.left, S.p.Bx_T, S.units);

  auto make_config = [&](const std::vector<double>& knots) {
    PlanarConfig cfg = Planar::StepConfig(S.p, n, kGamma, kMu0);
    Apply(scheme.value(), cfg);
    cfg.cfl = cfl;
    cfg.knots_s = knots;
    return cfg;
  };
  PlanarCells init = Planar::StepCells(S.p, S.p.x0_m, n, kGamma, kMu0);
  std::string transplant_note = "none";
  if (t0 > 0.0) {
    // Mechanism test (changes the initial data; NOT a repair): evolve the
    // step to t0, cut the discrete shock profile out of the window around
    // the exact shock position, and paste it, shifted by an integer number
    // of cells, onto the step at x0.
    auto pre = PlanarColumn::Create(make_config({}), init);
    if (!pre.ok()) return Fail(2, pre.error().Describe());
    const Status st = pre.value().AdvanceTo(t0);
    if (!st.ok()) return Fail(1, "pre-run: " + st.error().Describe());
    const int shift = static_cast<int>(std::lround(S.p.exact_speed_m_s * t0 / S.dx));
    const int js = static_cast<int>((S.p.x0_m + S.p.exact_speed_m_s * t0) / S.dx);
    int pasted = 0;
    for (int j = js - kWindowCells; j <= js + kWindowCells; ++j) {
      const int dst = j - shift;
      if (j < 0 || j >= n || dst < 0 || dst >= n) continue;
      for (int k = 0; k < kComponents; ++k) init.q[k][dst] = pre.value().cells().q[k][j];
      ++pasted;
    }
    std::ostringstream o;
    o << "profile of t0=" << t0 << " s pasted over " << pasted << " cells, shifted by " << shift
      << " cells (residual offset " << (S.p.exact_speed_m_s * t0 / S.dx - shift) << " cells)";
    transplant_note = o.str();
  }

  struct stat sb;
  if (stat(out.c_str(), &sb) == 0) return Fail(3, "output directory exists: " + out);
  if (std::system(("mkdir -p '" + out + "'").c_str()) != 0) return Fail(3, "cannot create " + out);

  auto col = PlanarColumn::Create(make_config(times), init);
  if (!col.ok()) return Fail(2, col.error().Describe());
  std::ofstream run(out + "/run.txt");
  run << "case=" << id << "\ncells=" << n << "\nscheme=" << scheme.value().name
      << "\nsolver=" << scheme.value().solver->Name() << "\nsolver_description=" << scheme.value().solver->Description()
      << "\ncfl=" << cfl << "\nwindow_half_width_cells=" << kWindowCells << "\ntransplant=" << transplant_note
      << "\nprojection_regular=" << (S.proj.regular ? "yes" : "no (" + S.proj.reason + ")")
      << "\nshock_speed_m_s=" << S.p.exact_speed_m_s << "\ndownstream_vx_m_s=" << S.p.left.v.x << '\n';
  std::ofstream startup(out + "/startup.tsv");
  startup << "step\tt_s\tdt_s\tprofile_mass_dMm\tdownstream_mass_dMm\tprofile_energy_pMm\tdownstream_energy_pMm\t"
             "emitted_entropy_ampMm\tprofile_beta_entropy_ampMm\tprofile_shift_cells\tbehind_core_entropy_ampMm\n";
  startup.precision(10);
  const double d = S.units.d_kg_m3, pst = S.units.p_Pa();
  auto observer = [&](const PlanarColumn& C) {
    if (C.time() > trace_s) return;
    const Snapshot s = Measure(S, C, nullptr);
    startup << C.diagnostics().accepted_steps << '\t' << C.time() << '\t' << C.diagnostics().last_dt_s << '\t'
            << s.P[0] / d / 1e6 << '\t' << s.D[0] / d / 1e6 << '\t' << s.P[6] / pst / 1e6 << '\t'
            << s.D[6] / pst / 1e6 << '\t' << s.aD[3] << '\t' << s.beta[3] << '\t' << s.shift_cells << '\t'
            << s.behind_core_entropy << '\n';
  };
  std::ofstream summary(out + "/summary.tsv");
  summary << Header() << '\n';
  int code = 0;
  std::vector<std::array<double, 3>> profile;
  for (double t : times) {
    const Status st = col.value().AdvanceTo(t, observer);
    if (!st.ok()) {
      std::cerr << "evolution stopped: " << st.error().Describe() << '\n';
      code = 1;
      break;
    }
    profile.clear();
    const Snapshot s = Measure(S, col.value(), &profile);
    summary << Row(s, S) << '\n';
    std::printf("t=%7.2f s  emitted entropy %+.4e amp*Mm  profile beta_entropy %+.4e  behind-core %+.4e  peak "
                "%+.4e (width %.1f cells)  density peak %+.4e  local %.4e\n",
                s.t, s.aD[3], s.beta[3], s.behind_core_entropy, s.peak, s.width_cells, s.density_peak, s.local);
  }
  std::ofstream prof(out + "/profile_final.tsv");
  prof << "x_Mm\tentropy_amplitude\tdensity_error_d\n";
  prof.precision(10);
  for (const auto& r : profile) prof << r[0] / 1e6 << '\t' << r[1] << '\t' << r[2] << '\n';
  if (!run.flush() || !startup.flush() || !summary.flush() || !prof.flush()) return Fail(3, "write failed in " + out);
  return code;
}
