// tests/test_solar_archive.cpp
//
// The six archive rows of part 2, stage B (DECISIONS.md item 30, family
// "Archive", choice f; item 31, reading w; proposal Appendix C2, C4, C5 and
// E4).  The series is written by the PROGRAM amhd-run as a user runs it and
// read back through the standalone read-only reader; nothing of the writer is
// used to judge it.
//
//   amhd-test-solar-archive --group-dir DIR --group solar --test-name NAME
//                           --amhd-run PROGRAM --amhd-inspect PROGRAM
//                           --examples DIR [--only solver|epochs|fault]
//
// Family `solver`: examples/solar-cap-1.in (256 x 64, localized drive, one
// arm) with stop_s=1800 is run by amhd-run: 31 cuts, one per minute.
//   archive.solver.roundtrip   Sources of truth: the test runs the same deck
//       with its own solver object, which is only ever advanced (no recovery,
//       no operator sample), and compares mass, pr, ptheta, lz, etot, flux_r,
//       flux_theta, flux_phi and tag_mass_0 of every cut bit for bit, and the
//       elapsed time, step count and generation of every cut exactly.
//       Caches: rho, p, v, B, div_v and div_B are recomputed by the code of
//       THIS FILE from the stored sources of truth and from geometry derived
//       from the stored faces (the reader's volumes and areas, and the
//       moments written below); div_B is the radial difference of the face
//       fluxes plus their angular difference, each formed first (section 6;
//       the amendment of reading w); `heat` is compared with the prescribed
//       heating of the test's own solver over the reader's volume (a
//       prescribed input cannot be derived from the state).  The measure of
//       an array is the largest absolute difference over the largest
//       magnitude of the stored array.  PASS: no bit differs and the largest
//       measure is at most 1e-12.
//   archive.solver.replay      amhd-inspect --replay-ledger re-adds every
//       interval of the domain and of the fixed sector from the archive
//       alone; its largest closure is judged against 1e-10.
//   archive.solver.psi_paths   C4.  The flux function at the corner
//       (i_face, j_face) by two paths: the sum of the radial fluxes of the
//       cells j < j_face along radial face i_face, and the same sum along
//       the radial face below minus the conical flux between them
//       (-Delta_r Psi = F_theta).  Their difference over the sum of the
//       absolute fluxes on both paths, largest over all corners and cuts,
//       against 1e-12.
//   archive.solver.energy_convention   Failed checks, gate zero: the root key
//       `potential` is the token of the convention with the GM of the card;
//       the pressure recovered WITH the cell mean of the potential agrees
//       with the cached pressure to 1e-12 in every cut; recovered WITHOUT it,
//       it disagrees in every cut; a checkpoint of the run is restored with
//       the run's options (control); the same checkpoint is refused, as a
//       record of another run that names GM, when gravity is switched off.
// Family `epochs`:
//   archive.solver.complete_epochs   Failed checks, gate zero.  A run stopped
//       by --max-outputs 3 has exactly four cuts, at 0, 60, 120 and 180 s,
//       and passes amhd-inspect --verify-all.  A run that is KILLED after
//       two outputs leaves no directory of the arm's name; what it leaves is
//       refused by the reader and by amhd-inspect.
// Family `fault`:
//   archive.fault.rejected_state     Failed checks, gate zero (E4: "Write
//       diagnostics from a rejected state").  In this program: a state
//       reached by accepted steps is appended (control); a step whose every
//       attempt is rejected (the solver's test hook) leaves the state where
//       it was, and offering it as the next cut is refused with
//       Code::generation_conflict; the series stays usable, takes one more
//       accepted cut, and the published archive holds exactly the three
//       accepted cuts.
//
// Geometry of this file (written from the definitions, not from the mesh
// code).  Radial cell [a, b], h = b - a:
//   <r>   = (3/4) (b^4 - a^4) / (b^3 - a^3)      volume mean of r
//   <r^2> = (3/5) (b^5 - a^5) / (b^3 - a^3)      volume mean of r^2
//   xi    = (b^3 - a^3) / 3
//   mean of 1/r over the volume = (3/2) (a + b) / (a^2 + a b + b^2)
// with the differences of powers written as h times a polynomial.  Angular
// cell [t-, t+], d = t+ - t-, S = t+ + t-:
//   I1      = integral of sin   = 2 sin(S/2) sin(d/2)
//   I2      = integral of sin^2 = [ (d - sin d) + 2 sin d sin^2(S/2) ] / 2
//   <sin>   = I2 / I1
//   <sin^2> = [ sin^2 t- + sin^2 t+ + sin^2(d/2) + sin^2(S/2) ] / 3
// Cell field from the face fluxes: B_r = h (F_r- + F_r+) / (2 V); for B_theta
// the conical flux is taken linear in cos(theta) between the two faces and
// B_theta = F / (pi (b^2 - a^2) sin theta) is averaged over the volume, which
// gives B_theta = (w- F- + w+ F+) / (pi (b^2 - a^2)) with
//   w+ = [ cos t- (d - sin d) + 2 sin t- sin^2(d/2) ] / I1^2
//   w- = [ -cos t+ (d - sin d) + 2 sin t+ sin^2(d/2) ] / I1^2 ;
// B_phi = (F_phi / (xi I1)) <R>, v_phi = (L_z / (M <R^2>)) <R> with
// <R> = <r> <sin> and <R^2> = <r^2> <sin^2>.  Pressure:
//   p = (gamma - 1) [ E - M Phi - (p_r^2 + p_theta^2)/(2M) - L_z^2/(2 M <R^2>)
//                     - V (B_r^2 + B_theta^2 + (F_phi/(xi I1))^2 <R^2>)/(2 mu0) ] / V
// with Phi = -GM times the mean of 1/r above.  GM is typed here.
//
// Status rules: a child that cannot be started, a run that should succeed and
// does not, or a file that should exist and does not is an infrastructure
// failure (ERROR of the family's rows).  Files: every run goes into
// <group-dir>/archive/<family>/, which the family removes first.  Units: SI;
// times in seconds since the start of a run.
#include <unistd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_series.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/reader.hpp"
#include "amps_mhd/schema.hpp"
#include "amps_mhd/status.hpp"
#include "support/child_process.hpp"
#include "support/json_lite.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

// Gravitational parameter of the Sun of the stage B card [m^3 s^-2] and the
// token it must give (typed here; DECISIONS.md item 30).
constexpr double kGM = 1.3271244e20;
constexpr char kPotentialTokenExpected[] = "point-mass-cell-mean-1:1.3271244e+20";
constexpr double kPi = 3.14159265358979323846264338327950288;
constexpr char kZeroDigest[] = "0000000000000000000000000000000000000000000000000000000000000000";

struct Setup {
  std::string amhd_run, amhd_inspect, examples;
  std::string scratch;  // <group-dir>/archive/<family>
};

void Prepare(const std::string& scratch) {
  std::error_code ec;
  fs::remove_all(scratch, ec);
  Need(MakeDirectories(scratch), "scratch directory " + scratch);
}

// The example deck with some values replaced.
std::string Deck(const Setup& at, const std::vector<std::pair<std::string, std::string>>& changes) {
  std::string card = ReadFile(at.examples + "/solar-cap-1.in");
  Require(!card.empty(), "the example deck " + at.examples + "/solar-cap-1.in cannot be read");
  for (const auto& change : changes) {
    card = WithDeckValue(card, change.first, change.second);
    Require(!card.empty(), "the example deck has no single line " + change.first + "=");
  }
  return card;
}

// Value of `key` in a manifest; fixture failure when it is absent.
std::string ManifestValue(const std::map<std::string, std::string>& manifest, const std::string& key) {
  const auto it = manifest.find(key);
  Require(it != manifest.end(), "the manifest has no key " + key);
  return it->second;
}

// The solver that a deck text describes, built as apps/run_solar.cpp builds
// one arm of it.
struct OwnRun {
  Solar::CapDeck deck;
  std::unique_ptr<MeridianMesh> mesh;
  Solar::ProblemPtr problem;
  MeridianOptions options;
};
OwnRun Resolve(const std::string& deck_text) {
  OwnRun run;
  const ConfigSchema schema = Take(Solar::CapDeckSchema(), "cap deck schema");
  const ParsedConfig parsed = Take(ParseConfig(deck_text, schema), "parsing the deck");
  run.deck = Take(Solar::ResolveCapDeck(parsed), "resolving the deck");
  run.mesh = std::make_unique<MeridianMesh>(Take(Solar::MakeCapMesh(run.deck), "cap mesh"));
  run.problem = Take(Solar::MakeCapProblem(run.deck), "cap problem");
  run.options = run.deck.options;
  run.options.sector_cells = Solar::CapSectorCells(run.deck);
  return run;
}

// ---------------------------------------------------------------------------
// Geometry of this file (header comment)
// ---------------------------------------------------------------------------
// x - sin x without cancellation.
double XMinusSin(double x) {
  if (std::fabs(x) >= 0.1) return x - std::sin(x);
  const double x2 = x * x;
  return x * x2 * (1.0 / 6.0 - x2 * (1.0 / 120.0 - x2 * (1.0 / 5040.0 - x2 / 362880.0)));
}

struct OwnGeometry {
  int nr = 0, nt = 0;
  std::vector<double> h, dr2, xi, mean_r, mean_r2, mean_inverse_r;  // per radial cell
  std::vector<double> i1, mean_sin, mean_sin2, w_minus, w_plus;     // per angular cell
};

OwnGeometry MakeGeometry(const std::vector<double>& r, const std::vector<double>& theta) {
  OwnGeometry g;
  g.nr = static_cast<int>(r.size()) - 1;
  g.nt = static_cast<int>(theta.size()) - 1;
  for (int i = 0; i < g.nr; ++i) {
    const double a = r[static_cast<std::size_t>(i)], b = r[static_cast<std::size_t>(i) + 1], h = b - a;
    const double p2 = a + b, p3 = a * a + a * b + b * b, p4 = (a + b) * (a * a + b * b);
    const double p5 = a * a * a * a + a * a * a * b + a * a * b * b + a * b * b * b + b * b * b * b;
    g.h.push_back(h);
    g.dr2.push_back(h * p2);
    g.xi.push_back(h * p3 / 3.0);
    g.mean_r.push_back(0.75 * p4 / p3);
    g.mean_r2.push_back(0.6 * p5 / p3);
    g.mean_inverse_r.push_back(1.5 * p2 / p3);
  }
  for (int j = 0; j < g.nt; ++j) {
    const double tm = theta[static_cast<std::size_t>(j)], tp = theta[static_cast<std::size_t>(j) + 1];
    const double d = tp - tm, half_sum = 0.5 * (tp + tm);
    const double sd2 = std::sin(0.5 * d), sh = std::sin(half_sum);
    const double i1 = 2.0 * sh * sd2;
    const double i2 = 0.5 * (XMinusSin(d) + 2.0 * std::sin(d) * sh * sh);
    const double sin_m = std::sin(tm), sin_p = std::sin(tp);
    g.i1.push_back(i1);
    g.mean_sin.push_back(i2 / i1);
    g.mean_sin2.push_back((sin_m * sin_m + sin_p * sin_p + sd2 * sd2 + sh * sh) / 3.0);
    g.w_plus.push_back((std::cos(tm) * XMinusSin(d) + 2.0 * sin_m * sd2 * sd2) / (i1 * i1));
    g.w_minus.push_back((-std::cos(tp) * XMinusSin(d) + 2.0 * sin_p * sd2 * sd2) / (i1 * i1));
  }
  return g;
}

// ---------------------------------------------------------------------------
// Reading a cut
// ---------------------------------------------------------------------------
const std::vector<double>& F64(const Archive::Window& window, std::uint64_t cut, const std::string& name,
                               std::vector<Archive::ArrayPtr>* keep) {
  Archive::ArrayPtr array = Take(window.Read(cut, name), "reading " + name + " of cut " + std::to_string(cut));
  Require(array->f64() != nullptr, "the record " + name + " is not binary64");
  keep->push_back(array);
  return *array->f64();
}

// Number of elements whose bits differ.
std::uint64_t BitDifferences(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return std::max(a.size(), b.size());
  std::uint64_t n = 0;
  for (std::size_t k = 0; k < a.size(); ++k)
    if (std::memcmp(&a[k], &b[k], sizeof(double)) != 0) ++n;
  return n;
}

// Largest |stored - own| over the largest |stored| (0/0 counts as zero).
double CacheMeasure(const std::vector<double>& stored, const std::vector<double>& own) {
  Require(stored.size() == own.size(), "a cache array has another size than its recomputation");
  double difference = 0.0, magnitude = 0.0;
  for (std::size_t k = 0; k < stored.size(); ++k) {
    difference = std::max(difference, std::fabs(stored[k] - own[k]));
    magnitude = std::max(magnitude, std::fabs(stored[k]));
  }
  return difference == 0.0 ? 0.0 : difference / magnitude;
}

// ---------------------------------------------------------------------------
// Family `solver`
// ---------------------------------------------------------------------------
void SolverRows(Rows& rows, const Setup& at) {
  const auto t0 = std::chrono::steady_clock::now();
  Prepare(at.scratch);
  const std::string deck_text = Deck(at, {{"stop_s", "1800"}});
  const std::string input = at.scratch + "/roundtrip.in", output = at.scratch + "/roundtrip";
  Require(WriteFile(input, deck_text), "cannot write " + input);
  const ChildOutcome run = RunProgram(at.amhd_run, {"--input", input, "--output", output}, at.scratch + "/roundtrip.log");
  Require(run.exit_status == 0, "amhd-run ended with status " + std::to_string(run.exit_status) + ": " + run.messages);
  const std::map<std::string, std::string> manifest = KeyValues(ReadFile(output + "/manifest.txt"));
  const std::string identity = ManifestValue(manifest, "full_series_identity");
  const std::string directory = output + "/" + ManifestValue(manifest, "full_series_directory");

  // The standalone reader, with the identity from the manifest.
  const Archive::Series series = Take(Archive::Series::Open(directory, identity, Archive::kSeriesSchema), "opening the series");
  const Archive::SeriesInfo& info = series.info();
  const Archive::Geometry& geometry = series.geometry();
  const int nr = static_cast<int>(info.nr), nt = static_cast<int>(info.ntheta);
  const std::size_t cells = static_cast<std::size_t>(nr) * static_cast<std::size_t>(nt);
  Require(info.cuts == 31, "the series has " + std::to_string(info.cuts) + " cuts, expected 31");
  Require(info.tag_names.size() == 1, "the series of a driven cap has one tag");
  const Archive::Window window =
      Take(series.Cover(info.coverage_begin_s, info.coverage_end_s, Archive::Uses()), "covering the series");
  const OwnGeometry g = MakeGeometry(geometry.r_face_m, geometry.theta_face_rad);
  const double gamma = info.gamma, mu0 = info.mu0_H_m;

  // The test's own run of the same deck: only ever advanced.
  OwnRun own = Resolve(deck_text);
  Require(own.mesh->nr() == nr && own.mesh->ntheta() == nt, "the deck and the archive have different meshes");
  MeridianSolver solver = Take(MeridianSolver::Create(*own.mesh, own.problem, own.options, own.deck.start_s), "own solver");
  const std::vector<double> heating_W = solver.heating_W();

  std::uint64_t bit_differences = 0, header_differences = 0;
  std::string first_difference;
  Worst cache, psi, with_potential;
  double least_without_potential = std::numeric_limits<double>::infinity();
  std::map<std::string, double> worst_by_cache;
  const auto cell = [nt](int i, int j) { return static_cast<std::size_t>(i) * static_cast<std::size_t>(nt) + static_cast<std::size_t>(j); };
  const auto rface = cell;  // radial faces have the same angular count
  const auto cface = [nt](int i, int j) {
    return static_cast<std::size_t>(i) * static_cast<std::size_t>(nt + 1) + static_cast<std::size_t>(j);
  };

  for (std::uint64_t k = 0; k < info.cuts; ++k) {
    const double time_s = 60.0 * static_cast<double>(k);
    if (k > 0) Need(solver.AdvanceTo(time_s), "advancing the own solver to " + std::to_string(time_s) + " s");
    const MeridianSolution& sol = solver.solution();
    const Archive::CutInfo cut = Take(window.Cut(k), "cut " + std::to_string(k));
    if (cut.elapsed_s != sol.time_s || cut.elapsed_s != time_s) ++header_differences;
    if (cut.generation != sol.generation) ++header_differences;
    if (cut.accepted_steps != solver.counters().steps) ++header_differences;

    std::vector<Archive::ArrayPtr> keep;
    const std::vector<double>& mass = F64(window, k, "mass", &keep);
    const std::vector<double>& pr = F64(window, k, "pr", &keep);
    const std::vector<double>& pt = F64(window, k, "ptheta", &keep);
    const std::vector<double>& lz = F64(window, k, "lz", &keep);
    const std::vector<double>& etot = F64(window, k, "etot", &keep);
    const std::vector<double>& fr = F64(window, k, "flux_r", &keep);
    const std::vector<double>& ft = F64(window, k, "flux_theta", &keep);
    const std::vector<double>& fphi = F64(window, k, "flux_phi", &keep);
    const std::vector<double>& tag = F64(window, k, "tag_mass_0", &keep);
    const std::pair<const char*, std::pair<const std::vector<double>*, const std::vector<double>*>> truths[] = {
        {"mass", {&mass, &sol.mass}},
        {"pr", {&pr, &sol.pr}},
        {"ptheta", {&pt, &sol.ptheta}},
        {"lz", {&lz, &sol.lz}},
        {"etot", {&etot, &sol.etot}},
        {"flux_r", {&fr, &sol.fluxes.flux_r}},
        {"flux_theta", {&ft, &sol.fluxes.flux_theta}},
        {"flux_phi", {&fphi, &sol.fluxes.flux_phi}},
        {"tag_mass_0", {&tag, &sol.tag_mass[0]}}};
    for (const auto& truth : truths) {
      const std::uint64_t n = BitDifferences(*truth.second.first, *truth.second.second);
      if (n > 0 && first_difference.empty()) first_difference = std::string(truth.first) + " of cut " + std::to_string(k);
      bit_differences += n;
    }

    // ---- caches from the stored sources of truth ------------------------------
    std::vector<double> rho(cells), p(cells), p_without(cells), v(3 * cells), b(3 * cells), div_v(cells), div_b(cells),
        heat(cells, 0.0);
    for (int i = 0; i < nr; ++i) {
      const std::size_t iu = static_cast<std::size_t>(i);
      for (int j = 0; j < nt; ++j) {
        const std::size_t ju = static_cast<std::size_t>(j), c = cell(i, j);
        const double volume = geometry.volume_m3[c], m = mass[c];
        const double lever = g.mean_r[iu] * g.mean_sin[ju], lever2 = g.mean_r2[iu] * g.mean_sin2[ju];
        const double b_r = g.h[iu] * (fr[rface(i, j)] + fr[rface(i + 1, j)]) / (2.0 * volume);
        const double b_t = (g.w_minus[ju] * ft[cface(i, j)] + g.w_plus[ju] * ft[cface(i, j + 1)]) / (kPi * g.dr2[iu]);
        const double beta = fphi[c] / (g.xi[iu] * g.i1[ju]);
        const double kinetic = (pr[c] * pr[c] + pt[c] * pt[c]) / (2.0 * m) + lz[c] * lz[c] / (2.0 * m * lever2);
        const double magnetic = volume * (b_r * b_r + b_t * b_t + beta * beta * lever2) / (2.0 * mu0);
        const double potential = -kGM * g.mean_inverse_r[iu];
        rho[c] = m / volume;
        p[c] = (gamma - 1.0) * (etot[c] - m * potential - kinetic - magnetic) / volume;
        p_without[c] = (gamma - 1.0) * (etot[c] - kinetic - magnetic) / volume;
        v[3 * c] = pr[c] / m;
        v[3 * c + 1] = pt[c] / m;
        v[3 * c + 2] = lz[c] / (m * lever2) * lever;
        b[3 * c] = b_r;
        b[3 * c + 1] = b_t;
        b[3 * c + 2] = beta * lever;
        // The radial and the angular difference first, then their sum
        // (section 6): the four terms cancel to rounding, so the order of
        // the additions is part of the definition of this cache.
        div_b[c] = ((fr[rface(i + 1, j)] - fr[rface(i, j)]) + (ft[cface(i, j + 1)] - ft[cface(i, j)])) / volume;
        if (!heating_W.empty()) heat[c] = heating_W[c] / volume;
      }
    }
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nt; ++j) {
        const std::size_t c = cell(i, j);
        const double vr = v[3 * c], vt = v[3 * c + 1];
        const double vr_in = i > 0 ? 0.5 * (v[3 * cell(i - 1, j)] + vr) : vr;
        const double vr_out = i < nr - 1 ? 0.5 * (vr + v[3 * cell(i + 1, j)]) : vr;
        const double vt_low = j > 0 ? 0.5 * (v[3 * cell(i, j - 1) + 1] + vt) : vt;
        const double vt_high = j < nt - 1 ? 0.5 * (vt + v[3 * cell(i, j + 1) + 1]) : vt;
        div_v[c] = (geometry.area_r_m2[rface(i + 1, j)] * vr_out - geometry.area_r_m2[rface(i, j)] * vr_in +
                    geometry.area_theta_m2[cface(i, j + 1)] * vt_high - geometry.area_theta_m2[cface(i, j)] * vt_low) /
                   geometry.volume_m3[c];
      }
    }
    const std::vector<double>& stored_p = F64(window, k, "p", &keep);
    const std::pair<const char*, const std::vector<double>*> caches[] = {
        {"rho", &rho}, {"p", &p}, {"v", &v}, {"B", &b}, {"div_v", &div_v}, {"div_B", &div_b}, {"heat", &heat}};
    for (const auto& item : caches) {
      const std::string name = item.first;
      const double measure = CacheMeasure(name == "p" ? stored_p : F64(window, k, name, &keep), *item.second);
      cache.Add(measure, [&] { return name + " of cut " + std::to_string(k); });
      worst_by_cache[name] = std::max(worst_by_cache[name], measure);
      if (name == "p") with_potential.Add(measure, [&] { return "cut " + std::to_string(k); });
    }
    least_without_potential = std::min(least_without_potential, CacheMeasure(stored_p, p_without));

    // ---- the flux function by two paths (C4) ----------------------------------
    // Along a radial face: running sums of the flux and of its magnitude over
    // the cells below the corner.
    std::vector<long double> below(static_cast<std::size_t>(nt) + 1), below_abs(static_cast<std::size_t>(nt) + 1);
    std::vector<long double> here(static_cast<std::size_t>(nt) + 1), here_abs(static_cast<std::size_t>(nt) + 1);
    for (int i_face = 0; i_face <= nr; ++i_face) {
      here[0] = here_abs[0] = 0.0L;
      for (int j = 0; j < nt; ++j) {
        const long double flux = fr[rface(i_face, j)];
        here[static_cast<std::size_t>(j) + 1] = here[static_cast<std::size_t>(j)] + flux;
        here_abs[static_cast<std::size_t>(j) + 1] = here_abs[static_cast<std::size_t>(j)] + std::fabs(flux);
      }
      if (i_face > 0) {
        for (int j_face = 1; j_face <= nt; ++j_face) {
          const std::size_t ju = static_cast<std::size_t>(j_face);
          const long double conical = ft[cface(i_face - 1, j_face)];
          const long double difference = std::fabs(here[ju] - (below[ju] - conical));
          const long double scale = here_abs[ju] + below_abs[ju] + std::fabs(conical);
          const double measure = difference == 0.0L ? 0.0 : static_cast<double>(difference / scale);
          psi.Add(measure, [&] {
            return "corner (" + std::to_string(i_face) + ", " + std::to_string(j_face) + ") of cut " + std::to_string(k);
          });
        }
      }
      below = here;
      below_abs = here_abs;
    }
  }

  // ---- archive.solver.roundtrip ---------------------------------------------------
  Extra extra;
  extra.push_back({"cuts", static_cast<double>(info.cuts)});
  extra.push_back({"bit_differences", static_cast<double>(bit_differences)});
  extra.push_back({"header_differences", static_cast<double>(header_differences)});
  for (const auto& item : worst_by_cache) extra.push_back({"cache_" + item.first, item.second});
  const bool exact = bit_differences == 0 && header_differences == 0;
  rows.Judge("archive.solver.roundtrip", exact && cache.value <= 1e-12, cache.value, 1e-12, "<=", "1",
             "the solver's own arrays of a second run of the same deck; caches recomputed in the test from the stored "
             "sources of truth (DECISIONS.md item 30 and item 31, reading w)",
             exact ? "sources of truth bit for bit; the value is the largest cache difference over the largest magnitude of "
                     "its array"
                   : "sources of truth or cut headers differ, first in " + (first_difference.empty() ? "a header" : first_difference),
             cache.where, Since(t0), extra);

  // ---- archive.solver.psi_paths -----------------------------------------------------
  rows.Judge("archive.solver.psi_paths", psi.value <= 1e-12, psi.value, 1e-12, "<=", "1",
             "two summation paths of the stored fluxes (Appendix C4; item 31, reading w)",
             "largest difference of the two paths over the sum of the absolute fluxes on both", psi.where, Since(t0),
             {{"corners_checked", static_cast<double>(psi.count)}});

  // ---- archive.solver.energy_convention ----------------------------------------------
  {
    int failed = 0;
    std::string first_failed;
    Extra checks;
    const auto check = [&](const std::string& what, bool ok) {
      checks.push_back({what, ok ? 1.0 : 0.0});
      if (!ok) {
        ++failed;
        if (first_failed.empty()) first_failed = what;
      }
    };
    check("root_key_potential_is_the_convention_token", info.potential == kPotentialTokenExpected);
    check("pressure_with_potential_agrees", with_potential.value <= 1e-12);
    check("pressure_without_potential_disagrees", least_without_potential > 1e-12);
    // A checkpoint of the run: restored with the run's options, refused when
    // gravity is switched off.
    const std::string bundle = output + "/" + ManifestValue(manifest, "full_last_checkpoint_directory");
    const RestartPayload payload =
        Take(ReadRestartPayload(bundle, ManifestValue(manifest, "full_last_checkpoint_identity")), "reading the checkpoint");
    const Result<MeridianSolver> restored = MeridianSolver::Restore(*own.mesh, own.problem, own.options, payload.record);
    check("checkpoint_restored_with_its_own_options", restored.ok());
    MeridianOptions without_gravity = own.options;
    without_gravity.gm_m3_s2 = 0.0;
    const Result<MeridianSolver> refused = MeridianSolver::Restore(*own.mesh, own.problem, without_gravity, payload.record);
    const std::string refusal = refused.ok() ? std::string() : refused.error().Describe();
    check("checkpoint_refused_without_gravity", !refused.ok());
    // The reason of the refusal (item 31, third amendment of reading w): the
    // solver compares the stored-energy convention before GM, so that is what
    // the refusal of a checkpoint written with gravity must name.
    check("refusal_names_the_convention",
          !refused.ok() && refused.error().code == Code::generation_conflict &&
              refusal.find("stored-energy convention") != std::string::npos);
    checks.push_back({"pressure_with_potential", with_potential.value});
    checks.push_back({"pressure_without_potential_least", least_without_potential});
    rows.Judge("archive.solver.energy_convention", failed == 0, failed, 0.0, "==", "failed checks",
               "the stored-energy convention of DECISIONS.md item 30 (energy holds the cell mean of the potential); "
               "item 31, reading w",
               failed == 0 ? "token, both recoveries and both restores as required"
                           : "first failed check: " + first_failed + (refusal.empty() ? "" : "; refusal: " + refusal),
               "archive " + directory, Since(t0), checks);
  }
  // The replay comes last: it needs the inspection tool, and a failure to
  // run that tool must not take the other rows of the family with it.
  // ---- archive.solver.replay --------------------------------------------------------
  {
    const std::string report = at.scratch + "/replay.json";
    const ChildOutcome replay =
        RunProgram(at.amhd_inspect, {"--series", directory + "/series.txt", "--expected-digest", identity, "--replay-ledger",
                                     "--report", report},
                   at.scratch + "/replay.log");
    Require(replay.exit_status == 0,
            "amhd-inspect --replay-ledger ended with status " + std::to_string(replay.exit_status) + ": " + replay.messages);
    JsonValue json;
    std::string json_error;
    Require(ParseJson(ReadFile(report), &json, &json_error), "the replay report " + report + " is not JSON: " + json_error);
    const JsonValue* worst = json.Get("max_closure");
    const JsonValue* inventory = json.Get("max_inventory_disagreement");
    const JsonValue* closures = json.Get("closures");
    Require(worst && inventory && closures && closures->kind == JsonValue::Kind::array,
            "the replay report lacks max_closure, max_inventory_disagreement or closures");
    const double closure = worst->Number("value");
    const double intervals = json.Number("intervals_replayed");
    Require(std::isfinite(closure), "the replay report has no number max_closure.value");
    Require(intervals == 30.0, "the replay report counts " + std::to_string(intervals) + " intervals, expected 30");
    // What was replayed: the domain in both ledgers and the fixed sector.
    int domain_effective = 0, domain_raw = 0, sector = 0;
    for (const JsonValue& entry : closures->array) {
      const std::string ledger = entry.String("ledger"), region = entry.String("region");
      if (region == "domain" && ledger == "effective") ++domain_effective;
      if (region == "domain" && ledger == "raw") ++domain_raw;
      if (region == "sector") ++sector;
    }
    // Six fixed quantities and one tag; a tag has no raw form.
    Require(domain_effective == 7 && domain_raw == 6 && sector == 7,
            "the replay covered " + std::to_string(domain_effective) + " effective and " + std::to_string(domain_raw) +
                " raw quantities of the domain and " + std::to_string(sector) + " of the sector, expected 7, 6 and 7");
    rows.Judge("archive.solver.replay", closure <= 1e-10, closure, 1e-10, "<=", "1",
               "amhd-inspect --replay-ledger: the ledger re-added from the archive alone (item 31, reading w)",
               "largest closure of an interval of the domain or of the sector, effective or raw ledger",
               worst->String("ledger") + " " + worst->String("region") + " " + worst->String("quantity") + ", cut " +
                   std::to_string(static_cast<long>(worst->Number("cut"))),
               Since(t0),
               {{"intervals", intervals},
                {"closures_evaluated", json.Number("closures_evaluated")},
                {"max_inventory_disagreement", inventory->Number("value")}});
  }
}

// ---------------------------------------------------------------------------
// Family `epochs`
// ---------------------------------------------------------------------------
// Number of lines of a text file (0 when it cannot be read).
long LineCount(const std::string& path) {
  const std::string text = ReadFile(path);
  return static_cast<long>(std::count(text.begin(), text.end(), '\n'));
}

void EpochRow(Rows& rows, const Setup& at) {
  const auto t0 = std::chrono::steady_clock::now();
  Prepare(at.scratch);
  int failed = 0;
  std::string first_failed;
  Extra extra;
  const auto check = [&](const std::string& what, bool ok) {
    extra.push_back({what, ok ? 1.0 : 0.0});
    if (!ok) {
      ++failed;
      if (first_failed.empty()) first_failed = what;
    }
  };
  const std::string input = at.scratch + "/cap.in";
  Require(WriteFile(input, Deck(at, {})), "cannot write " + input);

  // ---- a run stopped by --max-outputs ---------------------------------------------
  {
    const std::string output = at.scratch + "/stopped";
    const ChildOutcome run =
        RunProgram(at.amhd_run, {"--input", input, "--output", output, "--max-outputs", "3"}, at.scratch + "/stopped.log");
    Require(run.exit_status == 0, "amhd-run ended with status " + std::to_string(run.exit_status) + ": " + run.messages);
    const std::map<std::string, std::string> manifest = KeyValues(ReadFile(output + "/manifest.txt"));
    const std::string identity = ManifestValue(manifest, "full_series_identity");
    const Archive::Series series =
        Take(Archive::Series::Open(output + "/full", identity, Archive::kSeriesSchema), "opening the stopped series");
    check("stopped_run_has_four_cuts", series.info().cuts == 4);
    check("stopped_run_manifest_counts_four_cuts", ManifestValue(manifest, "full_series_cuts") == "4");
    bool times_ok = series.info().cuts == 4;
    for (std::uint64_t k = 0; times_ok && k < 4; ++k) {
      const Result<Archive::CutInfo> cut = series.Cut(k);
      times_ok = cut.ok() && cut.value().elapsed_s == 60.0 * static_cast<double>(k);
    }
    check("stopped_run_cuts_at_0_60_120_180_s", times_ok);
    long epoch_directories = 0;
    for (const fs::directory_entry& entry : fs::directory_iterator(output + "/full/epochs")) {
      if (entry.is_directory()) ++epoch_directories;
    }
    check("stopped_run_has_four_epoch_directories", epoch_directories == 4);
    const ChildOutcome verify = RunProgram(
        at.amhd_inspect, {"--series", output + "/full/series.txt", "--expected-digest", identity, "--verify-all"},
        at.scratch + "/stopped-verify.log");
    check("stopped_run_passes_verify_all", verify.exit_status == 0);
  }

  // ---- a run that is killed after two outputs ---------------------------------------
  {
    const std::string output = at.scratch + "/killed";
    const pid_t child = StartProgram(at.amhd_run, {"--input", input, "--output", output}, at.scratch + "/killed.log");
    Require(child > 0, "amhd-run could not be started");
    // The series table gets one row per output reached; wait for two.
    bool reached = false;
    for (int tries = 0; tries < 12000 && !reached; ++tries) {
      reached = LineCount(output + "/series-full.tsv") >= 3;
      if (!reached) std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    const bool killed = StopProgram(child);
    Require(reached, "the run did not reach two outputs within two minutes: " + ReadFile(at.scratch + "/killed.log"));
    Require(killed, "the run had ended before it could be killed (it is meant to be interrupted)");
    check("killed_run_has_no_directory_of_the_arm", !fs::exists(output + "/full"));
    check("killed_run_has_no_manifest", !fs::exists(output + "/manifest.txt"));
    std::vector<std::string> left;
    for (const fs::directory_entry& entry : fs::directory_iterator(output)) {
      const std::string name = entry.path().filename().string();
      if (entry.is_directory() && name.compare(0, 5, "full.") == 0) left.push_back(entry.path().string());
    }
    extra.push_back({"partial_directories_left", static_cast<double>(left.size())});
    check("killed_run_leaves_one_partial_directory", left.size() == 1);
    bool reader_refuses = !left.empty(), tool_refuses = !left.empty();
    for (const std::string& partial : left) {
      if (Archive::Series::Open(partial, kZeroDigest, Archive::kSeriesSchema).ok()) reader_refuses = false;
      const ChildOutcome inspect =
          RunProgram(at.amhd_inspect, {"--series", partial + "/series.txt", "--expected-digest", kZeroDigest, "--verify-all"},
                     at.scratch + "/killed-inspect.log");
      if (inspect.exit_status == 0 || inspect.exit_status == -1) tool_refuses = false;
    }
    check("reader_refuses_what_is_left", reader_refuses);
    check("inspection_tool_refuses_what_is_left", tool_refuses);
  }
  rows.Judge("archive.solver.complete_epochs", failed == 0, failed, 0.0, "==", "failed checks",
             "the rule itself: only complete, sealed series exist under the arm's name (C1, C2; item 31, reading w)",
             failed == 0 ? "a stopped run has exactly its cuts; a killed run leaves nothing that is accepted"
                         : "first failed check: " + first_failed,
             "runs in " + at.scratch, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// Family `fault`
// ---------------------------------------------------------------------------
void FaultRow(Rows& rows, const Setup& at) {
  const auto t0 = std::chrono::steady_clock::now();
  Prepare(at.scratch);
  int failed = 0;
  std::string first_failed;
  Extra extra;
  const auto check = [&](const std::string& what, bool ok) {
    extra.push_back({what, ok ? 1.0 : 0.0});
    if (!ok) {
      ++failed;
      if (first_failed.empty()) first_failed = what;
    }
  };

  OwnRun own = Resolve(Deck(at, {}));
  // The solver's test hook: while `reject` is set every attempt is rejected.
  auto reject = std::make_shared<bool>(false);
  own.options.stage_fault = [reject](int, double) { return *reject; };
  MeridianSolver solver = Take(MeridianSolver::Create(*own.mesh, own.problem, own.options, own.deck.start_s), "solver");

  SeriesRunInfo info;
  info.run_id = "test:archive.fault.rejected_state";
  info.code_revision = "test";
  info.code_tree_digest = kZeroDigest;
  info.compiler = "test";
  info.frame = "nonrotating-inertial-polar-axis-1";
  info.origin = "controlled";
  info.clock = "model-elapsed-seconds-1";
  info.eos = "ideal-gas-constant-gamma-1";
  info.composition = "unspecified";
  info.tag_names = {"ejecta"};
  info.capabilities = {"fields"};
  info.capability_mask = 1;
  info.scope = "test";
  info.config_text = "schema=test-1\n";
  const std::string directory = at.scratch + "/series";
  MeridianSeriesRecorder recorder = Take(MeridianSeriesRecorder::Create(directory, solver, info), "recorder");

  Need(recorder.Append(solver), "the initial cut");
  Need(solver.AdvanceTo(60.0), "advancing to 60 s");
  check("accepted_state_is_appended", recorder.Append(solver).ok());  // the control

  // A step whose every attempt is rejected.
  const std::uint64_t generation_before = solver.solution().generation;
  const double time_before = solver.solution().time_s;
  *reject = true;
  const Status stepped = solver.StepToward(120.0);
  *reject = false;
  check("step_is_refused", !stepped.ok());
  check("state_did_not_advance", solver.solution().generation == generation_before && solver.solution().time_s == time_before);
  extra.push_back({"rejected_attempts", static_cast<double>(solver.counters().halvings)});
  const Status offered = recorder.Append(solver);
  check("rejected_state_is_refused", !offered.ok());
  check("refusal_is_a_generation_conflict", !offered.ok() && offered.error().code == Code::generation_conflict);
  check("series_still_has_two_cuts", recorder.cuts() == 2);

  // The series stays usable.
  Need(solver.AdvanceTo(120.0), "advancing to 120 s after the rejected step");
  check("next_accepted_state_is_appended", recorder.Append(solver).ok());
  const Result<std::string> identity = recorder.Publish();
  check("series_is_published", identity.ok());
  if (identity.ok()) {
    const Result<Archive::Series> series = Archive::Series::Open(directory, identity.value(), Archive::kSeriesSchema);
    check("published_series_opens", series.ok());
    bool three_accepted = series.ok() && series.value().info().cuts == 3;
    std::uint64_t last_generation = 0;
    for (std::uint64_t k = 0; three_accepted && k < 3; ++k) {
      const Result<Archive::CutInfo> cut = series.value().Cut(k);
      three_accepted = cut.ok() && cut.value().elapsed_s == 60.0 * static_cast<double>(k) &&
                       (k == 0 || cut.value().generation > last_generation);
      if (cut.ok()) last_generation = cut.value().generation;
    }
    check("published_series_holds_the_three_accepted_cuts", three_accepted);
  }
  rows.Judge("archive.fault.rejected_state", failed == 0, failed, 0.0, "==", "failed checks",
             "the rule itself: only a state produced by an accepted step is a cut (E4; item 31, reading w)",
             failed == 0 ? "the rejected state is refused as a generation conflict and the series holds the accepted cuts"
                         : "first failed check: " + first_failed + (offered.ok() ? "" : "; refusal: " + offered.error().Describe()),
             "series " + directory, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "amhd-run", "amhd-inspect", "examples"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  if (a.get("amhd-run").empty() || a.get("amhd-inspect").empty() || a.get("examples").empty()) {
    std::cerr << "usage: amhd-test-solar-archive --group-dir DIR --group solar --test-name NAME --amhd-run PROGRAM "
                 "--amhd-inspect PROGRAM --examples DIR [--only solver|epochs|fault]\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "archive"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = a.get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Setup at;
  at.amhd_run = a.get("amhd-run");
  at.amhd_inspect = a.get("amhd-inspect");
  at.examples = a.get("examples");
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("solver")) {
    at.scratch = ctx.value().group_dir() + "/archive/solver";
    RunFamily(rows,
              {"archive.solver.roundtrip", "archive.solver.psi_paths", "archive.solver.replay",
               "archive.solver.energy_convention"},
              [&] { SolverRows(rows, at); });
  }
  if (want("epochs")) {
    at.scratch = ctx.value().group_dir() + "/archive/epochs";
    RunFamily(rows, {"archive.solver.complete_epochs"}, [&] { EpochRow(rows, at); });
  }
  if (want("fault")) {
    at.scratch = ctx.value().group_dir() + "/archive/fault";
    RunFamily(rows, {"archive.fault.rejected_state"}, [&] { FaultRow(rows, at); });
  }
  return rows.not_pass ? 1 : 0;
}
