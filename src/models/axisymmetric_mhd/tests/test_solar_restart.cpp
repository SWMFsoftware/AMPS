// tests/test_solar_restart.cpp
//
// The row `cap.restart.bitwise` of part 2, stage B (DECISIONS.md item 30,
// family "Cap invariants": "Restart at a checkpoint, in the pulse and after a
// rejected attempt | Uninterrupted run | Arrays identical bit for bit";
// item 31, readings v and x; proposal Appendix C5).
//
//   amhd-test-solar-restart --group-dir DIR --group solar --test-name NAME
//                           --examples DIR
//
// The run (reading x): examples/solar-cap-1.in (256 x 64, localized drive) as
// the pair transport=full and transport=columns in LOCKSTEP, from 0 to
// 2,100 s with an output every 60 s; the whole interval lies inside the
// drive's pulse of 3,600 s.  The uninterrupted pair is advanced once and its
// arrays are kept at the outputs that follow each restart point.
//
// Three restart points of that one run:
//   checkpoint   the output at 1,800 s (the first multiple of the deck's
//                checkpoint stride).  The payload is marked resumable and is
//                checked with the application's rule (CheckRestartPayload:
//                executable, deck text, geometry, schedule) before the
//                restore.
//   in_pulse     the state two accepted steps after the output at 600 s,
//                between two outputs.
//   rejected     the state right after the first step past the output at
//                1,200 s, whose first attempt the solver's test hook rejects
//                in the first arm: both arms discard it and retry with half
//                the step.
// The payloads of the last two are not taken at an output and are marked not
// resumable, as the application would mark them; they are restored through
// the solver's own restore after the payload reader has checked the bundle.
//
// Every restart goes through the payload: the snapshot of each arm is written
// as a sealed bundle `amhd-restart-1`, read back with its identity and
// restored into a NEW solver object (without the test hook).  The restored
// pair advances in lockstep through the next five outputs.
//
// Measure: the number of array elements, over both arms, the five outputs
// after each restart point and the arrays mass, pr, ptheta, lz, etot,
// tag_mass, flux_r, flux_theta and flux_phi, whose bits differ from the
// uninterrupted run, plus one for every output at which the time, the
// generation, the count of accepted steps or the last step size differs.
// Gate: zero.  Oracle: the uninterrupted run itself (C5).
//
// Status rules: the run must contain the rejected attempt (at least one
// halving in each arm of the uninterrupted pair, none before the hook is
// armed); otherwise the fixture did not do what the row needs and the row is
// ERROR, never PASS.  Files: <group-dir>/restart/, removed first.  Units: SI;
// times in seconds since the start of the run.
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_output.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/status.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

constexpr double kOutputStride_s = 60.0;
constexpr int kOutputs = 35;            // 2,100 s
constexpr int kOutputsAfterRestart = 5;  // compared after each restart point
constexpr int kArms = 2;

// A restart point: the output it follows and how the state is reached.
struct Point {
  const char* name;
  int after_output;    // the restart state lies at or after this output
  int extra_steps;     // accepted lockstep steps beyond that output
  bool reject_first;   // the first of those steps has a rejected attempt
  bool at_output;      // the state is an output of the schedule
};
constexpr Point kPoints[] = {{"in_pulse", 10, 2, false, false},
                             {"rejected", 20, 1, true, false},
                             {"checkpoint", 30, 0, false, true}};

// What is compared at an output.
struct Kept {
  MeridianSolution solution;
  std::uint64_t steps = 0;
  double last_dt_s = 0.0;
};

std::uint64_t BitDifferences(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return std::max(a.size(), b.size());
  std::uint64_t n = 0;
  for (std::size_t k = 0; k < a.size(); ++k)
    if (std::memcmp(&a[k], &b[k], sizeof(double)) != 0) ++n;
  return n;
}

// Differing array elements and differing header values of one arm at one output.
struct Difference {
  std::uint64_t elements = 0, headers = 0;
};
Difference Compare(const Kept& reference, const MeridianSolver& solver, int tags) {
  Difference d;
  const MeridianSolution& a = reference.solution;
  const MeridianSolution& b = solver.solution();
  d.elements += BitDifferences(a.mass, b.mass) + BitDifferences(a.pr, b.pr) + BitDifferences(a.ptheta, b.ptheta) +
                BitDifferences(a.lz, b.lz) + BitDifferences(a.etot, b.etot) +
                BitDifferences(a.fluxes.flux_r, b.fluxes.flux_r) + BitDifferences(a.fluxes.flux_theta, b.fluxes.flux_theta) +
                BitDifferences(a.fluxes.flux_phi, b.fluxes.flux_phi);
  for (int q = 0; q < tags; ++q)
    d.elements += BitDifferences(a.tag_mass[static_cast<std::size_t>(q)], b.tag_mass[static_cast<std::size_t>(q)]);
  if (std::memcmp(&a.time_s, &b.time_s, sizeof(double)) != 0 || a.generation != b.generation ||
      reference.steps != solver.counters().steps ||
      std::memcmp(&reference.last_dt_s, &solver.counters().last_dt_s, sizeof(double)) != 0)
    d.headers = 1;
  return d;
}

void RestartRow(Rows& rows, const std::string& examples, const std::string& scratch) {
  const auto t0 = std::chrono::steady_clock::now();
  std::error_code ec;
  fs::remove_all(scratch, ec);
  Need(MakeDirectories(scratch), "scratch directory " + scratch);

  // ---- the deck, resolved as apps/run_solar.cpp resolves it ------------------------
  const std::string card = ReadFile(examples + "/solar-cap-1.in");
  Require(!card.empty(), "the example deck " + examples + "/solar-cap-1.in cannot be read");
  const std::string deck_text = WithDeckValue(card, "stop_s", "2100");
  Require(!deck_text.empty(), "the example deck has no single line stop_s=");
  const ConfigSchema schema = Take(Solar::CapDeckSchema(), "cap deck schema");
  const ParsedConfig parsed = Take(ParseConfig(deck_text, schema), "parsing the deck");
  const Solar::CapDeck deck = Take(Solar::ResolveCapDeck(parsed), "resolving the deck");
  Require(deck.options.transport == MeridianTransport::full, "the example deck states transport=full");
  Require(deck.setup.driver.duration_s >= kOutputStride_s * kOutputs, "the run lies inside the drive's pulse");
  const MeridianMesh mesh = Take(Solar::MakeCapMesh(deck), "cap mesh");
  const Solar::ProblemPtr problem = Take(Solar::MakeCapProblem(deck), "cap problem");
  std::array<MeridianOptions, kArms> options;
  options[0] = deck.options;
  options[0].sector_cells = Solar::CapSectorCells(deck);
  options[1] = options[0];
  options[1].transport = MeridianTransport::columns;
  const int tags = options[0].tags;
  // The configuration text of a comparison run's payloads (reading v).
  const std::string payload_config = parsed.canonical_text() + "compare_columns=true\n";
  const std::string executable_sha256 = Take(ExecutableIdentity(), "identity of this program").second;
  std::vector<double> schedule;
  for (int k = 1; k <= kOutputs; ++k) schedule.push_back(kOutputStride_s * k);

  // ---- the uninterrupted pair ---------------------------------------------------------
  // The hook of the first arm rejects one first attempt when it is armed.
  auto armed = std::make_shared<bool>(false);
  std::array<MeridianOptions, kArms> hooked = options;
  hooked[0].stage_fault = [armed](int attempt, double) {
    if (!*armed || attempt != 0) return false;
    *armed = false;
    return true;
  };
  std::vector<std::unique_ptr<MeridianSolver>> pair_owner;
  std::vector<MeridianSolver*> pair;
  for (int a = 0; a < kArms; ++a) {
    pair_owner.push_back(std::make_unique<MeridianSolver>(
        Take(MeridianSolver::Create(mesh, problem, hooked[static_cast<std::size_t>(a)], deck.start_s), "an arm of the pair")));
    pair.push_back(pair_owner.back().get());
  }

  // The snapshot of both arms at a restart point, through the payload.
  struct Restart {
    const Point* point = nullptr;
    std::array<std::string, kArms> directory, identity;
    double time_s = 0.0;
  };
  std::vector<Restart> restarts;
  const auto take_restart = [&](const Point& point, int cursor) {
    Restart r;
    r.point = &point;
    r.time_s = pair[0]->solution().time_s;
    for (int a = 0; a < kArms; ++a) {
      RestartCursor at;
      at.output_cursor = static_cast<std::uint64_t>(cursor);
      at.outputs_total = static_cast<std::uint64_t>(kOutputs);
      at.has_next_knot = cursor < kOutputs;
      if (at.has_next_knot) at.next_knot_s = schedule[static_cast<std::size_t>(cursor)];
      at.resumable = point.at_output;
      const std::size_t au = static_cast<std::size_t>(a);
      r.directory[au] = scratch + "/" + point.name + "-" + MeridianTransportName(options[au].transport);
      r.identity[au] = Take(WriteRestartPayload(r.directory[au], pair[au]->Snapshot(), payload_config, executable_sha256, at),
                            std::string("writing the payload of ") + point.name);
    }
    restarts.push_back(r);
  };

  // kept[output][arm], for the outputs that follow a restart point.
  std::map<int, std::array<Kept, kArms>> kept;
  const auto wanted = [](int output) {
    for (const Point& point : kPoints)
      if (output > point.after_output && output <= point.after_output + kOutputsAfterRestart) return true;
    return false;
  };
  std::uint64_t halvings_before_hook = 0;
  for (int output = 1; output <= kOutputs; ++output) {
    Need(MeridianSolver::AdvanceLockstep(pair, schedule[static_cast<std::size_t>(output) - 1]),
         "advancing the uninterrupted pair to output " + std::to_string(output));
    if (wanted(output)) {
      for (int a = 0; a < kArms; ++a) {
        Kept& k = kept[output][static_cast<std::size_t>(a)];
        k.solution = pair[static_cast<std::size_t>(a)]->solution();
        k.steps = pair[static_cast<std::size_t>(a)]->counters().steps;
        k.last_dt_s = pair[static_cast<std::size_t>(a)]->counters().last_dt_s;
      }
    }
    for (const Point& point : kPoints) {
      if (point.after_output != output) continue;
      if (point.reject_first) {
        halvings_before_hook = pair[0]->counters().halvings + pair[1]->counters().halvings;
        *armed = true;
      }
      // The extra steps are the first steps of the next interval: taking them
      // one by one here is the same sequence as the loop of AdvanceLockstep.
      for (int step = 0; step < point.extra_steps; ++step)
        Need(MeridianSolver::StepLockstep(pair, schedule[static_cast<std::size_t>(output)]),
             std::string("a single lockstep step before the restart point ") + point.name);
      if (point.reject_first) {
        Require(!*armed, "the test hook was never called for the step that it should reject");
        Require(pair[0]->counters().halvings == pair[1]->counters().halvings,
                "the two arms of a lockstep pair count different numbers of rejected attempts");
      }
      take_restart(point, output);
    }
  }
  const std::uint64_t halvings_total = pair[0]->counters().halvings + pair[1]->counters().halvings;
  Require(halvings_before_hook == 0, "the uninterrupted run rejected an attempt before the hook was armed");
  Require(halvings_total == 2, "the uninterrupted run has " + std::to_string(halvings_total) +
                                   " rejected attempts over both arms, expected one in each (the hooked step)");

  // ---- the three restarts ---------------------------------------------------------------
  std::uint64_t differing_elements = 0, differing_headers = 0;
  std::string first_difference;
  Extra extra;
  for (const Restart& r : restarts) {
    std::vector<std::unique_ptr<MeridianSolver>> owner;
    std::vector<MeridianSolver*> restored;
    for (int a = 0; a < kArms; ++a) {
      const std::size_t au = static_cast<std::size_t>(a);
      const RestartPayload payload =
          Take(ReadRestartPayload(r.directory[au], r.identity[au]), std::string("reading the payload of ") + r.point->name);
      if (r.point->at_output) {
        // The application's rule for a checkpoint.
        RestartExpectation expected;
        expected.executable_sha256 = executable_sha256;
        expected.resolved_config = payload_config;
        expected.spherical = mesh.spherical();
        expected.r_face_m = mesh.r_face_m();
        expected.theta_face_rad = mesh.theta_face_rad();
        expected.start_s = deck.start_s;
        expected.output_times_s = schedule;
        Need(CheckRestartPayload(payload, expected), "the application's check of the checkpoint");
      }
      owner.push_back(std::make_unique<MeridianSolver>(
          Take(MeridianSolver::Restore(mesh, problem, options[au], payload.record), std::string("restoring ") + r.point->name)));
      restored.push_back(owner.back().get());
    }
    std::uint64_t elements = 0, headers = 0;
    for (int output = r.point->after_output + 1; output <= r.point->after_output + kOutputsAfterRestart; ++output) {
      Need(MeridianSolver::AdvanceLockstep(restored, schedule[static_cast<std::size_t>(output) - 1]),
           std::string("advancing the restored pair of ") + r.point->name + " to output " + std::to_string(output));
      for (int a = 0; a < kArms; ++a) {
        const Difference d = Compare(kept.at(output)[static_cast<std::size_t>(a)], *restored[static_cast<std::size_t>(a)], tags);
        if ((d.elements > 0 || d.headers > 0) && first_difference.empty())
          first_difference = std::string(r.point->name) + ", arm " + MeridianTransportName(options[static_cast<std::size_t>(a)].transport) +
                             ", output " + std::to_string(output);
        elements += d.elements;
        headers += d.headers;
      }
    }
    extra.push_back({std::string("restart_time_s_") + r.point->name, r.time_s});
    extra.push_back({std::string("differing_elements_") + r.point->name, static_cast<double>(elements)});
    extra.push_back({std::string("differing_headers_") + r.point->name, static_cast<double>(headers)});
    differing_elements += elements;
    differing_headers += headers;
  }
  extra.push_back({"rejected_attempts_per_arm", static_cast<double>(pair[0]->counters().halvings)});
  extra.push_back({"accepted_steps", static_cast<double>(pair[0]->counters().steps)});
  extra.push_back({"outputs_compared_per_restart", static_cast<double>(kOutputsAfterRestart)});
  const double measured = static_cast<double>(differing_elements + differing_headers);
  rows.Judge("cap.restart.bitwise", measured == 0.0, measured, 0.0, "==", "differing values",
             "the uninterrupted lockstep pair (C5; DECISIONS.md item 31, reading x)",
             measured == 0.0 ? "both arms repeat the uninterrupted run bit for bit after a restart at a checkpoint, between two "
                               "outputs inside the pulse, and after a rejected attempt"
                             : "first difference: " + first_difference,
             "payloads in " + scratch, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "examples"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  if (a.get("examples").empty()) {
    std::cerr << "usage: amhd-test-solar-restart --group-dir DIR --group solar --test-name NAME --examples DIR\n";
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "cap-restart"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  const std::string scratch = ctx.value().group_dir() + "/restart";
  RunFamily(rows, {"cap.restart.bitwise"}, [&] { RestartRow(rows, a.get("examples"), scratch); });
  return rows.not_pass ? 1 : 0;
}
