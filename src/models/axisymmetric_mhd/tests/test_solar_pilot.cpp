// tests/test_solar_pilot.cpp -- the timing pilot of the cap campaign of part
// 2, stage B (proposal section 17; DECISIONS.md item 20, term 7; item 30,
// "Timing pilot" and choice h; item 31, reading z).  STATUS: stage B,
// EXPERIMENTAL.  Diagnostics only (prefix cap.pilot.): nothing here has a
// vote, and the pilot is made whether or not the predecessors of the campaign
// pass, because it measures cost and judges no physics.
//
// THE RUN.  The localized drive on 1,024x256 as a comparison pair, both arms
// in lockstep: the configuration of the costliest cases of the run matrix.
// It is made here through the deck layer (amps_mhd/problems/solar_deck.hpp),
// with the solver and the series recorder that amhd-run uses, because the
// run program has no option that stops after a number of steps: exactly 200
// accepted lockstep steps from the start, then one cut of each arm appended
// to its series archive and the archives published.
//
// MEASURED.
//   cap.pilot.cell_steps_per_second     200 steps x cells x 2 arms over the
//                                       wall time of the stepping [1/s]
//   cap.pilot.steps_per_simulated_hour  at the start of the drive [1/h]
//   cap.pilot.peak_resident_GiB         of this process [GiB]
//   cap.pilot.bytes_per_cut             one cut of one arm [bytes]
//
// PROJECTED (reading z) over the eighteen cases of the run matrix, the case
// on 2,048x512 of DECISIONS.md item 38 among them
// (tests/support/cap_campaign_matrix.hpp):
//   steps of a case  = 3 x (pilot steps per simulated second) x stop time
//                      x (radial cells of the case / 1,024)
//                      x (0.35 / Courant number of the case)
//   core seconds     = steps x cells x arms / (cell steps per second)
//   bytes            = (cuts + checkpoints) x arms x (bytes per cut of the
//                      pilot) x (cells of the case / cells of the pilot)
// The factor 3 is the shortening of the step at the peak of the drive,
// applied to the whole run (measured 2.5 on 256x64; reading z).  A
// checkpoint is counted as a whole cut.
//   cap.pilot.projected_core_hours      against 100 core-hours
//   cap.pilot.projected_GiB             against 200 GiB
// Both rows carry `within_budget` (1 or 0).  Item 30: the campaign starts
// without a further question only when both are inside their budget (and no
// predecessor is open); otherwise the projection is reported and the
// implementer waits.
//
// --mesh NRxNTHETA and --steps N exist to exercise this program quickly.
// With either of them every row says that it is not the pilot of item 30.
//
// Files: <group-dir>/pilot/ (removed first), holding the two archives.
// Status rules: an infrastructure failure (a deck that does not resolve, a
// step or an append that is refused) is ERROR of the six rows.  Units: SI.
#include <sys/resource.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_series.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd/status.hpp"
#include "support/cap_campaign_matrix.hpp"
#include "support/child_process.hpp"
#include "support/row_writer.hpp"
#include "support/test_support.hpp"

namespace fs = std::filesystem;
using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;

namespace {

// Item 30: the pilot's mesh and number of accepted steps, and the budget
// (choice h).
constexpr int kPilotNr = 1024, kPilotNtheta = 256, kPilotSteps = 200;
constexpr double kBudgetCoreHours = 100.0, kBudgetGiB = 200.0;
// Reading z: shortening of the step at the peak of the drive, applied to the
// whole run, and the Courant number of the card.
constexpr double kStepSafetyFactor = 3.0, kCardCfl = 0.35;
constexpr double kGiB = 1024.0 * 1024.0 * 1024.0;
// Checkpoint stride of the card [s]: one bundle at the start and at each
// multiple (apps/run_solar.cpp).
constexpr double kCheckpointStride_s = 1800.0;

std::uint64_t DirectoryBytes(const std::string& directory) {
  std::uint64_t bytes = 0;
  for (const auto& entry : fs::recursive_directory_iterator(directory))
    if (entry.is_regular_file()) bytes += entry.file_size();
  return bytes;
}

void Pilot(Rows& rows, const std::string& examples, const std::string& scratch, int nr, int ntheta, int steps) {
  const auto t0 = std::chrono::steady_clock::now();
  const bool formal = nr == kPilotNr && ntheta == kPilotNtheta && steps == kPilotSteps;
  const std::string note = formal ? std::string() : "NOT THE PILOT OF ITEM 30 (another mesh or step count, to exercise the program); ";

  // The deck of the case localized-fine, resolved by the layer amhd-run uses.
  std::string text = ReadFile(examples + "/solar-cap-1.in");
  Require(!text.empty(), "the example deck cannot be read");
  text = WithDeckValue(text, "nr", std::to_string(nr));
  text = WithDeckValue(text, "ntheta", std::to_string(ntheta));
  Require(!text.empty(), "the card has no single nr or ntheta key");
  // The pilot times the configuration of record, which states the
  // shock-front switch (DECISIONS.md item 35; item 31, reading aa).
  text = WithShockSwitch(text, true);
  const ConfigSchema schema = Take(Solar::CapDeckSchema(), "cap deck schema");
  const ParsedConfig parsed = Take(ParseConfig(text, schema), "parsing the deck");
  const Solar::CapDeck deck = Take(Solar::ResolveCapDeck(parsed), "resolving the deck");
  Require(deck.options.transport == MeridianTransport::full && deck.options.tags == 1, "the card is the localized, coupled cap");
  Require(deck.options.shock_switch == MeridianShockSwitch::pressure_jump_1 && deck.options.shock_switch_threshold == kCampaignShockThreshold,
          "the pilot deck states the shock-front switch of the campaign");
  const MeridianMesh mesh = Take(Solar::MakeCapMesh(deck), "cap mesh");
  const Solar::ProblemPtr problem = Take(Solar::MakeCapProblem(deck), "cap problem");
  const int sector_cells = Solar::CapSectorCells(deck);

  // The two arms, as amhd-run --compare-columns makes them.
  static const char* const kArmName[2] = {"full", "columns"};
  std::vector<std::unique_ptr<MeridianSolver>> owned;
  std::vector<MeridianSolver*> pair;
  for (int arm = 0; arm < 2; ++arm) {
    MeridianOptions options = deck.options;
    options.transport = arm == 0 ? MeridianTransport::full : MeridianTransport::columns;
    options.sector_cells = sector_cells;
    owned.push_back(std::make_unique<MeridianSolver>(Take(MeridianSolver::Create(mesh, problem, options, deck.start_s), "an arm of the pair")));
    pair.push_back(owned.back().get());
  }
  fs::remove_all(scratch);
  fs::create_directories(scratch);
  std::vector<MeridianSeriesRecorder> recorders;
  for (int arm = 0; arm < 2; ++arm) {
    SeriesRunInfo info;
    info.run_id = std::string("cap-timing-pilot:") + kArmName[arm];
    info.code_revision = "timing-pilot";
    info.code_tree_digest = std::string(64, '0');
    info.compiler = "not recorded by the timing pilot";
    info.frame = "nonrotating-inertial-polar-axis-1";
    info.origin = "controlled";
    info.clock = "model-elapsed-seconds-1";
    info.eos = "ideal-gas-constant-gamma-1";
    info.composition = "unspecified";
    info.tag_names = {"ejecta"};
    info.capabilities = {"fields", "caches", "regions", "ledger", "tracks"};
    info.capability_mask = 31;
    info.scope = "stage-B:experimental:serial:nonrotating";
    info.config_text = std::string("pilot_arm=") + kArmName[arm] + "\nrun_sector_cells=" + std::to_string(sector_cells) +
                       "\nschema=amhd-run-1\n";
    recorders.push_back(Take(MeridianSeriesRecorder::Create(scratch + "/" + kArmName[arm], *pair[static_cast<std::size_t>(arm)], info),
                             "creating the archive of an arm"));
    Need(recorders.back().Append(*pair[static_cast<std::size_t>(arm)]), "cut 0 of an arm");
  }

  // The 200 accepted lockstep steps.
  const double start_s = pair[0]->solution().time_s;
  const auto step_begin = std::chrono::steady_clock::now();
  for (int n = 0; n < steps; ++n) Need(MeridianSolver::StepLockstep(pair, deck.stop_s), "lockstep step " + std::to_string(n + 1));
  const double step_wall_s = Since(step_begin);
  Require(pair[0]->counters().steps == static_cast<std::uint64_t>(steps) && pair[1]->counters().steps == static_cast<std::uint64_t>(steps),
          "the arms did not accept exactly the requested number of steps");
  const double simulated_s = pair[0]->solution().time_s - start_s;
  Require(simulated_s > 0.0 && simulated_s < deck.setup.driver.duration_s, "the pilot left the interval of the drive");

  // One output of each arm.
  const auto output_begin = std::chrono::steady_clock::now();
  for (int arm = 0; arm < 2; ++arm) {
    Need(recorders[static_cast<std::size_t>(arm)].Append(*pair[static_cast<std::size_t>(arm)]), "the output of an arm");
    Take(recorders[static_cast<std::size_t>(arm)].Publish(), "publishing the archive of an arm");
  }
  const double output_wall_s = Since(output_begin);
  const double bytes_per_cut = static_cast<double>(DirectoryBytes(scratch + "/full/epochs/0000000001"));
  Require(bytes_per_cut > 0.0, "the cut of the coupled arm holds no bytes");
  struct rusage usage {};
  getrusage(RUSAGE_SELF, &usage);
  const double peak_GiB = static_cast<double>(usage.ru_maxrss) * 1024.0 / kGiB;  // ru_maxrss is in kB on Linux

  const double cells = static_cast<double>(nr) * static_cast<double>(ntheta);
  const double throughput = static_cast<double>(steps) * cells * 2.0 / step_wall_s;  // cell steps per second
  const double steps_per_simulated_s = static_cast<double>(steps) / simulated_s;

  // The projection over the run matrix (reading z).
  Matrix matrix;  // the run matrix of item 30
  double core_seconds = 0.0, bytes = 0.0, case_steps_largest = 0.0;
  const std::vector<Case> cases = Cases(matrix);
  for (const Case& c : cases) {
    const int case_nr = c.size.nr + (c.extended ? Extension(c.size.nr).first : 0);
    const double case_cells = static_cast<double>(case_nr) * static_cast<double>(c.size.ntheta);
    const double arms = c.compare ? 2.0 : 1.0;
    const double case_steps = kStepSafetyFactor * steps_per_simulated_s * matrix.stop_s * (static_cast<double>(c.size.nr) / nr) * (kCardCfl / c.cfl);
    case_steps_largest = std::max(case_steps_largest, case_steps);
    core_seconds += case_steps * case_cells * arms / throughput;
    const double cuts = matrix.stop_s / c.stride_s + 1.0, checkpoints = matrix.stop_s / kCheckpointStride_s + 1.0;
    bytes += (cuts + checkpoints) * arms * bytes_per_cut * (case_cells / cells);
  }
  const double core_hours = core_seconds / 3600.0, total_GiB = bytes / kGiB;

  rows.Diagnostic("cap.pilot.cell_steps_per_second", throughput, "1/s",
                  note + "accepted lockstep steps times cells times two arms over the wall time of the stepping; localized drive, "
                         "comparison pair, serial", Since(t0),
                  {{"steps", static_cast<double>(steps)}, {"nr", static_cast<double>(nr)}, {"ntheta", static_cast<double>(ntheta)},
                   {"stepping_wall_s", step_wall_s}, {"output_wall_s", output_wall_s},
                   {"rejected_attempts", static_cast<double>(pair[0]->counters().halvings)}});
  rows.Diagnostic("cap.pilot.steps_per_simulated_hour", steps_per_simulated_s * 3600.0, "1/h",
                  note + "at the start of the drive, where the step is longest", Since(t0), {{"simulated_s", simulated_s}});
  rows.Diagnostic("cap.pilot.peak_resident_GiB", peak_GiB, "GiB", note + "peak resident memory of the process, both arms and both recorders",
                  Since(t0));
  rows.Diagnostic("cap.pilot.bytes_per_cut", bytes_per_cut, "bytes", note + "one cut of the coupled arm in its series archive", Since(t0),
                  {{"bytes_per_cell", bytes_per_cut / cells}});
  rows.Diagnostic("cap.pilot.projected_core_hours", core_hours, "core-hours",
                  note + "serial time of the eighteen cases of the run matrix, with three times the pilot's steps per simulated second "
                         "(reading z); budget 100 core-hours (item 30, choice h)", Since(t0),
                  {{"budget", kBudgetCoreHours}, {"within_budget", core_hours <= kBudgetCoreHours ? 1.0 : 0.0},
                   {"step_safety_factor", kStepSafetyFactor}, {"cases", static_cast<double>(cases.size())},
                   {"largest_steps_of_a_case", case_steps_largest}});
  rows.Diagnostic("cap.pilot.projected_GiB", total_GiB, "GiB",
                  note + "archives of the eighteen cases, a checkpoint counted as a whole cut (reading z); budget 200 GiB (item 30, "
                         "choice h)", Since(t0),
                  {{"budget", kBudgetGiB}, {"within_budget", total_GiB <= kBudgetGiB ? 1.0 : 0.0}});
  std::cout << "pilot: " << throughput << " cell steps/s, " << steps_per_simulated_s * 3600.0 << " steps per simulated hour, "
            << bytes_per_cut << " bytes per cut; projection " << core_hours << " core-hours and " << total_GiB << " GiB\n";
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "examples", "mesh", "steps"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const Args& a = args.value();
  const char* usage = "usage: amhd-test-solar-pilot --group-dir DIR --group solar --test-name NAME --examples DIR [--mesh NRxNTHETA] [--steps N]\n";
  if (a.get("examples").empty()) {
    std::cerr << usage;
    return 2;
  }
  int nr = kPilotNr, ntheta = kPilotNtheta, steps = kPilotSteps;
  if (a.has("mesh")) {
    const std::string mesh = a.get("mesh");
    const std::size_t x = mesh.find('x');
    nr = x == std::string::npos ? 0 : std::atoi(mesh.substr(0, x).c_str());
    ntheta = x == std::string::npos ? 0 : std::atoi(mesh.substr(x + 1).c_str());
  }
  if (a.has("steps")) steps = std::atoi(a.get("steps").c_str());
  if (nr < 8 || ntheta < 8 || steps < 1) {
    std::cerr << usage;
    return 2;
  }
  auto ctx = RunContext::Open(a.get("group-dir"), a.get("group"), a.get("test-name", "cap-pilot"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  RunFamily(rows,
            {"cap.pilot.cell_steps_per_second", "cap.pilot.steps_per_simulated_hour", "cap.pilot.peak_resident_GiB",
             "cap.pilot.bytes_per_cut", "cap.pilot.projected_core_hours", "cap.pilot.projected_GiB"},
            [&] { Pilot(rows, a.get("examples"), ctx.value().group_dir() + "/pilot", nr, ntheta, steps); });
  return rows.not_pass ? 1 : 0;
}
