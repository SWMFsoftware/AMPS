// tests/test_transaction.cpp -- the writer is transactional and strict
// (proposal C1: "Write to a fresh sibling temporary directory.  Close and
// sync files and directories ...  Publish by same-filesystem atomic rename
// without replacement.  Interrupted publication is detectable and yields no
// archive."; E4: "the cut is rejected state"; C2 normative arrays).
//
//   amhd-test-archive-transaction --scratch <directory>
//
// What is shown
//   A. a successful publication leaves exactly the archive (no temporary
//      sibling), with both publication methods;
//   B. publishing onto an existing name is refused -- archive, empty
//      directory, file or dangling link, whether it existed before the
//      writer started or appeared while it was writing -- and the existing
//      entry is byte-identical afterwards;
//   C. a failure before sealing publishes nothing: a dropped writer, an
//      abandoned writer, a refused cut, an operating-system failure
//      (permission, file-size limit) and a crashed process (the child calls
//      _exit without publishing).  Only the crash can leave anything behind:
//      an in-progress sibling that carries no seal and that the reader
//      refuses by name and by content;
//   D. the writer enforces the normative names, dtypes, shapes and units,
//      the order of the cuts and the generation lineage BEFORE anything of
//      the offending cut is written, and every later call returns the first
//      error.
//
// Not covered here (stated in the README): a power loss in the middle of
// the rename, and the durability guarantee of fsync itself.
#include <fcntl.h>
#include <signal.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "amps_mhd/reader.hpp"
#include "amps_mhd/writer.hpp"
#include "fixture_writer.hpp"
#include "test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::Archive;
using namespace amhd_archive_test;

namespace {

const char* const kProgram = "amhd-test-archive-transaction";

std::string Names(const std::string& directory) {
  std::string joined;
  for (const std::string& name : ListNames(directory)) joined += name + " ";
  return joined;
}

bool Exists(const std::string& path) {
  struct stat st;
  return ::lstat(path.c_str(), &st) == 0;
}

// Entries of `directory` that carry the writer's in-progress infix.
std::vector<std::string> Leftovers(const std::string& directory) {
  std::vector<std::string> found;
  for (const std::string& name : ListNames(directory)) {
    if (name.find(kInProgressInfix) != std::string::npos) found.push_back(name);
  }
  return found;
}

// Run `body` in a child process and return its exit status (-1 if it did
// not exit normally).  The child leaves through _exit: no destructor of the
// parent's objects runs twice and no buffered output is duplicated.
int InChild(const std::function<int()>& body) {
  std::fflush(stdout);
  std::fflush(stderr);
  const pid_t pid = ::fork();
  if (pid < 0) return -1;
  if (pid == 0) ::_exit(body());
  int status = 0;
  if (::waitpid(pid, &status, 0) != pid) return -1;
  return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

struct Lab {
  Checker check;
  std::string scratch;
  FixtureSpec spec;

  // A writer with the valid header and `cuts_before` valid cuts appended.
  Result<SeriesWriter> Begin(const std::string& target, std::uint64_t cuts_before,
                             const WriterOptions& options = WriterOptions()) const {
    Result<SeriesWriter> writer = SeriesWriter::Create(target, FixtureHeader(spec), FixtureConfig(spec),
                                                       FixtureRFace(spec), FixtureThetaFace(spec), options);
    if (!writer.ok()) return writer;
    for (std::uint64_t c = 0; c < cuts_before; ++c) {
      FixtureCutStorage storage;
      const Status appended = writer.value().AppendCut(FixtureCutHeader(spec, c), FixtureCutArrays(spec, c, &storage),
                                                       FixtureLedger(spec, c));
      if (!appended.ok()) return appended.error();
    }
    return writer;
  }

  // After a refused operation: the writer is failed, Publish returns the
  // same first error, nothing is published and nothing is left behind.
  void NothingPublished(const std::string& name, SeriesWriter* writer, const std::string& target, Code first_code) {
    const Result<std::string> published = writer->Publish();
    const bool ok = writer->failed() && !writer->published() && !published.ok() &&
                    published.error().code == first_code && !Exists(target) && Leftovers(scratch).empty();
    check.Report(name + " [writer failed, publish returns the first error, nothing on disk]", ok,
                 std::string(writer->failed() ? "failed" : "NOT failed") + ", publish " +
                     (published.ok() ? "ACCEPTED" : std::string("refused with ") + CodeName(published.error().code)) +
                     ", target " + (Exists(target) ? "EXISTS" : "absent") + ", leftovers " +
                     std::to_string(Leftovers(scratch).size()),
                 std::string("failed, publish refused with ") + CodeName(first_code) + ", target absent, leftovers 0");
  }

  // A refused cut: `damage` edits the header, the arrays or the ledger of
  // the cut that follows `cuts_before` valid cuts.
  void RefusedCut(const std::string& name, std::uint64_t cuts_before,
                  const std::function<void(CutHeader*, std::vector<ArrayRef>*, std::string*)>& damage, Code code,
                  const std::vector<std::string>& needles) {
    const std::string target = scratch + "/refused";
    Result<SeriesWriter> writer = Begin(target, cuts_before);
    if (!writer.ok()) {
      check.Report(name, false, "setup failed: " + writer.error().Describe(), "a writer");
      return;
    }
    FixtureCutStorage storage;
    CutHeader header = FixtureCutHeader(spec, cuts_before);
    std::vector<ArrayRef> arrays = FixtureCutArrays(spec, cuts_before, &storage);
    std::string ledger = FixtureLedger(spec, cuts_before);
    damage(&header, &arrays, &ledger);
    // Validation precedes writing: nothing of the offending cut may reach
    // the disk (its directory must not exist when the call returns).
    const std::string cut_directory = writer.value().temporary_directory() + "/" + CutDirectory(cuts_before);
    const Status appended = writer.value().AppendCut(header, arrays, ledger);
    check.Refused(name, appended, code, needles);
    NothingPublished(name, &writer.value(), target, code);
    if (Exists(cut_directory)) {
      check.Report(name + " [offending cut not written]", false, "its directory exists", "no directory");
    }
  }

  // A refused series header.
  void RefusedCreate(const std::string& name,
                     const std::function<void(SeriesHeader*, std::string*, std::vector<double>*, std::vector<double>*)>& damage,
                     Code code, const std::vector<std::string>& needles) {
    const std::string target = scratch + "/refused";
    SeriesHeader header = FixtureHeader(spec);
    std::string config = FixtureConfig(spec);
    std::vector<double> r = FixtureRFace(spec), theta = FixtureThetaFace(spec);
    damage(&header, &config, &r, &theta);
    const Result<SeriesWriter> writer = SeriesWriter::Create(target, header, config, r, theta);
    check.Refused(name, writer, code, needles);
    check.Report(name + " [nothing on disk]", !Exists(target) && Leftovers(scratch).empty(),
                 std::string("target ") + (Exists(target) ? "EXISTS" : "absent") + ", leftovers " +
                     std::to_string(Leftovers(scratch).size()),
                 "target absent, leftovers 0");
  }
};

ArrayRef* Find(std::vector<ArrayRef>* arrays, const std::string& name) {
  for (ArrayRef& array : *arrays) {
    if (array.name == name) return &array;
  }
  return nullptr;
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch"}, &args)) return 2;
  Lab lab;
  lab.scratch = args[0];
  if (!FreshDirectory(lab.scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", lab.scratch.c_str());
    return 2;
  }
  Checker& check = lab.check;
  const std::string& scratch = lab.scratch;
  const FixtureSpec& spec = lab.spec;
  WriterOptions claim;
  claim.publish = PublishMethod::mkdir_claim;

  // =========================================================================
  // A. Successful publication
  // =========================================================================
  const std::string existing = scratch + "/existing";
  std::string existing_identity;
  {
    Result<SeriesWriter> writer = BeginFixture(existing, spec);
    if (!check.Accepted("publish.writer_created", writer)) return check.Finish(kProgram);
    const std::string temporary = writer.value().temporary_directory();
    // While writing: a sibling with the in-progress infix, no target yet.
    check.True("publish.writes_into_a_sibling_temporary_directory",
               temporary.find(existing + kInProgressInfix) == 0 && temporary.size() == existing.size() + 14 + 16 &&
                   Exists(temporary) && !Exists(existing) && Leftovers(scratch).size() == 1,
               "<target>.amhd-partial.<16 hex> exists next to the target; the target does not");
    check.True("publish.temporary_has_no_seal_before_publish",
               !Exists(temporary + "/SEALED") && !Exists(temporary + "/series.txt") && !Exists(temporary + "/index.tsv"),
               "no SEALED, series.txt or index.tsv before Publish");
    check.Refused("publish.reader_refuses_the_in_progress_directory",
                  Series::Open(temporary, std::string(64, '0'), kSeriesSchema), Code::invalid_input,
                  {"in-progress directory"});
    check.True("publish.state_before", !writer.value().published() && !writer.value().failed() &&
                                           writer.value().cut_count() == 3 &&
                                           writer.value().target_directory() == existing,
               "not published, not failed, 3 cuts");
    const Result<std::string> identity = writer.value().Publish();
    if (!check.Accepted("publish.accepted", identity)) return check.Finish(kProgram);
    existing_identity = identity.value();
    check.Equal("publish.only_the_archive_remains", Names(scratch), "existing ");
    check.True("publish.state_after", writer.value().published() && !writer.value().failed() && !Exists(temporary),
               "published, temporary directory gone");
    check.Accepted("publish.archive_opens", Series::Open(existing, existing_identity, kSeriesSchema));
    check.Refused("publish.second_publish_refused", writer.value().Publish(), Code::invalid_input,
                  {"already published"});
    FixtureCutStorage storage;
    check.Refused("publish.append_after_publish_refused",
                  writer.value().AppendCut(FixtureCutHeader(spec, 0), FixtureCutArrays(spec, 0, &storage),
                                           FixtureLedger(spec, 0)),
                  Code::invalid_input, {"already published"});
    check.Refused("publish.track_after_publish_refused", writer.value().AddTrackTable("limits", "a\tb\n1\t2\n"),
                  Code::invalid_input, {"already published"});
  }
  const std::string existing_tree = TreeDigest(existing);
  check.Equal("publish.archive_survives_the_writer_object", TreeDigest(existing), existing_tree);

  // =========================================================================
  // B. Never replace an existing entry
  // =========================================================================
  FixtureSpec second = spec;
  second.key = spec.key + 5;
  second.run_id = "fixture-second";
  for (const WriterOptions& options : {WriterOptions(), claim}) {
    const std::string tag = options.publish == PublishMethod::automatic ? "rename_noreplace" : "mkdir_claim";
    // The target is an archive before the writer starts.
    check.Refused("existing." + tag + ".create_refused", BeginFixture(existing, second, options), Code::invalid_input,
                  {"already exists", "never replaced"});
    check.Equal("existing." + tag + ".archive_byte_identical", TreeDigest(existing) + " " + Names(scratch),
                existing_tree + " existing ");
    // The target appears while the writer is writing (publication race).
    const std::string raced = scratch + "/raced";
    Result<SeriesWriter> loser = BeginFixture(raced, second, options);
    if (check.Accepted("race." + tag + ".loser_created", loser)) {
      const Result<std::string> winner = WriteFixture(raced, spec);
      check.Accepted("race." + tag + ".winner_published", winner);
      const std::string raced_tree = TreeDigest(raced);
      const Result<std::string> late = loser.value().Publish();
      check.Refused("race." + tag + ".late_publish_refused", late, Code::invalid_input,
                    {"already exists", "nothing was replaced"});
      check.Equal("race." + tag + ".winner_byte_identical", TreeDigest(raced), raced_tree);
      check.True("race." + tag + ".winner_still_opens",
                 winner.ok() && Series::Open(raced, winner.value(), kSeriesSchema).ok(),
                 "the first archive is intact under its identity");
      check.True("race." + tag + ".loser_failed_and_cleaned",
                 loser.value().failed() && !loser.value().published() && Leftovers(scratch).empty(),
                 "the losing writer is failed and left no temporary directory");
      check.Refused("race." + tag + ".loser_stays_failed", loser.value().Publish(), Code::invalid_input,
                    {"already exists"});
    }
    RemoveTree(raced);
    // Other kinds of entries that appear at the target name.
    const struct {
      const char* kind;
      std::function<void(const std::string&)> make;
    } entries[] = {
        {"empty_directory", [](const std::string& p) { ::mkdir(p.c_str(), 0777); }},
        {"regular_file", [](const std::string& p) { WriteFile(p, "precious\n"); }},
        {"dangling_symlink", [](const std::string& p) {
           if (::symlink("nowhere", p.c_str()) != 0) std::perror("symlink");
         }},
    };
    for (const auto& entry : entries) {
      const std::string target = scratch + "/occupied";
      Result<SeriesWriter> writer = BeginFixture(target, second, options);
      if (!writer.ok()) {
        check.Report("occupied." + tag + "." + entry.kind, false, writer.error().Describe(), "a writer");
        continue;
      }
      entry.make(target);
      check.Refused("occupied." + tag + "." + entry.kind + ".publish_refused", writer.value().Publish(),
                    Code::invalid_input, {"already exists", "nothing was replaced"});
      // The entry must still be exactly what was put there.
      struct stat st;
      const bool still = ::lstat(target.c_str(), &st) == 0;
      const bool same_kind = still && ((std::string(entry.kind) == "empty_directory" && S_ISDIR(st.st_mode) &&
                                        ListNames(target).empty()) ||
                                       (std::string(entry.kind) == "regular_file" && S_ISREG(st.st_mode) &&
                                        ReadFile(target) == "precious\n") ||
                                       (std::string(entry.kind) == "dangling_symlink" && S_ISLNK(st.st_mode)));
      check.True("occupied." + tag + "." + entry.kind + ".entry_untouched", same_kind && Leftovers(scratch).empty(),
                 "the existing entry is unchanged and no temporary directory remains");
      // Also refused up front when it exists before the writer starts.
      check.Refused("occupied." + tag + "." + entry.kind + ".create_refused", BeginFixture(target, second, options),
                    Code::invalid_input, {"already exists"});
      std::error_code ec;
      fs::remove_all(target, ec);
    }
  }
  check.Equal("existing.archive_byte_identical_after_all_attempts", TreeDigest(existing) + " " + Names(scratch),
              existing_tree + " existing ");

  // =========================================================================
  // C. Failure before sealing publishes nothing
  // =========================================================================
  const std::string target = scratch + "/unpublished";
  {
    std::string temporary;
    {
      Result<SeriesWriter> writer = BeginFixture(target, spec);
      if (writer.ok()) temporary = writer.value().temporary_directory();
      check.True("dropped.temporary_exists_while_writing", writer.ok() && Exists(temporary),
                 "the in-progress directory exists");
    }  // dropped without Publish
    check.True("dropped.writer_leaves_nothing", !temporary.empty() && !Exists(temporary) && !Exists(target) &&
                                                    Names(scratch) == "existing ",
               "no target, no temporary directory");
  }
  {
    Result<SeriesWriter> writer = BeginFixture(target, spec);
    if (check.Accepted("abandoned.writer_created", writer)) {
      writer.value().Abandon();
      check.True("abandoned.writer_leaves_nothing", !Exists(target) && Names(scratch) == "existing " &&
                                                        writer.value().failed(),
                 "no target, no temporary directory, writer failed");
      check.Refused("abandoned.publish_refused", writer.value().Publish(), Code::invalid_input, {"abandoned"});
      FixtureCutStorage storage;
      check.Refused("abandoned.append_refused",
                    writer.value().AppendCut(FixtureCutHeader(spec, 0), FixtureCutArrays(spec, 0, &storage),
                                             FixtureLedger(spec, 0)),
                    Code::invalid_input, {"abandoned"});
    }
  }
  {
    // A moved-from writer and its destination.
    Result<SeriesWriter> writer = BeginFixture(target, spec);
    if (check.Accepted("moved.writer_created", writer)) {
      SeriesWriter moved = std::move(writer.value());
      check.Refused("moved.source_is_unusable", writer.value().Publish(), Code::invalid_input, {"moved from"});
      const Result<std::string> identity = moved.Publish();
      check.True("moved.destination_publishes", identity.ok() && Exists(target + "/SEALED"), "published");
      RemoveTree(target);
    }
  }
  {
    // Crash: the child writes all cuts and leaves through _exit(9) without
    // publishing.  No destructor runs, so the in-progress directory stays.
    const int status = InChild([&]() {
      Result<SeriesWriter> writer = BeginFixture(target, spec);
      if (!writer.ok()) return 3;
      ::_exit(9);
      return 0;
    });
    check.Equal("crash.child_exit_status", std::to_string(status), "9");
    const std::vector<std::string> left = Leftovers(scratch);
    check.True("crash.nothing_published", !Exists(target), "the target does not exist");
    check.Equal("crash.one_in_progress_sibling", std::to_string(left.size()), "1");
    if (left.size() == 1) {
      const std::string partial = scratch + "/" + left[0];
      check.True("crash.leftover_is_named_in_progress",
                 left[0].compare(0, std::string("unpublished").size() + 14, std::string("unpublished") + kInProgressInfix) == 0,
                 "unpublished.amhd-partial.<suffix>");
      check.True("crash.leftover_has_no_seal",
                 !Exists(partial + "/SEALED") && !Exists(partial + "/series.txt") && !Exists(partial + "/index.tsv") &&
                     Exists(partial + "/epochs/0000000002/mass.bin"),
                 "payload present, no SEALED, no series.txt, no index.tsv");
      check.Refused("crash.reader_refuses_leftover_by_name", Series::Open(partial, existing_identity, kSeriesSchema),
                    Code::invalid_input, {"in-progress directory", "not a published archive"});
      // A fresh writer for the same target neither adopts nor removes it.
      const Result<std::string> again = WriteFixture(target, spec);
      check.True("crash.new_writer_publishes_without_adopting_leftover",
                 again.ok() && again.value() == existing_identity && Exists(partial) && Leftovers(scratch).size() == 1,
                 "published the same archive; the leftover is still there, untouched");
      RemoveTree(target);
      // Renamed by hand to a published-looking name it is still refused.
      std::error_code ec;
      fs::rename(partial, target, ec);
      check.Refused("crash.reader_refuses_leftover_renamed_by_hand", Series::Open(target, existing_identity, kSeriesSchema),
                    Code::invalid_input, {"SEALED", "not a published archive"});
      RemoveTree(target);
    }
    for (const std::string& name : Leftovers(scratch)) RemoveTree(scratch + "/" + name);
  }
  {
    // Crash during the very first write (nothing but the grid on disk).
    const int status = InChild([&]() {
      Result<SeriesWriter> writer = lab.Begin(target, 0);
      if (!writer.ok()) return 3;
      ::_exit(9);
      return 0;
    });
    const std::vector<std::string> left = Leftovers(scratch);
    check.True("crash_early.nothing_published", status == 9 && !Exists(target) && left.size() == 1,
               "exit 9, no target, one in-progress sibling");
    if (left.size() == 1) {
      check.Refused("crash_early.reader_refuses_leftover",
                    Series::Open(scratch + "/" + left[0], existing_identity, kSeriesSchema), Code::invalid_input,
                    {"in-progress directory"});
    }
    for (const std::string& name : left) RemoveTree(scratch + "/" + name);
  }
  if (::geteuid() != 0) {
    // Operating-system refusal in the middle of the series: the directory
    // that receives the cuts becomes read-only after the first cut.
    Result<SeriesWriter> writer = lab.Begin(target, 1);
    if (check.Accepted("io_failure.writer_created", writer)) {
      const std::string temporary = writer.value().temporary_directory();
      ::chmod((temporary + "/epochs").c_str(), 0500);
      FixtureCutStorage storage;
      const Status appended = writer.value().AppendCut(FixtureCutHeader(spec, 1), FixtureCutArrays(spec, 1, &storage),
                                                       FixtureLedger(spec, 1));
      check.Refused("io_failure.append_refused", appended, Code::io_failure, {"epochs/0000000001"});
      lab.NothingPublished("io_failure", &writer.value(), target, Code::io_failure);
      check.True("io_failure.temporary_removed_despite_permissions", !Exists(temporary), "temporary directory gone");
    }
  } else {
    std::printf("SKIP io_failure.append_refused | running as root: permissions cannot deny access\n");
  }
  {
    // Operating-system refusal of a write (the file-size limit stands in
    // for a full disk).  Run in a child because the limit is per process.
    //   0 as required; 1 setup failed; 2 the cut was accepted; 3 wrong error
    //   class; 4 publish not refused; 5 something was published or left.
    const int status = InChild([&]() {
      Result<SeriesWriter> writer = lab.Begin(target, 1);
      if (!writer.ok()) return 1;
      ::signal(SIGXFSZ, SIG_IGN);
      struct rlimit limit;
      limit.rlim_cur = 20;  // bytes: smaller than any array of a cut
      limit.rlim_max = 20;
      if (::setrlimit(RLIMIT_FSIZE, &limit) != 0) return 1;
      FixtureCutStorage storage;
      const Status appended = writer.value().AppendCut(FixtureCutHeader(spec, 1), FixtureCutArrays(spec, 1, &storage),
                                                       FixtureLedger(spec, 1));
      if (appended.ok()) return 2;
      if (appended.error().code != Code::io_failure) return 3;
      if (writer.value().Publish().ok() || !writer.value().failed()) return 4;
      if (Exists(target) || !Leftovers(scratch).empty()) return 5;
      return 0;
    });
    check.Equal("write_failure.file_size_limit [0 = refused with io_failure, nothing published or left]",
                std::to_string(status), "0");
    check.True("write_failure.nothing_on_disk", !Exists(target) && Leftovers(scratch).empty(),
               "no target and no temporary directory after the child");
  }
  {
    // Publishing an empty series is refused.
    Result<SeriesWriter> writer = lab.Begin(target, 0);
    if (check.Accepted("empty_series.writer_created", writer)) {
      check.Refused("empty_series.publish_refused", writer.value().Publish(), Code::invalid_input,
                    {"at least one cut"});
      lab.NothingPublished("empty_series", &writer.value(), target, Code::invalid_input);
    }
  }
  // Targets that cannot be used.
  check.Refused("target.parent_does_not_exist", BeginFixture(scratch + "/no-such-parent/series", spec),
                Code::io_failure, {"parent directory"});
  check.Refused("target.in_progress_name", BeginFixture(scratch + "/x" + kInProgressInfix + "y", spec),
                Code::invalid_input, {"in-progress infix"});
  check.Refused("target.empty_name", BeginFixture("", spec), Code::invalid_input, {"directory name"});
  check.Refused("target.dot_dot", BeginFixture(scratch + "/..", spec), Code::invalid_input, {"directory name"});
  check.Equal("target.refusals_left_nothing", Names(scratch), "existing ");

  // =========================================================================
  // D. Validation before writing (C2, E4)
  // =========================================================================
  using Header = CutHeader;
  using Arrays = std::vector<ArrayRef>;
  // Order and lineage of the cuts.
  lab.RefusedCut("order.first_cut_must_be_ordinal_0", 0, [](Header* h, Arrays*, std::string*) { h->ordinal = 1; },
                 Code::generation_conflict, {"appended in order", "next ordinal is 0"});
  lab.RefusedCut("order.skipped_ordinal", 1, [](Header* h, Arrays*, std::string*) { h->ordinal = 2; },
                 Code::generation_conflict, {"appended in order", "next ordinal is 1"});
  lab.RefusedCut("order.repeated_ordinal", 1, [](Header* h, Arrays*, std::string*) { h->ordinal = 0; },
                 Code::generation_conflict, {"appended in order"});
  lab.RefusedCut("lineage.stale_generation", 1, [](Header* h, Arrays*, std::string*) { h->generation = 99; },
                 Code::generation_conflict, {"generation 99 does not exceed 100", "stale or rejected state"});
  lab.RefusedCut("lineage.rejected_state_same_generation", 1,
                 [](Header* h, Arrays*, std::string*) { h->generation = 100; }, Code::generation_conflict,
                 {"generation 100 does not exceed 100"});
  lab.RefusedCut("lineage.time_not_increasing", 1, [](Header* h, Arrays*, std::string*) { h->elapsed_s = 0.0; },
                 Code::generation_conflict, {"elapsed time does not increase"});
  lab.RefusedCut("lineage.time_decreasing", 1, [](Header* h, Arrays*, std::string*) { h->elapsed_s = -1.0; },
                 Code::generation_conflict, {"elapsed time does not increase"});
  lab.RefusedCut("lineage.accepted_steps_not_increasing", 1,
                 [](Header* h, Arrays*, std::string*) { h->accepted_steps = 0; }, Code::generation_conflict,
                 {"accepted step count does not increase"});
  lab.RefusedCut("lineage.cumulative_count_decreasing", 2,
                 [](Header* h, Arrays*, std::string*) { h->rejections_total = 0; }, Code::generation_conflict,
                 {"cumulative"});
  // epoch.txt values.
  lab.RefusedCut("epoch.nan_time", 0,
                 [](Header* h, Arrays*, std::string*) { h->elapsed_s = std::numeric_limits<double>::quiet_NaN(); },
                 Code::invalid_input, {"elapsed_s"});
  // A non-finite clock is a malformed record (invalid input); a non-finite
  // or out-of-range diagnostic of the state is nonphysical.
  lab.RefusedCut("epoch.infinite_timestep", 0,
                 [](Header* h, Arrays*, std::string*) { h->dt_s = std::numeric_limits<double>::infinity(); },
                 Code::nonphysical, {"dt_s"});
  lab.RefusedCut("epoch.negative_cfl", 0, [](Header* h, Arrays*, std::string*) { h->cfl = -0.1; },
                 Code::nonphysical, {"cfl"});
  lab.RefusedCut("epoch.nan_divergence_residual", 0, [](Header* h, Arrays*, std::string*) {
                   h->max_div_b_residual = std::numeric_limits<double>::quiet_NaN();
                 }, Code::nonphysical, {"max_div_b_residual"});
  lab.RefusedCut("epoch.zero_minimum_density", 0, [](Header* h, Arrays*, std::string*) { h->min_rho_kg_m3 = 0.0; },
                 Code::nonphysical, {"min_rho_kg_m3"});
  lab.RefusedCut("epoch.negative_minimum_pressure", 0, [](Header* h, Arrays*, std::string*) { h->min_p_Pa = -1.0; },
                 Code::nonphysical, {"min_p_Pa"});
  lab.RefusedCut("epoch.mask_beyond_capabilities", 0, [](Header* h, Arrays*, std::string*) { h->capability_mask = 8; },
                 Code::invalid_input, {"capability_mask"});
  lab.RefusedCut("epoch.scope_with_space", 0, [](Header* h, Arrays*, std::string*) { h->scope = "full run"; },
                 Code::invalid_input, {"scope"});
  lab.RefusedCut("epoch.empty_scope", 0, [](Header* h, Arrays*, std::string*) { h->scope.clear(); },
                 Code::invalid_input, {"scope"});
  // Arrays: names, dtypes, shapes, units, counts, content.
  lab.RefusedCut("arrays.required_array_missing", 0, [](Header*, Arrays* a, std::string*) {
                   for (std::size_t k = 0; k < a->size(); ++k) {
                     if ((*a)[k].name == "etot") {
                       a->erase(a->begin() + static_cast<std::ptrdiff_t>(k));
                       break;
                     }
                   }
                 }, Code::invalid_input, {"required array 'etot' is missing"});
  lab.RefusedCut("arrays.tag_array_missing", 0, [](Header*, Arrays* a, std::string*) {
                   for (std::size_t k = 0; k < a->size(); ++k) {
                     if ((*a)[k].name == "tag_mass_0") {
                       a->erase(a->begin() + static_cast<std::ptrdiff_t>(k));
                       break;
                     }
                   }
                 }, Code::invalid_input, {"required array 'tag_mass_0' is missing"});
  lab.RefusedCut("arrays.no_arrays_at_all", 0, [](Header*, Arrays* a, std::string*) { a->clear(); },
                 Code::invalid_input, {"required array"});
  lab.RefusedCut("arrays.unknown_name", 0, [](Header*, Arrays* a, std::string*) { Find(a, "etot")->name = "energy"; },
                 Code::invalid_input, {"'energy'"});
  lab.RefusedCut("arrays.name_with_path", 0, [](Header*, Arrays* a, std::string*) { Find(a, "etot")->name = "../etot"; },
                 Code::invalid_input, {"../etot"});
  lab.RefusedCut("arrays.tag_beyond_declared", 0, [](Header*, Arrays* a, std::string*) {
                   ArrayRef extra = *Find(a, "tag_mass_0");
                   extra.name = "tag_mass_1";
                   a->push_back(extra);
                 }, Code::invalid_input, {"'tag_mass_1'"});
  lab.RefusedCut("arrays.supplied_twice", 0, [](Header*, Arrays* a, std::string*) { a->push_back(*Find(a, "mass")); },
                 Code::invalid_input, {"'mass' is supplied twice"});
  lab.RefusedCut("arrays.wrong_dtype", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->dtype = DType::u64; },
                 Code::invalid_input, {"'mass'", "f64"});
  lab.RefusedCut("arrays.wrong_shape_transposed", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->shape = {2, 3}; },
                 Code::invalid_input, {"'mass'", "3,2"});
  lab.RefusedCut("arrays.wrong_shape_of_face_array", 0,
                 [](Header*, Arrays* a, std::string*) { Find(a, "flux_r")->shape = {3, 2}; }, Code::invalid_input,
                 {"'flux_r'", "4,2"});
  lab.RefusedCut("arrays.vector_without_trailing_3", 0,
                 [](Header*, Arrays* a, std::string*) { Find(a, "v")->shape = {3, 2}; }, Code::invalid_input,
                 {"'v'", "3,2,3"});
  lab.RefusedCut("arrays.wrong_unit", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->unit = "g"; },
                 Code::invalid_input, {"'mass'", "kg"});
  lab.RefusedCut("arrays.count_differs_from_shape", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->count = 5; },
                 Code::invalid_input, {"mass"});
  lab.RefusedCut("arrays.null_data", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->data = nullptr; },
                 Code::invalid_input, {"mass"});
  {
    static const std::vector<double> with_nan = {1.0, 2.0, std::numeric_limits<double>::quiet_NaN(), 4.0, 5.0, 6.0};
    static const std::vector<double> with_inf = {1.0, -std::numeric_limits<double>::infinity(), 3.0, 4.0, 5.0, 6.0};
    static const std::vector<std::uint8_t> bad_region = {0, 1, 2, 6, 4, 5};
    static const std::vector<std::uint8_t> bad_valid = {0, 1, 2, 1, 0, 1};
    lab.RefusedCut("arrays.nan_content", 0, [](Header*, Arrays* a, std::string*) { Find(a, "mass")->data = with_nan.data(); },
                   Code::nonphysical, {"mass", "element 2"});
    lab.RefusedCut("arrays.infinite_content", 0,
                   [](Header*, Arrays* a, std::string*) { Find(a, "flux_phi")->data = with_inf.data(); },
                   Code::nonphysical, {"flux_phi", "element 1"});
    lab.RefusedCut("arrays.unknown_region_code", 0,
                   [](Header*, Arrays* a, std::string*) { Find(a, "region")->data = bad_region.data(); },
                   Code::invalid_input, {"region", "code 6"});
    lab.RefusedCut("arrays.valid_mask_not_boolean", 0,
                   [](Header*, Arrays* a, std::string*) { Find(a, "valid")->data = bad_valid.data(); },
                   Code::invalid_input, {"valid", "code 2"});
  }
  // Ledger.
  lab.RefusedCut("ledger.empty", 0, [](Header*, Arrays*, std::string* l) { l->clear(); }, Code::invalid_input,
                 {"ledger.tsv"});
  lab.RefusedCut("ledger.ragged", 0, [](Header*, Arrays*, std::string* l) { *l += "short\n"; }, Code::invalid_input,
                 {"ledger.tsv", "fields"});
  lab.RefusedCut("ledger.crlf", 0, [](Header*, Arrays*, std::string* l) { *l = "a\tb\r\n1\t2\r\n"; },
                 Code::invalid_input, {"ledger.tsv", "carriage return"});
  lab.RefusedCut("ledger.no_final_lf", 0, [](Header*, Arrays*, std::string* l) { l->pop_back(); },
                 Code::invalid_input, {"ledger.tsv"});
  // A refused cut after valid ones withdraws the whole series (checked by
  // NothingPublished inside RefusedCut); show it once more explicitly with
  // two cuts already on disk.
  lab.RefusedCut("refused_third_cut_withdraws_series", 2,
                 [](Header* h, Arrays*, std::string*) { h->generation = 1; }, Code::generation_conflict,
                 {"generation"});

  // Series header.
  using SH = SeriesHeader;
  using V = std::vector<double>;
  lab.RefusedCreate("header.gamma_one", [](SH* h, std::string*, V*, V*) { h->gamma = 1.0; }, Code::nonphysical,
                    {"gamma"});
  lab.RefusedCreate("header.gamma_nan",
                    [](SH* h, std::string*, V*, V*) { h->gamma = std::numeric_limits<double>::quiet_NaN(); },
                    Code::nonphysical, {"gamma"});
  lab.RefusedCreate("header.mu0_zero", [](SH* h, std::string*, V*, V*) { h->mu0_H_m = 0.0; }, Code::nonphysical,
                    {"mu0_H_m"});
  lab.RefusedCreate("header.zero_cells", [](SH* h, std::string*, V*, V*) { h->nr = 0; }, Code::invalid_input,
                    {"dimensions"});
  lab.RefusedCreate("header.unknown_geometry", [](SH* h, std::string*, V*, V*) { h->geometry = "cartesian-2d"; },
                    Code::unsupported, {"geometry"});
  lab.RefusedCreate("header.unknown_basis", [](SH* h, std::string*, V*, V*) { h->basis = "cartesian-1"; },
                    Code::unsupported, {"basis"});
  lab.RefusedCreate("header.left_handed", [](SH* h, std::string*, V*, V*) { h->handedness = "left"; },
                    Code::unsupported, {"handedness"});
  lab.RefusedCreate("header.run_id_with_space", [](SH* h, std::string*, V*, V*) { h->run_id = "run 1"; },
                    Code::invalid_input, {"run_id"});
  lab.RefusedCreate("header.empty_run_id", [](SH* h, std::string*, V*, V*) { h->run_id.clear(); },
                    Code::invalid_input, {"run_id"});
  lab.RefusedCreate("header.bad_tree_digest", [](SH* h, std::string*, V*, V*) { h->code_tree_digest = "abc"; },
                    Code::invalid_input, {"code_tree_digest"});
  lab.RefusedCreate("header.triad_not_orthonormal", [](SH* h, std::string*, V*, V*) { h->triad[8] = 2.0; },
                    Code::invalid_input, {"triad"});
  lab.RefusedCreate("header.triad_reflection", [](SH* h, std::string*, V*, V*) { h->triad[8] = -1.0; },
                    Code::invalid_input, {"triad"});
  lab.RefusedCreate("header.repeated_tag", [](SH* h, std::string*, V*, V*) { h->tag_names = {"a", "a"}; },
                    Code::invalid_input, {"tag_names"});
  lab.RefusedCreate("header.repeated_capability", [](SH* h, std::string*, V*, V*) { h->capabilities = {"x", "x"}; },
                    Code::invalid_input, {"capabilities"});
  lab.RefusedCreate("header.compiler_with_tab", [](SH* h, std::string*, V*, V*) { h->compiler = "g++\t9"; },
                    Code::invalid_input, {"compiler"});
  lab.RefusedCreate("header.compiler_with_newline", [](SH* h, std::string*, V*, V*) { h->compiler = "g++\nschema=x"; },
                    Code::invalid_input, {"compiler"});
  lab.RefusedCreate("grid.wrong_radial_count", [](SH*, std::string*, V* r, V*) { r->pop_back(); },
                    Code::invalid_input, {"Nr+1 = 4 radial", "got 3 and 3", "file: grid"});
  lab.RefusedCreate("grid.wrong_angular_count", [](SH*, std::string*, V*, V* t) { t->push_back(3.2); },
                    Code::invalid_input, {"Ntheta+1 = 3 angular", "got 4 and 4", "file: grid"});
  lab.RefusedCreate("grid.radii_not_increasing", [](SH*, std::string*, V* r, V*) { std::swap((*r)[1], (*r)[2]); },
                    Code::nonphysical, {"r_face_m", "strictly increasing"});
  lab.RefusedCreate("grid.zero_radius", [](SH*, std::string*, V* r, V*) { (*r)[0] = 0.0; }, Code::nonphysical,
                    {"positive radius"});
  lab.RefusedCreate("grid.nan_radius",
                    [](SH*, std::string*, V* r, V*) { (*r)[1] = std::numeric_limits<double>::quiet_NaN(); },
                    Code::nonphysical, {"r_face_m"});
  lab.RefusedCreate("grid.theta_beyond_pi", [](SH*, std::string*, V*, V* t) { t->back() = 3.2; }, Code::nonphysical,
                    {"theta_face_rad"});
  lab.RefusedCreate("grid.theta_negative", [](SH*, std::string*, V*, V* t) { t->front() = -0.1; }, Code::nonphysical,
                    {"theta_face_rad"});
  lab.RefusedCreate("config.not_key_value", [](SH*, std::string* c, V*, V*) { *c = "free text\n"; },
                    Code::invalid_input, {"config.txt"});
  lab.RefusedCreate("config.without_schema_key", [](SH*, std::string* c, V*, V*) { *c = "a=1\n"; },
                    Code::invalid_input, {"config.txt", "schema"});
  lab.RefusedCreate("config.unsorted_keys", [](SH*, std::string* c, V*, V*) { *c = "schema=x\na=1\n"; },
                    Code::invalid_input, {"config.txt", "sorted"});
  lab.RefusedCreate("config.crlf", [](SH*, std::string* c, V*, V*) { *c = "a=1\r\nschema=x\r\n"; },
                    Code::invalid_input, {"config.txt"});
  lab.RefusedCreate("config.empty", [](SH*, std::string* c, V*, V*) { c->clear(); }, Code::invalid_input,
                    {"config.txt"});

  // Track tables: only the two names of C1; stored and hashed, not parsed.
  {
    Result<SeriesWriter> writer = lab.Begin(target, 1);
    if (check.Accepted("tracks.writer_created", writer)) {
      check.Refused("tracks.unknown_table_name", writer.value().AddTrackTable("extras", "a\tb\n1\t2\n"),
                    Code::invalid_input, {"extras"});
      lab.NothingPublished("tracks.unknown_table_name", &writer.value(), target, Code::invalid_input);
    }
    Result<SeriesWriter> twice = lab.Begin(target, 1);
    if (twice.ok()) {
      check.Accepted("tracks.first_table", twice.value().AddTrackTable("limits", "a\tb\n1\t2\n"));
      check.Refused("tracks.same_table_twice", twice.value().AddTrackTable("limits", "a\tb\n1\t2\n"),
                    Code::invalid_input, {"tracks/limits.tsv"});
    }
    Result<SeriesWriter> ragged = lab.Begin(target, 1);
    if (ragged.ok()) {
      check.Refused("tracks.ragged_table", ragged.value().AddTrackTable("surfaces", "a\tb\n1\n"), Code::invalid_input,
                    {"tracks/surfaces.tsv"});
    }
  }

  // Generic bundle writer: paths and root fields.
  {
    const std::string bundle = scratch + "/bundle";
    const std::vector<double> values = {1.0, 2.0};
    const auto attempt = [&](const std::string& name, const std::function<Status(BundleWriter*)>& call, Code code,
                             const std::vector<std::string>& needles) {
      Result<BundleWriter> writer = BundleWriter::Create(bundle, "amhd-checkpoint-1", "checkpoint.txt");
      if (!writer.ok()) {
        check.Report(name, false, writer.error().Describe(), "a writer");
        return;
      }
      check.Refused(name, call(&writer.value()), code, needles);
      const Result<std::string> published = writer.value().Publish(Metadata());
      check.True(name + " [nothing published]", !published.ok() && !Exists(bundle) && Leftovers(scratch).empty(),
                 "publish refused, no target, no temporary directory");
    };
    const ArrayRef u = ArrayRef::F64("u", {2}, "J", values);
    attempt("bundle.path_parent_traversal", [&](BundleWriter* w) { return w->AddArray("../escape.bin", u); },
            Code::invalid_input, {"parent traversal"});
    attempt("bundle.path_absolute", [&](BundleWriter* w) { return w->AddArray("/tmp/escape.bin", u); },
            Code::invalid_input, {"absolute path"});
    attempt("bundle.path_reserved_seal", [&](BundleWriter* w) { return w->AddText("SEALED", Kind::meta, "a=1\n"); },
            Code::invalid_input, {"SEALED"});
    attempt("bundle.path_reserved_index", [&](BundleWriter* w) { return w->AddText("index.tsv", Kind::table, "a\tb\n"); },
            Code::invalid_input, {"reserved"});
    attempt("bundle.path_reserved_root", [&](BundleWriter* w) { return w->AddText("checkpoint.txt", Kind::meta, "a=1\n"); },
            Code::invalid_input, {"reserved"});
    attempt("bundle.record_twice", [&](BundleWriter* w) {
              const Status first = w->AddArray("u.bin", u);
              return first.ok() ? w->AddArray("u.bin", u) : first;
            }, Code::invalid_input, {"already exists"});
    attempt("bundle.file_then_directory_of_same_name", [&](BundleWriter* w) {
              const Status first = w->AddArray("u.bin", u);
              return first.ok() ? w->AddArray("u.bin/v.bin", u) : first;
            }, Code::invalid_input, {"u.bin"});
    attempt("bundle.array_wrong_suffix", [&](BundleWriter* w) { return w->AddArray("u.dat", u); },
            Code::invalid_input, {".bin"});
    attempt("bundle.array_count_mismatch", [&](BundleWriter* w) {
              ArrayRef bad = u;
              bad.shape = {3};
              return w->AddArray("u.bin", bad);
            }, Code::invalid_input, {"u.bin"});
    attempt("bundle.metadata_as_text_with_tab", [&](BundleWriter* w) { return w->AddText("m.txt", Kind::meta, "a=1\tb\n"); },
            Code::invalid_input, {"m.txt"});
    {
      Result<BundleWriter> writer = BundleWriter::Create(bundle, "amhd-checkpoint-1", "checkpoint.txt");
      if (writer.ok() && writer.value().AddArray("u.bin", u).ok()) {
        Metadata fields;
        const Status set = fields.Set("schema", "forged-schema");
        check.Refused("bundle.root_field_schema_reserved", writer.value().Publish(fields), Code::invalid_input,
                      {"'schema' and 'index_digest'"});
        check.True("bundle.root_field_schema_reserved [nothing published]",
                   set.ok() && !Exists(bundle) && Leftovers(scratch).empty(), "no target, no temporary directory");
      }
      Result<BundleWriter> failing = BundleWriter::Create(bundle, "amhd-checkpoint-1", "checkpoint.txt");
      if (failing.ok() && failing.value().AddArray("u.bin", u).ok()) {
        // The caller's root callback fails after the payload is complete:
        // "simulated failure before sealing".
        const Result<std::string> published =
            failing.value().Publish([](const std::string&) -> Result<Metadata> {
              return MakeError(Code::io_failure, "test", "simulated failure before sealing");
            });
        check.Refused("bundle.failure_before_sealing", published, Code::io_failure, {"simulated failure before sealing"});
        check.True("bundle.failure_before_sealing [nothing published]",
                   failing.value().failed() && !Exists(bundle) && Leftovers(scratch).empty(),
                   "writer failed, no target, no temporary directory");
      }
    }
    check.Refused("bundle.schema_not_a_token", BundleWriter::Create(bundle, "bad schema", "checkpoint.txt"),
                  Code::invalid_input, {"schema"});
    check.Refused("bundle.root_name_with_directory", BundleWriter::Create(bundle, "amhd-checkpoint-1", "a/b.txt"),
                  Code::invalid_input, {"root metadata name"});
    check.Refused("bundle.root_name_wrong_suffix", BundleWriter::Create(bundle, "amhd-checkpoint-1", "root.dat"),
                  Code::invalid_input, {"root metadata name"});
  }

  check.Equal("end.only_the_first_archive_remains", Names(scratch), "existing ");
  check.Equal("end.first_archive_byte_identical", TreeDigest(existing), existing_tree);
  RemoveTree(scratch);
  return check.Finish(kProgram);
}
