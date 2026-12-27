// tests/test_coverage.cpp -- time-coverage semantics of the reader
// (proposal C3: "Require full contiguous coverage.  Use left-closed/
// right-open time intervals, with equality to the last time supported only
// as the final state.  A missing interior cut invalidates the interval.").
//
//   amhd-test-archive-coverage --scratch <directory>
//
// Fixture: five cuts at 0, 10, 20, 30 and 40 s.
//   capability masks   7 7 5 7 7   (cut 2 lacks "magnetic": an interior gap)
//   derived caches     y n y y y   (cut 1 has no rho/p/v/B/...)
//   scope              full full full full restart
//
// Semantics under test (reader.hpp):
//   * cut k supports the instants [t_k, t_k+1); a window [b, e) therefore
//     needs every cut from the last one at or before b to the first one at
//     or after e, and each of them must satisfy the declared uses;
//   * e itself is not covered, except that the last time of the series is
//     supported as the final state;
//   * [t, t) is empty and refused, except at the last time (final state).
// The expected ordinals below follow from these rules by hand.
#include <cmath>
#include <cstdint>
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

const char* const kProgram = "amhd-test-archive-coverage";

Uses Capabilities(std::vector<std::string> names) {
  Uses uses;
  uses.capabilities = std::move(names);
  return uses;
}
Uses Arrays(std::vector<std::string> names) {
  Uses uses;
  uses.arrays = std::move(names);
  return uses;
}
Uses Scope(const std::string& scope) {
  Uses uses;
  uses.scope = scope;
  return uses;
}

// "first..last final" of a window, or the error text.
std::string Span(const Result<Window>& window) {
  if (!window.ok()) return window.error().Describe();
  return std::to_string(window.value().first_ordinal()) + ".." + std::to_string(window.value().last_ordinal()) +
         (window.value().reaches_final_state() ? " final" : "");
}

// "lower,upper" (or "final N") of a bracket, or the error text.
std::string Pair(const Result<Bracket>& bracket) {
  if (!bracket.ok()) return bracket.error().Describe();
  if (bracket.value().final_state) return "final " + std::to_string(bracket.value().lower);
  return std::to_string(bracket.value().lower) + "," + std::to_string(bracket.value().upper);
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> args;
  if (!ParseArgs(argc, argv, {"--scratch"}, &args)) return 2;
  const std::string scratch = args[0];
  if (!FreshDirectory(scratch)) {
    std::fprintf(stderr, "cannot create the scratch directory %s\n", scratch.c_str());
    return 2;
  }
  Checker check;

  FixtureSpec spec;
  spec.run_id = "fixture-coverage";
  spec.elapsed_s = {0.0, 10.0, 20.0, 30.0, 40.0};
  spec.capability_masks = {7, 7, 5, 7, 7};
  spec.caches = {true, false, true, true, true};
  spec.scopes = {"full", "full", "full", "full", "restart"};
  const std::string dir = scratch + "/series";
  const Result<std::string> identity = WriteFixture(dir, spec);
  if (!check.Accepted("setup.series_written", identity)) return check.Finish(kProgram);
  Result<Series> opened = Series::Open(dir, identity.value(), kSeriesSchema);
  if (!check.Accepted("setup.series_opens", opened)) return check.Finish(kProgram);
  const Series& series = opened.value();
  check.True("series.declared_coverage", series.info().coverage_begin_s == 0.0 &&
                                             series.info().coverage_end_s == 40.0 && series.cut_count() == 5,
             "coverage_begin_s = 0, coverage_end_s = 40, 5 cuts");

  // =========================================================================
  // Selection of cuts: left-closed, right-open
  // =========================================================================
  const Uses none;
  check.Equal("window.whole_series", Span(series.Cover(0.0, 40.0, none)), "0..4 final");
  check.Equal("window.one_output_interval", Span(series.Cover(10.0, 20.0, none)), "1..2");
  check.Equal("window.inside_one_interval", Span(series.Cover(12.0, 18.0, none)), "1..2");
  check.Equal("window.begin_on_a_cut_is_included", Span(series.Cover(20.0, 25.0, none)), "2..3");
  check.Equal("window.end_on_a_cut_selects_that_cut", Span(series.Cover(5.0, 20.0, none)), "0..2");
  check.Equal("window.straddling_a_cut", Span(series.Cover(5.0, 15.0, none)), "0..2");
  check.Equal("window.host_step_spanning_many_intervals", Span(series.Cover(1.0, 39.0, none)), "0..4");
  check.Equal("window.up_to_the_last_time", Span(series.Cover(35.0, 40.0, none)), "3..4 final");
  check.Equal("window.just_before_the_last_time",
              Span(series.Cover(30.0, std::nextafter(40.0, 0.0), none)), "3..4");
  check.Equal("window.just_after_a_cut", Span(series.Cover(std::nextafter(10.0, 20.0), 20.0, none)), "1..2");
  check.Equal("window.just_before_a_cut", Span(series.Cover(std::nextafter(10.0, 0.0), 20.0, none)), "0..2");
  check.Equal("window.ending_just_after_a_cut", Span(series.Cover(0.0, std::nextafter(10.0, 20.0), none)), "0..2");
  check.Equal("window.ending_on_the_first_interval", Span(series.Cover(0.0, 10.0, none)), "0..1");

  // =========================================================================
  // Final-state equality
  // =========================================================================
  check.Equal("final.instant_at_the_last_time", Span(series.Cover(40.0, 40.0, none)), "4..4 final");
  check.Refused("final.instant_at_an_interior_cut_refused", series.Cover(10.0, 10.0, none), Code::invalid_input,
                {"half-open interval is empty", "final state"});
  check.Refused("final.instant_at_the_first_time_refused", series.Cover(0.0, 0.0, none), Code::invalid_input,
                {"half-open interval is empty"});
  check.Refused("final.instant_between_cuts_refused", series.Cover(15.0, 15.0, none), Code::invalid_input,
                {"half-open interval is empty"});
  {
    Result<Window> final_window = series.Cover(40.0, 40.0, none);
    if (final_window.ok()) {
      check.Equal("final.locate_last_time", Pair(final_window.value().Locate(40.0)), "final 4");
      Result<ArrayPtr> mass = final_window.value().Read(4, "mass");
      check.True("final.state_readable", mass.ok() && *mass.value()->f64() == FixtureF64(spec, 4, "mass"),
                 "the final cut is served");
      check.Refused("final.other_cut_outside_window", final_window.value().Read(3, "mass"), Code::missing_coverage,
                    {"outside the window"});
    }
  }

  // =========================================================================
  // Bracketing an instant inside a window
  // =========================================================================
  {
    Result<Window> w = series.Cover(10.0, 30.0, none);  // cuts 1..3
    if (check.Accepted("locate.window_10_30", w)) {
      check.Equal("locate.left_end_is_inside", Pair(w.value().Locate(10.0)), "1,2");
      check.Equal("locate.interior", Pair(w.value().Locate(15.0)), "1,2");
      check.Equal("locate.just_before_a_cut", Pair(w.value().Locate(std::nextafter(20.0, 0.0))), "1,2");
      check.Equal("locate.on_a_cut_belongs_to_the_next_interval", Pair(w.value().Locate(20.0)), "2,3");
      check.Equal("locate.just_before_the_end", Pair(w.value().Locate(std::nextafter(30.0, 0.0))), "2,3");
      check.Refused("locate.right_end_is_outside", w.value().Locate(30.0), Code::missing_coverage,
                    {"right-open", "last time of the series"});
      check.Refused("locate.before_the_window", w.value().Locate(9.0), Code::missing_coverage,
                    {"outside the window"});
      check.Refused("locate.after_the_window", w.value().Locate(31.0), Code::missing_coverage,
                    {"outside the window"});
      check.Refused("locate.nan", w.value().Locate(std::numeric_limits<double>::quiet_NaN()), Code::invalid_input,
                    {"finite"});
      Result<Bracket> b = w.value().Locate(15.0);
      check.True("locate.bracket_times", b.ok() && b.value().lower_s == 10.0 && b.value().upper_s == 20.0 &&
                                             !b.value().final_state,
                 "lower 10 s, upper 20 s");
      check.True("locate.window_accessors", w.value().begin_s() == 10.0 && w.value().end_s() == 30.0 &&
                                                w.value().first_ordinal() == 1 && w.value().last_ordinal() == 3 &&
                                                !w.value().reaches_final_state(),
                 "[10, 30) s, cuts 1..3, not the final state");
      // Cuts of the window are served, others refused.
      check.Accepted("locate.cut_inside_window", w.value().Cut(2));
      check.Refused("locate.cut_before_window", w.value().Cut(0), Code::missing_coverage, {"outside the window"});
      check.Refused("locate.cut_after_window", w.value().Cut(4), Code::missing_coverage, {"outside the window"});
      check.Refused("locate.read_outside_window", w.value().Read(4, "mass"), Code::missing_coverage,
                    {"outside the window", "cut: 4"});
      check.Refused("locate.ledger_outside_window", w.value().Ledger(0), Code::missing_coverage,
                    {"outside the window"});
      check.Refused("locate.flux_outside_window", w.value().MeasureFluxImbalance(4), Code::missing_coverage,
                    {"outside the window"});
      check.True("locate.has_outside_window_is_false", !w.value().Has(4, "mass") && w.value().Has(3, "mass"),
                 "Has() is false outside the window");
    }
    Result<Window> last = series.Cover(30.0, 40.0, none);  // reaches the last time
    if (check.Accepted("locate.window_30_40", last)) {
      check.Equal("locate.final_state_at_the_last_time", Pair(last.value().Locate(40.0)), "final 4");
      check.Equal("locate.interior_of_last_interval", Pair(last.value().Locate(35.0)), "3,4");
    }
  }

  // =========================================================================
  // Outside the series, malformed requests
  // =========================================================================
  check.Refused("outside.begins_before_first_cut", series.Cover(-1.0, 10.0, none), Code::missing_coverage,
                {"not covered", "[0, 40] s"});
  check.Refused("outside.ends_after_last_cut", series.Cover(30.0, 41.0, none), Code::missing_coverage,
                {"not covered", "[0, 40] s"});
  check.Refused("outside.one_ulp_after_last_cut", series.Cover(30.0, std::nextafter(40.0, 50.0), none),
                Code::missing_coverage, {"not covered"});
  check.Refused("outside.one_ulp_before_first_cut", series.Cover(-std::numeric_limits<double>::denorm_min(), 10.0, none),
                Code::missing_coverage, {"not covered"});
  check.Refused("outside.starts_at_last_time", series.Cover(40.0, 50.0, none), Code::missing_coverage,
                {"not covered"});
  check.Refused("outside.entirely_after", series.Cover(50.0, 60.0, none), Code::missing_coverage, {"not covered"});
  check.Refused("outside.entirely_before", series.Cover(-20.0, -10.0, none), Code::missing_coverage, {"not covered"});
  check.Refused("request.reversed_interval", series.Cover(20.0, 10.0, none), Code::invalid_input,
                {"ends before it begins"});
  check.Refused("request.nan_begin", series.Cover(std::numeric_limits<double>::quiet_NaN(), 10.0, none),
                Code::invalid_input, {"finite"});
  check.Refused("request.infinite_end", series.Cover(0.0, std::numeric_limits<double>::infinity(), none),
                Code::invalid_input, {"finite"});

  // =========================================================================
  // Interior gaps: capability, array, scope
  // =========================================================================
  check.Refused("gap.capability_missing_in_interior_cut", series.Cover(0.0, 40.0, Capabilities({"magnetic"})),
                Code::missing_coverage, {"cut 2 at 20 s", "'magnetic'", "not contiguously covered", "cut: 2"});
  // [0, 20) needs the cut at 20 s as the upper neighbour of [10, 20).
  check.Refused("gap.capability_missing_in_bounding_cut", series.Cover(0.0, 20.0, Capabilities({"magnetic"})),
                Code::missing_coverage, {"cut 2 at 20 s", "'magnetic'"});
  check.Refused("gap.capability_missing_window_inside_interval", series.Cover(12.0, 18.0, Capabilities({"magnetic"})),
                Code::missing_coverage, {"cut 2 at 20 s"});
  check.Refused("gap.capability_missing_window_starting_on_gap", series.Cover(20.0, 30.0, Capabilities({"magnetic"})),
                Code::missing_coverage, {"cut 2 at 20 s"});
  check.Equal("gap.capability_present_before_gap", Span(series.Cover(0.0, 10.0, Capabilities({"magnetic"}))), "0..1");
  check.Equal("gap.capability_present_after_gap", Span(series.Cover(30.0, 40.0, Capabilities({"magnetic"}))),
              "3..4 final");
  check.Equal("gap.other_capabilities_unaffected", Span(series.Cover(0.0, 40.0, Capabilities({"fluid", "tracks"}))),
              "0..4 final");
  check.Refused("gap.two_capabilities_one_missing", series.Cover(0.0, 40.0, Capabilities({"fluid", "magnetic"})),
                Code::missing_coverage, {"cut 2", "'magnetic'"});
  check.Refused("gap.capability_unknown_to_series", series.Cover(0.0, 40.0, Capabilities({"radiation"})),
                Code::missing_coverage, {"'radiation'", "not provided by this series"});
  // An absent cache in an interior cut (C3 / E3 "absent caches").
  check.Refused("gap.array_absent_in_interior_cut", series.Cover(0.0, 40.0, Arrays({"rho"})), Code::missing_coverage,
                {"cut 1 at 10 s", "'rho'", "cut: 1"});
  check.Refused("gap.array_absent_in_bounding_cut", series.Cover(0.0, 5.0, Arrays({"rho"})), Code::missing_coverage,
                {"cut 1 at 10 s", "'rho'"});
  check.Equal("gap.array_present_after_gap", Span(series.Cover(20.0, 40.0, Arrays({"rho", "B"}))), "2..4 final");
  check.Equal("gap.source_of_truth_arrays_always_present", Span(series.Cover(0.0, 40.0, Arrays({"mass", "flux_r"}))),
              "0..4 final");
  check.Refused("gap.array_name_not_in_schema", series.Cover(0.0, 40.0, Arrays({"temperature"})),
                Code::invalid_input, {"'temperature'", "not an array name"});
  // Scope.
  check.Refused("gap.scope_differs_in_last_cut", series.Cover(0.0, 40.0, Scope("full")), Code::missing_coverage,
                {"cut 4", "'restart'", "'full'"});
  check.Equal("gap.scope_uniform_before_last_cut", Span(series.Cover(0.0, 30.0, Scope("full"))), "0..3");
  check.Equal("gap.no_scope_requested", Span(series.Cover(0.0, 40.0, Scope(""))), "0..4 final");
  check.Refused("gap.scope_unknown", series.Cover(0.0, 10.0, Scope("other")), Code::missing_coverage, {"'other'"});

  // =========================================================================
  // A cut that disappears from disk invalidates every interval that needs it
  // =========================================================================
  {
    const std::string copy = scratch + "/copy";
    CopyTree(dir, copy);
    Result<Series> live = Series::Open(copy, identity.value(), kSeriesSchema);
    if (check.Accepted("missing_cut.copy_opens", live)) {
      RemoveTree(copy + "/epochs/0000000002");
      check.Refused("missing_cut.interval_through_it", live.value().Cover(0.0, 40.0, none), Code::missing_coverage,
                    {"cut 2 at 20 s", "missing or altered", "invalidates the interval", "cut: 2"});
      check.Refused("missing_cut.interval_bounded_by_it", live.value().Cover(10.0, 20.0, none),
                    Code::missing_coverage, {"cut 2"});
      check.Refused("missing_cut.interval_starting_on_it", live.value().Cover(20.0, 30.0, none),
                    Code::missing_coverage, {"cut 2"});
      check.Equal("missing_cut.interval_before_it", Span(live.value().Cover(0.0, 10.0, none)), "0..1");
      check.Equal("missing_cut.interval_after_it", Span(live.value().Cover(30.0, 40.0, none)), "3..4 final");
    }
    // The damaged directory can no longer be opened at all.
    check.Refused("missing_cut.reopen_refused", Series::Open(copy, identity.value(), kSeriesSchema), Code::corrupt,
                  {"missing", "epochs/0000000002"});
    RemoveTree(copy);
  }

  // =========================================================================
  // A window pins what it references: it outlives the Series handle
  // =========================================================================
  {
    Result<Window> pinned = Error{};
    {
      Result<Series> scoped = Series::Open(dir, identity.value(), kSeriesSchema);
      if (scoped.ok()) pinned = scoped.value().Cover(0.0, 20.0, none);
    }  // the Series handle is gone here
    Result<ArrayPtr> etot = pinned.ok() ? pinned.value().Read(1, "etot") : Result<ArrayPtr>(Error{});
    check.True("pinning.window_outlives_series_handle",
               pinned.ok() && etot.ok() && *etot.value()->f64() == FixtureF64(spec, 1, "etot"),
               "the window still serves verified arrays");
    Result<CutInfo> cut = pinned.ok() ? pinned.value().Cut(1) : Result<CutInfo>(Error{});
    check.True("pinning.generation_available", cut.ok() && cut.value().generation == FixtureGeneration(1),
               "generation of the pinned cut");
  }

  // =========================================================================
  // Irregular times; a series of one cut
  // =========================================================================
  {
    FixtureSpec odd;
    odd.run_id = "fixture-irregular";
    odd.elapsed_s = {-3.5, 0.1, 7.25};
    const std::string odd_dir = scratch + "/irregular";
    const Result<std::string> odd_identity = WriteFixture(odd_dir, odd);
    if (check.Accepted("irregular.written", odd_identity)) {
      Result<Series> s = Series::Open(odd_dir, odd_identity.value(), kSeriesSchema);
      if (check.Accepted("irregular.opens", s)) {
        check.True("irregular.declared_coverage", s.value().info().coverage_begin_s == -3.5 &&
                                                      s.value().info().coverage_end_s == 7.25,
                   "[-3.5, 7.25]");
        check.Equal("irregular.whole", Span(s.value().Cover(-3.5, 7.25, none)), "0..2 final");
        check.Equal("irregular.negative_times", Span(s.value().Cover(-3.0, 0.0, none)), "0..1");
        Result<Window> w = s.value().Cover(-3.5, 7.25, none);
        if (w.ok()) {
          check.Equal("irregular.locate_on_inexact_decimal_cut_time", Pair(w.value().Locate(0.1)), "1,2");
          check.Equal("irregular.locate_just_below_cut_time", Pair(w.value().Locate(std::nextafter(0.1, -1.0))), "0,1");
        }
        check.Refused("irregular.before_negative_start", s.value().Cover(-3.6, 0.0, none), Code::missing_coverage,
                      {"[-3.5, 7.25] s"});
      }
    }
    RemoveTree(odd_dir);
    FixtureSpec single;
    single.run_id = "fixture-single";
    single.elapsed_s = {5.0};
    single.capability_masks = {7};
    single.caches = {false};
    const std::string single_dir = scratch + "/single";
    const Result<std::string> single_identity = WriteFixture(single_dir, single);
    if (check.Accepted("single_cut.written", single_identity)) {
      Result<Series> s = Series::Open(single_dir, single_identity.value(), kSeriesSchema);
      if (check.Accepted("single_cut.opens", s)) {
        check.Equal("single_cut.final_state_only", Span(s.value().Cover(5.0, 5.0, none)), "0..0 final");
        check.Refused("single_cut.no_interval", s.value().Cover(5.0, 6.0, none), Code::missing_coverage,
                      {"not covered"});
        check.Refused("single_cut.before", s.value().Cover(4.0, 5.0, none), Code::missing_coverage, {"not covered"});
        Result<Window> w = s.value().Cover(5.0, 5.0, none);
        if (w.ok()) check.Equal("single_cut.locate", Pair(w.value().Locate(5.0)), "final 0");
      }
    }
    RemoveTree(single_dir);
  }

  RemoveTree(scratch);
  return check.Finish(kProgram);
}
