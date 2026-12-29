#!/bin/sh
# test/srcAxisymmetricMHD/nightly.sh -- what the AMPS nightly routine runs for
# the axisymmetric ideal-MHD library (src/models/axisymmetric_mhd): the tiers
# T0, T1, T2, T3 and T3b of NIGHTLY_TEST_PROPOSAL_v1.md (sections 3.1 and
# 3.2), as DECISIONS.md items 61 and 62 of the library decided them.
#
# Use (from the AMPS root, after the prepare commands of the nightly entry
# model-axisymmetric-mhd in utility/nightly/runners.json):
#   ./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice
#   make -j 4 amps
#   sh test/srcAxisymmetricMHD/nightly.sh <output directory> <jobs>
#
# <output directory>  made if missing; it must be empty, so that nothing of an
#                     earlier run is read or replaced.
# <jobs>              the tests and the compilations run at the same time.
#
# What it does, in this order (each line is a step)
#   1. build.default   the row of the default build, made by `make amps`: PASS
#                      when its build record and the executable amps exist.
#   2. build.no-sun    make -C build/main mhd-library-no-sun     (tier T0)
#   3. build.sanitize  make -C build/main mhd-library-sanitize   (tier T0)
#   4. ./amps --tier nightly                (tiers T1, T2, T3 and T3b, on the
#                                            default build)
#   5. ./amps --build build/main/axisymmetric_mhd_sanitize --tier nightly-sanitizer
#      --results-label sanitize              (tier T0: general and bounded under
#                                            the sanitizers), only after step 3
#                                            passed
#   6. joins the rows of the steps into <output directory>/results.jsonl, the
#      file that the reader amps-results of the nightly reads.
# The tiers themselves -- which groups and tests, in which steps -- are the
# `tier` lines of the library's test table, src/models/axisymmetric_mhd/tests/
# test_table.txt; the rows of the tests and of the rows that the inventories
# record as FAIL are written by the runner (see the head of main.cpp).
#
# What the output directory holds
#   results.jsonl        the rows for the nightly (written last)
#   parts/*.jsonl        the rows of each step before they are joined
#   logs/build.*.log     the output of each make
#   logs/amps.*.log      the output of each run of the runner
#   runs-default/, runs-sanitize/
#                        the records of the runner: tests.tsv, summary.txt and
#                        the logs of every test
#
# The rows this script writes itself (one JSON object a line)
#   build.default, build.no-sun, build.sanitize
#       PASS, or FAILED with the stage build.
#   tier.nightly, sanitize/tier.nightly-sanitizer
#       only when the runner could not write its rows (it ended with a status
#       other than 0 or 1, or left no rows file): FAILED, stage run, reason
#       beginning "error:".  The second also when step 5 is not run because the
#       sanitizer build failed (stage build).
#   nightly.sh: stopped
#       only when the script was told to stop (SIGINT, SIGTERM or SIGHUP, as
#       the nightly does at its time limit): FAILED, stage run, naming the
#       steps that were not started.  The rows of the steps that ran are kept.
#
# Exit status
#   0  every step passed: each make and each run of the runner ended with 0
#   1  a step did not pass, or the script was told to stop; the rows say why
#   2  the script cannot be used: wrong arguments, not started in the AMPS root
#      after the prepare commands, or an output directory that is not empty
#
# Failure behaviour.  A step that fails does not stop the later steps, except
# that step 5 needs the sanitizer build of step 3.  A signal stops the step
# that runs (make and the runner end on it; the runner still writes the rows
# of the tests that ended), starts nothing more, and joins the rows.
#
# POSIX sh; no bash feature is used.

set -u

usage="usage: sh test/srcAxisymmetricMHD/nightly.sh <output directory> <jobs>"
say() { printf 'nightly.sh: %s\n' "$*"; }
refuse() { printf 'nightly.sh: %s\n' "$*" >&2; exit 2; }

[ $# -eq 2 ] || refuse "$usage"
out=$1
jobs=$2
case $jobs in
  '' | *[!0-9]*) refuse "<jobs> must be a positive whole number, not '$jobs'" ;;
esac
[ "$jobs" -ge 1 ] || refuse "<jobs> must be at least 1"
case $out in
  /*) ;;
  *) out=$(pwd)/$out ;;
esac
# The output directory is written into the rows, inside JSON strings, as it is:
# a character that JSON would need escaped is refused, not escaped.
case $out in
  *'"'* | *'\'*) refuse "the output directory must not contain a double quote or a backslash: $out" ;;
esac
if printf '%s' "$out" | LC_ALL=C grep -q '[[:cntrl:]]'; then
  refuse "the output directory must not contain a control character"
fi

# Started in the AMPS root, after the prepare commands.
root=$(pwd)
build=$root/build/main/axisymmetric_mhd
sanitize_build=$root/build/main/axisymmetric_mhd_sanitize
[ -f "$root/test/srcAxisymmetricMHD/nightly.sh" ] || refuse "start it in the AMPS root (test/srcAxisymmetricMHD/nightly.sh is not below $root)"
[ -f "$root/build/main/makefile" ] || refuse "build/main/makefile is missing: run the prepare commands first (Config.pl -application=test/axisymmetric-mhd ..., make amps)"

if [ -d "$out" ]; then
  [ -z "$(ls -A "$out")" ] || refuse "the output directory $out is not empty"
fi
mkdir -p "$out/logs" "$out/parts" || refuse "cannot make the directories of $out"

# Stop requests: noted here, acted on between steps.  The step that runs gets
# the signal too (the nightly signals the whole process group) and ends.
stopped=0
trap 'stopped=1' INT TERM HUP

failed=0
not_started=""

# row <test> <status> <stage> <reason> <seconds> <log> -- one row, on stdout.
# Every argument comes from this script; the reasons are fixed texts without
# quotes or backslashes, and the paths were checked above.
row() {
  printf '{"test": "%s", "status": "%s"' "$1" "$2"
  if [ -n "$3" ]; then printf ', "stage": "%s"' "$3"; fi
  printf ', "reason": "%s"' "$4"
  if [ -n "$5" ]; then printf ', "duration_s": %s' "$5"; fi
  if [ -n "$6" ]; then printf ', "log": "%s"' "$6"; fi
  printf '}\n'
}

say "started $(date '+%Y-%m-%d %H:%M:%S %Z') on $(hostname) in $root with $jobs jobs; output $out"

# Step 1: the default build, which `make amps` (prepare) made.
if [ -f "$build/identity/build_config.txt" ] && [ -x "$root/amps" ]; then
  row build.default PASS "" "made by make amps (prepare)" "" "$build/identity/build_config.txt" >> "$out/parts/build.jsonl"
  default_ready=1
else
  row build.default FAILED build "error: the build record $build/identity/build_config.txt or the executable amps is missing after make amps" "" "" >> "$out/parts/build.jsonl"
  failed=1
  default_ready=0
fi
say "step build.default: $([ $default_ready -eq 1 ] && echo PASS || echo FAILED)"

# Steps 2 and 3: the two other variants of the library.
# build_step <label> <goal>; sets build_status to 0 when the make ended with 0.
build_step() {
  if [ $stopped -ne 0 ]; then
    not_started="$not_started build.$1"
    build_status=1
    return
  fi
  log=$out/logs/build.$1.log
  t0=$(date +%s)
  make -C "$root/build/main" -j "$jobs" "$2" > "$log" 2>&1
  build_status=$?
  seconds=$(( $(date +%s) - t0 ))
  if [ $build_status -eq 0 ]; then
    row "build.$1" PASS "" "make $2" "$seconds" "$log" >> "$out/parts/build.jsonl"
  else
    row "build.$1" FAILED build "make $2 ended with status $build_status; see the log" "$seconds" "$log" >> "$out/parts/build.jsonl"
    failed=1
  fi
  say "step build.$1: make $2 ended with status $build_status after $seconds s"
}
build_step no-sun mhd-library-no-sun
build_step sanitize mhd-library-sanitize
sanitize_ready=$([ $build_status -eq 0 ] && echo 1 || echo 0)

# Steps 4 and 5: the runner.
# tier_step <tier> <build> <label or empty> <part> <records>
tier_step() {
  tier=$1
  tier_build=$2
  label=$3
  part=$4
  records=$5
  name=${label:+$label/}tier.$tier
  if [ $stopped -ne 0 ]; then
    not_started="$not_started $name"
    return
  fi
  log=$out/logs/amps.$tier.log
  # The command; the label only when one is given.
  set -- "$root/amps" --build "$tier_build" --tier "$tier" --jobs "$jobs" --out "$out/$records" --results "$out/parts/$part.jsonl"
  if [ -n "$label" ]; then set -- "$@" --results-label "$label"; fi
  t0=$(date +%s)
  "$@" > "$log" 2>&1
  status=$?
  seconds=$(( $(date +%s) - t0 ))
  if { [ $status -ne 0 ] && [ $status -ne 1 ]; } || [ ! -f "$out/parts/$part.jsonl" ]; then
    row "$name" FAILED run "error: the runner ended with status $status and could not write all its rows; see the log" "$seconds" "$log" >> "$out/parts/$part.after.jsonl"
  fi
  [ $status -eq 0 ] || failed=1
  say "step $name: the runner ended with status $status after $seconds s"
}
if [ $default_ready -eq 1 ]; then
  tier_step nightly "$build" "" default runs-default
else
  row tier.nightly FAILED build "error: not run: the default build is missing (build.default)" "" "" >> "$out/parts/default.after.jsonl"
fi
if [ $sanitize_ready -eq 1 ]; then
  tier_step nightly-sanitizer "$sanitize_build" sanitize sanitize runs-sanitize
elif [ $stopped -eq 0 ]; then
  row sanitize/tier.nightly-sanitizer FAILED build "error: not run: the sanitizer build failed (build.sanitize)" "" "" >> "$out/parts/sanitize.after.jsonl"
  say "step sanitize/tier.nightly-sanitizer: not run, the sanitizer build failed"
else
  not_started="$not_started sanitize/tier.nightly-sanitizer"
fi

if [ $stopped -ne 0 ]; then
  row "nightly.sh: stopped" FAILED run "error: told to stop; steps not started:${not_started:- none}" "" "" >> "$out/parts/stop.jsonl"
  failed=1
  say "told to stop; steps not started:${not_started:- none}"
fi

# Step 6: one file of rows, in the order of the steps, made whole before it
# gets its name.
: > "$out/results.jsonl.part" || refuse "cannot write $out/results.jsonl.part"
for part in build default default.after sanitize sanitize.after stop; do
  if [ -f "$out/parts/$part.jsonl" ]; then
    cat "$out/parts/$part.jsonl" >> "$out/results.jsonl.part" || failed=1
  fi
done
mv "$out/results.jsonl.part" "$out/results.jsonl" || refuse "cannot name $out/results.jsonl"
say "rows: $(wc -l < "$out/results.jsonl") in $out/results.jsonl"
say "ended $(date '+%Y-%m-%d %H:%M:%S %Z') with status $failed"
exit $failed
