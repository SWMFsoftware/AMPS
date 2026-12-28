#!/bin/sh
# tests/run_stage_b.sh -- formal run of part 2, stage B (DECISIONS.md items
# 20, 30, 31, 32, 35, 38 and 40 to 42): the group `solar` with its receipt, after the
# independent references (groups `reference` and `reference-ladder`), the
# portable archive (group `archive`), the part-1 group `general` and the
# stage A group `meridian`, all built from the same source, so that stage A
# is repeated on the stage B source.  The supporting checks without a receipt
# (groups `analysis` and `run2d`) are run as well; their counts are recorded
# for information and are never part of a receipt verdict.
#
# The build and the runner (DECISIONS.md item 59).  The library is built by
# its own makefile and the groups are run by the runner of the AMPS test
# application, test/srcAxisymmetricMHD/main.cpp, which reads the test table
# tests/test_table.txt.  The script compiles the runner into the job
# directory; it does not configure AMPS.  Until item 59 this script used CMake
# and CTest; that form is in commit a048540.
#
# Run from the AMPS root:
#     AMHD_CAMPAIGN_CORES=<a>,<b>,... taskset -c <list> \
#         sh src/models/axisymmetric_mhd/tests/run_stage_b.sh
# AMHD_JOBS (default 2) is the number of tests run at a time.
# AMHD_CAMPAIGN_CORES (default "0") lists the processors on which the cap
# campaign runs its cases, one serial case on each; the list must lie inside
# the affinity of this script.  It is given to the runner as the variable
# campaign_cores of the test table.
#
# THE CAP CAMPAIGN is part of the group `solar`.  The test
# solar.cap-campaign-run starts it only when every predecessor of the stop
# rule of item 30 has a PASS row and the timing pilot (solar.cap-pilot)
# projects a cost inside the budget of item 30.  Otherwise nothing is run,
# the 47 rows of the campaign are SKIP, the receipt of the group fails, and
# the implementer reports and waits: that is the intended outcome, not an
# error of this script.  A complete campaign takes tens of core-hours and
# about 150 GiB under the job directory; its longest case, the one on
# 2,048x512 of item 38, runs for about half a day on one processor.  The
# eleven rows of the second reading of the front (item 40; names ending in
# .r2) are judged only when the known-answer rows track.r2.* and wall.* of
# the same run have passed; otherwise they are SKIP.  The rows wall.* are
# those of the plane shock of item 44 (tests solar.wall-512x128 and
# solar.wall-1024x256, about 75 minutes and 7.5 hours of one core); the
# campaign starts when they have ended.
#
# Preconditions.  The gates of DECISIONS.md items 30, 35, 38, 40 and 44 and
# the inventory tests/expected/solar.txt are approved (by the owner, on 20
# December 2026; the rows of the shock-front switch and those of the finer
# comparison on 22 December 2026; the rows of the second reading of the
# front on 24 December 2026; the rows wall.* in place of the rows
# incline.* on 25 December 2026).
# The script does not check this; it records the hash of the inventory it
# ran against.
#
# What it records (root AGENTS.md, "Test outputs"): source revision and the
# hash of every library file, the hashes of the runner and of the test table,
# compiler and make, the build logs, the runner's log of every group
# (<build>/runner-<group>.log; the output of each test is in the directory
# named on its last line), every receipt verdict, the rows, and the wall time
# of each test.  A new job directory is created for every
# invocation; nothing is overwritten.  Every group runs even if an earlier
# one fails; exit codes are recorded, never interpreted.
#
# Not run here: the part-1 groups bounded, planar-release and qualification
# and the sanitizer build (tests/run_review.sh).
set -u
m=src/models/axisymmetric_mhd
root=$(pwd)
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/amhd-stage-b.XXXXXXXX)
log="$job/review.log"
runner="$root/$job/amps"
jobs=${AMHD_JOBS:-2}
campaign_cores=${AMHD_CAMPAIGN_CORES:-0}
echo "job=$job" | tee "$log"
{
  echo "started=$(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "revision=$(git rev-parse HEAD 2>/dev/null)"
  echo "dirty_diff_sha256=$(git diff HEAD -- "$m" 2>/dev/null | sha256sum | cut -d' ' -f1)"
  # Code identity: every library file except the Markdown documents (which
  # do not enter any binary); the per-file list is kept for audit.
  find "$m" -type f ! -name '*.md' -print0 | sort -z | xargs -0 sha256sum > "$job/source-files.sha256"
  echo "library_code_sha256=$(sha256sum < "$job/source-files.sha256" | cut -d' ' -f1)"
  echo "expected_solar_sha256=$(sha256sum < "$m/tests/expected/solar.txt" | cut -d' ' -f1)"
  echo "expected_meridian_sha256=$(sha256sum < "$m/tests/expected/meridian.txt" | cut -d' ' -f1)"
  echo "decisions_sha256=$(sha256sum < "$m/DECISIONS.md" | cut -d' ' -f1)"
  echo "runner_sha256=$(sha256sum < test/srcAxisymmetricMHD/main.cpp | cut -d' ' -f1)"
  echo "test_table_sha256=$(sha256sum < "$m/tests/test_table.txt" | cut -d' ' -f1)"
  echo "compiler=$(c++ --version | head -1)"
  echo "make=$(make --version | head -1)"
  echo "runner_jobs=$jobs"
  echo "campaign_cores=$campaign_cores"
  echo "affinity=$(taskset -p $$ 2>/dev/null | sed 's/.*: //')"
  echo "mpi=off openmp=off (serial; DECISIONS.md item 20, term 6)"
} >> "$log"

# The runner ends with 0 when every test of the group passed, with 1 when a
# test failed, ran over its time limit or was not run, with 2 when the table
# or the build cannot be used, and with 3 when the group holds no test.  The
# variable campaign_cores is used by one test, solar.cap-campaign-run; it is
# given in every call so that every call reads the table in the same way.
run_group() {  # build_dir group
  "$runner" --build "$root/$1" --group "$2" --jobs "$jobs" --output-on-failure \
      --set campaign_cores="$campaign_cores" > "$1/runner-$2.log" 2>&1
  rc=$?
  echo "runner build=$(basename "$1") group=$2 exit=$rc" | tee -a "$log"
  # The runner's line of counts: "<n> tests: <p> passed, <f> failed, ...".
  grep -E '^[0-9]+ tests: ' "$1/runner-$2.log" | tee -a "$log"
  # Wall time of every test of the group, as the runner reports it.
  grep -E '^\[ *[0-9]+/[0-9]+\] ' "$1/runner-$2.log" | sed "s/^/time group=$2: /" >> "$log"
  if [ -f "$1/results/$2/current/receipt.txt" ]; then
    grep -E '^(RECEIPT|  PROBLEM|  LIMITATION)' "$1/results/$2/current/receipt.txt" \
        | sed "s/^/receipt build=$(basename "$1") group=$2: /" | tee -a "$log"
  fi
}

# A group without a receipt.  The output of every test is kept by the
# runner, in the directory named on the last line of its log.
run_supporting() {  # build_dir group
  "$runner" --build "$root/$1" --group "$2" --jobs "$jobs" \
      --set campaign_cores="$campaign_cores" > "$1/runner-$2.log" 2>&1
  echo "runner build=$(basename "$1") label=$2 exit=$? (supporting; outside every receipt group)" | tee -a "$log"
  grep -E '^[0-9]+ tests: ' "$1/runner-$2.log" | tee -a "$log"
}

# The runner, compiled from the source of the test application.  A warning
# is an error.
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -o "$runner" \
    test/srcAxisymmetricMHD/main.cpp > "$job/runner-build.log" 2>&1
echo "runner build exit=$?" | tee -a "$log"

# The default build of the library: Release, with the solar part, serial.
make -f "$m/makefile" AMHD_BUILD="$root/$job/build" AMHD_BUILD_TYPE=Release \
     AMHD_SOLAR=1 -j "$jobs" > "$job/build.log" 2>&1
echo "build exit=$?" | tee -a "$log"
echo "build warnings=$(grep -c 'warning' "$job/build.log")" | tee -a "$log"

# The references first (term 2 of item 20: each reference is built and
# checked before the solver it judges), then the archive, the part-1 group
# that shares the headers, the supporting checks, the stage A group on this
# source, and last the stage B group, which holds the campaign.
for g in reference reference-ladder archive general; do run_group "$job/build" "$g"; done

run_supporting "$job/build" analysis
run_supporting "$job/build" run2d
records=$(sed -n 's/^records: //p' "$job/build/runner-run2d.log" | tail -n 1)
for s in PASS FAIL ERROR SKIP; do
  n=$(cat "$records"/logs/*.log 2>/dev/null | grep -c -E "^$s ")
  echo "checks label=run2d status=$s count=$n" | tee -a "$log"
done

run_group "$job/build" meridian
run_group "$job/build" solar

# What the campaign did: the list of its cases with their exit statuses, or
# the reason for which it was held back (the first SKIP row of the scorer).
grep -h '"status":"SKIP"' "$job/build/results/solar/current/rows/cap-campaign.jsonl" 2>/dev/null | head -n 1 \
    | sed 's/^/campaign held back: /' >> "$log"
if [ -f "$job/build/results/solar/campaign/logs/campaign.tsv" ]; then
  sed 's/^/campaign case: /' "$job/build/results/solar/campaign/logs/campaign.tsv" >> "$log"
  echo "campaign bytes=$(du -sb "$job/build/results/solar/campaign" | cut -f1)" | tee -a "$log"
else
  echo "campaign: not run (no case list under results/solar/campaign)" | tee -a "$log"
fi

# Row counts by status, from the rows this run wrote (not from the runner).
for g in general meridian solar; do
  d="$job/build/results/$g/current/rows"
  if [ -d "$d" ]; then
    for s in PASS FAIL ERROR SKIP DIAGNOSTIC; do
      n=$(cat "$d"/*.jsonl 2>/dev/null | grep -c "\"status\":\"$s\"")
      echo "rows group=$g status=$s count=$n" | tee -a "$log"
    done
  else
    echo "rows group=$g MISSING $d" | tee -a "$log"
  fi
done
echo "finished=$(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$log"
echo "done job=$job" | tee -a "$log"
