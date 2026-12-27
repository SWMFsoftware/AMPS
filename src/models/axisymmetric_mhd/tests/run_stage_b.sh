#!/bin/sh
# tests/run_stage_b.sh -- formal run of part 2, stage B (DECISIONS.md items
# 20, 30, 31, 32, 35, 38 and 40 to 42): the CTest group `solar` with its receipt, after the
# independent references (labels `reference` and `reference-ladder`), the
# portable archive (label `archive`), the part-1 group `general` and the
# stage A group `meridian`, all built from the same source, so that stage A
# is repeated on the stage B source.  The supporting checks without a receipt
# (labels `analysis` and `run2d`) are run as well; their counts are recorded
# for information and are never part of a receipt verdict.
#
# Run from the AMPS root:
#     AMHD_CAMPAIGN_CORES=<a>,<b>,... taskset -c <list> \
#         sh src/models/axisymmetric_mhd/tests/run_stage_b.sh
# AMHD_JOBS (default 2) is the number of CTest tests run at a time.
# AMHD_CAMPAIGN_CORES (default "0") lists the processors on which the cap
# campaign runs its cases, one serial case on each; the list must lie inside
# the affinity of this script.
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
# hash of every library file, compiler and CMake, configure and build logs,
# the CTest log of every group, every receipt verdict, the rows, and the
# wall time of each test.  A new job directory is created for every
# invocation; nothing is overwritten.  Every group runs even if an earlier
# one fails; exit codes are recorded, never interpreted.
#
# Not run here: the part-1 groups bounded, planar-release and qualification
# and the sanitizer build (tests/run_review.sh).
set -u
m=src/models/axisymmetric_mhd
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/amhd-stage-b.XXXXXXXX)
log="$job/review.log"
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
  echo "compiler=$(c++ --version | head -1)"
  echo "cmake=$(cmake --version | head -1)"
  echo "ctest_jobs=$jobs"
  echo "campaign_cores=$campaign_cores"
  echo "affinity=$(taskset -p $$ 2>/dev/null | sed 's/.*: //')"
  echo "mpi=off openmp=off (serial; DECISIONS.md item 20, term 6)"
} >> "$log"

run_group() {  # build_dir group
  ( cd "$1" && ctest -L "^$2\$" --no-tests=error --output-on-failure -j "$jobs" ) \
      > "$1/ctest-$2.log" 2>&1
  rc=$?
  echo "ctest build=$(basename "$1") group=$2 exit=$rc" | tee -a "$log"
  grep -E '^[0-9]+% tests passed' "$1/ctest-$2.log" | tee -a "$log"
  # Wall time of every test of the group, as CTest reports it.
  grep -E '^ *[0-9]+/[0-9]+ Test +#' "$1/ctest-$2.log" | sed "s/^/time group=$2: /" >> "$log"
  if [ -f "$1/results/$2/current/receipt.txt" ]; then
    grep -E '^(RECEIPT|  PROBLEM|  LIMITATION)' "$1/results/$2/current/receipt.txt" \
        | sed "s/^/receipt build=$(basename "$1") group=$2: /" | tee -a "$log"
  fi
}

run_supporting() {  # build_dir label
  ( cd "$1" && ctest -L "^$2\$" --no-tests=error -V -j "$jobs" ) > "$1/ctest-$2.log" 2>&1
  echo "ctest build=$(basename "$1") label=$2 exit=$? (supporting; outside every receipt group)" | tee -a "$log"
  grep -E '^[0-9]+% tests passed' "$1/ctest-$2.log" | tee -a "$log"
}

cmake -S "$m" -B "$job/build" -DCMAKE_BUILD_TYPE=Release \
      -DAMHD_SOLAR=ON -DAMHD_MPI=OFF -DBUILD_TESTING=ON \
      -DAMHD_CAP_CAMPAIGN_CORES="$campaign_cores" > "$job/configure.log" 2>&1 \
  && cmake --build "$job/build" --parallel "$jobs" > "$job/build.log" 2>&1
echo "build exit=$?" | tee -a "$log"
echo "build warnings=$(grep -c 'warning' "$job/build.log")" | tee -a "$log"

# The references first (term 2 of item 20: each reference is built and
# checked before the solver it judges), then the archive, the part-1 group
# that shares the headers, the supporting checks, the stage A group on this
# source, and last the stage B group, which holds the campaign.
for g in reference reference-ladder archive general; do run_group "$job/build" "$g"; done

run_supporting "$job/build" analysis
run_supporting "$job/build" run2d
for s in PASS FAIL ERROR SKIP; do
  n=$(grep -c -E "^[0-9]+: $s " "$job/build/ctest-run2d.log")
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

# Row counts by status, from the rows this run wrote (not from CTest).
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
