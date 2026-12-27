#!/bin/sh
# tests/run_stage_a.sh -- formal run of part 2, stage A (DECISIONS.md items
# 20-22 and 29): the CTest group `meridian` with its receipt, the tests of the
# portable archive (label `archive`), the two independent references that the
# group is judged against (labels `reference` and `reference-ladder` of
# reference/geometry and reference/cylindrical), and the part-1 group
# `general`, which shares the headers that stage A changed.  The checks of the
# two-dimensional path of amhd-run (label `run2d`) are run as well; they are
# outside every receipt group and have no inventory, so their counts are
# recorded for information and are never part of a receipt verdict.
#
# Run from the AMPS root, on two cores:
#     taskset -c <a>,<b> sh src/models/axisymmetric_mhd/tests/run_stage_a.sh
#
# Preconditions.  The gates of DECISIONS.md item 21 and the inventory
# tests/expected/meridian.txt must be approved (they were, by the owner, on
# 20 December 2026; revised by the owner's decision of item 29 on the same
# day: six rows are accepted limitations and one row is added).  The script
# does not check this; it records the hash of the inventory it ran against.
#
# Expected verdict of the group `meridian` since item 29: "RECEIPT PASS WITH
# 6 ACCEPTED LIMITATIONS".  The six rows are written as FAIL; the script
# prints them from the receipt and counts them under status=FAIL.
#
# What it records (root AGENTS.md, "Test outputs"): source revision and the
# hash of every library file, compiler and CMake, configure and build logs,
# the CTest log of every group, every receipt verdict, the rows, and the
# wall time of each test.  A new job directory is created for every
# invocation; nothing is overwritten.  Every group runs even if an earlier
# one fails; exit codes are recorded, never interpreted.
#
# Not run here: the part-1 groups bounded, planar-release and qualification
# and the solar-disabled and sanitizer builds (tests/run_review.sh); the
# magnetic ring's own solar-disabled build is part of the group `meridian`.
set -u
m=src/models/axisymmetric_mhd
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/amhd-stage-a.XXXXXXXX)
log="$job/review.log"
jobs=${AMHD_JOBS:-2}
echo "job=$job" | tee "$log"
{
  echo "started=$(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "revision=$(git rev-parse HEAD 2>/dev/null)"
  echo "dirty_diff_sha256=$(git diff HEAD -- "$m" 2>/dev/null | sha256sum | cut -d' ' -f1)"
  # Code identity: every library file except the Markdown documents (which
  # do not enter any binary); the per-file list is kept for audit.
  find "$m" -type f ! -name '*.md' -print0 | sort -z | xargs -0 sha256sum > "$job/source-files.sha256"
  echo "library_code_sha256=$(sha256sum < "$job/source-files.sha256" | cut -d' ' -f1)"
  echo "expected_meridian_sha256=$(sha256sum < "$m/tests/expected/meridian.txt" | cut -d' ' -f1)"
  echo "compiler=$(c++ --version | head -1)"
  echo "cmake=$(cmake --version | head -1)"
  echo "ctest_jobs=$jobs"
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

cmake -S "$m" -B "$job/build" -DCMAKE_BUILD_TYPE=Release \
      -DAMHD_SOLAR=ON -DAMHD_MPI=OFF -DBUILD_TESTING=ON > "$job/configure.log" 2>&1 \
  && cmake --build "$job/build" --parallel "$jobs" > "$job/build.log" 2>&1
echo "build exit=$?" | tee -a "$log"
echo "build warnings=$(grep -c 'warning' "$job/build.log")" | tee -a "$log"

# The references first (terms 2 of item 20: each reference is built and
# checked before the solver it judges), then the archive, the part-1 group
# that shares the changed headers, and last the stage A group.  The group
# `meridian` runs the cylindrical ladder again as a fixture of its ring test.
for g in reference reference-ladder archive general; do run_group "$job/build" "$g"; done

# Supporting checks of the two-dimensional path of amhd-run (label `run2d`,
# program amhd-test-run-meridian).  No receipt and no inventory exist for
# them: the verbose log is kept and the check lines are counted by status.
# They run before the group `meridian` only because that group takes hours.
( cd "$job/build" && ctest -L '^run2d$' --no-tests=error -V -j "$jobs" ) > "$job/build/ctest-run2d.log" 2>&1
echo "ctest build=build label=run2d exit=$? (supporting; outside every receipt group)" | tee -a "$log"
grep -E '^[0-9]+% tests passed' "$job/build/ctest-run2d.log" | tee -a "$log"
for s in PASS FAIL ERROR SKIP; do
  n=$(grep -c -E "^[0-9]+: $s " "$job/build/ctest-run2d.log")
  echo "checks label=run2d status=$s count=$n" | tee -a "$log"
done

run_group "$job/build" meridian

# Row counts by status, from the rows this run wrote (not from CTest).
for g in general meridian; do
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
