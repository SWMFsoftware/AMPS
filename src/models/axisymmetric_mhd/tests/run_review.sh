#!/bin/sh
# tests/run_review.sh -- part-1 form of the proposal's E2 automation contract.
#
# Run from the AMPS root:   sh src/models/axisymmetric_mhd/tests/run_review.sh
#
# Differences from the E2 listing, all forced by the part-1 scope or the
# installed tools (recorded in DECISIONS.md / STATUS.md):
#   * the cap and magnetic-ring decks (solar-cap-1, magnetic-ring-1) belong to
#     part 2 and are not run; amhd-run is exercised on the three planar decks;
#   * the library is built by its own makefile, and the groups are run by the
#     runner of the AMPS test application (test/srcAxisymmetricMHD/main.cpp,
#     which reads tests/test_table.txt).  The script compiles the runner into
#     the job directory; it does not configure AMPS.  Until DECISIONS.md item
#     59 this script used CMake and CTest; that form is in commit a048540;
#   * every group runs even if an earlier one fails; exit codes are
#     recorded.  Since DECISIONS.md item 19 the release receipt is expected to
#     read "PASS WITH 2 ACCEPTED LIMITATIONS" (the step-start local rows of
#     hlld2 stay FAIL on record);
#   * the qualification group follows planar-release in the same build tree:
#     the ramp rows of the experimental method read its Lagrangian reference.
# A new job directory is created for every invocation; nothing is overwritten.
set -u
m=src/models/axisymmetric_mhd
root=$(pwd)
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/amhd-review.XXXXXXXX)
log="$job/review.log"
runner="$root/$job/amps"
jobs=${AMHD_JOBS:-2}
echo "job=$job" | tee "$log"
{
  echo "revision=$(git rev-parse HEAD 2>/dev/null)"
  echo "dirty_diff_sha256=$(git diff HEAD -- "$m" 2>/dev/null | sha256sum | cut -d' ' -f1)"
  # Code identity: every library file except the Markdown documents (which
  # do not enter any binary); the per-file list is kept for audit.
  find "$m" -type f ! -name '*.md' -print0 | sort -z | xargs -0 sha256sum > "$job/source-files.sha256"
  echo "library_code_sha256=$(sha256sum < "$job/source-files.sha256" | cut -d' ' -f1)"
  echo "runner_sha256=$(sha256sum < test/srcAxisymmetricMHD/main.cpp | cut -d' ' -f1)"
  echo "test_table_sha256=$(sha256sum < "$m/tests/test_table.txt" | cut -d' ' -f1)"
  echo "compiler=$(c++ --version | head -1)"
  echo "make=$(make --version | head -1)"
} >> "$log"

# The runner ends with 0 when every test of the group passed, with 1 when a
# test failed, ran over its time limit or was not run, with 2 when the table
# or the build cannot be used, and with 3 when the group holds no test.
run_group() {  # build_dir group
  "$runner" --build "$root/$1" --group "$2" --jobs "$jobs" --output-on-failure \
      > "$1/runner-$2.log" 2>&1
  rc=$?
  echo "runner build=$(basename "$1") group=$2 exit=$rc" | tee -a "$log"
  # The runner's line of counts: "<n> tests: <p> passed, <f> failed, ...".
  grep -E '^[0-9]+ tests: ' "$1/runner-$2.log" | tee -a "$log"
  # The verdict comes from the receipt file itself: the runner prints the
  # output of a test only when it fails, so a "PASS WITH n ACCEPTED
  # LIMITATION(S)" line and the names of the limitation rows would otherwise
  # be missing from this log.
  if [ -f "$1/results/$2/current/receipt.txt" ]; then
    grep -E '^(RECEIPT|  PROBLEM|  LIMITATION)' "$1/results/$2/current/receipt.txt" \
        | sed "s/^/receipt build=$(basename "$1") group=$2: /" | tee -a "$log"
  else
    echo "receipt build=$(basename "$1") group=$2: MISSING receipt.txt" | tee -a "$log"
  fi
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
for g in general bounded planar-release qualification; do run_group "$job/build" "$g"; done
for deck in planar-brio-wu planar-piston-ramp planar-fast-shock; do
  "$job/build/amhd-run" --input "$m/examples/$deck.in" --output "$job/$deck" > "$job/$deck.log" 2>&1
  echo "amhd-run deck=$deck exit=$?" | tee -a "$log"
done
# The flux_correction key through the driver: the fast-shock deck selects the
# shock-layer correction and must report corrected layers; the same deck with
# flux_correction=none must report none (and zero corrected layers).
sed 's/^flux_correction=shock-layer$/flux_correction=none/' "$m/examples/planar-fast-shock.in" > "$job/planar-fast-shock-none.in"
"$job/build/amhd-run" --input "$job/planar-fast-shock-none.in" --output "$job/planar-fast-shock-none" \
    > "$job/planar-fast-shock-none.log" 2>&1
echo "amhd-run deck=planar-fast-shock-none exit=$?" | tee -a "$log"
for d in planar-fast-shock planar-fast-shock-none; do
  echo "manifest $d: $(grep -E '^flux_correction=|^flux_correction_layers_corrected=' "$job/$d/manifest.txt" | tr '\n' ' ')" | tee -a "$log"
done
# A part-2 deck of two keys must be refused, never run: as a problem that is
# not enabled in a build without the solar packs, and as an incomplete card
# of solar-cap-1 in a build with them (part 2, stage B).  Exit 2 either way.
printf 'schema=amhd-run-1\nproblem=solar-cap-1\n' > "$job/solar-cap-1.in"
"$job/build/amhd-run" --input "$job/solar-cap-1.in" --output "$job/cap" > "$job/cap-refusal.log" 2>&1
echo "amhd-run deck=solar-cap-1 exit=$? (2 = refused, expected)" | tee -a "$log"

# Reproducibility: repeat the deep rows on the same binary into a separate
# directory and compare status, measured value and location of every row with
# the group's rows (wall-clock fields excluded): hlld2 against planar-release,
# the experimental hlld2+shock-layer against qualification.
mkdir -p "$job/repeat/current" && echo repeat > "$job/repeat/current/token"
"$job/build/amhd-planar-benchmark" --group-dir "$job/repeat/current" --group repeat --test-name pmhd_deep \
    --role release --scheme hlld2 --mesh deep --cases PMHD01,PMHD02,PMHD03 \
    --expected-fail hlld2.PMHD01.deep.local,hlld2.PMHD02.deep.local > "$job/repeat.log" 2>&1
echo "repeat deep exit=$? (0 = exactly the two accepted limitations fail)" | tee -a "$log"
"$job/build/amhd-planar-benchmark" --group-dir "$job/repeat/current" --group repeat --test-name pmhd_deep_shock_layer \
    --role release --scheme hlld2+shock-layer --mesh deep --cases PMHD01,PMHD02,PMHD03 > "$job/repeat-shock-layer.log" 2>&1
echo "repeat deep (shock-layer) exit=$?" | tee -a "$log"
python3 - "$job/build/results/planar-release/current/rows" "$job/build/results/qualification/current/rows" \
    "$job/repeat/current/rows" <<'PY' | tee -a "$log"
import json, os, sys
def rows(d, prefix):
    out = {}
    for f in sorted(os.listdir(d)):
        for line in open(os.path.join(d, f)):
            r = json.loads(line)
            if r["name"].startswith(prefix) and ".deep." in r["name"]:
                out[r["name"]] = (r.get("status"), repr(r.get("measured")), r.get("max_location"))
    return out
for prefix, group_rows in (("hlld2.", sys.argv[1]), ("hlld2+shock-layer.", sys.argv[2])):
    a, b = rows(group_rows, prefix), rows(sys.argv[3], prefix)
    same = sum(1 for k in a if k in b and a[k] == b[k])
    diff = sorted(k for k in a if k not in b or a[k] != b[k]) + sorted(k for k in b if k not in a)
    print("reproducibility deep rows %s identical=%d different_or_missing=%d %s" % (prefix, same, len(diff), " ".join(diff)))
PY

# The build without the solar part: Release, as the default of the build type.
make -f "$m/makefile" AMHD_BUILD="$root/$job/no-sun" AMHD_BUILD_TYPE=Release \
     AMHD_SOLAR=0 -j "$jobs" > "$job/no-sun-build.log" 2>&1
echo "no-sun build exit=$?" | tee -a "$log"
for g in general planar-release; do run_group "$job/no-sun" "$g"; done

# The sanitizer build: Debug, with the address and undefined-behaviour
# sanitizers, with the solar part.
make -f "$m/makefile" AMHD_BUILD="$root/$job/sanitize" AMHD_BUILD_TYPE=Debug \
     AMHD_SANITIZE=1 AMHD_SOLAR=1 -j "$jobs" > "$job/sanitize-build.log" 2>&1
echo "sanitize build exit=$?" | tee -a "$log"
for g in general bounded; do run_group "$job/sanitize" "$g"; done
echo "done job=$job" | tee -a "$log"
