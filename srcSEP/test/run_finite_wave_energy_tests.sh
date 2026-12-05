#!/bin/sh
set -eu
src_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
case "${1:-}" in
  '') tier=routine ;;
  --extended) tier=extended ;;
  --shared-target) tier=kernel ;;
  *) printf 'Usage: %s [--extended|--shared-target]\n' "$0" >&2; exit 2 ;;
esac
if [ "$#" -gt 1 ]; then
  printf 'Usage: %s [--extended|--shared-target]\n' "$0" >&2
  exit 2
fi
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-fwe-build.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM

# Keep evidence after either verdict. Isolate each invocation and compiler mode
# so neither concurrent suites nor a rerun can overwrite a preceding result.
report_parent=${SRCSEP_REPORT_DIR:-${TMPDIR:-/tmp}}
mkdir -p "$report_parent"
report_dir=$(mktemp -d "$report_parent/srcsep-fwe.XXXXXX")
printf 'Finite-wave-energy reports: %s\n' "$report_dir"

build_shared() {
  output=$1
  shift
  # The optional source-only Extended build schedules independent full paths
  # on a bounded number of CPU workers. Native MPI replication, normal test
  # builds and the ordered reductions retain their established layout.
  if [ "$tier" = extended ]; then
    case "${SRCSEP_FWE22_SOURCE_WORKERS:-1}" in
      1) ;;
      2|4|8|16) set -- "$@" "-DSRCSEP_FWE22_SOURCE_WORKERS=$SRCSEP_FWE22_SOURCE_WORKERS" -pthread ;;
      *) printf 'Invalid SRCSEP_FWE22_SOURCE_WORKERS (choose 1, 2, 4, 8 or 16)\n' >&2; return 2 ;;
    esac
  fi
  # A4 uses the same private bounded RC targets as the native registry. The
  # reference-only and historical jump reports keep their original build and
  # exact test membership so FWE01–FWE16 remain directly comparable.
  "${CXX:-c++}" -std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g "$@" \
    -DSRCSEP_FWE_A4_TESTS "-DSRCSEP_FWE_W1_SOURCE_DIR=\"$src_root/validation/physics\"" \
    -I"$src_root/.." -I"$src_root/util" \
    "$src_root/util/sep_resonant_collision.cpp" \
    "$src_root/util/sep_finite_wave_reference.cpp" \
    "$src_root/util/sep_finite_wave_harness.cpp" \
    "$src_root/util/sep_finite_wave_validation.cpp" \
    "$src_root/util/sep_finite_wave_jump.cpp" \
    "$src_root/util/sep_finite_wave_jump_validation.cpp" \
    "$src_root/util/sep_finite_wave_identity_validation.cpp" \
    "$src_root/util/sep_finite_wave_a4_engine.cpp" \
    "$src_root/util/sep_finite_wave_a4_validation.cpp" \
    "$src_root/../src/models/sep_common/sep_transport_common.cpp" \
    "$src_root/../src/models/sep_common/sep_test_registry.cpp" \
    "$src_root/test/test_finite_wave_energy.cpp" -o "$output"
}

run_shared_case() {
  report_mode=$1
  shift
  # Rejected W1 decks execute their callback to record the reference FAIL.
  # A qualified deck must recheck the current sources and archived inputs
  # immediately before the process starts consuming any engine draws.
  header="$src_root/util/sep_finite_wave_a4_w1_frozen.h"
  if [ "$report_mode" = extended ] &&
      grep -q '^constexpr W1ReferenceStatus W1Status = W1ReferenceStatus::Qualified;$' "$header"; then
    if [ -z "${SRCSEP_FWE22_REFERENCE_DIR:-}" ]; then
      printf 'A qualified FWE22 header requires SRCSEP_FWE22_REFERENCE_DIR\n' >&2
      return 2
    fi
    "${SRCSEP_FWE22_PYTHON:-python3}" -B "$src_root/validation/physics/freeze_a4_w1.py" \
      --verify-qualified --evidence "$SRCSEP_FWE22_REFERENCE_DIR" --qualified-header "$header" \
      --attempt "${SRCSEP_FWE22_REFERENCE_ATTEMPT:-2}" --run-verified "$@"
  else
    "$@"
  fi
}

run_shared() {
  mode=$1
  shift
  # Routine cases preserve both per-build reports. The Extended campaign
  # repeats a single frozen keyed ensemble for build reproducibility, so a
  # non-passing strict run stops the campaign before any sanitizer draw.
  shared_status=0
  # A rejected W1 reference must still reach the registry and write its
  # reference FAIL without drawing engine samples. A scheduling replay only
  # has a meaning after the independent reference has qualified.
  replay_workers=false
  if [ "$mode" = extended ] && [ "${SRCSEP_FWE22_SOURCE_WORKERS:-1}" != 1 ] &&
      grep -q '^constexpr W1ReferenceStatus W1Status = W1ReferenceStatus::Qualified;$' \
        "$src_root/util/sep_finite_wave_a4_w1_frozen.h"; then
    replay_workers=true
  fi
  mkdir "$report_dir/$mode-strict" "$report_dir/$mode-sanitized"
  build_shared "$build_dir/fwe-shared-strict"
  if "$replay_workers"; then
    run_shared_case "$mode" "$build_dir/fwe-shared-strict" "$report_dir/$mode-strict" --replica-replay
  fi
  run_shared_case "$mode" "$build_dir/fwe-shared-strict" "$report_dir/$mode-strict" "$@" ||
    shared_status=$?
  if [ "$mode" = extended ]; then
    # The registry can return zero for a skipped test. Require the explicit
    # strict verdict before starting the next layout of the ensemble.
    if [ "$shared_status" -eq 0 ]; then
      "${SRCSEP_FWE22_PYTHON:-python3}" -B -c 'import json, sys
with open(sys.argv[1]) as stream:
    report = json.load(stream)
cases = [(row["id"], row["status"]) for row in report["results"]]
if cases != [("FWE22", "PASS")]:
    sys.exit("Extended FWE22 needs a strict PASS report")' "$report_dir/extended-strict/results.json" ||
        shared_status=$?
    fi
    # An accelerated strict layout must independently pass W1 and reproduce
    # the frozen serial CSV before the more expensive sanitizer run starts.
    if [ "$shared_status" -eq 0 ] && [ "${SRCSEP_FWE22_SOURCE_WORKERS:-1}" != 1 ]; then
      "${SRCSEP_FWE22_PYTHON:-python3}" -B "$src_root/test/check_fwe22_layout.py" \
        --report source-strict 0 "$report_dir/extended-strict/results.json" || shared_status=$?
    fi
    if [ "$shared_status" -ne 0 ]; then
      printf 'Extended FWE22 stopped before sanitized build\n'
      return "$shared_status"
    fi
  fi
  build_shared "$build_dir/fwe-shared-sanitized" -fsanitize=address,undefined \
    -fno-sanitize-recover=all -fno-omit-frame-pointer
  if "$replay_workers"; then
    run_shared_case "$mode" env ASAN_OPTIONS=detect_leaks=0 "$build_dir/fwe-shared-sanitized" \
      "$report_dir/$mode-sanitized" --replica-replay
  fi
  run_shared_case "$mode" env ASAN_OPTIONS=detect_leaks=0 "$build_dir/fwe-shared-sanitized" \
    "$report_dir/$mode-sanitized" "$@" || shared_status=$?
  return "$shared_status"
}

if [ "$tier" = extended ]; then
  run_shared extended FWE22
  exit $?
fi
if [ "$tier" = kernel ]; then
  run_shared kernel --shared-target
  exit $?
fi

mkdir "$report_dir/strict" "$report_dir/sanitized" \
  "$report_dir/jump-strict" "$report_dir/jump-sanitized"

build() {
  output=$1
  shift
  # The common sources contain the independent scale/speed references and
  # stopped-chain solver. FWE01–03 and FWE10 link without RC or either jump
  # kernel, so the oracle cannot evaluate the rates it is meant to test.
  "${CXX:-c++}" -std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g "$@" \
    -I"$src_root/.." -I"$src_root/util" \
    "$src_root/util/sep_finite_wave_reference.cpp" \
    "$src_root/util/sep_finite_wave_harness.cpp" \
    "$src_root/util/sep_finite_wave_validation.cpp" \
    "$src_root/util/sep_finite_wave_a3_reference.cpp" \
    "$src_root/../src/models/sep_common/sep_transport_common.cpp" \
    "$src_root/../src/models/sep_common/sep_test_registry.cpp" \
    "$src_root/test/test_finite_wave_energy.cpp" -o "$output"
}

build "$build_dir/fwe-strict"
"$build_dir/fwe-strict" "$report_dir/strict"
build "$build_dir/fwe-sanitized" -fsanitize=address,undefined \
  -fno-sanitize-recover=all -fno-omit-frame-pointer
# LeakSanitizer task enumeration is unavailable in the managed test sandbox.
# Address and undefined-behavior checks remain enabled and fail the runner.
ASAN_OPTIONS=detect_leaks=0 "$build_dir/fwe-sanitized" "$report_dir/sanitized"

build_jump() {
  output=$1
  shift
  # A2 and A3 use RC's signed orbit mapping and privately staged candidates.
  # Keep these production dependencies distinct from the reference-only build.
  build "$output" -DSRCSEP_FWE_KERNEL_TESTS "$@" \
    "$src_root/util/sep_resonant_collision.cpp" \
    "$src_root/util/sep_finite_wave_jump.cpp" \
    "$src_root/util/sep_finite_wave_jump_validation.cpp" \
    "$src_root/util/sep_finite_wave_a3_validation.cpp" \
    "$src_root/util/sep_finite_wave_identity_validation.cpp"
}

build_jump "$build_dir/fwe-jump-strict"
"$build_dir/fwe-jump-strict" "$report_dir/jump-strict"
build_jump "$build_dir/fwe-jump-sanitized" -fsanitize=address,undefined \
  -fno-sanitize-recover=all -fno-omit-frame-pointer
ASAN_OPTIONS=detect_leaks=0 "$build_dir/fwe-jump-sanitized" "$report_dir/jump-sanitized"

python3 -B "$src_root/test/test_fwe_a4_predecessors.py"
python3 -B "$src_root/test/test_fwe_a5_predecessors.py"
# IDs come from the same frozen table read by the A4 predecessor comparator.
# Evaluate the selector first so a failed report table read cannot run all
# callbacks, including the expensive Extended weight-convergence ensemble.
shared_ids=$(python3 -B -c 'import json, sys
with open(sys.argv[1]) as stream:
    source = json.load(stream)["source"]
strict = source["shared-strict"]
if not strict or strict != source["shared-sanitized"] or "FWE22" in strict:
    raise RuntimeError("invalid routine shared-wave report membership")
print(" ".join(strict))' "$src_root/test/finite_wave_a4_report_layouts.json")
# Expansion passes each manifest ID as a separate existing registry selector.
# shellcheck disable=SC2086
run_shared shared $shared_ids
