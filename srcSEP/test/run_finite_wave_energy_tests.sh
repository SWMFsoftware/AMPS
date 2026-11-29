#!/bin/sh
set -eu
src_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-fwe-build.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM

# Keep evidence after either verdict. Isolate each invocation and compiler mode
# so neither concurrent suites nor a rerun can overwrite a preceding result.
report_parent=${SRCSEP_REPORT_DIR:-${TMPDIR:-/tmp}}
mkdir -p "$report_parent"
report_dir=$(mktemp -d "$report_parent/srcsep-fwe.XXXXXX")
mkdir "$report_dir/strict" "$report_dir/sanitized" \
  "$report_dir/jump-strict" "$report_dir/jump-sanitized"
printf 'Finite-wave-energy reports: %s\n' "$report_dir"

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
