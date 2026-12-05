#!/bin/sh
# Phase A5 independent-reference development checks (A5.1 continuum R and
# A5.7 finite-process simulator), as listed in srcSEP/test/README.md section
# "Phase A5 independent reference", without the 8,192-replica sizing pilot.
#
# Usage: sh srcSEP/test/run_a5_reference_tests.sh OUTPUT_DIRECTORY
#
# Every check prints one verdict line "PASS|FAIL <name>" for the nightly
# orchestrator (tools/sep_test_orchestrator.py, step a5-reference). A failed
# check does not stop the later ones; the exit status is nonzero if any
# check failed. The checks are independent of the A4 engine and of AMPS:
#   * A5.1 R (strict and ASan/UBSan): analytic scale and exit time,
#     conservation, the two-branch chart measure and quadrature, frozen-bin
#     uniformization and the F2 wall/domain checks, in SI units;
#   * A5.1 F2 mesh comparison: an independent Python solver of the same F2
#     problem on separate meshes (NumPy/SciPy/mpmath, SRCSEP_A5_PYTHON);
#   * A5.7 X1 (strict and ASan/UBSan): callable closed-form evaluator,
#     every first mark and an independent 256-bit full-trace replay;
#   * A5.7 simulator: the exact G4, G4-2 and G4-D tree laws, the depletion
#     limit and the required failure of the cached-rate control on G4-D.
set -u
if [ "$#" -ne 1 ]; then
    echo "usage: $0 OUTPUT_DIRECTORY" >&2
    exit 2
fi
src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
output=$1
mkdir -p "$output" || exit 2
output=$(CDPATH= cd -- "$output" && pwd)
python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}
cxx=${CXX:-g++}
strict="-std=c++11 -Wall -Wextra -Wpedantic -Werror -I$src_dir/util -I$src_dir/.."
sanitize="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer"
export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}
export UBSAN_OPTIONS=${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
failed=0

# verdict NAME LOG EXPECTED_TEXT COMMAND...: run COMMAND with its output in
# LOG and print PASS only for a zero exit status and the expected final text.
verdict() {
    name=$1 log=$2 text=$3
    shift 3
    "$@" > "$log" 2>&1
    code=$?
    if [ "$code" -eq 0 ] && grep -q -F -- "$text" "$log"; then
        echo "PASS $name"
    else
        echo "FAIL $name: exit $code, expected '$text' in $log"
        tail -n 20 "$log"
        failed=1
    fi
}

build() {
    log=$1
    shift
    if ! "$cxx" "$@" > "$log" 2>&1; then
        cat "$log"
        return 1
    fi
}

reference="$src_dir/util/sep_finite_wave_a5_reference.cpp $src_dir/util/sep_finite_wave_a5_reference_checks.cpp $src_dir/test/test_finite_wave_a5_reference.cpp"
simulator="$src_dir/util/sep_finite_wave_a5_simulator.cpp"

# A5.1 continuum reference R. The strict output directory also feeds the
# independent Python mesh comparison.
mkdir -p "$output/continuum-strict" "$output/continuum-sanitized"
# shellcheck disable=SC2086
if build "$output/continuum-strict-build.log" $strict -O2 $reference -o "$output/continuum"; then
    verdict "A5.1 continuum reference R, strict build" "$output/continuum-strict.log" \
        "FWE24 continuum reference PASS" "$output/continuum" --fwe24-with-development "$src_dir" "$output/continuum-strict"
    verdict "A5.1 independent R1, W1 and E1 orbit solutions" "$output/orbit-comparison.log" \
        "Shared orbit independent comparison PASS" \
        "$python" -B "$src_dir/test/compare_a5_continuum_reference.py" --shared-orbits "$output/continuum-strict"
    verdict "A5.1 independent F2 mesh comparison" "$output/continuum-comparison.log" \
        "F2 independent mesh comparison PASS" \
        "$python" -B "$src_dir/test/compare_a5_continuum_reference.py" "$output/continuum-strict"
else
    echo "FAIL A5.1 continuum reference R, strict build: compilation failed"
    echo "FAIL A5.1 independent R1, W1 and E1 orbit solutions: no strict continuum output"
    echo "FAIL A5.1 independent F2 mesh comparison: no strict continuum output"
    failed=1
fi
# shellcheck disable=SC2086
if build "$output/continuum-sanitized-build.log" $strict $sanitize $reference -o "$output/continuum-asan"; then
    verdict "A5.1 continuum reference R, ASan/UBSan build" "$output/continuum-sanitized.log" \
        "FWE24 continuum reference PASS" "$output/continuum-asan" --fwe24-with-development "$src_dir" "$output/continuum-sanitized"
else
    echo "FAIL A5.1 continuum reference R, ASan/UBSan build: compilation failed"
    failed=1
fi

# A5.7 standalone X1 replay.
# shellcheck disable=SC2086
if build "$output/x1-build.log" $strict -O3 $simulator "$src_dir/test/test_finite_wave_a5_x1.cpp" -o "$output/x1"; then
    verdict "A5.7 X1 standalone replay, strict build" "$output/x1.log" \
        "A5.7 X1 standalone replay PASS" "$output/x1" "$output/x1.csv"
    verdict "A5.7 X1 independent 256-bit sequence" "$output/x1-comparison.log" \
        "X1 independent 256-bit replay PASS" "$python" -B "$src_dir/test/compare_a5_x1_sequence.py" \
        "$output/x1.csv" "$output/x1-comparison.csv"
    # Optional campaign seeds need the entire uint64 key. This value sets
    # bit 63 and shares its low word with the distinct two-event seed 64.
    key=9223372036854775872
    if "$output/x1" "$output/x1-high-bit.csv" "$key" > "$output/x1-high-bit.log" 2>&1; then
        verdict "A5.7 X1 full-width effective seed" "$output/x1-high-bit-comparison.log" \
            "X1 independent 256-bit replay PASS" "$python" -B "$src_dir/test/compare_a5_x1_sequence.py" \
            --seed "$key" "$output/x1-high-bit.csv" "$output/x1-high-bit-comparison.csv"
    else
        echo "FAIL A5.7 X1 full-width effective seed: generation failed"
        failed=1
    fi
else
    echo "FAIL A5.7 X1 standalone replay, strict build: compilation failed"
    echo "FAIL A5.7 X1 independent 256-bit sequence: no strict replay output"
    echo "FAIL A5.7 X1 full-width effective seed: no strict replay output"
    failed=1
fi
# shellcheck disable=SC2086
if build "$output/x1-asan-build.log" $strict $sanitize $simulator "$src_dir/test/test_finite_wave_a5_x1.cpp" -o "$output/x1-asan"; then
    # Equal keyed inputs give a deterministic X1 trajectory. Match each
    # exported field so passing the binary64 checks on both builds cannot
    # conceal a sanitizer-dependent change to a waiting reader or deadline.
    if "$output/x1-asan" "$output/x1-asan.csv" > "$output/x1-asan.log" 2>&1 &&
       grep -q -F "A5.7 X1 standalone replay PASS" "$output/x1-asan.log" &&
       cmp "$output/x1.csv" "$output/x1-asan.csv" >> "$output/x1-asan.log" 2>&1; then
        echo "PASS A5.7 X1 standalone replay, ASan/UBSan build"
    else
        echo "FAIL A5.7 X1 standalone replay, ASan/UBSan build: run or trace comparison failed"
        tail -n 20 "$output/x1-asan.log"
        failed=1
    fi
else
    echo "FAIL A5.7 X1 standalone replay, ASan/UBSan build: compilation failed"
    failed=1
fi

# A5.7 simulator against the exact tree laws (no --pilot). The checker
# prints "<case> PASS|FAIL ..." per tree case and exits nonzero on a FAIL.
# shellcheck disable=SC2086
if build "$output/simulator-build.log" $strict -O3 $simulator "$src_dir/test/a5_reference_samples.cpp" -o "$output/simulator"; then
    "$python" -B "$src_dir/test/check_a5_reference_simulator.py" "$output/simulator" \
        "$output/simulator-report" --jobs 4 > "$output/simulator-check.log" 2>&1
    code=$?
    while read -r mode status rest; do
        case "$status" in
            PASS|FAIL) echo "$status A5.7 simulator case $mode $rest" ;;
        esac
    done < "$output/simulator-check.log"
    if [ "$code" -eq 0 ]; then
        echo "PASS A5.7 simulator exact-law and depletion checks"
        # Reuse the four 65,536-path sample tables already emitted above.
        # The A5.9 manifest stores absolute magnetic moments and class
        # membership from the no-sampling tree, independent of these paths.
        # Preserve the registered source-step label and its historical
        # Python receipt. The reviewed C++ scorer checks the same 90 rows.
        verdict "A5.9 G4 candidate on independent simulator paths" "$output/g4-manifest.log" \
            "PASS all 90 C++ scores vs independent simulator replay" sh \
            "$src_dir/test/run_a5_g4_score_replay.sh" "$output/simulator-report" "$output"
    else
        echo "FAIL A5.7 simulator exact-law and depletion checks: exit $code, see $output/simulator-check.log"
        tail -n 20 "$output/simulator-check.log"
        failed=1
    fi
else
    echo "FAIL A5.7 simulator exact-law and depletion checks: compilation failed"
    failed=1
fi
exit "$failed"
