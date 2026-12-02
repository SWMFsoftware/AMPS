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
#   * A5.7 X1 (strict and ASan/UBSan): callable closed-form evaluator and
#     replay of two effective seeds from ordered uniforms;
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
strict="-std=c++11 -Wall -Wextra -Wpedantic -Werror -I$src_dir/util"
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

reference="$src_dir/util/sep_finite_wave_a5_reference.cpp $src_dir/test/test_finite_wave_a5_reference.cpp"
simulator="$src_dir/util/sep_finite_wave_a5_simulator.cpp"

# A5.1 continuum reference R. The strict output directory also feeds the
# independent Python mesh comparison.
mkdir -p "$output/continuum-strict" "$output/continuum-sanitized"
# shellcheck disable=SC2086
if build "$output/continuum-strict-build.log" $strict -O2 $reference -o "$output/continuum"; then
    verdict "A5.1 continuum reference R, strict build" "$output/continuum-strict.log" \
        "A5.1 development checks PASS" "$output/continuum" "$output/continuum-strict"
    verdict "A5.1 independent F2 mesh comparison" "$output/continuum-comparison.log" \
        "F2 independent mesh comparison PASS" \
        "$python" -B "$src_dir/test/compare_a5_continuum_reference.py" "$output/continuum-strict"
else
    echo "FAIL A5.1 continuum reference R, strict build: compilation failed"
    echo "FAIL A5.1 independent F2 mesh comparison: no strict continuum output"
    failed=1
fi
# shellcheck disable=SC2086
if build "$output/continuum-sanitized-build.log" $strict $sanitize $reference -o "$output/continuum-asan"; then
    verdict "A5.1 continuum reference R, ASan/UBSan build" "$output/continuum-sanitized.log" \
        "A5.1 development checks PASS" "$output/continuum-asan" "$output/continuum-sanitized"
else
    echo "FAIL A5.1 continuum reference R, ASan/UBSan build: compilation failed"
    failed=1
fi

# A5.7 standalone X1 replay.
# shellcheck disable=SC2086
if build "$output/x1-build.log" $strict -O3 $simulator "$src_dir/test/test_finite_wave_a5_x1.cpp" -o "$output/x1"; then
    verdict "A5.7 X1 standalone replay, strict build" "$output/x1.log" \
        "A5.7 X1 standalone replay PASS" "$output/x1"
else
    echo "FAIL A5.7 X1 standalone replay, strict build: compilation failed"
    failed=1
fi
# shellcheck disable=SC2086
if build "$output/x1-asan-build.log" $strict $sanitize $simulator "$src_dir/test/test_finite_wave_a5_x1.cpp" -o "$output/x1-asan"; then
    verdict "A5.7 X1 standalone replay, ASan/UBSan build" "$output/x1-asan.log" \
        "A5.7 X1 standalone replay PASS" "$output/x1-asan"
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
