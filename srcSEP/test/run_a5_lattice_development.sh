#!/bin/sh
# A5.2 production-kernel probes on separate unscored W1/E1-family decks.
# All normalized candidates, lookups and actual traversed bins come from
# PrepareSupport/PrepareMultiBinStep. The Python oracle links no AMPS code.
set -eu
reviewed_build=0
split_build=0
if [ "${1:-}" = --build-split ]; then split_build=1; reviewed_build=1; shift; fi
if [ "${1:-}" = --build-reviewed ]; then reviewed_build=1; shift; fi
if [ "$#" -ne 1 ]; then echo "usage: $0 [--build-reviewed|--build-split] NEW_OUTPUT_DIRECTORY" >&2; exit 2; fi
src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
mkdir -p "$1"
out=$(CDPATH= cd -- "$1" && pwd)
cxx=${CXX:-g++}
scientific_python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}
export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}
export UBSAN_OPTIONS=${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}

build() {
    # Link the same approved proton fixture helper as FWE06 and its normal
    # compilation dependencies. No special function-section linker is needed.
    "$cxx" -std=c++11 -Wall -Wextra -Wpedantic -Werror -I"$src_dir/.." -I"$src_dir/util" "$@" \
        "$src_dir/util/sep_resonant_collision.cpp" "$src_dir/util/sep_finite_wave_jump.cpp" \
        "$src_dir/util/sep_finite_wave_harness.cpp" "$src_dir/util/sep_finite_wave_reference.cpp" \
        "$src_dir/util/sep_finite_wave_validation.cpp" "$src_dir/util/sep_finite_wave_jump_validation.cpp" \
        "$src_dir/util/sep_finite_wave_identity_validation.cpp" \
        "$src_dir/../src/models/sep_common/sep_test_registry.cpp" \
        "$src_dir/../src/models/sep_common/sep_transport_common.cpp" \
        "$src_dir/util/sep_finite_wave_a5_reference.cpp" "$src_dir/util/sep_finite_wave_a5_lattice.cpp" \
        "$src_dir/util/sep_finite_wave_a5_lattice_case.cpp" "$src_dir/test/test_finite_wave_a5_lattice.cpp"
}
for mode in strict sanitized; do
    mkdir "$out/$mode"
    if [ "$mode" = strict ]; then
        set -- -O2
    else
        set -- -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
    fi
    if [ "$reviewed_build" -eq 1 ]; then
        set -- "$@" -DSRCSEP_A5_REVIEWED_LATTICE "-DSRCSEP_FWE_A5_SOURCE_DIR=\"$src_dir\"" \
            "$src_dir/util/sep_finite_wave_a5_validation.cpp"
    fi
    if [ "$split_build" -eq 1 ]; then
        set -- "$@" -DSRCSEP_A5_SPLIT_PROBE -fno-pie -no-pie \
          "$src_dir/test/sep_a5_split_probe.cpp" "$src_dir/test/sep_a5_chronology_geometry.cpp" \
          "$src_dir/util/sep_material_tube_kinematics.cpp" "$src_dir/util/sep_polarized_wave_state.cpp" \
          "$src_dir/util/sep_exact_nonnegative_sum.cpp" "$src_dir/util/sep_polarized_wkb_transport.cpp" \
          "$src_dir/util/sep_polarized_wkb_validation.cpp" "$src_dir/util/sep_finite_wave_a5_split_validation.cpp"
    fi
    build "$@" -o "$out/lattice-$mode" > "$out/$mode/build.log" 2>&1 || {
        cat "$out/$mode/build.log"; exit 2;
    }
    if [ "$reviewed_build" -eq 1 ]; then continue; fi
    "$out/lattice-$mode" --development "$out/$mode" > "$out/$mode/probes.log" 2>&1 || {
        cat "$out/$mode/probes.log"; exit 1;
    }
done
if [ "$reviewed_build" -eq 1 ]; then exit 0; fi
# The independent implicit solve is deterministic and observes only these
# raw rate and history tables. Establish identical inputs for both builds
# before evaluating it once, using every direction and every time cut.
for result in "$out"/strict/*-rates.csv "$out"/strict/*-history.csv "$out"/strict/*-links.csv; do
    cmp "$result" "$out/sanitized/${result##*/}"
done
echo "PASS A5.2 strict and sanitized replay"
"$scientific_python" -B "$src_dir/test/compare_a5_development_lattice.py" "$out/strict" \
    > "$out/independent.log" 2>&1 || { cat "$out/independent.log"; exit 1; }
echo "PASS A5.2 strict independent rates and histories"
echo "PASS A5.2 sanitized independent rates and histories"
