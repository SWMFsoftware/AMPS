#!/bin/sh
# Source-level stationary prototype. Use the B9 physical plasma packet for
# both builds. No PIC wave owner, native mover or event data are configured.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
common="$src/../src/models/sep_common"
science_python=${1:-/usr/bin/python3}
out=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-so-energy-grid.XXXXXX")
echo "Common-energy graph artifacts $out"
"$science_python" -B "$src/validation/physics/b9_exchange_reference.py" packet > "$out/packet"
for build in strict sanitized; do
    set --
    if [ "$build" = sanitized ]; then
        set -- -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
    fi
    "${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror -pedantic -O2 "$@" -I"$src/util" -I"$common" \
        "$src/util/sep_two_frame_energy_grid.cpp" "$src/util/sep_b8_legacy_rates.cpp" \
        "$common/sep_transport_common.cpp" "$src/test/b9/solar_orbiter_common_grid.cpp" -o "$out/$build"
    ASAN_OPTIONS=detect_leaks=0 "$out/$build" --self-test < "$out/packet" > "$out/$build.log"
    cat "$out/$build.log"
    # The native sampler must demonstrate all three distinct invariants in
    # each build. Checking only the process exit would admit an empty suite.
    for check in 'graph and clock' 'work and rollback' 'intersection'; do
        grep -Fxq "PASS SO common energy $check" "$out/$build.log"
    done
    echo "PASS SO common-grid $build"
done
# Independent preparation and matrix exponential check per-bin work on
# both fixed and live spectra at the 50 s and 100 s host cuts.
"$science_python" -B "$src/test/score_solar_orbiter_common_grid.py" --probe "$out/strict" --output "$out/score"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$science_python" -B "$src/test/test_energy_grid_single_branch.py" \
    "$out/strict" "$out/packet" "$out/single-branch"
"$science_python" -B "$src/test/pilot_solar_orbiter_common_grid.py" --self-test
OPENBLAS_NUM_THREADS=1 "$science_python" -B "$src/test/test_energy_grid_rate_bound.py" \
    "$out/strict" "$out/packet" "$out/translated-bound"
"$science_python" -B "$src/test/b9/test_common_grid_mutations.py" "$out/packet" "$out/mutations"
