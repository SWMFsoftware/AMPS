#!/bin/sh
# Compile the actual two-branch batch with the independent B9 rate oracle.
# Each binary gets the identical signed plasma constants and keyed streams.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
common="$src/../src/models/sep_common"
out=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-so-history.XXXXXX")
echo "Solar Orbiter marked history receipt directory $out"
python3 -B "$src/validation/physics/b9_exchange_reference.py" packet > "$out/packet"
source="$src/util/sep_b9_legacy_exchange.cpp"
build() {
    input=$1
    shift
    "${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror -pedantic -O2 -I"$src/util" -I"$common" \
        "$input" "$src/util/sep_b8_legacy_rates.cpp" "$common/sep_transport_common.cpp" \
        "$src/test/b9/test_solar_orbiter_marked_history.cpp" "$@"
}
build "$source" -o "$out/strict"
"$out/strict" < "$out/packet" > "$out/strict.log"
cat "$out/strict.log"
echo "PASS SO two-branch marked history strict"
build "$source" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie -o "$out/sanitized"
ASAN_OPTIONS=detect_leaks=0 "$out/sanitized" < "$out/packet" > "$out/sanitized.log"
cat "$out/sanitized.log"
# Confirm the two-frame knot counterexample from the original physical
# inputs at 80 decimal digits and compare both observed native rate traces.
# The receipt documents a limitation of the two-wave process.
python3 -B "$src/test/b9/check_slab_knot_intersection.py" "$out/packet" \
    "$out/strict.log" "$out/sanitized.log" "$out/knot-intersection.json"
echo "PASS SO two-branch marked history sanitized"

# Plant a real defect: all subsequent wait times within one host batch
# incorrectly retain the pre-collision rate. Marks continue to use their
# current rates and the energy ledger can still close for every jump.
sed -e '/long double remaining=durationS;/a\    long double savedHazard=0;' \
    -e '/const long double exposure=generator.totalPerS\*remaining;/c\      if (savedHazard==0) savedHazard=generator.totalPerS;\n      const long double exposure=savedHazard*remaining;' \
    -e 's/item.opticalDepth\/generator.totalPerS/item.opticalDepth\/savedHazard/' \
    "$source" > "$out/stale.cpp"
build "$out/stale.cpp" -o "$out/stale"
if "$out/stale" < "$out/packet" > "$out/stale.log" 2>&1; then
    echo "FAIL SO stale-rate mutant survived" >&2
    exit 1
fi
grep -Fxq 'finite-time event chronology' "$out/stale.log"
echo "PASS SO two-branch marked history stale-rate control"

# Keep booking the computed work in the internal ledger but fail to publish
# the changed bin. The independent readback in the live two-interval case
# must fail even though the kernel's own scalar work residual still passes.
sed 's/staged.waves\[k\].magneticJ\[j\]=encoded;/staged.waves[k].magneticJ[j]=old;/' \
    "$source" > "$out/unpublished.cpp"
build "$out/unpublished.cpp" -o "$out/unpublished"
if "$out/unpublished" < "$out/packet" > "$out/unpublished.log" 2>&1; then
    echo "FAIL SO unpublished-wave mutant survived" >&2
    exit 1
fi
grep -Fxq 'live published magnetic store' "$out/unpublished.log"
echo "PASS SO two-branch marked history publication control"

# Keep all phase, wave and energy receipts correct and omit only the final
# no-event residence from the predictable branch work. The independent
# compensator check must detect it even on a path with no realized kick.
sed 's/integrateWork(generator,remaining);/\/\* deliberately omit the final residence \*\//' \
    "$source" > "$out/truncated-work.cpp"
build "$out/truncated-work.cpp" -o "$out/truncated-work"
if "$out/truncated-work" < "$out/packet" > "$out/truncated-work.log" 2>&1; then
    echo "FAIL SO truncated-work mutant survived" >&2
    exit 1
fi
grep -Fxq 'finite-time predictable branch work' "$out/truncated-work.log"
echo "PASS SO two-branch marked history compensator control"
