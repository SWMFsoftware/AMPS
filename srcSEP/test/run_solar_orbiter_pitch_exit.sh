#!/bin/sh
# The independent forward solver reads actual compiled outgoing links.
# It never substitutes rates from the uniform-grid formula for the probe.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
common="$src/../src/models/sep_common"
out=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-so-compiled-exit.XXXXXX")
echo "Solar Orbiter compiled first-exit receipt directory $out"
python=${1:-/usr/bin/python3}
"$python" -B "$src/validation/physics/b9_exchange_reference.py" packet > "$out/packet"
source="$src/util/sep_b9_legacy_exchange.cpp"
build() {
    impl=$1
    shift
    "${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror -pedantic -O2 -I"$src/util" -I"$common" \
        "$impl" "$src/util/sep_b8_legacy_rates.cpp" "$common/sep_transport_common.cpp" \
        "$src/test/b9/solar_orbiter_pitch_exit.cpp" "$@"
}
score() {
    OPENBLAS_NUM_THREADS=1 "$python" -B "$src/test/test_solar_orbiter_compiled_exit.py" "$1"
}
build "$source" -o "$out/strict"
"$out/strict" < "$out/packet" > "$out/strict.rates"
score "$out/strict.rates" > "$out/strict.log"
cat "$out/strict.log"
echo "PASS SO compiled pitch first exit strict"
build "$source" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie -o "$out/sanitized"
ASAN_OPTIONS=detect_leaks=0 "$out/sanitized" < "$out/packet" > "$out/sanitized.rates"
score "$out/sanitized.rates" > "$out/sanitized.log"
echo "PASS SO compiled pitch first exit sanitized"

# Replace the actual off-grid starting point by its interval midpoint. The
# successor indices still agree with the fixture; only the transition rates
# and resulting finite-time survival reveal this change in the initial law.
sed 's/mesh.pitch.insert(found,pitch);/mesh.pitch.insert(found,(mesh.pitch[i-1]+*found)\/2);/' \
    "$source" > "$out/snapped.cpp"
build "$out/snapped.cpp" -o "$out/snapped"
"$out/snapped" < "$out/packet" > "$out/snapped.rates"
if score "$out/snapped.rates" > "$out/snapped.log" 2>&1; then
    echo "FAIL SO off-grid midpoint substitution survived" >&2
    exit 1
fi
grep -Fq 'AssertionError: compiled first-exit survival differs from the declared killed chain' "$out/snapped.log"
echo "PASS SO compiled pitch first exit midpoint control"
