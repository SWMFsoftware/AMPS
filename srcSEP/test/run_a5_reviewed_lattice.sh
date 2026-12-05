#!/bin/sh
# Score the accepted W1/E1 reference on independent source builds. The hash
# was recorded before the first nominal engine result. A digest computed from
# the current reference at run time cannot serve as the accepted hash.
set -eu
if [ "$#" -ne 1 ]; then echo 'usage: run_a5_reviewed_lattice.sh NEW_DIRECTORY' >&2; exit 2; fi
sep=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
mkdir -p "$1"
out=$(CDPATH= cd -- "$1" && pwd)
proof=$sep/validation/physics/a5_reference/w1-e1-review.json
radau=$sep/validation/physics/a5_reference/w1-e1.json
reviewed=bb7e3756c2dfea14ee39f722e26aab0b71d49818b70d823a37cf517c350c3e17
python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}
export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}
export UBSAN_OPTIONS=${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}
sh "$sep/test/run_a5_lattice_development.sh" --build-reviewed "$out/build"
for mode in strict sanitized; do
    "$python" -B "$sep/test/score_a5_shared_orbit_lattice.py" \
        --review "$proof" --reviewed-sha256 "$reviewed" --reference "$radau" \
        --binary "$out/build/lattice-$mode" --output "$out/$mode" > "$out/$mode.log" 2>&1 || {
            cat "$out/$mode.log"; exit 1;
        }
    echo "PASS A5.2 reviewed $mode W1/E1/C1"
    mkdir "$out/component-$mode"
    "$out/build/lattice-$mode" --component "$out/component-$mode" > "$out/component-$mode.log" 2>&1 || {
        cat "$out/component-$mode.log"; exit 1;
    }
    echo "PASS FWE25 registered callback $mode"
done
# The independent checking scripts also produce scored node and cut tables.
# Both arithmetic builds must produce the same raw and scored values.
for f in "$out"/strict/*.csv; do cmp "$f" "$out/sanitized/${f##*/}"; done
echo 'PASS A5.2 reviewed CSV replay'
