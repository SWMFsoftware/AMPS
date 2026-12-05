#!/bin/sh
# Source qualification of the shared native FWE28 callback. Compile once per
# arithmetic layout and replay the predecessor matrix on that same executable.
set -eu
if [ "$#" -ne 1 ]; then echo 'usage: run_a5_split_tests.sh NEW_OUTPUT_DIRECTORY' >&2; exit 2; fi
sep=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
mkdir -p "$1"
out=$(CDPATH= cd -- "$1" && pwd)
python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}
export OPENBLAS_NUM_THREADS=1
export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}
export UBSAN_OPTIONS=${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}
sh "$sep/test/run_a5_lattice_development.sh" --build-split "$out/build"
for mode in strict sanitized; do
  bin="$out/build/lattice-$mode"
  "$python" -B "$sep/test/score_a5_split.py" --binary "$bin" --output "$out/$mode"
  mkdir "$out/$mode/FWE25" "$out/$mode/FWE28"
  "$bin" --component "$out/$mode/FWE25" > "$out/$mode/FWE25/component.log" 2>&1 || {
    cat "$out/$mode/FWE25/component.log"; exit 1;
  }
  "$bin" --split-component "$out/$mode/FWE28" > "$out/$mode/FWE28/component.log" 2>&1 || {
    cat "$out/$mode/FWE28/component.log"; exit 1;
  }
  cmp "$out/$mode/raw.csv" "$out/$mode/FWE28/FWE28-rows.csv"
  echo "PASS FWE28 $mode S1, G4 and G4-2; same-executable FWE25 and WKB01-WKB08"
done
for f in "$out"/strict/FWE28/*.csv; do cmp "$f" "$out/sanitized/FWE28/${f##*/}"; done
echo 'PASS FWE28 strict/sanitized CSV replay'
