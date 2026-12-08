#!/bin/sh
# Canonical default campaign. Each group owns a distinct scientific receipt;
# failures in a group do not hide independent work on the remaining groups.
set -eu
root=$(CDPATH= cd -- "$(dirname "$0")/../.." && pwd)
base=${1:-${TMPDIR:-/tmp}}
faults=${2:-}
case "$faults" in ''|--faults) ;; *) echo "usage: $0 ARTIFACT_BASE [--faults]" >&2; exit 2 ;; esac
mkdir -p "$base"
run=$(mktemp -d "$(cd "$base" && pwd)/fwe31-chronology.XXXXXXXX")
printf 'FWE31 artifacts: %s\n' "$run"
cd "$root"
python3 -B srcSEP/test/test_fwe29_layouts.py
python3 -B srcSEP/test/fwe31_native_assets.py --check
python3 -B srcSEP/test/fwe31_x1_reference.py --check
status=0
for mode in strict sanitized; do
  dir="$run/$mode"
  mkdir "$dir"
  if ! make -j"${JOBS:-2}" -f srcSEP/test/fwe31_cases.mk MODE="$mode" OUT="$dir" "$dir/fwe31" > "$dir/build.log" 2>&1; then
    cat "$dir/build.log" >&2
    status=1
    continue
  fi
  for case in replay transitions X1 exact-cuts; do
    mkdir "$dir/$case"
    if ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0}" "$dir/fwe31" "$case" "$dir/$case" > "$dir/$case/run.log" 2>&1; then
      echo "PASS FWE31 $mode $case"
    else
      cat "$dir/$case/run.log" >&2
      status=1
    fi
  done
  if ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0}" python3 -B srcSEP/test/fwe31_redraw_control.py "$dir" --mode "$mode" > "$dir/redraw.log" 2>&1; then
    echo "PASS FWE31 $mode K9 residual detector"
  else
    cat "$dir/redraw.log" >&2
    status=1
  fi
  # Compiling fourteen planted kernel/driver variants per build is a
  # separate qualification campaign. The nightly run still checks the
  # canonical science assertions and the lightweight K9 replay above.
  if [ "$faults" = --faults ]; then
    set -- "$dir" "$dir/x1-cut-controls" --jobs "${JOBS:-2}"
    if [ "$mode" = sanitized ]; then set -- "$@" --sanitized; fi
    python3 -B srcSEP/test/fwe31_x1_mutations.py "$@" || status=1
    python3 -B srcSEP/test/fwe31_transition_controls.py "$dir" "$dir/transition-controls"       --mode "$mode" --jobs "${JOBS:-2}" || status=1
  fi
done
[ "$status" -eq 0 ] || exit "$status"
python3 -B srcSEP/test/compare_fwe24_layouts.py --case FWE31 --source-only \
  --source "$run/strict" "$run/sanitized" --output "$run/source-layouts.json" > "$run/source-layouts.log"
echo "PASS FWE31 four chronology tables identical"
