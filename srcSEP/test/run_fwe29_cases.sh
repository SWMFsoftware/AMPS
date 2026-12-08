#!/bin/sh
# Run the bounded FWE29 preparations, with each executable linked to the same
# production transport and collision kernels. Save the results for each case
# separately so a refusal in one fixture cannot hide the other outcomes.
set -eu
root=$(CDPATH= cd -- "$(dirname "$0")/../.." && pwd)
base=${1:-${TMPDIR:-/tmp}}
mkdir -p "$base"
run=$(mktemp -d "$(cd "$base" && pwd)/fwe29-ledgers.XXXXXXXX")
printf 'FWE29 artifacts: %s\n' "$run"
cd "$root"
python3 -B srcSEP/validation/physics/fwe29_expansion_reference.py --check
python3 -B srcSEP/validation/physics/fwe29_supply_reference.py --check
python3 -B srcSEP/test/fwe29_p1_freeze.py --check
python3 -B srcSEP/test/fwe29_l1x_reference.py --check
# Verify membership, rank ownership and digest corruption before shipping evidence.
python3 -B srcSEP/test/test_fwe29_layouts.py
status=0
for layout in strict sanitized; do
  obj="$run/$layout"
  mkdir "$obj"
  if ! make -j"${JOBS:-2}" -f srcSEP/test/fwe29_cases.mk MODE="$layout" OUT="$obj" all > "$obj/build.log" 2>&1; then
    cat "$obj/build.log" >&2
    status=1
    continue
  fi
  for fixture in L1-P L1-PI L1-X L1-S P1; do
    dir="$obj/$fixture"
    mkdir "$dir"
    if ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0}" "$obj/fwe29" "$fixture" "$dir" > "$dir/run.log" 2>&1; then
      printf 'PASS FWE29 %s %s\n' "$layout" "$fixture"
    else
      status=1
      cat "$dir/run.log" >&2
    fi
  done
done
[ "$status" -eq 0 ] || exit "$status"
# The same initial particle keys, forced marks, and reservoir image are used
# in both builds. Compare each required scientific file, including the K12
# control and the independently reconstructed outer ledger.
python3 -B srcSEP/test/compare_fwe24_layouts.py --case FWE29 --source-only \
  --source "$run/strict" "$run/sanitized" --output "$run/source-layouts.json" > "$run/source-layouts.log" || {
    cat "$run/source-layouts.log" >&2
    exit 1
  }
echo "PASS FWE29 eight ledger tables identical"
# Mutate private copies of the expansion driver and WKB operator. Each
# altered executable must fail its named assertion on the same frozen data.
for layout in strict sanitized; do
  set -- "$run/$layout" "$run/$layout/expansion-controls" --jobs "${JOBS:-2}"
  if [ "$layout" = sanitized ]; then set -- "$@" --sanitized; fi
  if python3 -B srcSEP/test/fwe29_expansion_mutations.py "$@" > "$run/$layout/expansion-controls.log" 2>&1; then
    printf 'PASS FWE29 %s expansion fault controls\n' "$layout"
  else
    cat "$run/$layout/expansion-controls.log" >&2
    exit 1
  fi
done

# These independent mutations must change the measured L1-X trajectory
# or its cap pressure work. Keep them distinct from the P/PI controls:
# passing an expansion defect says nothing about the sign of axial strain.
for layout in strict sanitized; do
  set -- "$run/$layout" "$run/$layout/l1x-controls" --jobs "${JOBS:-2}"
  if [ "$layout" = sanitized ]; then set -- "$@" --sanitized; fi
  if python3 -B srcSEP/test/fwe29_l1x_mutations.py "$@" > "$run/$layout/l1x-controls.log" 2>&1; then
    printf 'PASS FWE29 %s L1-X fault controls\n' "$layout"
  else
    cat "$run/$layout/l1x-controls.log" >&2
    exit 1
  fi
done
