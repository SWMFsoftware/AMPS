#!/bin/sh
# Compile the used production chronology, wave transport and marked collision
# clocks together with the independent exact-law scorer. Every standalone
# layout writes the 82 binomial classes, 8 truncated moments and the physical
# checks at cuts. The nominal seed and 65,536 paths per case are fixed here.
set -eu
if [ "$#" -ne 1 ]; then echo "usage: $0 NEW_OUTPUT_DIRECTORY" >&2; exit 2; fi
src=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
mkdir -p "$(dirname -- "$1")"
mkdir "$1"
out=$(CDPATH= cd -- "$1" && pwd)
CXX=${CXX:-c++}
run() {
  mode=$1
  mkdir "$out/$mode"
  set -- -std=c++11 -Wall -Wextra -Wpedantic -Werror -I"$src/.." -I"$src/util"
  if [ "$mode" = strict ]; then set -- "$@" -O3
  else set -- "$@" -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -fno-pie -no-pie
  fi
  set -- "$@" "$src/test/test_finite_wave_a5_g4.cpp" "$src/test/sep_a5_g4_qualification.cpp" \
    "$src/test/sep_a5_g4_ensemble.cpp" "$src/util/sep_finite_wave_a5_g4_score.cpp" \
    "$src/util/sep_finite_wave_a5_simulator.cpp" "$src/test/sep_a5_chronology.cpp" \
    "$src/test/sep_a5_chronology_geometry.cpp" "$src/test/sep_a5_material_map.cpp" \
    "$src/util/sep_focused_transport_core.cpp" "$src/util/sep_material_tube_kinematics.cpp" \
    "$src/util/sep_polarized_wkb_transport.cpp" "$src/util/sep_exact_nonnegative_sum.cpp" \
    "$src/util/sep_polarized_wave_state.cpp" "$src/util/sep_finite_wave_a5_migration.cpp" \
    "$src/util/sep_finite_wave_a4_engine.cpp" "$src/util/sep_finite_wave_jump.cpp" \
    "$src/util/sep_finite_wave_harness.cpp" "$src/util/sep_finite_wave_reference.cpp" \
    "$src/util/sep_resonant_collision.cpp" "$src/../src/models/sep_common/sep_transport_common.cpp"
  printf '%s\n' "$CXX" "$@" > "$out/$mode/build.argv"
  "$CXX" "$@" -o "$out/$mode/g4" > "$out/$mode/build.log" 2>&1 || { cat "$out/$mode/build.log" >&2; return 1; }
  # Independent replica groups can run concurrently without changing the
  # keyed clocks. Never abandon a control job on a nominal failure; collect
  # both exit codes and retain every diagnostic in its own output directory.
  python3 -B "$src/test/run_a5_g4_controls.py" --binary "$out/$mode/g4" \
    --srcsep "$src" --output "$out/$mode/controls" --jobs "${FWE27_CONTROL_JOBS:-3}" &
  control_pid=$!
  mode_ok=0
  "$out/$mode/g4" "$src" "$out/$mode" > "$out/$mode/run.log" 2>&1 || mode_ok=1
  wait "$control_pid" || mode_ok=1
  if [ "$mode_ok" -ne 0 ]; then cat "$out/$mode/run.log" >&2; return 1; fi
  grep -F -x -q "PASS FWE27 exact chronology" "$out/$mode/run.log"
  echo "PASS FWE27 $mode exact chronology"
}
export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}
export UBSAN_OPTIONS=${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}
run strict &
strict_pid=$!
run sanitized &
sanitized_pid=$!
code=0
wait "$strict_pid" || code=1
wait "$sanitized_pid" || code=1
[ "$code" = 0 ] || exit "$code"
for name in G4-K2 G4-K4 G4-2-K2 G4-2-K4 cut-audits; do
  cmp "$out/strict/FWE27-$name.csv" "$out/sanitized/FWE27-$name.csv"
done
python3 -B "$src/test/compare_a5_g4_controls.py" --output "$out/control-replay.json" \
  "$out/strict/controls" "$out/sanitized/controls"
echo "PASS FWE27 strict and sanitized scientific replay"
