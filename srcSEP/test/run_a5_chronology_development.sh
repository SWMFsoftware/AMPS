#!/bin/sh
# Development transaction, outside the FWE nominal evidence. Source and
# sanitizer layouts link the same material, wave and finite-quanta kernels.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
base=${1:-${TMPDIR:-/tmp}}
mkdir -p "$base"
out=$(mktemp -d "$base/chronology.XXXXXX")
printf 'A5 chronology reports %s\n' "$out"
for mode in strict sanitized; do
  set -- -std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g -I"$src/.." -I"$src/util"
  if [ "$mode" = sanitized ]; then
    set -- "$@" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
  fi
  set -- "$@" "$src/test/test_a5_chronology.cpp" "$src/test/sep_a5_chronology_x1_probe.cpp" "$src/test/sep_a5_chronology_l1x_probe.cpp" "$src/test/sep_a5_chronology.cpp" "$src/test/sep_a5_chronology_geometry.cpp" \
    "$src/test/sep_a5_material_map.cpp" "$src/util/sep_focused_transport_core.cpp" "$src/util/sep_material_tube_kinematics.cpp" \
    "$src/util/sep_polarized_wkb_transport.cpp" "$src/util/sep_exact_nonnegative_sum.cpp" "$src/util/sep_polarized_wave_state.cpp" "$src/util/sep_finite_wave_a5_migration.cpp" \
    "$src/util/sep_finite_wave_a4_engine.cpp" "$src/util/sep_finite_wave_jump.cpp" "$src/util/sep_finite_wave_harness.cpp" \
    "$src/util/sep_finite_wave_reference.cpp" "$src/util/sep_resonant_collision.cpp" "$src/../src/models/sep_common/sep_transport_common.cpp"
  printf '%s\n' "${CXX:-c++}" "$@" -o "$out/$mode" > "$out/$mode-compile.argv"
  "${CXX:-c++}" "$@" -o "$out/$mode"
  # The managed test environment traces child processes. Keep ASan and
  # UBSan active for every C++ call, including probes launched by Python.
  # LeakSanitizer's ptrace requirement is separate from those checks.
  export ASAN_OPTIONS="${ASAN_OPTIONS:+$ASAN_OPTIONS:}detect_leaks=0"
  "$out/$mode" > "$out/$mode.log"
  "$out/$mode" --libm-operands > "$out/$mode-libm.txt"
  python3 "$src/test/check_a5_chronology_libm.py" "$out/$mode-libm.txt" > "$out/$mode-libm.json"
  "${SRCSEP_A5_PYTHON:-/usr/bin/python3}" -B "$src/test/check_a5_material_decks.py" "$out/$mode" "$out/$mode-deck.json" > "$out/$mode-deck.log"
  "${SRCSEP_A5_PYTHON:-/usr/bin/python3}" -B "$src/test/check_a5_assembled_x1.py" "$out/$mode" "$out/$mode-x1" > "$out/$mode-x1.log"
  "${SRCSEP_A5_PYTHON:-/usr/bin/python3}" -B "$src/test/check_a5_assembled_l1x.py" "$out/$mode" "$out/$mode-l1x" > "$out/$mode-l1x.log"
done
cmp "$out/strict-x1.log" "$out/sanitized-x1.log"
cmp "$out/strict-l1x.log" "$out/sanitized-l1x.log"
cmp "$out/strict.log" "$out/sanitized.log"
cat "$out/strict.log"
cat "$out/strict-x1.log"
cat "$out/strict-l1x.log"
