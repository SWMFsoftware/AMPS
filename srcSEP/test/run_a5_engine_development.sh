#!/bin/sh
# Exercise the normal A4 engine in both compiler layouts. The constructed
# clocks and comparison points here are development controls, outside the
# nominal A5.9 freeze. Retain each binary, command and log in the receipt.
set -eu
family=$1
shift
case "$family" in
  rebase|migration) ;;
  *) echo "invalid A5 engine fixture" >&2; exit 2 ;;
esac
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
out=${1:-${SRCSEP_REPORT_DIR:-${TMPDIR:-/tmp}}}
mkdir -p "$out"
dir=$(mktemp -d "$out/a5-$family.XXXXXX")
printf 'A5 %s reports: %s\n' "$family" "$dir"
for mode in strict sanitized; do
  set -- -std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g
  if [ "$mode" = sanitized ]; then
    set -- "$@" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
  fi
  if [ "$family" = migration ]; then
    set -- "$@" "$src/util/sep_finite_wave_a5_migration.cpp"
  fi
  set -- "$@" -I"$src/.." -I"$src/util" "$src/util/sep_resonant_collision.cpp" \
    "$src/util/sep_finite_wave_reference.cpp" "$src/util/sep_finite_wave_harness.cpp" \
    "$src/util/sep_finite_wave_jump.cpp" "$src/util/sep_finite_wave_a4_engine.cpp" \
    "$src/../src/models/sep_common/sep_transport_common.cpp" "$src/test/test_a5_$family.cpp" -o "$dir/$mode"
  printf '%s\n' "${CXX:-c++}" "$@" > "$dir/$mode-compile.argv"
  "${CXX:-c++}" "$@"
  if ASAN_OPTIONS=detect_leaks=0 "$dir/$mode" > "$dir/$mode.log" 2>&1; then
    printf 'PASS A5 %s %s\n' "$family" "$mode"
  else
    cat "$dir/$mode.log" >&2
    printf 'FAIL A5 %s %s\n' "$family" "$mode"
    exit 1
  fi
done
