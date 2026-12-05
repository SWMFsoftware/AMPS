#!/bin/sh
# S, P and X are the frozen static, expanding and strained material maps.
# Compile the same focused-transport core in both layouts and compare every
# emitted verdict before publishing the suite-level sanitized replay result.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
mkdir -p "$1"
out=$(mktemp -d "$1/material.XXXXXX")
for mode in strict sanitized; do
  set -- -I"$src/.." -std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g
  if [ "$mode" = sanitized ]; then
    set -- "$@" -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
  fi
  "${CXX:-c++}" "$@" "$src/test/test_a5_material_map.cpp" "$src/test/sep_a5_material_map.cpp" \
      "$src/util/sep_focused_transport_core.cpp" "$src/../src/models/sep_common/sep_transport_common.cpp" -o "$out/$mode"
  ASAN_OPTIONS=detect_leaks=0 "$out/$mode" > "$out/$mode.log"
done
cmp "$out/strict.log" "$out/sanitized.log"
cat "$out/strict.log"
