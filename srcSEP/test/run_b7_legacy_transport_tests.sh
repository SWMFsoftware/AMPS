#!/bin/sh
set -eu
src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-b7-legacy.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM

python3 -B "$src_dir/validation/physics/b7_legacy_transport_reference.py" verify

# This links the native legacy core and keeps the closed-form continuum and
# semidiscrete answers in test-only code. Opt-in instrumented builds reuse
# the same assertions and fixture with no stochastic variance.
${CXX:-c++} -std=c++11 -O2 -Wall -Wextra -Werror -pedantic ${B7_TEST_CXXFLAGS:-} \
  -I"$src_dir/util" -I"$src_dir/../src/models/sep_common" \
  "$src_dir/../src/models/sep_common/sep_transport_common.cpp" \
  "$src_dir/util/sep_turbulence_core.cpp" \
  "$src_dir/test/b7/test_legacy_transport.cpp" \
  -o "$build_dir/b7-legacy-transport"
"$build_dir/b7-legacy-transport"
