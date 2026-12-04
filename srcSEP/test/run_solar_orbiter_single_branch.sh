#!/bin/sh
# Rebuild the compiled, forward-branch B9 coefficient and mesh readback for
# each run. All physical inputs are supplied by the signed fixture chain.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
common="$src/../src/models/sep_common"
out=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-so-single-branch.XXXXXX")
echo "Solar Orbiter one-branch preparation receipt directory $out"
"${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror -pedantic -O2 -I"$src/util" -I"$common" \
    "$src/util/sep_b9_legacy_exchange.cpp" "$src/util/sep_b8_legacy_rates.cpp" \
    "$common/sep_transport_common.cpp" "$src/test/b9/solar_orbiter_single_branch.cpp" -o "$out/probe"
OPENBLAS_NUM_THREADS=1 "${1:-/usr/bin/python3}" -B "$src/test/test_solar_orbiter_single_branch.py" "$out/probe" "$out/result.json"
