#!/bin/sh
# Compile the actual B9 coefficients and two-frame generator. The probe reads
# independent shell weights; its printed work is never used as a reference.
set -eu
src=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
common="$src/../src/models/sep_common"
out=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-so-onset.XXXXXX")
echo "Solar Orbiter onset receipt directory $out"
"${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror -pedantic -O2 -I"$src/util" -I"$common" \
    "$src/util/sep_b9_legacy_exchange.cpp" "$src/util/sep_b8_legacy_rates.cpp" \
    "$common/sep_transport_common.cpp" "$src/test/b9/solar_orbiter_slab_onset.cpp" -o "$out/probe"
OPENBLAS_NUM_THREADS=1 "$1" -B "$src/test/run_solar_orbiter_slab_onset.py" "$out/probe" --out "$out/result.json"
OPENBLAS_NUM_THREADS=1 "$1" -B "$src/test/test_solar_orbiter_slab_bin_ledger.py" "$out/probe" "$out/bin-payments.json"
