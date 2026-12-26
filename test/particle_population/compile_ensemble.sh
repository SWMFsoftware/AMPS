#!/bin/bash
# Build only the already shipped planning kernels in this local adapter.
# No generated AMPS settings, live solver or external data are required.
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:?provide a fresh output directory}
mkdir -p "$out"
flags=(-std=c++17 -O3 -Wall -Wextra -Werror -Wpedantic -ffp-contract=off)
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags+=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined)
fi
src=src/pic/particle_population
set -x
"${CXX:-g++}" "${flags[@]}" -I"$src" test/particle_population/ensemble.cpp \
    "$src"/population_{dispatch,amps,weights,phase_space}.cpp -o "$out/ensemble"
"$out/ensemble" controls
"${CXX:-g++}" "${flags[@]}" -I"$src" test/particle_population/ensemble_shadow.cpp \
    "$src"/population_{dispatch,amps,weights,phase_space}.cpp -o "$out/ensemble_shadow"
