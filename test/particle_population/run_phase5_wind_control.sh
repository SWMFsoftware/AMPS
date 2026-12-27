#!/bin/bash
# Compile only the C++17 owner planner and its numerical controls. No
# generated solver tree is required. Long-double interval tests require
# normal rounding, no contraction and no unsafe algebraic reassociation.
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:?usage: run_phase5_wind_control.sh OUTPUT_DIRECTORY}
mkdir -p "$out"
"${CXX:-g++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -Isrc/pic test/particle_population/phase5_wind_control.cpp \
    src/pic/particle_population/population_{dispatch,weights,amps,phase_space,geometry}.cpp \
    -o "$out/wind_control"
"$out/wind_control" | tee "$out/wind_control.log"
