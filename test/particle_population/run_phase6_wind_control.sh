#!/usr/bin/env bash
# Local C++17 tests for the actual C16 surface protection and planner.
# Use ordinary IEEE rounding, matching the body-free wind controls.
set -euo pipefail
out=$(realpath -m "${1:?usage: run_phase6_wind_control.sh FRESH_OUTPUT_DIRECTORY}")
mkdir "$out"
cd "$(dirname "$0")/../.."
"${CXX:-g++}" --version > "$out/compiler.log"
"${CXX:-g++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -Isrc/pic test/particle_population/phase6_wind_control.cpp \
    src/pic/particle_population/population_{dispatch,weights,amps,phase_space,geometry}.cpp \
    -o "$out/sphere_control"
"$out/sphere_control" 2>&1 | tee "$out/sphere_control.log"
