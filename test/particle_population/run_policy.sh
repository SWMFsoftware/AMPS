#!/bin/bash
# Keep test binaries and receipts outside the source tree.
set -euo pipefail
cd "$(dirname "$0")/../.."
dest=${1:?provide an output directory}
mkdir -p "$dest"
"${CXX:-g++}" -std=c++17 -Wall -Wextra -Werror -O3 -Isrc/pic test/particle_population/policy_cases.cpp \
  src/pic/particle_population/population_{dispatch,weights,amps,phase_space,geometry}.cpp -o "$dest/policy_cases"
"$dest/policy_cases" | tee "$dest/policy_cases.log"
