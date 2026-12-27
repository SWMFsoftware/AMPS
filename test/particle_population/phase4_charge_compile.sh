#!/bin/bash
# Build the offline replay with the unchanged Phase 3 planner and intervals.
# This executable requires no MPI library and does not launch a simulation.
set -euo pipefail
dest=$(realpath -m "${1:?usage: phase4_charge_compile.sh NEW_BUILD}")
here=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "$here/../..")
lib="$root/src/pic/particle_population"
cxx=${CXX:-g++}
mkdir "$dest"
{
  git -C "$root" rev-parse HEAD
  "$cxx" --version
  uname -sm
  /usr/bin/python3 -V
} > "$dest/build-info.log"
{
  cd "$root"
  sha256sum src/pic/particle_population/population_*.{cpp,h} \
    test/particle_population/{phase4_charge_compile.sh,phase4_charge_replay.cpp,phase4_charge_run.py,charge_replay.cpp,replay_transport.h,charge_campaign.py}
  # The separately reviewed design can be present in a development
  # checkout. Its absence from a source release must not prevent the
  # ordinary numerical test from building.
  proposal=src/pic/ecsim/PARTICLE_POPULATION_CONTROL_PROPOSAL.md
  if test -f "$proposal"; then
    sha256sum "$proposal"
  fi
} > "$dest/sources.sha256"
{
  set -x
  "$cxx" -std=c++17 -O3 -flto=4 -Wall -Wextra -Wpedantic -Werror -fno-fast-math -ffp-contract=off \
    -I"$root/src/pic" "$here/phase4_charge_replay.cpp" \
    "$lib"/population_{dispatch,amps,geometry,phase_space,weights}.cpp -o "$dest/phase4_charge_replay"
  set +x
} > "$dest/build.log" 2>&1
(cd "$dest" && sha256sum phase4_charge_replay > executable.sha256)
printf '%s\n' "$dest/phase4_charge_replay"
