#!/bin/bash
# Build independent PC3 charge tests against the checked-out production
# planner. Optional arguments name directories holding complete population
# tapes. The runner always requires a fresh output path.
set -euo pipefail
dest=$(realpath -m "${1:?usage: bash test/particle_population/run_charge.sh NEW_OUTPUT [TAPE ...]}")
shift
mkdir "$dest"
here=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "$here/../..")
lib=$root/src/pic/particle_population
cxx=${CXX:-g++}
flags=(-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -fno-fast-math -ffp-contract=off -I"$root/src/pic")
objects=()
# Compile each shared object once. The replay and controls use the same
# dispatch, weights and tuple selection. No MPI libraries are required.
(
  cd "$root"
  git rev-parse HEAD
  "$cxx" --version
  uname -sm
  python3 -V
) > "$dest/build-info.log"
sha256sum "$lib"/population_*.{cpp,h} "$here"/charge_{controls.cpp,replay.cpp,interval.py} \
  "$here"/replay_transport.h "$here"/run_charge.sh > "$dest/sources.sha256"
{
  set -x
  for src in "$lib"/population_{dispatch,amps,geometry,phase_space,weights}.cpp; do
    obj="$dest/$(basename "$src" .cpp).o"
    "$cxx" "${flags[@]}" -c "$src" -o "$obj"
    objects+=("$obj")
  done
  for test in charge_controls charge_replay; do
    "$cxx" "${flags[@]}" "$here/$test.cpp" "${objects[@]}" -o "$dest/$test"
  done
  set +x
} > "$dest/build.log" 2>&1
sha256sum "$dest"/charge_{controls,replay} > "$dest/executables.sha256"
"$dest/charge_controls" | tee "$dest/controls.log"
python3 -B "$here/charge_interval.py" "$dest/charge_controls" | tee "$dest/interval.log"
index=0
for tape in "$@"; do
  label="$dest/history-$index"
  printf '%s\n' "$(realpath "$tape")" > "$label.input"
  (cd "$tape"; sha256sum population_*_v1-r*) > "$label.sha256"
  "$dest/charge_replay" "$tape" "$label" "${CHARGE_WINDOW_START:-1}" "${CHARGE_METHOD:-fast}" \
    2>&1 | tee "$label.log"
  ((index+=1))
done
