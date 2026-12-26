#!/bin/bash
# The numerical fixture uses the same production mesh, solver archive,
# MPI settings and sparse assembly source as the configured application.
# No generated source is edited. Missing symbols or a failed run abort.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tree=$(realpath "${1:?configured AMPS tree required}")
mkdir -p "${2:?new output directory required}"
out=$(realpath "$2")
cd "$tree"
flags=$(make -s -f Makefile --eval='print-search:;@echo $(SEARCH_C)' print-search)
# Supply the current observer if replaying a configured baseline tree
# without this header. All generated AMPS headers take precedence.
set -x
mpicxx $flags -I"$here/../../src/pic" -std=c++17 -O3 -DAMPS_POPULATION_RESPONSE_MPI \
  -c "$here/response_cases.cpp" -o "$out/response.o"
mpif90 -o "$out/response" "$out/response.o" build/libAMPS.a -lstdc++ -lstdc++fs -lmpi_cxx ./share/lib/libSHARE.a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for ranks in 1 4; do
  run="$out/ranks-$ranks"
  mkdir -p "$run/PT/plots"
  (cd "$run"; timeout 90 mpiexec -n "$ranks" "$out/response") > "$run/stdout.log" 2>&1
  grep -F "PASS native stale and refreshed response, MPI ranks=$ranks" "$run/stdout.log"
done
