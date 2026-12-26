#!/bin/bash
# Link the post-transaction replay against the same generated AMPS build
# as the owner writer. The replay reads all MPI owners in one process,
# without rewriting the particle files or running a new timestep.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tree=$(realpath "${1:?configured AMPS tree required}")
pre=$(realpath "${2:?original observer directory required}")
post=$(realpath "${3:?edited owner snapshot directory required}")
state=${4:?state index required}
mkdir "${5:?new output directory required}"
out=$(realpath "$5")
cd "$tree"
flags=$(make -s -f Makefile --eval='print-search:;@echo $(SEARCH_C)' print-search)
set -x
mpicxx $flags -std=c++17 -O3 -c "$here/response_shadow.cpp" -o "$out/response_shadow.o"
mpif90 -o "$out/response_shadow" "$out/response_shadow.o" build/libAMPS.a -lstdc++ -lstdc++fs -lmpi_cxx ./share/lib/libSHARE.a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$out/response_shadow" "$pre" "$post" "$state" | tee "$out/shadow.log"
