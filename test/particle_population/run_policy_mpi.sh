#!/bin/bash
# Usage: supply a private, already built gc-coupled-amr-norm configuration
# and a new evidence directory. No edits to any generated source or object.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tree=$(realpath "$1")
mkdir -p "$2"
dir=$(realpath "$2")
cd "$tree"
flags=$(make -s -f Makefile --eval='print-search:;@echo $(SEARCH_C)' print-search)
mpicxx $flags -O3 -std=c++17 -c "$here/policy_mpi.cpp" -o "$dir/policy_mpi.o"
mpif90 -o "$dir/policy_mpi" "$dir/policy_mpi.o" build/libAMPS.a -lstdc++ -lstdc++fs -lmpi_cxx ./share/lib/libSHARE.a
export OMP_NUM_THREADS=1
run_case() {
    local n=$1 mode=$2 expected=$3 rc=0 deck=${4:-adaptive-fast} method=${5:-2}
    local dest="$dir/$mode.$n"
    if [[ "$deck" != adaptive-fast ]]; then dest="$dest.$deck"; fi
    mkdir -p "$dest/PT/plots"
    (cd "$dest"; timeout 60 mpiexec -n "$n" "$dir/policy_mpi" "$mode" "$here/$deck.in") > "$dest/run.log" 2>&1 || rc=$?
    echo "$rc" > "$dest/exit-code"
    if [[ $mode == roundtrip ]]; then
        test "$rc" -eq 0
        grep -Fq " merge_method=$method " "$dest/run.log"
    else
        test "$rc" -ne 0 && test "$rc" -ne 124 || return 1
    fi
    grep -Frq "$expected" "$dest" --include='*.log'
    echo "PASS ranks=$n $mode $expected deck=$deck"
}
run_case 1 roundtrip POPULATION_WIRE_PASS
run_case 4 roundtrip POPULATION_WIRE_PASS
run_case 4 different ECSIM_AMR_INCONSISTENT_SETTINGS
run_case 4 twice ECSIM_AMR_POLICY_ALREADY_CONFIGURED
run_case 4 production ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER
# Both constrained policies travel over the same wire. Exercise production
# refusal independently of the isolated owner driver, which does allow them.
for deck in owner-charge owner-charge-diagonal; do
    method=3
    if [[ "$deck" == owner-charge-diagonal ]]; then method=4; fi
    run_case 4 roundtrip POPULATION_WIRE_PASS "$deck" "$method"
    run_case 4 different ECSIM_AMR_INCONSISTENT_SETTINGS "$deck"
    run_case 4 production ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER "$deck"
done
