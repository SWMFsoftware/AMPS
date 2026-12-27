#!/bin/bash
# Run with the normal 200000-slot gc-coupled-amr-norm executable. This
# checks isolated policy selection on owner lists, not a wind intervention.
set -euo pipefail
dir=$(cd "$(dirname "$0")" && pwd)
exe=$(realpath "$1")
mkdir -p "$2"
out=$(realpath "$2")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for mode in fast amps charge charge-diagonal; do
    for n in 1 4; do
        path="$out/$mode-np$n"
        mkdir "$path"
        mkdir -p "$path/PT/plots"
        (cd "$path"; timeout 120 mpiexec -n "$n" "$exe" --population-policy "$dir/owner-$mode.in") > "$path/run.log" 2>&1
        grep '^POPULATION_POLICY_PASS ' "$path/run.log" | tee "$path/receipt"
    done
    # The same physical cell keys must give the same draws, algorithm
    # identity, mask counts and edit totals under either decomposition.
    cmp "$out/$mode-np1/receipt" "$out/$mode-np4/receipt"
done
