#!/usr/bin/env bash
# Run the production full-orbit wind adapter in freshly named directories.
# Inputs are the configured uniform and non-uniform bounded binaries.
set -euo pipefail
if [[ $# != 3 ]]; then
    printf 'Usage  bash %s UNIFORM_AMPS NON_UNIFORM_AMPS NEW_RESULTS_DIRECTORY\n' "$0" >&2
    exit 2
fi
uniform=$(realpath "$1")
non_uniform=$(realpath "$2")
mkdir "$3"
work=$(realpath "$3")
sha256sum "$uniform" "$non_uniform" > "$work/executables.sha256"
export OMP_NUM_THREADS=1

run_guard_case() (
    local name=$1 binary=$2 ranks=$3 expected=$4 scenario=$5
    mkdir -p "$work/$name/PT/plots"
    cd "$work/$name"
    cmd=(mpiexec -n "$ranks" "$binary" --bounded-wind native-lab "$scenario" 16 1 .1 original 8054)
    printf '%q ' "${cmd[@]}" > command.txt
    printf '\n' >> command.txt
    local rc=0
    timeout 300 "${cmd[@]}" > run.log 2>&1 || rc=$?
    printf '%s\n' "$rc" > exit.status
    if [[ $expected == solve ]]; then
        [[ $rc == 0 ]] && awk '
            /^WIND_NATIVE_SOLVE / {++count; if ($2!=1 || $3>1e-10) wrong=1}
            END {exit !(count==1 && !wrong)}' run.log
    else
        [[ $rc != 0 && $rc != 124 ]] &&
          rg -q "message=$expected" run.log &&
          ! rg -q 'WIND_NATIVE_SOLVE|MPI_ERR_TRUNCATE|incompatible payload reached' run.log
    fi
)

status=0
score_guard_case() {
    if run_guard_case "$@"; then
        printf 'PASS  %s\n' "$1"
    else
        printf 'ERROR %s\n' "$1"
        status=1
    fi
}
{
    for rank_count in 1 2 4; do
        score_guard_case "mixed-r$rank_count" "$non_uniform" "$rank_count" \
            ECSIM_NATIVE_MIXED_LEVEL_UNSUPPORTED mixed-cold
    done
    score_guard_case equal-level-uniform "$uniform" 4 solve cold
    score_guard_case equal-level-non-uniform "$non_uniform" 4 solve cold
    score_guard_case incompatible-byte-count "$uniform" 4 ECSIM_CORNER_MOMENT_ROUTE_MISMATCH bad-route
    score_guard_case missing-peer "$uniform" 4 ECSIM_CORNER_MOMENT_ROUTE_MISMATCH bad-peer
    score_guard_case displaced-block-id "$uniform" 4 ECSIM_CORNER_MOMENT_ROUTE_MISMATCH bad-id
} > "$work/summary.txt"
cat "$work/summary.txt"
exit "$status"
