#!/usr/bin/env bash
# Continue from the complete Phase 6 short and charge reference screens.
# No earlier evidence is overwritten. Every live trajectory is an actual
# AMPS launch on a disjoint set of physical cores within its batch.
set -euo pipefail
if (( $# != 4 )); then
    echo "usage: $0 AMPS PC4_STATISTICS_JSON SHORT_DIRECTORY explore|impulse" >&2
    exit 2
fi
bin=$(realpath -e "$1")
stats=$(realpath -e "$2")
out=$(realpath -e "$3")
case "$4" in explore|impulse) ;; *) exit 2 ;; esac
t=$(cd "$(dirname "$0")" && pwd)
cd "$t/../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=( "${PYTHON:-/usr/bin/python3}" -B )
checks="$out/checks"
mkdir "$out/long"
long="$out/long"
exec > >(tee "$long/launch.log") 2>&1
stage() { printf '%s %s\n' "$(date -u +%FT%TZ)" "$1" | tee -a "$long/progress"; }
trap 'stage "STOPPED at line $LINENO"' ERR
seeds=(8301 8302 8303 8304)
pulse=(8501 8502 8503 8504 8505 8506 8507 8508)
sha256sum "$bin" "$stats" "$checks"/{guards/result,parity,late,downstream{2,50,150},lateral{2,50,150}}.json \
    "$t"/phase{5,6}* "$t"/run_phase6*.sh > "$long/input.sha256"
"${py[@]}" "$t/phase6_decision.py" check "$out" "$bin" > "$long/admission.json"

bash "$t/phase6_late_contacts.sh" "$out"/late/{native,nodal}-830{1..4} > "$long/late-contacts.log"
stage '600 pushes with matched OFF, downstream, and downstream plus lateral ion control'
"${py[@]}" "$t/phase5_cases.py" "$bin" "$out/runs/paired" --sphere --steps 600 --seeds "${seeds[@]}" \
    --arms baseline downstream lateral
for arm in downstream lateral; do
    stage "physical, owner, response and charge checks for $arm"
    "${py[@]}" "$t/phase5_gate.py" "$out/runs/paired" --sphere --steps 600 --arm "$arm" --workers 4 \
        --seeds "${seeds[@]}" --anchors "$out/anchors" --late-anchors "$out/late" > "$long/gate-$arm.json"
done
"${py[@]}" "$t/phase5_report.py" "$long/gate-downstream.json" "$long/gate-lateral.json" > "$long/summary.json"
# Both masks use the same four OFF trajectories. Use independent process
# groups for statistics but preserve the order of samples in each pair.
stage 'paired physical metrics and trajectory separation'
children=()
for arm in downstream lateral; do
    "${py[@]}" "$t/phase5_metrics_stage.py" "$out/runs/paired" --sphere --workers 2 --arm "$arm" \
        --statistics "$stats" > "$long/metrics-$arm.json" &
    children+=("$!")
done
for child in "${children[@]}"; do wait "$child"; done
"${py[@]}" "$t/phase6_decision.py" explore "$out" "$bin" > "$long/exploration.json"
if [[ $4 == impulse ]]; then
    # Duplicate the OFF trajectory with the ordinary parser path and no
    # controller. Never pool these eight different seeds with exploration.
    stage 'independent single-sweep shots with a separate ordinary OFF repeat'
    "${py[@]}" "$t/phase5_cases.py" "$bin" "$out/runs/impulse" --sphere --steps 600 --seeds "${pulse[@]}" \
        --arms baseline impulse ordinary
    stage 'impulse exposure, ledger, ordinary parity, and numerical sensitivity'
    "${py[@]}" "$t/phase5_gate.py" "$out/runs/impulse" --sphere --steps 600 --arm impulse --workers 4 \
        --seeds "${pulse[@]}" --anchors "$out/anchors" --controls "$out/runs/impulse" > "$long/gate-impulse.json"
    "${py[@]}" "$t/phase6_sensitivity.py" campaign "$out/runs/impulse" --workers 4 > "$long/sensitivity.json" &
    diagnostic=$!
    "${py[@]}" "$t/phase5_metrics_stage.py" "$out/runs/impulse" --sphere --arm impulse --workers 2 \
        --seeds "${pulse[@]}" --statistics "$stats" > "$long/metrics-impulse.json"
    wait "$diagnostic"
    "${py[@]}" "$t/phase6_decision.py" impulse "$out" "$bin" > "$long/results.json"
fi
sha256sum --quiet -c "$long/input.sha256"
stage 'Phase 6 engineering comparisons complete'
