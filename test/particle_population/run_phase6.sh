#!/usr/bin/env bash
# Reproduce the C16 sphere screens in an independent directory. The
# baseline is the ordinary absorber with the exact same magnetic and
# particle transport policies. Change only the population intervention.
set -euo pipefail
if (( $# != 4 )); then
    echo "usage: $0 AMPS PC4_STATISTICS_JSON NEW_DIRECTORY short|explore|impulse" >&2
    exit 2
fi
bin=$(realpath -e "$1")
stats=$(realpath -e "$2")
out=$(realpath -m "$3")
through=$4
case "$through" in short|explore|impulse) ;; *) exit 2 ;; esac
t=$(cd "$(dirname "$0")" && pwd)
cd "$t/../.."
mkdir "$out"
mkdir "$out"/{checks,runs}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=( "${PYTHON:-/usr/bin/python3}" -B )
sha256sum "$bin" "$stats" "$t"/phase{5,6}* "$t"/run_phase6*.sh > "$out/input.sha256"
git rev-parse HEAD > "$out/revision"
for unit in phase6_charge phase5_gate phase5_metrics wind_impulse phase6_sensitivity; do
    "${py[@]}" "$t/${unit}_test.py" > "$out/checks/$unit-unit.log" 2>&1
done
bash "$t/run_phase6_wind_control.sh" "$out/checks/controller" > "$out/checks/controller.log"
"${py[@]}" "$t/phase5_wind_guard.py" "$bin" "$out/checks/guards" --sphere > "$out/checks/guards.log"

# A single matched warm push can certify all prefixes starting at
# launch. Cold plasma needs its own reference. At launch identical
# velocities can suppress the signed electron-plus-ion defect almost
# completely. Recompute a full cold history through the longer screen.
warm=(8054 8301 8302 8303 8304)
if [[ $through == impulse ]]; then warm+=(850{1..8}); fi
"${py[@]}" "$t/phase5_anchors.py" --geometry sphere --binary "$bin" --out "$out/anchors" \
    --seeds "${warm[@]}" > "$out/checks/anchors.json"
for n in 2 50; do
    "${py[@]}" "$t/phase5_anchors.py" --geometry sphere --binary "$bin" --out "$out/cold$n" \
        --seeds 8054 --thermal cold --pushes "$n" > "$out/checks/cold$n.json"
done
# A rebased tape includes the retained body state at the cut. Compare
# the next step with a complete tape and an independent ordinary launch.
"${py[@]}" "$t/phase5_late_anchors.py" --geometry sphere --binary "$bin" --seeds 8054 \
    --start-state 2 --out "$out/parity" --verify-ordinary "$bin" \
    --replay "$out/anchors/charge-build/charge_replay" > "$out/checks/parity.json"

bash "$t/phase6_late_contacts.sh" "$out"/parity/{native,nodal}-8054 > "$out/checks/short-contacts.log"

for arm in downstream lateral; do
    for n in 2 50 150; do
        options=(--sphere --steps "$n" --thermal warm cold --seeds 8054)
        if (( n == 150 )); then options=(--sphere --steps 150 --seeds 8301 8302 8303 8304); fi
        stage="$out/runs/screen$n"
        arms=(baseline downstream)
        extra=()
        if [[ $arm == lateral ]]; then
            stage="$out/runs/lateral$n"
            arms=(lateral)
            extra=(--baselines "$out/runs/screen$n")
        elif (( n == 2 )); then
            arms+=(ordinary)
            extra=(--controls "$stage")
        fi
        "${py[@]}" "$t/phase5_cases.py" "$bin" "$stage" "${options[@]}" --arms "${arms[@]}"
        "${py[@]}" "$t/phase5_gate.py" "$stage" "${options[@]}" "${extra[@]}" --workers 4 \
            --anchors "$out/anchors" --cold-anchors "$out/cold$n" --arm "$arm" > "$out/checks/$arm$n.json"
        if [[ $n == 2 && $arm == downstream ]]; then
            for solver in native nodal; do
                "${py[@]}" "$t/phase6_surface_faults.py" "$stage/$solver-warm-8054-downstream" \
                    > "$out/checks/$solver-faults.log"
            done
        fi
    done
done
"${py[@]}" "$t/phase5_report.py" "$out/checks/downstream150.json" "$out/checks/lateral150.json" \
    > "$out/checks/short-summary.json"
sha256sum --quiet -c "$out/input.sha256"
if [[ $through != short ]]; then
    "${py[@]}" "$t/phase5_late_anchors.py" --geometry sphere --binary "$bin" --start-state 400 \
        --replay "$out/anchors/charge-build/charge_replay" --out "$out/late" > "$out/checks/late.json"
    bash "$t/run_phase6_long.sh" "$bin" "$stats" "$out" "$through"
fi
