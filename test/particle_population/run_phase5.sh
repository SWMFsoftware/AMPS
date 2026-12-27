#!/usr/bin/env bash
# A reproducible, gated body-free experiment. The binary is the registered
# moon-plasma-native Table build. Both solver branches run in that binary.
# The directory must be new. No failed or unfinished run is overwritten.
set -euo pipefail
if (( $# != 4 )); then
    echo "usage: $0 AMPS PC4_STATISTICS_JSON NEW_DIRECTORY short|explore|impulse" >&2
    exit 2
fi
binary=$(realpath -e "$1")
statistics=$(realpath -e "$2")
out=$(realpath -m "$3")
through=$4
case "$through" in short|explore|impulse) ;; *) exit 2;; esac
t=$(cd "$(dirname "$0")" && pwd)
cd "$t"/../..
mkdir "$out"
mkdir "$out"/{runs,checks}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=( "${PYTHON:-/usr/bin/python3}" -B )
seeds=(8301 8302 8303 8304)
sha256sum "$binary" "$statistics" "$t"/phase5* "$t"/run_phase5*.sh > "$out/input.sha256"
git rev-parse HEAD > "$out/revision"
"${py[@]}" "$t/phase5_gate_test.py" > "$out/checks/gates.log" 2>&1
"${py[@]}" "$t/phase5_metrics_test.py" > "$out/checks/metrics.log" 2>&1
bash "$t/run_phase5_wind_control.sh" "$out/checks/controller" > "$out/checks/controller.log" 2>&1
"${py[@]}" "$t/phase5_wind_guard.py" "$binary" "$out/checks/guards" > "$out/checks/guards.log"

# Each OFF anchor reconstructs one independent laboratory-current defect.
# It is only used to form a conservative lower bound on a prefix maximum.
"${py[@]}" "$t/phase5_anchors.py" --binary "$binary" --out "$out/anchors" \
    > "$out/checks/startup.json"
for n in 2 50 150; do
    options=(--steps "$n" --thermal warm cold)
    if (( n == 150 )); then options=(--steps "$n" --seeds "${seeds[@]}"); fi
    baseline="$out/runs/screen$n"
    arms=(baseline downstream)
    controls=()
    if (( n == 2 )); then
        arms+=(ordinary uniform uniform-control)
        controls=(--controls "$baseline")
    fi
    "${py[@]}" "$t/phase5_cases.py" "$binary" "$baseline" "${options[@]}" --arms "${arms[@]}"
    "${py[@]}" "$t/phase5_gate.py" "$baseline" "${options[@]}" --anchors "$out/anchors" \
        --workers 2 "${controls[@]}" > "$out/checks/downstream$n.json"
    if (( n == 2 )); then
        bash "$t/run_phase5_wind_inlet.sh" "$baseline" "$out/checks/inlet" "$baseline"
    fi
done

# A larger mask may be scored only after downstream safety and exposure.
# The saved unedited lists cover both geographic masks. The baseline is
# paired by seed and execution layout, never copied from a different mesh.
for n in 2 50 150; do
    options=(--steps "$n" --thermal warm cold)
    if (( n == 150 )); then options=(--steps "$n" --seeds "${seeds[@]}"); fi
    active="$out/runs/lateral$n"
    "${py[@]}" "$t/phase5_cases.py" "$binary" "$active" "${options[@]}" --arms lateral
    "${py[@]}" "$t/phase5_gate.py" "$active" "${options[@]}" --arm lateral --workers 2 \
        --baselines "$out/runs/screen$n" --anchors "$out/anchors" > "$out/checks/lateral$n.json"
done
for arm in downstream lateral; do
    stage=screen150
    if [[ "$arm" == lateral ]]; then stage=lateral150; fi
    "${py[@]}" "$t/phase5_metrics_stage.py" "$out/runs/$stage" --arm "$arm" \
        --baselines "$out/runs/screen150" --statistics "$statistics" > "$out/checks/metrics-$arm.json"
done
"${py[@]}" "$t/phase5_report.py" "$out/checks/downstream150.json" "$out/checks/lateral150.json" > "$out/checks/summary.json"
sha256sum --quiet -c "$out/input.sha256"
if [[ "$through" != short ]]; then
    bash "$t/run_phase5_long.sh" "$binary" "$statistics" "$out/anchors" "$out/anchors/charge-build/charge_replay" \
        "$out/checks/downstream150.json" "$out/checks/lateral150.json" "$out/exploration" "$through"
fi
