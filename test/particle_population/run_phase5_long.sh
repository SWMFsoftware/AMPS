#!/usr/bin/env bash
# Advance only screened scopes. Both methods must have the required pairs.
# The full-duration arms share a baseline and a late OFF measurement.
# Impulses use separate seeds and cannot enter the repeated-edit statistics.
set -euo pipefail
if (( $# != 8 )); then
    echo "usage: $0 AMPS STATISTICS ANCHORS REPLAY DOWNSTREAM150 LATERAL150 NEW_DIR explore|impulse" >&2
    exit 2
fi
t=$(cd "$(dirname "$0")" && pwd)
driver=$(realpath -e "$0")
bin=$(realpath -e "$1")
stats=$(realpath -e "$2")
first=$(realpath -e "$3")
replay=$(realpath -e "$4")
off_screen=$(realpath -e "$5")
wide_screen=$(realpath -e "$6")
out=$(realpath -m "$7")
case "$8" in explore|impulse) ;; *) exit 2;; esac
cd "$t"/../..
mkdir "$out"
exec > >(tee "$out/launch.log") 2>&1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=( "${PYTHON:-/usr/bin/python3}" -B )
sha256sum "$bin" "$stats" "$replay" "$off_screen" "$wide_screen" "$t"/phase5* "$driver" > "$out/input.sha256"
# A scorer can legitimately report a safe two-step run, or a single good
# seed, without an activity verdict. Neither satisfies this admission.
"${py[@]}" - "$off_screen" "$wide_screen" <<'PY'
import json
import math
import sys
for arm, path in zip(('downstream', 'lateral'), sys.argv[1:]):
    with open(path) as stream:
        record = json.load(stream)
    if (record['arm'], record['steps'], record['status']) != (arm,150,'PASS'):
        raise SystemExit(f'missing successful {arm} 150-push screen')
    for method in ('native','nodal'):
        group = [record['cases'][f'{method}-warm-{seed}'] for seed in range(8301,8305)]
        for pair in group:
            if (pair['status']!='PASS' or pair['active']['live_edit_exposure']!='PASS'
                or pair['matched_draws']!=151 or pair['charge'][0]['status']!='PASS'):
                raise SystemExit('incomplete paired numerical gate')
        mean = math.fsum(1-r['activity']['active_count']/r['activity']['off_count'] for r in group)/4
        verdict = record['activity'][method]
        if verdict['status']!='PASS' or mean!=verdict['reduction'] or not mean>=.05:
            raise SystemExit('ineligible four-seed activity')
        print(arm, method, 'mean reduction', mean, flush=True)
PY
# Leave a small, readable stage record even when a subsequent MPI job
# fails. Detailed rank logs are inside each sealed case directory.
stage() { printf '%s %s\n' "$(date -u +%FT%TZ)" "$1" | tee -a "$out/progress"; }
trap 'stage "STOPPED at line $LINENO"' ERR
seeds=(8301 8302 8303 8304)
stage 'OFF physical state 400 to 401'
"${py[@]}" "$t/phase5_late_anchors.py" --binary "$bin" --replay "$replay" \
    --out "$out/late" --start-state 400 --jobs 2 > "$out/late.json"
stage '600 pushes on matched baseline, downstream and wider masks'
"${py[@]}" "$t/phase5_cases.py" "$bin" "$out/paired" --steps 600 --seeds "${seeds[@]}" \
    --arms baseline downstream lateral
for arm in downstream lateral; do
    stage "600 push safety and paired histories for $arm"
    "${py[@]}" "$t/phase5_gate.py" "$out/paired" --steps 600 --arm "$arm" --workers 4 \
        --seeds "${seeds[@]}" --anchors "$first" --late-anchors "$out/late" > "$out/gate-$arm.json"
    "${py[@]}" "$t/phase5_metrics_stage.py" "$out/paired" --arm "$arm" --statistics "$stats" \
        > "$out/metrics-$arm.json"
done
# The activity interval stays fixed at pushes 76–150. Costs and error
# maxima cover all 600 pushes, including the wall time of the diagnostics.
"${py[@]}" "$t/phase5_report.py" "$out/gate-downstream.json" "$out/gate-lateral.json" > "$out/summary.json"
if [[ "$8" == impulse ]]; then
    # The impulse acts on push one in this card. Later pushes with zero
    # additional edits require no late denominator. If that ever changes,
    # the scorer withholds the corresponding window certificate.
    stage 'single-sweep upstream transmission, independent seeds'
    pulse=(8501 8502 8503 8504 8505 8506 8507 8508)
    "${py[@]}" "$t/phase5_anchors.py" --binary "$bin" --out "$out/impulse-off" --seeds "${pulse[@]}" \
        > "$out/impulse-anchors.json"
    "${py[@]}" "$t/phase5_cases.py" "$bin" "$out/impulse" --steps 600 --seeds "${pulse[@]}" \
        --arms baseline impulse
    "${py[@]}" "$t/phase5_gate.py" "$out/impulse" --steps 600 --arm impulse --workers 4 \
        --seeds "${pulse[@]}" --anchors "$out/impulse-off" > "$out/gate-impulse.json"
    "${py[@]}" "$t/phase5_metrics_stage.py" "$out/impulse" --arm impulse --seeds "${pulse[@]}" \
        > "$out/metrics-impulse.json"
fi
sha256sum --quiet -c "$out/input.sha256"
stage 'Numerical comparison finished. No production promotion or statistical equivalence decision.'
