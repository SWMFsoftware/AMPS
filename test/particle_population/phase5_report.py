#!/usr/bin/env python3
"""Extract compact engineering results from scored Phase 5 seed pairs.

A successful summary does not replace the live gates or establish a speedup.
Keep the stage JSON, all timing logs and full region histories alongside it.
"""
import argparse
import json
import math
from pathlib import Path
import statistics

from phase5_response import require


def costs(directory, steps):
    # Each wall clock covers one MPI launch through return, including setup,
    # the solver and all validation I/O. The two stage costs are maxima over
    # ranks taken separately. Do not subtract them to reconstruct pure solver
    # time because different owners can be the slowest in each stage.
    d = Path(directory)
    elapsed = json.loads((d/'exit.json').read_text())['elapsed_s']
    stage, iterations = [], []
    for line in (d/'stdout.log').read_text(errors='replace').splitlines():
        if line.startswith('WIND_POPULATION_COST '):
            parts = dict(token.split('=',1) for token in line.split()[1:])
            require(int(parts['step']) == len(stage)+1, 'population timing clock mismatch')
            stage.append(float(parts['transaction_s']))
        if line.startswith(('WIND_NATIVE_AMR_SOLVE ', 'WIND_NODAL_SOLVE ')):
            iterations.append(int(line.split()[3]))
    require(len(stage) == len(iterations) == steps and elapsed > 0 and math.isfinite(elapsed)
            and all(math.isfinite(v) and v>=0 for v in stage), 'invalid timing record')
    return dict(elapsed_s=elapsed, mean_transaction_s=math.fsum(stage)/steps,
                mean_iterations=statistics.mean(iterations))


def summary(path):
    card = json.loads(path.read_text())
    require(card['status']=='PASS' and card['steps'] in (150,600,1200)
            and card['arm'] in ('downstream','lateral'), 'expected a complete, eligible stage')
    for method in ('native','nodal'):
        cases = [card['cases'][f'{method}-warm-{seed}'] for seed in range(8301,8305)]
        require(all(c['status']=='PASS' for c in cases), 'incomplete warm comparisons')
        times = {}
        for role in ('baseline','active'):
            measurements = [costs(c[role]['path'],card['steps']) for c in cases]
            times[role] = {name: statistics.median(row[name] for row in measurements)
                           for name in measurements[0]}
        solves = [c[r] for c in cases for r in ('baseline','active')]
        activity = [c['activity'] for c in cases]
        # Preserve the paired denominator. Four equal-weight seeds, no
        # weighting by number of accepted groups or particle density.
        def mean(field):
            return math.fsum(a[field] for a in activity)/len(activity)
        require(card['activity'][method]['status']=='PASS' and
                mean('reduction') == card['activity'][method]['reduction'], 'inconsistent activity verdict')
        yield dict(method=method, arm=card['arm'], steps=card['steps'], median_instrumented_costs=times,
                   mask_reduction=mean('reduction'), all_markers_reduction=mean('whole_box_marker_reduction'),
                   mask_range=[min(a['reduction'] for a in activity),max(a['reduction'] for a in activity)],
                   idle_fraction=sum(a['idle'] for a in activity)/sum(a['triggered'] for a in activity),
                   charge_fraction_upper=max(window.get('ratio_upper',0.) for c in cases for window in c['charge']),
                   peak_response=max(max(s['response_maxima'].values()) for s in solves),
                   peak_flux_error=max(c[r+'_ledger']['peak_weight_error'] for c in cases for r in ('baseline','active')),
                   peak_residual=max(s['solve_maxima']['residual'] for s in solves),
                   peak_spectrum_error=max(c[r+'_samples']['maxima']['spectrum_error']
                                           for c in cases for r in ('baseline','active')))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gates',type=Path,nargs='+')
    args = parser.parse_args()
    print(json.dumps([record for path in args.gates for record in summary(path)],
                     indent=2,allow_nan=False))
