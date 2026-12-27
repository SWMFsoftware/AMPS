#!/usr/bin/env python3
"""Retain the component histories that are lost by averaging an impulse ensemble.

Run after the independent impulse gate. This is a descriptive diagnostic.
It reports samples at a one-second cadence and sets no detection threshold.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path

import phase5_gate as checks
import phase5_metrics as metrics
from phase5_response import require


def peak(times, samples):
    """Keep the earliest sampled maximum, including ties on a plateau.

    The input is the pointwise maximum of |active - OFF| in one region.
    A value of zero throughout the series has no time of onset. A one-ulp
    change is a stored difference, which can arise from arithmetic alone.
    Report it faithfully without assigning it a physical speed or an arrival.
    """
    require(times and len(times) == len(samples) and
            all(math.isfinite(t) for t in times) and
            all(a < b for a, b in zip(times, times[1:])), 'invalid sample clock')
    require(all(math.isfinite(x) and x >= 0. for x in samples), 'invalid component peak')
    maximum = max(samples)
    return dict(first_nonzero_s=next((t for t, x in zip(times, samples) if x > 0.), None),
                peak_abs=maximum, peak_time_s=times[samples.index(maximum)] if maximum else None,
                history=samples)


def exposure(case):
    """An impulse must reach the next response exactly once.

    New ion weights after push m affect the field solve at m+1. An edit at
    the last push, or a controller that keeps acting, cannot answer this test.
    The independent gate checks all later population transactions as well.
    """
    active = case['active']
    require(case['status'] == 'PASS' and active['mode'] == 'impulse' and
            active['scope'] == 'downstream-coarse' and active['removed'] > 0 and
            len(active['edit_pushes']) == 1 and active['live_edit_exposure'] == 'PASS' and
            active['edit_pushes'] == active['prepared_edit_pushes'] and
            0 < active['edit_pushes'][0] < active['solved'], 'expected one exposed impulse')
    return active['edit_pushes'][0]


def analyze(case):
    event = exposure(case)
    method, seed = case['solver'], case['seed']
    require(method in checks.SOLVERS and seed in range(8501, 8509) and case['thermal'] == 'warm',
            'unexpected impulse case')
    paths = [Path(case[role]['path']) for role in ('baseline', 'active')]
    # Recheck hashes before using the earlier numerical decision. The
    # physical pairing also compares the actual launch, inlet and first
    # solve, so relabelling an otherwise valid file cannot create a twin.
    before, after = (checks.identity(p, method, 'warm', seed, arm, 600)
                     for p, arm in zip(paths, ('baseline', 'impulse')))
    require(before[2] == after[2] and before[3][0] == after[3][0], 'unmatched twins')
    scan = metrics.compare(*paths)
    rows = scan['history']
    require([row['step'] for row in rows] == list(range(0, 601, 10)), 'missing impulse sample')
    times = [row['time_s'] for row in rows]
    output = {}
    for region in rows[0]['regions']:
        values = {}
        for name, _, _ in metrics.VECTORS:
            # The three component peaks need not lie on the same leaf.
            # Keep the vector peak evaluated pointwise before reduction.
            # Forming its norm from three separate maxima would inflate it.
            delta = [row['regions'][region]['active_minus_baseline'][name] for row in rows]
            if all(item is None for item in delta):
                values[name] = dict(status='SKIPPED', reason='empty geometric mask')
                continue
            require(all(item is not None for item in delta), 'changing region coverage')
            values[name] = dict(status='PASS', vector=peak(times, [d['peak'] for d in delta]),
                                rms=peak(times, [d['rms'] for d in delta]),
                                signed_mean_xyz=[d['mean'] for d in delta],
                                components={axis: peak(times, [d['component_peak_abs'][j] for d in delta])
                                            for j, axis in enumerate('xyz')})
        output[region] = values
    return dict(solver=method, seed=seed, push=event, removed=case['active']['removed'],
                event_time_s=event * scan['config']['step_s'], sample_times_s=times,
                regions=output, source_revision=scan['source_revision'],
                executable_sha256=scan['executable_sha256'], input_sha256=scan['input_sha256'])


def campaign(path, workers):
    receipt = json.loads(path.read_text())
    require((receipt['status'], receipt['arm'], receipt['steps']) == ('PASS', 'impulse', 600),
            'need a successful 600-push impulse gate')
    cases = receipt['cases']
    labels = {f'{solver}-warm-{seed}' for solver in checks.SOLVERS for seed in range(8501, 8509)}
    require(set(cases) == labels and all(k == f"{c['solver']}-warm-{c['seed']}" for k, c in cases.items()),
            'expected both methods and eight distinct impulse seeds')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        answers = dict(zip(cases, pool.map(analyze, cases.values())))
    return dict(status='PASS', decision='descriptive component histories only',
                detection_floor='SKIPPED', reason='no duplicate and sensitivity calibration',
                gate_sha256=checks.digest(path), cases=answers)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gate', type=Path)
    parser.add_argument('--workers', type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    try:
        result = campaign(args.gate, args.workers)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, ArithmeticError, OSError, IndexError, TypeError, KeyError, csv.Error) as error:
        print(json.dumps(dict(status='ERROR', reason=str(error))))
        raise SystemExit(2)
