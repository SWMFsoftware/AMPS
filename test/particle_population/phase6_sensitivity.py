#!/usr/bin/env python3
"""Compare paired numerical wind snapshots with independent duplicate OFF controls."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import itertools
import json
from pathlib import Path
from statistics import median
import sys

import numpy as np

from phase4_metrics import require
from phase5_metrics import sample_steps
from phase6_sensitivity_io import Grid, QUANTITIES, independent_control, read_run, snapshot
from phase6_sensitivity_stats import SCALE, absolute_values, compare, magnetic_plant, sample_time, summarize


SOLVERS = ('native', 'nodal')
IMPULSE_SEEDS = tuple(range(8501, 8509))
STATUSES = ('PASS', 'FAIL', 'ERROR', 'SKIPPED')


def analyze(baseline_path, active_path, duplicate_path=None, expected_event=None, expected_case=None):
    require(not baseline_path.samefile(active_path), 'paired arms must be distinct linked run directories')
    baseline = read_run(baseline_path)
    active = read_run(active_path, baseline)
    duplicate = read_run(duplicate_path, baseline) if duplicate_path is not None else None
    if duplicate is not None:
        independent_control(duplicate, baseline, active)
    elif active.mode in ('ordinary', 'baseline'):
        independent_control(active, baseline)
        duplicate = active
    cfg = baseline.config
    if expected_case:
        solver, seed = expected_case
        require((cfg['solver'], cfg['seed']) == (solver, seed) and
                cfg['inlet_electron_temperature_K'] == cfg['inlet_proton_temperature_K'] == 60000.,
                f'{active.path}: campaign solver, seed or thermal state mismatch')
    grid = Grid.from_config(cfg)
    steps = sample_steps(cfg)
    event = active.edits[0]['push'] if active.edits else None
    require(expected_event is None or expected_event == event, 'requested first edit disagrees with linked receipt')
    exposures = dict.fromkeys(QUANTITIES)
    if event is not None and event < cfg['steps']:
        exposures.update(B_nT=event + 1, E_mV_m=event + 1, J_A_m2=event)
    plant_step = next((step for step in steps if exposures['B_nT'] is not None and step >= exposures['B_nT']),
                      steps[0])
    # Region geometry and weights are independent of saved fields and edits.
    # Keep the coarse-cell weight at eight fine-cell volumes in mixed masks.
    fractions = {key: grid.widths[indices]**3 / np.sum(grid.widths[indices]**3)
                 for key, indices in grid.regions.items() if len(indices)}
    histories, duplicates, control_shapes = {}, {}, {}
    for name in fractions:
        histories[name] = {unit: [] for unit in QUANTITIES}
        duplicates[name] = {unit: {} for unit in QUANTITIES}
        control_shapes[name] = dict.fromkeys(QUANTITIES)
    pre_exposure_disagreements = {unit: [] for unit in QUANTITIES}
    for step in steps:
        left, owner = snapshot(baseline, grid, step)
        right, active_owner = snapshot(active, grid, step)
        require(np.array_equal(owner, active_owner), f'paired physical leaf ownership differs at push {step}')
        if duplicate is not None:
            replay, replay_owner = (right, active_owner) if duplicate is active else snapshot(duplicate, grid, step)
            require(np.array_equal(owner, replay_owner), f'duplicate physical leaf ownership differs at push {step}')
            replay_delta = replay - left
        if step == plant_step:
            plant_reference = left[:, 0, :]
        for i, unit in enumerate(QUANTITIES):
            before_exposure = event is not None and (step < event or (step == event and unit != 'J_A_m2'))
            if before_exposure and not np.array_equal(left[:, i], right[:, i]):
                pre_exposure_disagreements[unit].append(step)
        for name, weights in fractions.items():
            indices = grid.regions[name]
            for i, unit in enumerate(QUANTITIES):
                scale = SCALE[unit]
                first, second = left[indices, i], right[indices, i]
                point = compare(first, second, weights, scale)
                histories[name][unit].append(dict(step=step, **point))
                if duplicate is not None:
                    control_delta = replay_delta[indices, i]
                    if np.any(control_delta):
                        control_point = compare(first, replay[indices, i], weights, scale)
                        control_value = control_point['difference']
                        shape = control_point['spatial_shape_distance']
                    else:
                        control_value = dict.fromkeys(point['difference'], 0.)
                        shape = 0. if point['centered_arm_rms'][0] > point['storage_resolution']['centered_vector_rms'] else None
                    if shape is not None:
                        maximum = control_shapes[name][unit]
                        control_shapes[name][unit] = shape if maximum is None else max(maximum, shape)
                    repeat = absolute_values(control_value)
                    accumulated = duplicates[name][unit]
                    for metric, value in repeat.items():
                        accumulated[metric] = max(value, accumulated.get(metric, 0.))
    regions = {}
    failed = any(pre_exposure_disagreements.values())
    for name, indices in grid.regions.items():
        if not len(indices):
            regions[name] = dict(status='SKIPPED', reason='empty fixed geometry mask')
            continue
        plant = magnetic_plant(plant_reference[indices], fractions[name], duplicates[name]['B_nT'] or None)
        failed |= plant['status'] == 'FAIL'
        quantities = {unit: dict(metrics=summarize(histories[name][unit], cfg['step_s'],
                                                 duplicates[name][unit] or None, exposures[unit]),
                                 duplicate_off_spatial_shape_distance_max=control_shapes[name][unit],
                                 history=histories[name][unit]) for unit in QUANTITIES}
        regions[name] = dict(status=plant['status'] if plant['status'] == 'FAIL' else 'PASS',
                             leaf_count=len(indices), leaf_volume_m3=float(np.sum(grid.widths[indices]**3)),
                             offline_magnetic_plant=plant, quantities=quantities)
    repeatability = dict(status='SKIPPED', reason='no separately executed duplicate OFF control')
    if duplicate is not None:
        repeatability = dict(status='PASS', solve_trace_equal=duplicate.solves == baseline.solves,
                             plasma_files_byte_equal=all(h == duplicate.hashes.get(name)
                                                         for name, h in baseline.hashes.items()
                                                         if name.startswith('plasma-')),
                             summary='regional empirical envelopes from a single matched duplicate OFF history')
    exposure = dict(status='PASS', first_edit_push=event, edit_receipts=active.edits,
                    first_exposed_push=exposures, edit_time_s=sample_time(event, cfg['step_s'])) if (
                        event is not None and event < cfg['steps']) else dict(
                            status='SKIPPED', reason='no edit followed by another solved push',
                            edit_receipts=active.edits)
    precheck = dict(status='SKIPPED', reason='no edit epoch') if event is None else dict(
        status='FAIL' if any(pre_exposure_disagreements.values()) else 'PASS',
        disagrees_at_push=pre_exposure_disagreements)
    return dict(schema_version=1, status='FAIL' if failed else 'PASS',
                scope='descriptive numerical differences between stored trajectories', config=cfg,
                case_seals=dict(baseline=baseline.seal(), active=active.seal(),
                                duplicate=duplicate.seal() if duplicate is not None else None),
                edit_exposure=exposure, pre_exposure_snapshot_check=precheck, duplicate_off=repeatability,
                linked_charge_balanced_displacement=dict(status='SKIPPED',
                                                          reason='separate intervention evidence unavailable'),
                sample_steps=steps, sample_times_s=[sample_time(step, cfg['step_s']) for step in steps],
                offline_plant_sample_step=plant_step, regions=regions)


def report_error(function, *values):
    try:
        return function(*values)
    except (ValueError, OSError, TypeError, IndexError, KeyError, csv.Error) as exc:
        return dict(status='ERROR', reason=str(exc))
    except ArithmeticError as exc:
        return dict(status='FAIL', reason=str(exc))


def campaign_case(spec):
    run_root, baseline_root, duplicate_root, baseline_arm, active_arm, duplicate_arm, solver, seed = spec
    prefix = f'{solver}-warm-{seed}-'
    older, edited, duplicate = (root / (prefix + arm) for root, arm in (
        (baseline_root, baseline_arm), (run_root, active_arm), (duplicate_root, duplicate_arm)))
    if not older.is_dir() or not edited.is_dir():
        return dict(status='SKIPPED', reason='paired linked case directories unavailable',
                    paths=dict(baseline=str(older), active=str(edited)))
    return report_error(analyze, older, edited, duplicate if duplicate.is_dir() else None, None, (solver, seed))


def aggregates(cases, seeds):
    summary = {}
    for solver in SOLVERS:
        group = [cases[f'{solver}-warm-{seed}'] for seed in seeds]
        parsed = [case for case in group if 'regions' in case]
        count = Counter(case['status'] for case in group)
        entry = dict(pairs=dict(zip(STATUSES, (count[key] for key in STATUSES))), regions={})
        summary[solver] = entry
        if not parsed:
            continue
        for name, region in parsed[0]['regions'].items():
            if region['status'] == 'SKIPPED':
                entry['regions'][name] = dict(status='SKIPPED', reason=region['reason'])
                continue
            metrics = {unit: {} for unit in QUANTITIES}
            for unit in QUANTITIES:
                for key in region['quantities'][unit]['metrics']:
                    values = [case['regions'][name]['quantities'][unit]['metrics'][key] for case in parsed
                              if case['status'] == 'PASS' and case['regions'][name]['status'] == 'PASS']
                    qualified = [row for row in values if row['status'] == 'PASS']
                    times = [row['first_over_floor_time_s'] for row in qualified
                             if row['first_over_floor_time_s'] is not None]
                    boundaries = [row['observed_floor_envelope'] for row in qualified]
                    metrics[unit][key] = dict(
                        status='PASS' if qualified else 'SKIPPED', paired_histories=len(values),
                        assessed_histories=len(qualified), histories_over_floor=len(times) if qualified else None,
                        median_peak_abs=median(row['peak_abs'] for row in values) if values else None,
                        median_signed_difference_at_peak=(median(row['signed_difference_at_peak'] for row in values)
                                                          if values else None),
                        median_peak_floor=None if not boundaries else median(boundaries),
                        range_peak_floor=None if not boundaries else [min(boundaries), max(boundaries)],
                        range_first_over_floor_s=[min(times), max(times)] if times else None)
            entry['regions'][name] = dict(status='PASS' if count['PASS'] else 'SKIPPED', quantities=metrics)
    return summary


def campaign(args):
    require(len(set(args.seeds)) == len(args.seeds) and all(seed > 0 for seed in args.seeds),
            'expected distinct positive seeds')
    labels = list(itertools.product(SOLVERS, args.seeds))
    specs = [(args.runs, args.baselines or args.runs, args.duplicates or args.runs,
              args.baseline_arm, args.active_arm, args.duplicate_arm, solver, seed) for solver, seed in labels]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        cases = {f'{solver}-warm-{seed}': result for (solver, seed), result in zip(labels, pool.map(campaign_case, specs))}
    counts = Counter(case['status'] for case in cases.values())
    duplicate_counts = Counter(case.get('duplicate_off', {}).get('status', 'SKIPPED') for case in cases.values())
    exposure_counts = Counter(case.get('edit_exposure', {}).get('status', 'SKIPPED') for case in cases.values())
    status = next((key for key in ('ERROR', 'FAIL', 'SKIPPED') if counts[key]), 'PASS')
    return dict(schema_version=1, status=status,
                scope='sampled numerical differences with seed-specific arithmetic and repeatability floors',
                cohorts=dict(active_arm=args.active_arm, baseline_arm=args.baseline_arm,
                             duplicate_arm=args.duplicate_arm, seeds=args.seeds),
                pair_status_counts={key: counts[key] for key in STATUSES},
                duplicate_off_status_counts={key: duplicate_counts[key] for key in STATUSES},
                edit_exposure_status_counts={key: exposure_counts[key] for key in STATUSES},
                solvers=aggregates(cases, args.seeds), cases=cases)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] not in ('campaign', 'pair', '-h', '--help'):
        argv.insert(0, 'pair')
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    pair = sub.add_parser('pair', help='analyze one matched case')
    pair.add_argument('baseline', type=Path)
    pair.add_argument('active', type=Path)
    pair.add_argument('--duplicate', type=Path)
    pair.add_argument('--event-push', type=int, help='verify expected first edit against the sealed receipt')
    batch = sub.add_parser('campaign', help='aggregate native and nodal warm cases by seed')
    batch.add_argument('runs', type=Path)
    batch.add_argument('--baselines', type=Path)
    batch.add_argument('--duplicates', type=Path)
    batch.add_argument('--baseline-arm', default='baseline')
    batch.add_argument('--active-arm', default='impulse')
    batch.add_argument('--duplicate-arm', default='ordinary')
    batch.add_argument('--seeds', type=int, nargs='+', default=IMPULSE_SEEDS)
    batch.add_argument('--workers', type=int, choices=range(1, 5), default=1)
    args = parser.parse_args(argv)
    with np.errstate(over='raise', invalid='raise'):
        result = (report_error(campaign, args) if args.command == 'campaign' else
                  report_error(analyze, args.baseline, args.active, args.duplicate, args.event_push))
        print(json.dumps(result, allow_nan=False))
    return {'PASS': 0, 'SKIPPED': 0, 'FAIL': 1, 'ERROR': 2}[result['status']]


if __name__ == '__main__':
    raise SystemExit(main())
