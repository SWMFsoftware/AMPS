#!/usr/bin/env python3
"""Admit and summarize the fixed C16 absorbing-sphere engineering study.

A population reduction is a count of live markers. It supplies neither
a physical equivalence interval nor evidence for a faster computation.
The eight impulse seeds are a separate experiment and never enter the
choice between continuous scopes.
"""
import argparse
import json
import math
from pathlib import Path

from phase4_metrics import PRIMARY, SPECIES, WINDOW
from phase5_cases import SOLVERS, digest
from phase5_gate import SEEDS, MIN_ACTIVITY, contacts, traces
from phase5_response import require, gate


SCOPES = ('downstream', 'lateral')
SHOTS = tuple(range(8501, 8509))


def read(path):
    with path.open() as stream:
        return json.load(stream)


def joined(path, arm, steps, names, binary_hash):
    """Require the complete Cartesian product, including zero-edit cases."""
    card = read(path)
    require((card['geometry'], card['steps'], card['arm']) == ('sphere', steps, arm),
            f'wrong physical screen at {path}')
    require(card['status'] == 'PASS' and set(card['cases']) == names,
            f'incomplete or ineligible screen at {path}')
    for key, pair in card['cases'].items():
        require(pair['status'] == 'PASS' and pair['matched_draws'] == steps + 1,
                f'{key}: mismatched launch or boundary draws')
        for side in ('baseline', 'active'):
            observation = pair[side]
            manifest = read(Path(observation['path'])/'run_manifest.json')
            require(manifest['executable_sha256'] == binary_hash and
                    manifest['geometry'] == 'sphere' and manifest['ranks'] == 4 and
                    manifest['threads'] == 1 and manifest['steps'] == steps and
                    manifest['arm'] == (arm if side == 'active' else 'baseline') and
                    key == f"{manifest['solver']}-{manifest['thermal']}-{manifest['seed']}",
                    f'{key}: wrong arm, build or launch layout')
            samples = pair[side+'_samples']
            require(samples['status'] == samples['retained_charge'] == samples['surface_fluence'] == 'PASS'
                    and observation['solved'] == steps and pair[side+'_ledger']['status'] == 'PASS',
                    f'{key}: missing solve, impact or surface evidence')
        require([r['first'] for r in pair['charge']] == ([1, 401] if steps >= 600 else [1])
                and all(r['status'] == 'PASS' for r in pair['charge']), f'{key}: incomplete charge windows')
        if pair['thermal'] == 'warm':
            require(pair['active']['live_edit_exposure'] == 'PASS', f'{key}: no live response exposure')
        if arm == 'impulse':
            gate(pair['active']['edit_pushes'] == pair['active']['prepared_edit_pushes'] == [1],
                 f'{key}: wrong shot clock')
        if arm == 'impulse' or (steps == 2 and arm == 'downstream'):
            require(pair['control']['status'] == 'PASS' and pair['control']['byte_identical_files'] > 0,
                    f'{key}: absent unedited control')
    return card


def activity(card, solver):
    """Compute each ratio from the full count window before averaging."""
    samples = [card['cases'][f'{solver}-warm-{seed}']['activity'] for seed in SEEDS]
    fraction = math.fsum(1 - row['active_count']/row['off_count'] for row in samples)/len(SEEDS)
    total = math.fsum(row['whole_box_marker_reduction'] for row in samples)/len(SEEDS)
    saved = card['activity'][solver]
    require((fraction, total) == (saved['reduction'], saved['whole_box_marker_reduction']),
            'activity differs from the scored seed records')
    gate(fraction >= MIN_ACTIVITY and saved['status'] == 'PASS', 'insufficient downstream exposure')
    return dict(ion_reduction_in_mask=fraction, total_marker_reduction=total)


def admission(root, binary_hash):
    checks = root/'checks'
    require(read(checks/'guards/result.json')['counts'] == {'PASS': 54}, 'missing policy guards')
    parity = read(checks/'parity.json')
    require(parity['status'] == 'PASS' and set(parity['cases']) == {f'{s}-8054' for s in SOLVERS} and
            all(v['ordinary_parity'] == v['defect_map_parity'] == 'PASS' for v in parity['cases'].values()),
            'rebased contact or charge history unverified')
    late = read(checks/'late.json')
    require(late['status'] == 'PASS' and
            set(late['cases']) == {f'{s}-{k}' for s in SOLVERS for k in SEEDS} and
            all((v['status'], v['physical_start_state'], v['physical_final_push']) == ('PASS', 400, 401)
                for v in late['cases'].values()), 'missing late-window OFF tapes')
    results = {}
    for arm in SCOPES:
        for steps in (2, 50, 150):
            names = ({f'{s}-warm-{k}' for s in SOLVERS for k in SEEDS} if steps == 150 else
                     {f'{s}-{condition}-8054' for s in SOLVERS for condition in ('warm', 'cold')})
            card = joined(checks/f'{arm}{steps}.json', arm, steps, names, binary_hash)
        results[arm] = {method: activity(card, method) for method in SOLVERS}
    return results


def same_prefix(short, long):
    """The requested stop time must not change any earlier physical event."""
    for name, pair in short['cases'].items():
        for side in ('baseline', 'active'):
            a, b = (Path(c['cases'][name][side]['path']) for c in (short, long))
            draws, solves = traces(b)
            gate(traces(a) == (draws[:151], solves[:150]) and contacts(a) == contacts(b)[:151],
                 f'{name} {side}: short and extended launch histories differ')
        gate(pair['activity'] == long['cases'][name]['activity'], 'changed 76–150 occupancy')


def describe(group, records):
    """Join physical rates to represented impacts and keep missing metrics missing."""
    history = group['window_41_60_s']
    require(history['steps'] == list(WINDOW) and set(history['metrics']) == set(PRIMARY),
            'incorrect physical sample window')
    for seed in group['requested_seeds']:
        case = records[f"{group['solver']}-warm-{seed}"]
        for side in ('active', 'baseline'):
            ledger = case[side+'_ledger']['surface_history']
            for species in SPECIES:
                # The full, unrounded per-step number ledger and an average
                # of independent one-second differences have the same units.
                # Comparing them catches a shifted first or last time bin.
                rate = history['metrics'][species+'_collection_rate_s']['by_seed'][str(seed)][side]
                collected = math.fsum(r['species'][species]['interval_number']
                                      for r in ledger if 400 < r['step'] <= 600)
                gate(math.isclose(rate*20., collected, rel_tol=2.e-13),
                     'physical collection rate and individual impacts disagree')
    result = {}
    for metric, item in history['metrics'].items():
        paired = item['paired']
        if item['status'] != 'PASS' or paired['n'] != len(group['requested_seeds']):
            result[metric] = dict(status='SKIPPED', reason='incomplete observation window')
            continue
        scales = {v['phase4_margins']['metrics'][metric]['margin_abs'] for v in group['by_seed'].values()}
        require(len(scales) == 1 and min(scales) > 0., 'inconsistent Phase 4 scale')
        shift = paired['active_minus_baseline']
        margin, = scales
        result[metric] = dict(status='PASS', off=paired['baseline']['mean'], on=paired['active']['mean'],
                              delta=shift['mean'], paired_sd=shift['sample_sd'], correlation=paired['pearson'],
                              margin_abs=margin, absolute_mean_shift_in_margins=abs(shift['mean'])/margin)
    return result


def assessment(root, binary_hash, stage):
    eligible = admission(root, binary_hash)
    report = dict(status='PASS', binary_sha256=binary_hash, activity=eligible,
                  scope='Numerical engineering only. PASS identifies complete checks and measurements.',
                  equivalence='SKIPPED', production='SKIPPED')
    if stage == 'check':
        return report
    long = root/'long'
    outcomes = {}
    for arm in (*SCOPES, 'impulse') if stage == 'impulse' else SCOPES:
        seeds = SHOTS if arm == 'impulse' else SEEDS
        names = {f'{s}-warm-{k}' for s in SOLVERS for k in seeds}
        card = joined(long/f'gate-{arm}.json', arm, 600, names, binary_hash)
        if arm in SCOPES:
            same_prefix(read(root/f'checks/{arm}150.json'), card)
        data = read(long/f'metrics-{arm}.json')
        groups = data['stages'][0]['groups']
        require(data['status'] == 'PASS' and len(groups) == 2 and
                {g['solver'] for g in groups} == set(SOLVERS) and
                all(g['requested_seeds'] == list(seeds) and g['arm'] == arm and
                    g['config']['geometry'] == 'sphere' for g in groups), 'incorrect seed groups')
        outcomes[arm] = {g['solver']: describe(g, card['cases']) for g in groups}
    report['metrics'] = outcomes
    # Select from inventory alone, before measuring fresh pilot noise.
    # A true tie would need the separate response-disturbance comparison.
    # Redeposition *roundoff* is not that physical disturbance.
    report['priorities'] = {}
    for solver in SOLVERS:
        scores = {arm: eligible[arm][solver]['total_marker_reduction'] for arm in SCOPES}
        report['priorities'][solver] = (max(scores, key=scores.get) if len(set(scores.values())) > 1
                                        else 'SKIPPED: tied, needs response-disturbance comparison')
    if stage == 'impulse':
        sensitivity = read(long/'sensitivity.json')
        require(sensitivity['status'] == 'PASS' and sensitivity['cohorts']['seeds'] == list(SHOTS) and
                all(sensitivity[key]['PASS'] == 2*len(SHOTS) for key in
                    ('pair_status_counts', 'duplicate_off_status_counts', 'edit_exposure_status_counts')),
                'missing impulse exposure, repeat or sensitivity record')
        report['impulse_B_nT'] = {s: {region: sensitivity['solvers'][s]['regions'][region]
                                   ['quantities']['B_nT']['vector_peak']
                                   for region in ('wake', 'upstream', 'inflow', 'downstream')} for s in SOLVERS}
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('check', 'explore', 'impulse'))
    parser.add_argument('root', type=Path)
    parser.add_argument('binary', type=Path)
    args = parser.parse_args()
    try:
        result = assessment(args.root, digest(args.binary), args.stage)
    except ArithmeticError as error:
        result = dict(status='FAIL', reason=str(error))
    except (ValueError, OSError, KeyError, IndexError, TypeError) as error:
        result = dict(status='ERROR', reason=str(error))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit({'PASS': 0, 'FAIL': 1, 'ERROR': 2}[result['status']])
