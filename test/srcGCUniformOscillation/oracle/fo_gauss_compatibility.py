"""Test charge compatibility on frozen pre-admission Gauss states.

Only this offline control changes a target density. It never advances the
particles, feeds a modified target to ECSIM, or supplies an exposure result.
"""

import argparse
from collections import Counter
from itertools import zip_longest
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import lsmr

from fo_gauss_linear_audit import (LAYERS, STEPS, deposit, fields, history,
                                  jacobian, read_centres, read_markers)


def archived_admissions(lines):
    # The C++ fixture prints regional admissions before the event footer.
    # Bind them to physical event numbers, never to the position of a
    # successful move in the trace.
    result, pending = {}, {}
    for line in lines:
        for record in fields([line], 'FO_GAUSS_BUDGET'):
            if record['phase'] == 'linear':
                if record['region'] in pending:
                    raise ValueError('duplicate regional linear admission')
                pending[record['region']] = int(record['decision'])
        for event in fields([line], 'FO_GAUSS_EVENT'):
            step = int(event['step'])
            if step in STEPS and pending.keys() != LAYERS.keys():
                raise ValueError('missing archived regional admission')
            result[step], pending = pending, {}
    return result


def packet(run, budgets_path, gate):
    lines = (run/'run.log').read_text().splitlines()
    receipt, = fields(lines, 'FO_GAUSS_LINEAR_AUDIT_V1')
    n, ranks = int(receipt['mesh']), int(receipt['ranks'])
    spacing, cap = float(receipt['spacing']), float(receipt['cap'])
    if (n, ranks, spacing, cap) != (16, 4, 0.5, 1/64):
        raise ValueError('expected the frozen four-rank 16³ taper')
    events, _, _, event_counts = history(lines)
    archived = archived_admissions(lines)
    budget = json.loads(budgets_path.read_text())
    relative = budget['relative_limit']
    if relative != .05 or budget['budgets'].keys() != LAYERS.keys():
        raise ValueError('expected the existing calibrated limits')

    rowsets = read_centres(run/'gauss-linear-centres.bin', n)
    owners = [read_markers(run/f'gauss-linear-markers-r{r}.bin') for r in range(ranks)]
    indices = np.arange(n**3) % n
    volume, sqrt_volume = spacing**3, spacing**1.5
    result, commands, receipts = [], [], []
    norm = np.linalg.norm
    for step, centres, *parts in zip_longest(STEPS, rowsets, *owners):
        if step is None or centres is None or any(p is None for p in parts):
            raise ValueError('incomplete staggered snapshot set')
        request, original_image, active = centres
        markers = np.concatenate(parts)
        x, charge = markers[:, :3], markers[:, 3]
        j = jacobian(x, charge, n, spacing, active)
        links = j.copy()
        links.data[:] = 1.
        count, labels = connected_components((links @ links.T)[active][:, active], directed=False)

        # Each displacement is one derivative of a partition of unity. In
        # a connected component its column sum must vanish, even at the
        # periodic seam. Verify the constraint before imposing balance:
        # linking rows alone does not imply the existence of a constant
        # null mode if a nonzero derivative was masked out.
        membership = np.zeros((count, len(active)))
        membership[labels, np.flatnonzero(active)] = 1.
        null_defect = float(np.max(np.abs(membership @ j)))
        tangent_scale = float(np.max(np.abs(j.data)))
        b = np.where(active, request, 0.)
        norm_b = norm(b)
        if norm_b == 0. or tangent_scale == 0.:
            raise ValueError('expected a resolved supported request')
        mean = np.zeros_like(b)
        mean[active] = (np.bincount(labels, weights=b[active])/np.bincount(labels))[labels]
        balanced = b-mean

        # Same least-squares objective as the production density projection,
        # with a separate solver. Multiplying the displacement columns by
        # sqrt(V/|Q|) gives the minimum charge-weighted displacement. Both
        # requests use exactly the same particle state and sparse operator.
        inverse_sqrt_metric = np.repeat(np.sqrt(volume/np.abs(charge)), 3)
        a = j.multiply(inverse_sqrt_metric).tocsr()
        initial_density = deposit(x, charge, n, spacing)
        sample = dict(step=step, actual_event=events[step-1]['status'], components=count,
                      column_sum_relative=null_defect/tangent_scale,
                      original_active_charge=float(volume*np.sum(b)),
                      omitted_physical_charge=float(volume*np.sum(request[~active])),
                      original_full_charge=float(volume*np.sum(request)), controls={})

        for name, target in (('original', b), ('balanced', balanced), ('mean-restored', balanced+mean)):
            state = lsmr(a, target, atol=1e-14, btol=1e-14, maxiter=8192)
            dx = (inverse_sqrt_metric*state[0]).reshape(-1, 3)
            linear = j @ dx.ravel()
            size = np.max(np.abs(dx))/spacing
            scale = min(1., cap/size) if size else 1.
            change = deposit(x+scale*dx, charge, n, spacing)-initial_density
            target_norm = norm(target)
            if target_norm == 0.:
                raise ValueError('manufactured request must be nonzero')
            sample['controls'][name] = record = dict(
                request_charge=float(volume*np.sum(target)),
                endpoint_charge_change=float(volume*np.sum(change)),
                unresolved_relative=float(norm(target-linear)/target_norm),
                reference_image_error=float(norm(linear-original_image)/norm_b),
                nonlinear_density_remainder=float(sqrt_volume*norm(change-scale*linear)),
                outside_support_endpoint_density=float(sqrt_volume*norm(change[~active])),
                displacement_scale=float(scale), largest_endpoint_step_over_h=float(scale*size), regions={})

            # Conservatively budget rounding in this diagnostic's reductions.
            # With one signed-charge species, sum(|Q|)/sqrt(V) bounds the
            # volume norm of a full density deposit. Bound the subtraction of
            # two such deposits too. The operation budget deliberately uses
            # the full marker count rather than the local support count;
            # this margin is expressed in the units passed to Review().
            eps = np.finfo(float).eps
            mean_error = (n**3+8)*eps*sqrt_volume*target_norm
            arithmetic = (64*len(charge)+128)*eps
            for region, (lo, hi) in LAYERS.items():
                take = active & (indices >= lo) & (indices < hi)
                demand = float(sqrt_volume*norm(target[take]))
                entry = record['regions'][region] = {}
                for stage, image in (('linear', linear), ('endpoint', change)):
                    remainder = float(sqrt_volume*norm((target-image)[take]))
                    magnitude = (2*np.sum(np.abs(charge))/sqrt_volume if stage == 'endpoint'
                                 else sqrt_volume*norm(abs(j) @ np.abs(dx.ravel())))
                    error = mean_error+arithmetic/(1-arithmetic)*magnitude
                    receipt = entry[stage] = dict(request=demand, remainder=remainder,
                                                  rounding_allowance=error, absolute_limit=budget['budgets'][region])
                    commands.append((demand, remainder, mean_error, error, relative, budget['budgets'][region]))
                    receipts.append(receipt)
        result.append(sample)

    exchange = '\n'.join(' '.join(format(v, '.17g') for v in row) for row in commands)+'\n'
    called = subprocess.run([gate], input=exchange, text=True, stdout=subprocess.PIPE, check=True)
    verdicts = list(map(int, called.stdout.split()))
    if len(verdicts) != len(receipts) or any(v not in range(5) for v in verdicts):
        raise ValueError('incomplete admission policy replay')
    labels = ('admit', 'no-request', 'refuse', 'unresolved', 'invalid')
    for record, verdict in zip(receipts, verdicts):
        record.update(decision=labels[verdict])

    checks = Counter()
    for sample in result:
        balanced = sample['controls']['balanced']
        original = sample['controls']['original']
        restored = sample['controls']['mean-restored']
        checks['component_conservation'] += sample['column_sum_relative'] <= 1e-12
        checks['balanced_range'] += balanced['unresolved_relative'] <= 1e-10
        checks['original_image'] += original['reference_image_error'] <= 1e-8
        checks['balanced_endpoint_charge'] += abs(balanced['endpoint_charge_change']) <= 1e-12
        for region in LAYERS:
            expected = labels[archived[sample['step']][region]]
            checks['archived_linear_decisions'] += original['regions'][region]['linear']['decision'] == expected
            checks['restored_linear_decisions'] += restored['regions'][region]['linear']['decision'] == expected
            for stage in ('linear', 'endpoint'):
                checks[f'balanced_{stage}_admissions'] += balanced['regions'][region][stage]['decision'] == 'admit'
    requested = {k: len(STEPS) for k in ('component_conservation', 'balanced_range', 'original_image', 'balanced_endpoint_charge')}
    requested.update({k: len(STEPS)*len(LAYERS) for k in ('archived_linear_decisions', 'restored_linear_decisions',
                                                        'balanced_linear_admissions', 'balanced_endpoint_admissions')})
    return dict(status='PASS' if checks == requested else 'FAIL', passed=dict(checks), required=requested,
                production_event_counts=event_counts, efficacy='SKIPPED', snapshots=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('budgets', type=Path)
    parser.add_argument('gate', type=Path)
    parser.add_argument('output', type=Path)
    arguments = parser.parse_args()
    data = packet(arguments.run, arguments.budgets, arguments.gate.resolve())
    with arguments.output.open('x') as out:
        json.dump(data, out, indent=2, allow_nan=False)
        out.write('\n')
    return int(data['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
