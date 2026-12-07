"""Recover the linked correction's tangent and trial densities from its marker snapshots.

The bounded fit and the production admission code operate on parallel grid
arrays. This check starts from the captured physical positions, charges and
directions, and differentiates or re-deposits independent periodic CIC hats.
It can check an accepted or a refused event without mutating a particle.
"""

import argparse
import json
from itertools import zip_longest
from pathlib import Path

import numpy as np

from fo_gauss_linear_audit import (LAYERS, STEPS, deposit, fields, history, jacobian,
                                   read_centres, read_markers)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def budgets_and_scales(lines):
    # AMPS prints regional admissions before each event line and lists its
    # line-search attempts immediately afterwards. Retain all trial scales,
    # including rejected endpoints; a final commit alone loses that history.
    ledger, scales, pending = {}, {}, []
    last_step = None
    for line in lines:
        if line.startswith('FO_GAUSS_BUDGET '):
            pending.append(next(fields([line], 'FO_GAUSS_BUDGET')))
        elif line.startswith('FO_GAUSS_EVENT '):
            last_step = int(next(fields([line], 'FO_GAUSS_EVENT'))['step'])
            ledger[last_step], pending = pending, []
            scales[last_step] = []
        elif line.startswith('FO_GAUSS_TRIAL '):
            scales[last_step].append(float(next(fields([line], 'FO_GAUSS_TRIAL'))['s']))
    require(not pending, 'unassigned admission at end of run')
    return ledger, scales


def active_charge_bound(ledger, events, errors, allowances, h):
    """A necessary constraint on *any* direction on this periodic CIC support.

    Each movable marker has sum_i S_i = 1, hence sum_i dS_i/dx_p = 0.
    The pilot drops precisely the rows with zero derivative for every
    movable marker. Thus the integral of J dx over the remaining rows is
    zero, regardless of cap or iterations. Set e = b - J dx. A sum over
    a region of active volume V_r obeys |∫_r e| <= sqrt(V_r) ||e||_V.
    The five layers partition the full active domain. If |∫_active b|
    exceeds either the domain allowance or the sum of those five charge
    allowances, the mandatory tangent gate is impossible on this state.
    This argument concerns the start-point derivative and does not bound a
    free nonlinear step through a knot into a previously empty support.
    """
    certified, undecided = [], []
    for step, event in enumerate(events, 1):
        linear = [r for r in ledger[step] if r['phase'] == 'linear']
        require([r['region'] for r in linear] == list(LAYERS), 'missing linear support regions')
        counts = [int(r['active']) for r in linear]
        require(sum(counts[1:]) == counts[0], 'strata failed to partition the active rows')
        volumes_root = np.sqrt(np.asarray(counts)*h**3)
        norm_hi = np.array([float(r['request']) + float(r.get('request_error', errors[step]))
                            for r in linear])
        ceilings = [min(a, f*upper) for (a, f), upper in
                    zip((allowances[r['region']] for r in linear), norm_hi)]
        charge_caps = volumes_root*ceilings
        maximum = min(charge_caps[0], sum(charge_caps[1:]))
        signed = np.array([float(r['signed']) for r in linear])
        # Allow conservative binary64 rounding for the accumulated signed
        # request and decimal conversion of all six printed records. The
        # scale bounds the ABSOLUTE integrals even under cancellation.
        roundoff = ((2*counts[0]+128)*np.finfo(float).eps *
                    (volumes_root @ norm_hi + sum(charge_caps)))
        require(abs(sum(signed[1:]) - signed[0]) <= roundoff, 'signed strata fail the domain sum')
        demand_lo = abs(signed[0]) - volumes_root[0]*float(linear[0].get('request_error', errors[step]))
        margin = float(demand_lo - maximum - roundoff)
        if margin > 0.:
            require(event['status'] == 'pilot-refusal', 'an impossible tangent passed linear admission')
            certified.append({'step': step, 'margin_charge': margin})
        elif event['status'] == 'pilot-refusal':
            undecided.append(step)
    return {'certified_linear_refusals': certified, 'other_linear_refusal_steps': undecided}


def audit(directory, bounded):
    lines = (directory / 'run.log').read_text().splitlines()
    events, _, _, _ = history(lines)
    config, = fields(lines, 'FO_GAUSS_LINEAR_AUDIT_V1')
    setup, = fields(lines, 'FO_GAUSS_CONFIG_V1')
    require((setup['active'], setup['compatibility'], setup['body']) == ('periodic', 'calibrated', 'none'),
            'conservation argument requires periodic, unprotected derivative support')
    n, ranks = int(config['mesh']), int(config['ranks'])
    h, cap = float(config['spacing']), float(config['cap'])
    require((n, ranks, h, cap) == (16, 4, .5, 1/64), 'wrong spatial fixture')
    ledger, scales = budgets_and_scales(lines)
    errors = {int(r['event']): float(r['error']) for r in fields(lines, 'FO_GAUSS_PILOT_REQUEST')}
    allowances = {r['name']: (float(r['absolute']), float(r['relative']))
                  for r in fields(lines, 'FO_GAUSS_REGION')}
    proposals = list(fields(lines, 'FO_GAUSS_BOX'))
    require(set(allowances) == set(LAYERS) and all(t[1] == .05 for t in allowances.values()),
            'missing regional material limits')
    require(len(proposals) == (128 if bounded else 0), 'selected direction missing or wrong arm')
    owners = [read_markers(directory / f'gauss-linear-markers-r{i}.bin') for i in range(ranks)]
    records = read_centres(directory / 'gauss-linear-centres.bin', n)
    summaries = []
    dx_bound = cap*h
    ix = np.arange(n**3) % n
    for step, record, *markers in zip_longest(STEPS, records, *owners):
        require(step is not None and record is not None and all(p is not None for p in markers),
                'incomplete or mismatched snapshot streams')
        request, image, active = record
        data = np.concatenate(markers)
        x, q, dx = data[:, :3], data[:, 3], data[:, 4:]
        require(len(q) == 3584 and np.all(q < 0), f'wrong movable electron population at {step}')
        require(errors[step] > 0, 'missing request enclosure')
        max_dx = float(np.max(np.abs(dx)))
        if bounded:
            require(max_dx <= np.nextafter(dx_bound, np.inf), f'direction exceeds h/64 at {step}')
        derivative = jacobian(x, q, n, h, active)
        change = derivative @ dx.ravel()
        request_norm = np.linalg.norm(request[active])
        require(request_norm > 0, 'fixture contains no active request')
        relative = np.linalg.norm(change - image)/request_norm
        # Same relative image tolerance as the archived independent tangent
        # audit. A sign-reversed direction is a planted wrong Jacobian action.
        require(relative <= 1e-10, f'incorrect tangent at {step}')
        sign_fault = np.linalg.norm(-change - image)/request_norm
        initial = deposit(x, q, n, h)
        trial_scales = scales[step]
        maximum_ledger_error = charge_error = maximum_ratio = 0.
        blocks = ledger[step]
        require(len(blocks) == len(LAYERS)*(1+len(trial_scales)), 'missing regional comparisons')
        for j, scale in enumerate([None] + trial_scales):
            simulated = change
            if scale is not None:
                require(0 < scale <= 1 and scale*max_dx <= np.nextafter(dx_bound, np.inf),
                        f'trial displacement exceeds h/64 at {step}')
                # Moving a marker can cross a CIC knot. Re-evaluate at the
                # endpoint and difference full deposits, including excluded
                # cells. Sum over the complete periodic box for net charge.
                simulated = deposit(x + scale*dx, q, n, h) - initial
                charge_error = max(charge_error, abs(h**3 * np.sum(simulated, dtype=np.longdouble)))
            for row, (region, (lo, hi)) in zip(blocks[j*len(LAYERS):], LAYERS.items()):
                require(row['phase'] == ('linear' if scale is None else 'endpoint')
                        and row['region'] == region, 'incorrect trial or region ordering')
                included = active & (ix >= lo) & (ix < hi)
                remainder = h**1.5 * np.linalg.norm((request - simulated)[included])
                maximum_ledger_error = max(maximum_ledger_error, abs(remainder-float(row['unsupported'])))
                if scale is None:
                    absolute, relative_limit = allowances[region]
                    radius = min(absolute, relative_limit*h**1.5*np.linalg.norm(request[included]))
                    require(radius > 0, 'empty regional request in fixed fixture')
                    maximum_ratio = max(maximum_ratio, remainder/radius)
        if bounded:
            proposal = proposals[step-1]
            require(proposal['status'] == 'proposed' and
                    abs(float(proposal['peak_budget_ratio']) - maximum_ratio) <= 1e-10*max(1., maximum_ratio),
                    f'optimizer used different regional norm/weighting at {step}')
            require(abs(float(proposal['peak_fraction']) - max_dx/h) <= np.spacing(cap),
                    f'optimizer peak marker displacement mismatch at {step}')
        # The independently assembled volume norms must fit within the
        # published full-domain request roundoff for this event. Net charge
        # is measured in charge units and uses a separate cancellation bound.
        require(maximum_ledger_error <= errors[step], f'regional re-deposit mismatch at {step}')
        require(charge_error <= 256*np.finfo(float).eps*np.sum(abs(q)), f'net charge changed at {step}')
        summaries.append(dict(step=step, status=events[step-1]['status'], compared_trials=len(trial_scales),
                              max_displacement_over_h=max_dx/h, max_budget_ratio=maximum_ratio,
                              relative_tangent_error=float(relative),
                              reversed_sign_relative_error=float(sign_fault), max_region_error=float(maximum_ledger_error),
                              max_abs_charge_change=float(charge_error)))
    require(any(s['compared_trials'] for s in summaries), 'no physical endpoints compared')
    require(all(s['reversed_sign_relative_error'] > 1e-10 for s in summaries),
            'sign-reversal control was insensitive')
    balance = active_charge_bound(ledger, events, errors, allowances, h)
    return {'status': 'PASS', 'bounded_direction': bounded, 'snapshots': summaries, 'active_charge_bound': balance}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--bounded', action='store_true', help='also require the uncapped direction itself to fit')
    options = parser.parse_args()
    result = audit(options.run, options.bounded)
    with options.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
