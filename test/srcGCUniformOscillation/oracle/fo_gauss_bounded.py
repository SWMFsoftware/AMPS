"""Replay archived periodic Gauss states with an explicit displacement box."""

import argparse
from collections import Counter
from itertools import product, zip_longest
import json
from pathlib import Path
import subprocess

import numpy as np

from fo_gauss_linear_audit import (LAYERS, STEPS, basis, deposit, fields,
                                  history, jacobian, read_centres, read_markers)
from fo_gauss_support import checksum


EPS = np.finfo(float).eps
REQUEST_BUDGET_SHA256 = '7c90c315280b5d6a732da093c1820266441a3b5895f2aca522b73d22b9ec54f4'
NAMES = ('admit', 'no-request', 'refuse', 'unresolved', 'invalid')


def require(test, message):
    if not test:
        raise ValueError(message)


def norm(x):
    return float(np.linalg.norm(x))


def send(program, rows):
    data = ''.join(' '.join(format(value, '.19g') for value in row)+'\n' for row in rows)
    return subprocess.run([program], input=data, text=True, stdout=subprocess.PIPE,
                          check=True).stdout.splitlines()


def excess(residual, rows, limit):
    # The squared distance to a Euclidean ball has gradient r(1-R/|r|)
    # outside the ball, and zero inside. Normalize each region's ball by
    # its own allowance. The domain contributes an overlapping constraint.
    y = np.zeros_like(residual)
    cost = peak = 0.
    for take, radius in zip(rows, limit):
        ratio = norm(residual[take])/radius
        if ratio > 1.:
            cost += .5*(ratio-1.)**2
            y[take] += ((1.-1./ratio)/radius**2)*residual[take]
        peak = max(peak, ratio)
    return cost, peak, y


def fit_box(a, b, rows, limit, start, iterations):
    """Minimize the squared budget violation subject to |delta_x/h|<=1/64."""
    # Leave a small interior margin for independent re-deposition and
    # arithmetic enclosures. Admission below uses the original budgets.
    use = .98*limit
    w = sum(take.astype(float)/radius**2 for take, radius in zip(rows, use))
    absolute = abs(a.multiply(np.sqrt(w)[:, None])).tocsr()
    # The Hessian is bounded by A^T W A, with W the sum of inverse squared
    # radii touching each row. ||sqrt(W) A||_1 ||sqrt(W) A||_inf bounds its
    # spectral norm. Use an accelerated projected-gradient iteration with
    # that deterministic Lipschitz step and retain the best scored iterate.
    lipschitz = float(absolute.sum(axis=0).max()*absolute.sum(axis=1).max())
    require(lipschitz > 0., 'empty box-constrained tangent')
    x = np.clip(start, -1., 1.)
    z = x.copy()
    best = x
    _, best_peak, _ = excess(b-a@x, rows, use)
    t = 1.
    step = 0
    for step in range(1, iterations+1):
        _, _, y = excess(b-a@z, rows, use)
        next_x = np.clip(z + (a.T@y)/lipschitz, -1., 1.)
        _, peak, _ = excess(b-a@next_x, rows, use)
        if peak < best_peak:
            best, best_peak = next_x, peak
        if peak <= 1.:
            break
        next_t = .5*(1.+np.sqrt(1.+4.*t*t))
        z = next_x+(t-1.)/next_t*(next_x-x)
        x, t = next_x, next_t
    _, peak, dual = excess(b-a@best, rows, limit)
    return best, dual, step, peak


def period_weight(position, weight, n, h):
    value = np.zeros(len(position))
    for cell, factors, _ in basis(position, n, h):
        value += weight[cell]*np.prod(factors, axis=1)
    return value


def endpoint_support(position, charge, w, n, h, cap):
    # The weighted CIC field is multi-affine on each centre-to-centre box.
    # Cut each displacement box at any internal CIC knot and enumerate its
    # vertices. Each marker can maximize its own charge-weighted value.
    # This gives an upper bound on every nonlinear endpoint w·delta_rho,
    # including paths that cross centre knots, without optimization.
    lower, upper = position-cap, position+cap
    nearest = (np.floor(position/h)+.5)*h
    # n is 16 or 32 and 2*cap<h. The centre in the particle bin is the only
    # possible internal knot. At most one independent cut per coordinate.
    interior = (nearest > lower) & (nearest < upper)
    options = [(lower[:, d], upper[:, d], np.clip(nearest[:, d], lower[:, d], upper[:, d]))
               if np.any(interior[:, d]) else (lower[:, d], upper[:, d]) for d in range(3)]
    best = np.full(len(position), -np.inf)
    initial = period_weight(position, w, n, h)
    q = charge/h**1.5
    for xyz in product(*options):
        value = q*(period_weight(np.column_stack(xyz), w, n, h)-initial)
        np.maximum(best, value, out=best)
    # Floating-point evaluation of each vertex includes coordinate
    # arithmetic and the eight trilinear terms. Bound their rounding by
    # a whole-packet operation count and absolute same-sign charge.
    amplitude = float(np.max(np.abs(w)))
    unit_steps = (64*len(charge)+256)*EPS
    error = unit_steps/(1.-unit_steps)*2.*float(np.sum(np.abs(q)))*amplitude
    return float(np.sum(best, dtype=np.longdouble))+error, int(interior.any(axis=1).sum())


def witnesses(a, b, rows, allowed, error, dual, residual, uncapped):
    candidates = [('regional-gradient', dual), ('uncapped-residual', b-uncapped)]
    for name, take in zip(LAYERS, rows):
        candidates.append((name, np.where(take, residual, 0.)))
    best = []
    absolute_transpose = abs(a.T)
    for name, w in candidates:
        size = norm(w)
        if size == 0.:
            continue
        w = w/size
        # A candidate accepted by every region has residual inner product
        # no greater than the smaller of the domain and stratum bounds.
        # The overlap is intentional. Include outward roundoff and the
        # linked norm of the request uncertainty for conservative margins.
        bound = min(allowed[0]*norm(w[rows[0]]),
                    sum(radius*norm(w[take]) for take, radius in zip(rows[1:], allowed[1:])))
        demand = float(np.sum(w*b, dtype=np.longdouble))-error
        tangent = float(np.sum(np.abs(a.T@w), dtype=np.longdouble))
        dot_scale = float(np.sum(np.abs(w*b))+np.sum(absolute_transpose @ np.abs(w)))
        roundoff = (64*a.shape[1]+256)*EPS*(dot_scale+bound)
        intercept = demand-bound-roundoff
        best.append((intercept-tangent, name, intercept, w))
    return sorted(best, key=lambda entry: entry[0], reverse=True)


def decrease(target, change, target_error, move_error):
    value = float(np.sum(change.astype(np.longdouble)*(target-.5*change), dtype=np.longdouble))
    move = norm(change)
    magnitude = norm(target)
    radius = (magnitude*move_error+move*target_error+target_error*move_error
              +move*move_error+.5*move_error**2
              +(len(target)+32)*EPS*move*(magnitude+.5*move))
    return (float(np.nextafter(value-radius, -np.inf)), float(np.nextafter(value+radius, np.inf)))


def audit_direction(request, b, rows, budgets, req_error, position, charge, initial, n, h,
                    j, dx, start, admit, trial):
    # Density vectors here have sqrt(V) folded in. On the active rows the
    # target displacement is b; the full initial residual in the same
    # density units is request/eta. The common positive (4*pi*gamma)^2
    # factor cancels out of the line-search comparisons. Other species stay
    # fixed and cancel from the independent before/after deposit.
    sqrt_v = h**1.5
    exact_start = sqrt_v*initial
    nsteps = (64*len(charge)+128)*EPS
    rule_inputs = []
    observations = []

    def append_regions(change, change_error):
        output = []
        for region, take in zip(LAYERS, rows):
            demand = norm(b[take])
            remainder = norm((b-change)[take])
            radius = req_error+change_error+(len(b)+8)*EPS*(demand+remainder)
            rule_inputs.append((demand, remainder, req_error, radius, .05, budgets[region]))
            output.append({'request': demand, 'remainder': remainder,
                           'error_bound': radius, 'region': region})
        return output

    model = sqrt_v*(j@dx.ravel())
    lin_error = nsteps*sqrt_v*norm(abs(j)@np.abs(dx.ravel()))
    linear_regions = append_regions(model, lin_error)
    for level in range(7):
        scale = np.ldexp(start, -level)
        endpoint = position+scale*dx
        after = sqrt_v*deposit(endpoint, charge, n, h)
        change = after-exact_start
        charge_error = nsteps*norm(abs(after)+abs(exact_start))
        remainder = append_regions(change, charge_error)
        predicted = decrease(b, scale*model, req_error, scale*lin_error)
        actual = decrease(b, np.where(rows[0], change, 0.), req_error, charge_error)
        full = decrease(request/.5, change, req_error/.5, charge_error)
        crossings = (np.floor(endpoint/h-.5) != np.floor(position/h-.5)).any(axis=1)
        observations.append(dict(scale=scale, regions=remainder, predicted=predicted,
                                 actual=actual, full=full, max_step_over_h=scale*float(np.max(np.abs(dx)))/h,
                                 endpoint_knots=int(crossings.sum()), signed_charge_change=h**1.5*float(np.sum(change,
                                     dtype=np.longdouble)), excluded_density=norm(change[~rows[0]])))

    verdict = [int(x) for x in send(admit, rule_inputs)]
    require(len(verdict) == 8*len(LAYERS) and all(0 <= x < len(NAMES) for x in verdict),
            'incomplete material-policy replay')
    for region, value in zip(linear_regions+[r for a in observations for r in a['regions']], verdict):
        region['decision'] = NAMES[value]
    linear_admissible = all(v in (0, 1) for v in verdict[:len(LAYERS)])
    # The 8³ periodic physical box admits all the tested displacement
    # endpoints by wrapping; this says nothing about a protected body or
    # absorbing faces. The independent endpoint and work intervals are
    # sent through the actual production Search comparison.
    work = [start]
    for a in observations:
        a['material'] = all(r['decision'] in ('admit', 'no-request') for r in a['regions'])
        work.extend((*a['predicted'], *a['actual'], *a['full'], 1, int(a['material'])))
    complete, = send(trial, [work])
    trial_codes = list(map(int, complete.split()))
    require(1 <= len(trial_codes) <= 7 and all(0 <= v <= 5 for v in trial_codes), 'invalid trial trace')
    for a, code in zip(observations, trial_codes):
        a['verdict'] = code
    return dict(linear_regions=linear_regions, linear_admissible=linear_admissible,
                endpoint_policy_admissible=trial_codes[-1] == 0,
                whole_policy_admissible=linear_admissible and trial_codes[-1] == 0,
                first_scale=start, search=observations[:len(trial_codes)])


def run(directory, budgets_path, admit, trial, iterations):
    case = directory.resolve()
    budget = json.loads(budgets_path.read_text())
    budget_hash = checksum(budgets_path)
    require(budget_hash == REQUEST_BUDGET_SHA256 and budget['relative_limit'] == .05
            and budget['budgets'].keys() == LAYERS.keys(), 'frozen regional budgets changed')
    lines = (case/'run.log').read_text().splitlines()
    config, = fields(lines, 'FO_GAUSS_LINEAR_AUDIT_V1')
    n, ranks = int(config['mesh']), int(config['ranks'])
    h, cap = float(config['spacing']), float(config['cap'])
    require(n in (16, 32) and ranks == 4 and h == 8/n and cap == 1/64,
            'expected the archived four-rank NORM volume and displacement cap')
    events, _, _, _ = history(lines)
    request_error = {int(e['event']): float(e['error']) for e in fields(lines, 'FO_GAUSS_PILOT_REQUEST')}
    archived_norm = {int(e['event']): float(e['norm']) for e in fields(lines, 'FO_GAUSS_PILOT_REQUEST')}
    xindex = np.arange(n**3) % n
    centre_file = case/'gauss-linear-centres.bin'
    marker_files = [case/f'gauss-linear-markers-r{r}.bin' for r in range(ranks)]
    result = []
    for step, centre, *owners in zip_longest(STEPS, read_centres(centre_file, n),
                                               *(read_markers(p) for p in marker_files)):
        require(step is not None and centre is not None and all(x is not None for x in owners),
                'snapshot stream lengths changed')
        full_b, original_image, active = centre
        data = np.concatenate(owners)
        position, charge, dx = data[:, :3], data[:, 3], data[:, 4:]
        require(np.max(np.abs(position)) <= 8. and np.all(charge < 0.), 'non-pilot marker state')
        tangent = jacobian(position, charge, n, h, active)
        scaled_cap, sqrt_v = cap*h, h**1.5
        request = sqrt_v*full_b
        b = np.where(active, request, 0.)
        require(abs(norm(request)-archived_norm[step]) <= request_error[step], 'full request norm changed')
        require(norm(sqrt_v*(tangent@dx.ravel()-original_image)) <= 1e-9*norm(b), 'uncapped tangent image changed')
        initial = deposit(position, charge, n, h)
        rows = [active & (xindex >= lo*n//16) & (xindex < hi*n//16) for lo,hi in LAYERS.values()]
        amounts = np.array([norm(b[take]) for take in rows])
        absolute = np.array([budget['budgets'][name] for name in LAYERS])
        limit = np.minimum(absolute, .05*amounts)
        error = float(np.nextafter(request_error[step], np.inf))
        require(np.all(limit > 0.) and error > 0. and norm(b) > 0., 'invalid regional request')
        args = (request, b, rows, budget['budgets'], error, position, charge, initial, n, h, tangent)
        legacy_scale = min(1., scaled_cap/float(np.max(np.abs(dx))))
        legacy = audit_direction(*args, dx, legacy_scale, admit, trial)
        a = tangent*(scaled_cap*sqrt_v)
        vector, dual, count, peak = fit_box(a, b, rows, limit, dx.ravel()/scaled_cap, iterations)
        move = scaled_cap*vector.reshape(dx.shape)
        bounded = audit_direction(*args, move, 1., admit, trial)
        residual = b-a@vector
        allowed = np.minimum(absolute, .05*(amounts+error))
        duals = witnesses(a, b, rows, allowed, error, dual, residual, sqrt_v*original_image)
        witnesses_linear = sorted((gap, name) for gap,name,_,_ in duals)
        # Try all predetermined residual and regional witnesses so the
        # nonlinear certificate does not depend on selecting one snapshot.
        endpoint = []
        if not bounded['whole_policy_admissible']:
            for _, name, intercept, w in duals:
                support, knots = endpoint_support(position, charge, w, n, h, scaled_cap)
                endpoint.append((intercept-support, name, knots))
        linear_bound = witnesses_linear[-1] if witnesses_linear else None
        endpoint_bound = max(endpoint) if endpoint else None
        if bounded['linear_admissible']:
            require(linear_bound is None or linear_bound[0] <= 0., 'feasible trial contradicts linear certificate')
        if bounded['endpoint_policy_admissible']:
            require(endpoint_bound is None or endpoint_bound[0] <= 0., 'feasible trial contradicts endpoint certificate')
        expected = events[step-1]['status']
        replay = ('applied' if legacy['whole_policy_admissible'] else 'line-search-refusal'
                  if legacy['linear_admissible'] else 'pilot-refusal')
        result.append(dict(step=step, event=expected, legacy_replay=replay,
                           request_error=error, markers=len(charge), active=int(active.sum()),
                           legacy=legacy, box=bounded, optimizer_steps=count, peak_budget_ratio=peak,
                           linear_witness=linear_bound, endpoint_witness=endpoint_bound,
                           capped_tangent_gap_ratio=norm((b-sqrt_v*original_image*legacy_scale)[rows[3]])/amounts[3]))
        print(f'{case.name}/{n} step {step} archive={expected} replay={replay} '
              f'box_policy={bounded["whole_policy_admissible"]} peak={peak:.5g} '
              f'cert_linear={linear_bound} cert_endpoint={endpoint_bound}', flush=True)
    summary = Counter()
    for row in result:
        summary['snapshots'] += 1
        summary['legacy_replayed'] += row['event'] == row['legacy_replay']
        summary['box_linear_admitted'] += row['box']['linear_admissible']
        summary['box_entire_policy_admitted'] += row['box']['whole_policy_admissible']
        summary['new_box_entire_policy_admitted'] += (row['box']['whole_policy_admissible'] and row['event'] != 'applied')
        summary['linear_certified_impossible'] += row['linear_witness'] is not None and row['linear_witness'][0] > 0.
        summary['endpoint_certified_impossible'] += row['endpoint_witness'] is not None and row['endpoint_witness'][0] > 0.
    require(len(result) == len(STEPS), 'incomplete fixed sample set')
    return dict(case=str(case), mesh=n, budget_sha256=budget_hash,
                summary={name: int(value) for name, value in summary.items()}, snapshots=result,
                input_sha256={p.name: checksum(p) for p in [case/'run.log', centre_file, *marker_files]},
                efficacy='SKIPPED')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('budget', type=Path)
    parser.add_argument('admit', type=lambda p: Path(p).resolve())
    parser.add_argument('trial', type=lambda p: Path(p).resolve())
    parser.add_argument('output', type=Path)
    parser.add_argument('--iterations', type=int, default=600)
    args = parser.parse_args()
    require(args.iterations > 0, 'optimizer iterations must be positive')
    result = run(args.case, args.budget, args.admit, args.trial, args.iterations)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
