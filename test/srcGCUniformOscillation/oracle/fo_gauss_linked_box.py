"""Score the fixed 16³ Q1 periodic Gauss OFF, legacy and regional linked pilot."""

import argparse
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

from fo_gauss_linear_audit import fields, moment_rows
from fo_gauss_support import REGIONS, checksum, json_file, require


BUDGET_SHA256 = '7c90c315280b5d6a732da093c1820266441a3b5895f2aca522b73d22b9ec54f4'
ARMS = ('off', 'legacy', 'box')
STEPS = 128


def one(lines, tag):
    item, = fields(lines, tag)
    return item


def number(row, key):
    value = float(row[key])
    require(math.isfinite(value), f'nonfinite {key}')
    return value


def trajectories(lines):
    rows = list(moment_rows(lines))
    require([r['step'] for r in rows] == list(range(STEPS+1)), 'missing or reordered physical steps')
    for row in rows:
        for s in ('s0', 's1'):
            require(abs(row[s+'_W']-24) <= 1e-11 and row[s+'_variance'] >= 0.,
                    'invalid represented species moments')
        require(min(row['Rhalf'], row['Rgamma']) >= 0., 'negative residual norm')
    return rows


def compare_series(a, b):
    """Signed final a-b differences and the maximum absolute difference over time."""
    require(len(a) == len(b) and [r['step'] for r in a] == [r['step'] for r in b],
            'misaligned trajectories')
    return {key: {'final_signed': a[-1][key]-b[-1][key],
                  'max_absolute': max(abs(x[key]-y[key]) for x, y in zip(a, b)),
                  'identical_steps': sum(x[key] == y[key] for x, y in zip(a, b))}
            for key in a[0] if key != 'step'}


def events_by_push(lines):
    """A completed moment row closes a physical step after all of its trial records."""
    tags = ('FO_GAUSS_BUDGET', 'FO_GAUSS_BOX', 'FO_GAUSS_TRIAL', 'FO_GAUSS_EVENT',
            'FO_GAUSS_PILOT_REQUEST')
    buckets = {tag: [] for tag in tags}
    step = -1
    for line in lines:
        tag = line.partition(' ')[0]
        if tag in buckets:
            buckets[tag].append(next(fields([line], tag)))
        if tag == 'FO_GAUSS_PILOT_MOMENTS':
            step += 1
            if step:
                yield step, buckets
            else:
                require(not any(buckets.values()), 'event before launch')
            buckets = {t: [] for t in tags}
    require(not any(buckets.values()), 'orphan event or trial')


def regional_decision(r, budget):
    # Review receives binary64 inputs then compares long-double enclosures.
    # Independent integer ratios determine whether casting the exact product
    # to long double rounded inward at the relative threshold.
    request, rem, e, u = (np.longdouble(number(r, k)) for k in
                           ('request', 'unsupported', 'request_error', 'unsupported_error'))
    require(min(request, rem, e, u) >= 0., 'negative norm or norm error')
    if max(request, rem, e, u) == 0.:
        return 1
    def bounds(value, err):
        if err == 0:
            return value, value
        return max(0., np.nextafter(value-err, -np.inf)), np.nextafter(value+err, np.inf)

    def allowance(value, upper):
        product = np.longdouble(.05)*value
        exact = Fraction(.05)*Fraction(*value.as_integer_ratio())
        rounded = Fraction(*product.as_integer_ratio())
        if (upper and rounded < exact) or (not upper and rounded > exact):
            product = np.nextafter(product, np.inf if upper else -np.inf)
        return min(budget, product)

    lo, hi = bounds(request, e)
    left, right = bounds(rem, u)
    if left > allowance(hi, True):
        return 2
    if lo > 0. and right <= allowance(lo, False):
        return 0
    return 3


def group_regions(rows, budgets, phase):
    require([r['region'] for r in rows] == list(REGIONS)
            and all(r['phase'] == phase for r in rows), 'missing or reordered regional material records')
    decisions = []
    for r in rows:
        name = r['region']
        lo, hi = REGIONS[name]
        require(0 <= int(r['active']) <= int(r['total']) == (hi-lo)*16**2,
                f'{name} centre count')
        require(number(r, 'excluded') >= 0., 'negative excluded norm')
        number(r, 'signed')
        decision = regional_decision(r, budgets[name])
        require(decision == int(r['decision']), f'{name} {phase} material decision differs')
        decisions.append(decision)
    require(sum(int(r['active']) for r in rows[1:]) == int(rows[0]['active']),
            'regional active counts disagree with domain')
    for k in ('request', 'unsupported', 'excluded'):
        require(math.isclose(math.hypot(*(number(r, k) for r in rows[1:])), number(rows[0], k),
                             rel_tol=1e-12, abs_tol=1e-18), f'partition of {k} norm')
    return decisions


def trial_decision(row, material):
    bounds = {}
    for k in ('actual', 'predicted', 'full'):
        text = row[k]
        require(text.startswith('[') and text.endswith(']'), 'malformed work enclosure')
        lo, hi = map(np.longdouble, text[1:-1].split(','))
        require(np.isfinite(lo) and np.isfinite(hi) and lo <= hi, 'invalid work enclosure')
        bounds[k] = (lo, hi)
    p, a, f = (bounds[k] for k in ('predicted', 'actual', 'full'))
    # This periodic fixture has no geometric obstruction; every trial emits
    # a fresh set of six actual endpoint records. A rejected line-search
    # attempt can have a negative full-change lower endpoint.
    if not material:
        verdict = 5
    elif p[0] <= 0.:
        verdict = 2
    elif np.nextafter(a[0]-np.nextafter(.25*p[1], np.inf), -np.inf) < 0.:
        verdict = 3
    elif f[1] < 0.:
        verdict = 4
    else:
        verdict = 0
    require(verdict == int(row['decision']), 'trial decision does not match work and material')
    if verdict == 0:
        require(a[0] > 0., 'committed work is unresolved')
    if p[0] > 0.:
        require(math.isclose(number(row, 'ratio'), (a[0]+a[1])/(p[0]+p[1]), rel_tol=1e-14),
                'reported work ratio disagrees with the enclosures')
    else:
        require(math.isnan(float(row['ratio'])), 'expected an undefined ratio at unresolved prediction')
    return verdict


def check_event(step, data, arm, budgets):
    request, = data['FO_GAUSS_PILOT_REQUEST']
    event, = data['FO_GAUSS_EVENT']
    require(int(request['event']) == int(event['step']) == step, 'misordered event callback')
    full, error = number(request, 'norm'), number(request, 'error')
    require(min(full, error) >= 0., 'negative full-request norm/error')
    base = {'step': step, 'resolved': full > error, 'full_request': full, 'request_error': error}
    # An empty active set can coexist with a resolvable complete-domain
    # request. Preserve it in the exposure denominator and require zero
    # commits, trials and regional decisions on these early returns.
    if event['status'] in ('no-request', 'no-active-request', 'initial-knot', 'unsupported-direction'):
        require(int(request['committed']) == number(event, 'scale') == 0
                and not data['FO_GAUSS_TRIAL'] and not data['FO_GAUSS_BUDGET'], 'spurious early-return trial')
        if event['status'] in ('no-request', 'no-active-request'):
            require((full > error) == (event['status'] == 'no-active-request'), 'incorrect empty-request label')
        if event['status'] == 'unsupported-direction':
            require(arm == 'box' and data['FO_GAUSS_BOX'] == [{'status': 'unsupported-zero-radius'}],
                    'unexplained proposal failure')
        else:
            require(not data['FO_GAUSS_BOX'], 'unexpected early-return proposal')
        return dict(base, status=event['status'], linear_decisions=[], endpoint_decisions=[],
                    trial_decisions=[], max_excluded={}, box=None)
    raw = data['FO_GAUSS_BUDGET']
    linear = raw[:len(REGIONS)]
    linear_decisions = group_regions(linear, budgets, 'linear')
    require(math.isclose(math.hypot(number(linear[0], 'request'), number(linear[0], 'excluded')),
                         full, rel_tol=1e-12), 'active and excluded requests disagree with full norm')
    box = data['FO_GAUSS_BOX']
    require(len(box) == int(arm == 'box'), 'missing or unexpected box proposal')
    if box:
        row = box[0]
        require(row['status'] == 'proposed' and number(row, 'cap') == 1/64
                and number(row, 'interior') == .98 and 1 <= int(row['iterations']) <= int(row['iteration_cap']) == 600
                and 0. <= number(row, 'peak_fraction') <= 1/64, 'invalid box direction')
        ratio = max(number(r, 'unsupported')/min(budgets[r['region']], .05*number(r, 'request'))
                    for r in linear)
        require(math.isclose(ratio, number(row, 'peak_budget_ratio'), rel_tol=1e-11, abs_tol=1e-14),
                'reported peak ratio differs from independent regional maximum')

    trials = data['FO_GAUSS_TRIAL']
    linear_ok = max(linear_decisions) <= 1
    require(len(raw) == (1+len(trials))*len(REGIONS) and 0 <= len(trials) <= 7
            and linear_ok == bool(trials), 'incomplete trial or region sequence')
    endpoints = []
    outcomes = []
    for i, trial in enumerate(trials):
        begin = (i+1)*len(REGIONS)
        group = raw[begin:begin+len(REGIONS)]
        regions = group_regions(group, budgets, 'endpoint')
        require(all(all(a[k] == b[k] for k in ('active', 'total', 'request', 'request_error', 'excluded', 'signed'))
                    for a, b in zip(group, linear)), 'endpoint changed the original region/request')
        outcomes.append(trial_decision(trial, max(regions) <= 1))
        s = number(trial, 's')
        require(0. < s <= 1. and s == math.ldexp(number(trials[0], 's'), -i),
                'incorrect trial scale sequence')
        if arm == 'box':
            require(number(trials[0], 's') == 1., 'bounded proposal unexpectedly scaled')
        endpoints.append(regions)
    accepted = bool(outcomes) and outcomes[-1] == 0
    require(0 not in outcomes[:-1] and (not trials or accepted or len(trials) == 7),
            'incorrect line search termination')
    status = 'applied' if accepted else 'line-search-refusal' if linear_ok else 'pilot-refusal'
    require(event['status'] == status and int(request['committed']) == int(accepted)
            and number(event, 'scale') == (number(trials[-1], 's') if accepted else 0.),
            'unjustified event outcome/commit')
    require(not accepted or full > error, 'unresolved request counted as a commit')
    return dict(base, status=status, linear_decisions=linear_decisions, endpoint_decisions=endpoints,
                trial_decisions=outcomes, max_excluded={r['region']: number(r, 'excluded') for r in linear},
                accepted_actual_lower=float(trials[-1]['actual'][1:].split(',')[0]) if accepted else None,
                accepted_work_ratio=number(trials[-1], 'ratio') if accepted else None,
                box=box[0] if box else None)


def score_arm(directory, arm, budgets):
    log = directory/'run.log'
    lines = log.read_text().splitlines()
    trace = trajectories(lines)
    pilot = one(lines, 'FO_GAUSS_PILOT_V1')
    refine = one(lines, 'FO_GAUSS_REFINEMENT')
    loading = one(lines, 'FO_GAUSS_PILOT_LOADING')
    solves = one(lines, 'FO_GAUSS_PILOT_SOLVES')
    config, = [json.loads(line.partition(' ')[2]) for line in lines if line.startswith('ECSIM_SOLVER_CONFIG_V1 ')]
    require((config['estimator'], config['unit_system'], config['dt'], config['theta'],
             config['full_orbit_mover']) == ('laboratory', 'NORM', .125, .5, 'Lapenta2017'),
            'unexpected linked field/mover configuration')
    require((pilot['arm'], pilot['phase'], pilot['species'], int(pilot['ranks']), int(pilot['steps'])) ==
            ('off' if arm == 'off' else 'on', 'phase2', 'electron', 4, STEPS), 'triplet configuration differs')
    require((refine['density'], int(refine['mesh']), number(refine, 'dt'), number(refine, 'duration'),
             number(refine, 'spacing'), number(refine, 'cadence')) == ('taper', 16, .125, 16., .5, .125)
            and (int(loading['axial_quadrature']), int(loading['block_cells'])) == (1, 8),
            'incorrect deck or loading')
    require(int(solves['solves']) == STEPS and int(solves['cap']) == 30 and number(solves, 'tolerance') == 1e-6
            and 0 <= number(solves, 'relative_residual') <= 1e-6 and int(solves['not_converged']) == int(solves['nonfinite']) == 0,
            'electric solve receipt failed')
    result = {'log_sha256': checksum(log), 'initial': trace[0], 'final': trace[-1], 'solves': solves,
              'configuration': config}
    if arm == 'off':
        require(all(not any(data.values()) for _, data in events_by_push(lines))
                and (pilot['exposure'], int(pilot['scheduled']), int(pilot['resolved']), int(pilot['commits']))
                == ('control', 0, 0, 0), 'OFF unexpectedly issued a correction')
        export = one(lines, 'FO_GAUSS_PILOT_CALIBRATION')
        require((number(export, 'eta'), number(export, 'gamma'), int(export['mesh']),
                 int(export['samples']), int(export['axial_quadrature'])) == (.5, .51, 16, STEPS+1, 1),
                'unexpected density export configuration')
        path = directory/'gauss-density-request.f64'
        data = np.fromfile(path, dtype='=f8').reshape(STEPS+1, 16**3)
        implied = .5**1.5 * np.linalg.norm(data, axis=1)*4*np.pi*.51/.5
        np.testing.assert_allclose(implied, [r['Rgamma'] for r in trace], rtol=1e-12, atol=1e-15)
        result.update(status='PASS', density_sha256=checksum(path))
        return result, trace

    cfg = one(lines, 'FO_GAUSS_CONFIG_V1')
    expected = {'cap': 1/64, 'eta': .5, 'gamma': .51, 'compatible': 1e-10, 'normal': 1e-14,
                'ratio': .25, 'halvings': 6, 'iterations': 1024, 'cadence': .125, 'abs_budget': budgets['domain']}
    require(all(number(cfg, k) == v for k, v in expected.items())
            and cfg['active'] == 'periodic' and cfg['compatibility'] == 'calibrated', 'changed correction policy')
    regions = list(fields(lines, 'FO_GAUSS_REGION'))
    require([r['name'] for r in regions] == list(REGIONS), 'incomplete region setup')
    for r in regions:
        lo, hi = REGIONS[r['name']]
        require(number(r, 'relative') == .05 and number(r, 'absolute') == budgets[r['name']]
                and r['first'] == f'{lo},0,0' and r['end'] == f'{hi},16,16', 'changed regional limits or ranges')

    events = [check_event(step, data, arm, budgets) for step, data in events_by_push(lines)]
    resolved = sum(e['resolved'] for e in events)
    counts = Counter(e['status'] for e in events)
    commits = counts['applied']
    met = resolved >= 32 and 2*commits >= resolved
    require(len(events) == STEPS and (int(pilot['scheduled']), int(pilot['resolved']), int(pilot['commits']),
            pilot['exposure']) == (STEPS, resolved, commits, 'met' if met else 'insufficient'),
            'exposure card mismatch')
    result.update(status='PASS' if met else 'SKIPPED', resolved=resolved, scheduled=STEPS, commits=commits,
                  outcomes=dict(counts), events=events,
                  regions={name: {'linear_nonadmissions': sum(e['linear_decisions'][i] > 1 for e in events if e['linear_decisions']),
                                  'endpoint_nonadmissions': sum(c[i] > 1 for e in events for c in e['endpoint_decisions']),
                                  'max_excluded': max((e['max_excluded'][name] for e in events if e['linear_decisions']),
                                                      default=None)} for i, name in enumerate(REGIONS)})
    return result, trace


def replay_controls(packet, archive, results, traces):
    controls = {}
    for arm, name in [('off', 'off-q1'), ('legacy', 'on-q1')]:
        path = archive/name/'run.log'
        lines = path.read_text().splitlines()
        paired = compare_series(traces[arm], trajectories(lines))
        details = {'archive_log_sha256': checksum(path), 'fresh_minus_archive': paired}
        if arm == 'off':
            prior = archive/name/'gauss-density-request.f64'
            details['archive_density_sha256'] = checksum(prior)
            details['density_bitwise_identical'] = checksum(prior) == results[arm]['density_sha256']
            shape = (STEPS+1, 16**3)
            archived = np.fromfile(prior, dtype='=f8').reshape(shape)
            fresh = np.fromfile(packet/arm/'gauss-density-request.f64', dtype='=f8').reshape(shape)
            delta = fresh-archived
            details['different_density_values'] = int(np.count_nonzero(delta))
            details['total_density_values'] = int(delta.size)
            details['max_density_difference'] = float(np.max(np.abs(delta)))
            details['max_density_difference_volume_norm'] = float(.5**1.5*np.linalg.norm(delta, axis=1).max())
        else:
            old = [str(e['status']) for e in fields(lines, 'FO_GAUSS_EVENT')]
            new = [e['status'] for e in results[arm]['events']]
            require(len(old) == STEPS, 'incomplete archived decisions')
            details['identical_event_decisions'] = sum(x == y for x, y in zip(old, new))
            old_regions = [(r['phase'], r['region'], int(r['decision'])) for r in fields(lines, 'FO_GAUSS_BUDGET')]
            fresh = (packet/arm/'run.log').read_text().splitlines()
            new_regions = [(r['phase'], r['region'], int(r['decision'])) for r in fields(fresh, 'FO_GAUSS_BUDGET')]
            details['regional_decision_sequence_identical'] = old_regions == new_regions
            details['archive_regional_decisions'] = len(old_regions)
        controls[arm] = details
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('packet', type=Path)
    parser.add_argument('archive', type=Path, help='prior fo-gauss-support n16 directory')
    parser.add_argument('output', type=Path, help='fresh path for JSON scores')
    args = parser.parse_args()
    path = args.archive/'frozen-budget.json'
    require(checksum(path) == BUDGET_SHA256, 'frozen allowance file differs')
    payload = json.loads(path.read_text())
    require(payload['relative_limit'] == .05 and payload['pilot_phase'] == 'phase2', 'budget scope')
    scores, traces = {}, {}
    executable = checksum(args.packet/'fixture/amps')
    deck = checksum(args.packet/'fixture/input/test/fo-application-screen-norm.input')
    for arm in ARMS:
        directory = args.packet/arm
        manifest = json.loads((directory/'manifest.json').read_text())
        execution = json.loads((directory/'execution.json').read_text())
        require(execution['returncode'] == 0 and manifest['budget_sha256'] == BUDGET_SHA256
                and manifest['executable_sha256'] == executable and manifest['deck_sha256'] == deck
                and manifest['overrides']['OMP_NUM_THREADS'] == '1', 'run or build identity mismatch')
        scores[arm], traces[arm] = score_arm(args.packet/arm, arm, payload['budgets'])
    require(traces['off'][0] == traces['legacy'][0] == traces['box'][0], 'different starting moments')
    require(scores['off']['configuration'] == scores['legacy']['configuration'] == scores['box']['configuration'],
            'field/mover configuration differs between arms')
    first = [scores[a]['events'][0] for a in ('legacy', 'box')]
    require(first[0]['full_request'] == first[1]['full_request'] and first[0]['request_error'] == first[1]['request_error'],
            'different first pushed state/request')
    paired = {a+'_minus_'+b: compare_series(traces[a], traces[b])
              for a, b in [('box', 'off'), ('legacy', 'off'), ('box', 'legacy')]}
    controls = replay_controls(args.packet, args.archive, scores, traces)
    json_file(args.output, {'budget_sha256': BUDGET_SHA256, 'absolute_density_budgets': payload['budgets'],
                            'executable_sha256': executable, 'deck_sha256': deck,
                            's0': 'electron', 's1': 'ion', 'arms': scores, 'paired': paired, 'controls': controls})
    for arm in ARMS:
        s = scores[arm]
        print(arm, s['status'], 'commits', s.get('commits', 0), 'Rgamma', s['final']['Rgamma'])


if __name__ == '__main__':
    main()
