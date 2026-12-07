"""Score paired ECSIM whole-step timings after numerical equivalence checks.

This scorer is for the frozen 32-step, moving, unfiltered full-orbit SW-1
packet. Run the byte tracer separately. Read the performance result only
after the independent field residual, particle moments and signed current
work meet their existing comparison budgets.
"""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import re

import numpy as np
from scipy.stats import t

from application_screen import moments, sha


STEPS = 32
WARMUP = 8
SOLVE_LIMIT = 1e-12
TEMPERATURE_DRIFT_LIMIT_PP = 1e-5
WORK_LIMIT_NORM = 1e-9
TARGET_SPEEDUP = .05
SMALL_REGRESSION = .02
ARMS = ('baseline', 'cached')


class NumericalMismatch(ValueError):
    """A complete physical comparison missed an existing gate."""


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(value):
    return isinstance(value, str) and re.fullmatch(r'[0-9a-f]{64}', value) is not None


def values(log, tag, nkeys, width, expected):
    records = {}
    for line in log:
        if not line.startswith(tag+' '):
            continue
        row = line.split()
        key = tuple(map(int, row[1:1+nkeys]))
        data = np.array(row[1+nkeys:], dtype=float)
        check(key not in records and len(data) == width and np.isfinite(data).all(), f'invalid {tag} record')
        records[key] = data
    check(records.keys() == set(expected), f'incomplete {tag} history')
    return records


def verify_profile_path(path, log, layout, plan):
    check(sha(path/'solver.in') == plan['solver_sha256'], 'different runtime solver input')
    # Read Linux affinity independently of the launcher's plan. A layout
    # specifies one hardware CPU per rank in global MPI rank order.
    for rank, slot in enumerate(layout['placement']):
        row = json.loads((path/f'rank-{rank}.json').read_text())
        check(row['rank'] == rank and len(row['cpus']) == 1
              and f"{row['host']}:{row['cpus'][0]}" == slot, 'different recorded rank binding')
    # Identical input files are insufficient if a driver silently ignores
    # the cap and restarts. Verify the settings AMPS actually applied.
    pattern = re.compile(r'ECSIM linear solver settings \(non-default\): Tol=([\deE+.-]+) \([^)]*\), '
                         r'MaxIterPerCall=(\d+) \([^)]*\), MaxRestarts=(\d+), '
                         r'Preconditioner=(\w+), ResidualPolicy=(\w+)')
    budgets = [match.groups() for line in log for match in pattern.finditer(line)]
    check(len(budgets) == 1 and float(budgets[0][0]) == SOLVE_LIMIT
          and budgets[0][1:] == ('200', '3', 'BlockJacobiMass', 'Error'),
          'missing or different applied linear solver settings')


def score_run(path, arm, layout, plan):
    manifest = json.loads((path/'run.json').read_text())
    check(manifest['returncode'] == 0 and manifest['mpi_tracing'] is False,
          'failed execution or active MPI tracer')
    check(manifest['binary_sha256'] == plan['executables'][arm], 'unexpected executable for timing arm')
    check(manifest['allocation'] == layout['allocation'] and manifest['placement'] == layout['placement'],
          'different allocation or rank-to-core placement')
    packet, stdout = path/'application-screen.params', path/'stdout.log'
    check(sha(packet) == plan['input_sha256'] and sha(stdout) == manifest['stdout_sha256'],
          'input or stdout hash differs from the frozen receipt')
    header = packet.read_text().partition('\n')[0].split()
    check(len(header) == 16 and header[:5] == ['AS_PERIODIC_1', 'moving', '45', '1', '32']
          and float(header[11]) == 0., 'expected the frozen unseeded moving SW-1 configuration')
    start, end = float(manifest['start']), float(manifest['end'])
    check(math.isfinite(start) and math.isfinite(end) and 0 < start < end, 'invalid launcher times')

    wanted = {'step':1, 'mesh_generation':1, 'estimator':plan['estimator'], 'magnetic_emf':'off',
              'gauss_correction':'off', 'theta':.5, 'corrCoeff':0, 'stencil':81,
              'full_orbit_mover':'Lapenta2017', 'mesh_type':'uniform', 'b_location':'center',
              'time_step_mode':'single-global', 'ecsim_assembly':'NEW', 'unit_system':'NORM',
              'relativistic_push':False, 'coupler':'off', 'spatial_filter':'off'}
    log = stdout.read_text().splitlines()
    if plan.get('campaign') in ('local-smoke', 'cluster-v1'):
        verify_profile_path(path, log, layout, plan)
    path_receipts = [json.loads(line.split(' ', 1)[1]) for line in log if line.startswith('ECSIM_SOLVER_CONFIG_V1 ')]
    check(len(path_receipts) == 1 and all(path_receipts[0].get(k) == v for k, v in wanted.items()),
          'missing or different production solver selection')
    check([line for line in log if line.startswith('SW1_ORBIT_MODEL ')] == ['SW1_ORBIT_MODEL Lapenta2017 0'],
          'missing full-orbit witness')
    check([line for line in log if line.startswith('APP_LOAD ')] == ['APP_LOAD 64 8192'], 'unexpected loading')
    check(values(log, 'APP_COMPLETE', 0, 1, [()])[()][0] == STEPS, 'unexpected timing horizon')
    setup = values(log, 'APP_SETUP', 0, 17, [()])[()]
    check(np.array_equal(setup[:5], [32, 32, 16, STEPS, len(layout['placement'])]), 'unexpected grid or rank count')
    indexed = [(i,) for i in range(1, STEPS+1)]
    solves = values(log, 'APP_SOLVE', 1, 6, indexed)
    residuals = values(log, 'APP_RESIDUAL', 1, 1, indexed)
    check(min(r[0] for r in residuals.values()) >= 0, 'negative independent residual')
    residual = max(r[0] for r in residuals.values())
    if residual > SOLVE_LIMIT:
        raise NumericalMismatch(f'independent solver residual {residual:.6g} exceeds {SOLVE_LIMIT:g}')
    for row in solves.values():
        check(row[0] >= 0 and row[1] >= 1 and row[2] >= 0 and row[3] >= 0 and row[4] >= 0,
              'invalid solver work and residual receipt')

    states = values(log, 'APP_MOMENTS', 2, 15, [(i, s) for i in range(STEPS+1) for s in (0, 1)])
    work = values(log, 'ECSIM_COMOVING_WORK', 1, 2, indexed)
    timing = values(log, 'APP_PROFILE_STEP_V1', 1, 1, indexed)
    startup = float(values(log, 'APP_PROFILE_SETUP_V1', 0, 1, [()])[()][0])
    check(0 < startup <= end-start and all(0 < x[0] <= end-start for x in timing.values()),
          'reported interval outside the launcher wall time')

    # Compute temperatures from represented weights and velocity covariance
    # in the imposed 45-degree guide field using the existing SW-1 moment
    # routine. Compare the histories as a fraction of the initial species
    # temperatures and of the nonzero prescribed wind speed, converted to
    # percentage points. Check signed instantaneous and cumulative work too.
    axis = np.array([1., 0., 1.])/math.sqrt(2.)
    drift, temperatures = [], []
    for species in (0, 1):
        mass = setup[12+species]
        count = 32*32*16*64
        check(mass > 0 and setup[14] > 0, 'invalid species mass or moving reference speed')
        check(all(states[(i, species)][0] == count and states[(i, species)][1] > 0
                  for i in range(STEPS+1)), 'invalid represented particle history')
        velocity, thermal = map(np.asarray, zip(*(moments(states[(i, species)], axis, mass, False)
                                                  for i in range(STEPS+1))))
        check(np.isfinite(velocity).all() and np.isfinite(thermal).all() and np.all(thermal > 0.),
              'invalid full-orbit moment covariance')
        drift.append((velocity-velocity[0])*100/setup[14])
        temperatures.append((thermal/thermal[0]-1.)*100)
    return dict(interval=(start, end), solver=path_receipts[0], setup=setup,
                initial=[states[(0, s)] for s in (0, 1)], drift=np.asarray(drift),
                temperature=np.asarray(temperatures), work=np.array([work[k] for k in indexed]),
                max_residual=residual, seconds=sum(timing[(i,)][0] for i in range(WARMUP+1, STEPS+1)))


def compare(baseline, cached):
    check(baseline['solver'] == cached['solver'] and np.array_equal(baseline['setup'], cached['setup']),
          'paired launches changed the assembled solver or setup')
    check(np.array_equal(baseline['initial'], cached['initial']), 'paired launches have different initial moments')
    temperature = float(np.max(np.abs(baseline['temperature']-cached['temperature'])))
    drift = float(np.max(np.linalg.norm(baseline['drift']-cached['drift'], axis=-1)))
    work = float(np.max(np.abs(baseline['work']-cached['work'])))
    if max(temperature, drift) > TEMPERATURE_DRIFT_LIMIT_PP or work > WORK_LIMIT_NORM:
        raise NumericalMismatch(f'paired histories differ: temperature {temperature:.6g} pp, '
                                f'drift {drift:.6g} pp, signed work {work:.6g} NORM')
    return dict(temperature_pp=temperature, drift_pp=drift, work_norm=work,
                max_residual=max(baseline['max_residual'], cached['max_residual']))


def score_local_smoke(root):
    """Check one real AB pair from a shared local workstation.

    The launch and physical receipts meet the same requirements as one
    pair in a qualification campaign. There is no independent replication
    or exclusive allocation, so even clean receipts yield no speedup.
    """
    plan = json.loads((root/'plan.json').read_text())
    keys = plan['executables']
    layout = plan['layout']
    check(plan.get('campaign') == 'local-smoke' and plan.get('pairs') == 1,
          'expected a local-smoke plan with one pair')
    check(set(keys) == set(ARMS) and all(digest(x) for x in keys.values())
          and len(set(keys.values())) == 2 and digest(plan['input_sha256'])
          and digest(plan['solver_sha256']), 'unfrozen executable or input identity')
    check(plan['estimator'] in ('local-smoothed', 'support-normalized'), 'unsupported timed estimator')
    placement = layout['placement']
    check(layout['allocation'] and isinstance(placement, list) and placement
          and all(isinstance(core, str) and core for core in placement) and len(set(placement)) == len(placement),
          'invalid frozen allocation or placement')

    baseline, cached = (score_run(root/arm, arm, layout, plan) for arm in ARMS)
    check(baseline['interval'][1] <= cached['interval'][0], 'overlapping arms or incorrect AB execution order')
    result = compare(baseline, cached)
    return dict(status='PASS', numerical_checks='PASS', numerical=result,
                profile_records_per_arm=STEPS, performance_status='SKIPPED')


def interval(pairs):
    # Compute one fractional time saving per pair of launches, neither a
    # ratio of unrelated batch means nor a confidence interval over timesteps
    # from the same trajectory. Student t uses independent matched pairs as
    # the experimental units. A bound overlapping a gate is inconclusive.
    savings = np.asarray([1-cached/base for base, cached in pairs])
    mean = float(np.mean(savings))
    half = float(t.ppf(.95, len(pairs)-1)*np.std(savings, ddof=1)/np.sqrt(len(pairs)))
    return dict(mean_fraction=mean, lower95=mean-half, upper95=mean+half, paired_fractions=savings.tolist())


def score(root):
    plan = json.loads((root/'plan.json').read_text())
    check(plan.get('campaign') != 'local-smoke', 'local receipt pairs require --local-smoke')
    if plan.get('campaign') == 'cluster-v1':
        check(digest(plan.get('solver_sha256')), 'unfrozen runtime solver input')
    keys = plan['executables']
    check(set(keys) == set(ARMS) and all(digest(x) for x in keys.values())
          and len(set(keys.values())) == 2 and digest(plan['input_sha256']), 'unfrozen executable or input identity')
    check(plan['estimator'] in ('local-smoothed', 'support-normalized'), 'unsupported timed estimator')
    check(set(plan['layouts']) == {'target', 'small'}, 'target and small-layout runs are required')
    pairs_count = plan['pairs']
    check(type(pairs_count) is int and pairs_count >= 5, 'at least five matched pairs are required')

    numerical, raw, by_allocation = {}, {}, defaultdict(list)
    for name, layout in plan['layouts'].items():
        placement = layout['placement']
        check(layout['allocation'] and isinstance(placement, list) and placement
              and all(isinstance(core, str) and core for core in placement) and len(set(placement)) == len(placement),
              'invalid frozen allocation or placement')
        raw[name], numerical[name] = [], []
        first_baseline = None
        for pair in range(1, pairs_count+1):
            path = root/name/f'pair-{pair:02d}'
            ordered = ARMS if pair % 2 else ARMS[::-1]
            runs = {arm: score_run(path/arm, arm, layout, plan) for arm in ordered}
            first, last = (runs[arm]['interval'] for arm in ordered)
            check(first[1] <= last[0], 'overlapping arms or incorrect AB/BA execution order')
            # Reject nominally independent test arms that overlap elsewhere
            # on the same allocation. Otherwise rank maxima can measure
            # contention from another run in the campaign.
            by_allocation[layout['allocation']].extend((first, last))
            numerical[name].append(compare(*[runs[arm] for arm in ARMS]))
            baseline = runs['baseline']
            if first_baseline is None:
                first_baseline = baseline
            else:
                compare(first_baseline, baseline)
            raw[name].append(tuple(runs[arm]['seconds'] for arm in ARMS))
    for spans in by_allocation.values():
        spans.sort()
        check(all(a[1] <= b[0] for a, b in zip(spans, spans[1:])), 'overlapping timing runs on one allocation')

    # This is the first call that computes a benefit. A failed or incomplete
    # physical gate above produces no speedup or partial promotion result.
    bounds = {k: interval(raw[k]) for k in ('target', 'small')}
    target, small = bounds['target'], bounds['small']
    gate = ('FAIL' if target['upper95'] <= TARGET_SPEEDUP or small['upper95'] < -SMALL_REGRESSION
            else 'PASS' if target['lower95'] > TARGET_SPEEDUP and small['lower95'] >= -SMALL_REGRESSION
            else 'INCONCLUSIVE')
    return dict(status=gate, numerical_checks='PASS', numerical=numerical, timing=bounds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--local-smoke', action='store_true', help='validate one recorded AB pair without scoring speedup')
    args = parser.parse_args()
    try:
        result = score_local_smoke(args.campaign) if args.local_smoke else score(args.campaign)
    except NumericalMismatch as error:
        result = dict(status='FAIL', numerical_checks='FAIL', reason=str(error))
    except (OSError, ValueError, KeyError, TypeError) as error:
        result = dict(status='ERROR', reason=str(error))
    with args.output.open('x') as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write('\n')
    return {'PASS':0, 'FAIL':1, 'ERROR':2, 'INCONCLUSIVE':3}[result['status']]


if __name__ == '__main__':
    raise SystemExit(main())
