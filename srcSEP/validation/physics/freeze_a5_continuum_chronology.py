#!/usr/bin/env python3
"""Generate the independent W1/E1 candidate for the A5.9 fixture review.

Uses the analytic A2/A3 rates and finite-volume resistance of the planning
reference. No production generator, fitted engine output, or random stream
enters this deterministic problem. The output is a candidate until reviewed.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path

import a5_continuum_chronology_reference as ref
import numpy as np
import scipy
from scipy import sparse
from scipy.integrate import Radau


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def operators(bins, h, scheme, control):
    """Extract constant sparse matrices M_b for dy/dt = sum_b omega_b M_b rho.

    rho includes mass absorbed at both walls. omega_b = 32 W_b/a is the
    dimensionless magnetic energy. Each basis evaluation sends unit mass
    from exactly one node with unit omega in one bin. For the C1 arithmetic
    mean, the bin supplying a rate and the bin paying its work can differ.
    Keeping the reference's full RHS retains that distinction.
    """
    if scheme == 'FV':
        nodes, rhs, count = ref.build_fv_mf(bins, .25, .75, h)
    else:
        nodes, rhs, count = ref.build_lattice_mf(bins, .25, .75, h, control)
    size = len(nodes)
    quantum = bins.base.a / 32
    blocks = []
    for b in range(count):
        y = np.zeros(size + count)
        y[size + b] = quantum
        columns = []
        for j in range(size):
            y[j] = 1
            rates = rhs(0, y)
            rates[size:] /= quantum
            columns.append(rates)
            y[j] = 0
        blocks.append(sparse.csc_matrix(np.column_stack(columns)))
    return nodes, blocks


def history(bins, h, scheme, control, times, initial, split_at=None):
    nodes, blocks = operators(bins, h, scheme, control)
    size = len(nodes)
    y0 = np.zeros(size + len(blocks))
    y0[np.flatnonzero(nodes == .5).item()] = 1
    y0[size:] = initial

    def rhs(t, y):
        return sum(w * (m @ y[:size]) for w, m in zip(y[size:], blocks))

    def jac(t, y):
        # The exact derivative w.r.t. mass is sum omega_b M_b. The wave
        # columns are M_b rho. Supplying this sparse Jacobian makes the
        # stiff stopped-diffusion calculation practical on the finest grid.
        left = sum(w * m for w, m in zip(y[size:], blocks))
        right = np.column_stack([m @ y[:size] for m in blocks])
        return sparse.hstack((left, sparse.csc_matrix(right)), format='csc')

    # Save every accepted Radau endpoint. In the second solve the maximum
    # permitted step ends at the midpoint or endpoint of each first-solve
    # interval. Halving an inactive max_step cap would not measure time error.
    boundaries = times if split_at is None else split_at
    accepted = [0.]
    samples = []
    checkpoints = set(times)
    current = y0
    # The problem is autonomous. Integrate each prescribed interval on a
    # local clock to avoid the one-ulp remainder of adding small steps to a
    # large absolute epoch. Time cuts stay fixed at their serialized values.
    for start, target in zip([0., *boundaries[:-1]], boundaries):
        length = target-start
        solver = Radau(rhs, 0., current, length, jac=jac, rtol=1e-12, atol=2e-16,
                       first_step=length if split_at is not None else None)
        while solver.status == 'running':
            reason = solver.step()
            if solver.status == 'failed':
                raise ValueError(reason)
            accepted.append(target if solver.status=='finished' else start+solver.t)
        current = solver.y
        if target in checkpoints:
            samples.append(current.copy())
    if len(samples) != len(times):
        raise ValueError('missing physical observation time')
    rows = {}
    for t, y in enumerate(samples, 1):
        if abs(sum(y[:size])-1) > 6.1e-12 or min(y) < -6.1e-12:
            raise ValueError('mean-field mass or positivity check failed')
        if t == 1 and len(blocks) == 2:
            continue
        rows[f'stopped_t{t}'] = y[0]+y[size-1]
        for b, w in enumerate(y[size:]):
            rows[f'omega{b}_t{t}'] = w
    return rows, np.asarray(accepted)


def temporal_study(job):
    bins, level, scheme, control, times, initial = job
    coarse, accepted = history(bins, 1/level, scheme, control, times, initial)
    halves = np.column_stack((accepted[:-1]+np.diff(accepted)/2, accepted[1:])).ravel()
    if np.any(np.diff(halves)<=0):
        raise ValueError('unrepresentable reference time midpoint')
    fine, refined = history(bins, 1/level, scheme, control, times, initial, halves)
    return str(level), {'values':fine, 'steps':[len(accepted)-1, len(refined)-1],
                        'time_halving_absolute_change':{k:abs(fine[k]-coarse[k]) for k in fine}}


def derive():
    deck_path = Path(__file__).with_name('a5_shared_orbit_fixture.json')
    deck = json.loads(deck_path.read_text())
    c = deck['constants']
    if (c['mass_kg'], c['charge_C'], c['light_m_s'], c['permeability_H_m'],
        c['volume0_m3'], c['represented_protons']) != (
            ref.M_P, ref.Q_P, ref.C_L, ref.MU0, ref.VOL0, ref.W_REP):
        raise ValueError('SI constants differ from the independent orbit reference')
    ew, pw, _, gamma, speed = ref.orbit(*deck['parallel_perpendicular_kg_m_s'], 1,
                                         va=c['alfven0_m_s'])
    ks = ref.k_star(pw, gamma, c['B0_T'])
    times = deck['times_s']
    orbit = ref.OneBranch(ew, pw, gamma, speed, 7*ks)
    if (deck['start_pitch'], deck['stops_pitch'], deck['quantum_J']) != (
            .5, [.25,.75], orbit.a/32):
        raise ValueError('unsupported orbit deck')
    result = {'status':'candidate for independent review', 'times_s':times,
              'source_sha256':{p.name:digest(p) for p in
                               (Path(__file__), Path(ref.__file__), deck_path)},
              'numpy':np.__version__, 'scipy':scipy.__version__, 'fixtures':{}}
    for name, spec in deck['fixtures'].items():
        k = np.asarray(spec['k_edges_per_m'])
        edges = [ks/value for value in k[-2:0:-1]]
        if edges and (len(edges)!=1 or abs(edges[0]-.625)>np.spacing(.625)):
            raise ValueError('serialized E1 edge inconsistent with the 5/8 node')
        bins = ref.OneBranchBins(orbit, [.625] if edges else [], np.diff(k)[::-1])
        initial = np.asarray(spec['magnetic_J_in_increasing_k'][::-1])/deck['quantum_J']
        fixture = {}
        for scheme, levels, control in [('FV',(256,512,1024),None),
                                        ('lattice',(32,64,128,256),None),
                                        ('C1',(32,64,128,256),'C1')]:
            if control and name == 'W1':
                continue
            jobs = [(bins,level,scheme,control,times,initial) for level in levels]
            with ProcessPoolExecutor(max_workers=3) as pool:
                fixture[scheme] = dict(pool.map(temporal_study,jobs))
            print(name, scheme, 'temporal refinement complete', flush=True)
        extrap = {k:(4*v-fixture['FV']['512']['values'][k])/3 for k,v in
                  fixture['FV']['1024']['values'].items()}
        fixture['continuum'] = extrap
        for row in fixture['lattice'].values():
            # The contract rounds each absolute spatial error outwards at
            # three significant digits. Keep raw values for independent review.
            bounds = {}
            for k,v in row['values'].items():
                err = abs(v-extrap[k])
                unit = 10**(math.floor(math.log10(err))-2)
                bounds[k] = math.ceil(err/unit)*unit
            row['spatial_error_limits'] = bounds
        for scheme in ('lattice', 'C1'):
            if scheme not in fixture:
                continue
            previous = None
            for row in fixture[scheme].values():
                errors = {k:v-extrap[k] for k,v in row['values'].items()}
                row['signed_spatial_error'] = errors
                if previous is not None:
                    row['order_from_previous'] = {
                        k:math.log2(abs(previous[k]/e)) for k,e in errors.items()}
                previous = errors
        result['fixtures'][name] = fixture
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    record = derive()
    with args.output.open('x') as output:
        json.dump(record, output, indent=2, sort_keys=True, allow_nan=False)
        output.write('\n')
    print(digest(args.output), args.output)
