"""Independent centre-CIC range and endpoint audit for the periodic Gauss pilot.

The diagnostic differentiates the shape from the captured positions. It
does not consume the production Jacobian, its least-squares iterates or
its derivative routine. All field arrays have one entry per physical
centre. MPI rank files supply disjoint movable-marker degrees of freedom.
"""

import argparse
from collections import Counter
from itertools import product, zip_longest
import json
from pathlib import Path
import re

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import lsmr


STEPS = (1, 16, 32, 48, 64, 80, 96, 112, 128)
LAYERS = {'domain': (0, 16), 'left-bulk': (0, 5), 'left-flank': (5, 7),
          'central-gap': (7, 9), 'right-flank': (9, 11), 'right-bulk': (11, 16)}


def take(stream, dtype, count):
    values = np.fromfile(stream, dtype=dtype, count=count)
    if len(values) != count:
        raise ValueError(f'truncated snapshot in {stream.name}')
    return values


def read_centres(path, n, steps=STEPS):
    count = n**3
    with path.open('rb') as stream:
        for expected in steps:
            (step,) = take(stream, '=u8', 1)
            if step != expected:
                raise ValueError('centre snapshot step mismatch')
            b = take(stream, '=f8', count)
            image = take(stream, '=f8', count)
            mask = take(stream, 'u1', count)
            if not np.all(np.isin(mask, (0, 1))) or not np.all(np.isfinite([b, image])):
                raise ValueError('invalid centre state')
            yield b, image, mask.astype(bool)
        if stream.read(1):
            raise ValueError('unexpected extra centre data')


def read_markers(path, steps=STEPS):
    with path.open('rb') as stream:
        for expected in steps:
            step, count = take(stream, '=u8', 2)
            if step != expected:
                raise ValueError('marker snapshot step mismatch')
            data = take(stream, '=f8', 7*int(count)).reshape(-1, 7)
            if not np.all(np.isfinite(data)) or np.any(data[:, 3] == 0):
                raise ValueError('invalid marker state')
            yield data
        if stream.read(1):
            raise ValueError('unexpected extra marker data')


def basis(position, n, spacing):
    # The density grid is shifted by half a cell from the particle bins.
    # In each dimension q=x/h-1/2 identifies the two adjacent centres; the
    # upper endpoint uses the fractional part of q. Integer centre indices
    # wrap independently. x is the fastest index, exactly as in the receipt.
    centre_coordinate = position/spacing - 0.5
    base = np.floor(centre_coordinate).astype(int)
    fraction = centre_coordinate - base
    for bits in product((0, 1), repeat=3):
        indices = (base + bits) % n
        key = indices[:, 0] + n*(indices[:, 1] + n*indices[:, 2])
        factors = np.where(bits, fraction, 1-fraction)
        yield key, factors, np.asarray(bits)


def jacobian(position, charge, n, spacing, active):
    # Differentiating one hat replaces its factor by ±1/h. The transverse
    # hats stay evaluated at the captured positions. J maps physical marker
    # displacements to density, hence Q_p/V rather than bare species charge.
    # Strictly zero gradients and inactive rows contribute no columns.
    if np.any((position/spacing - 0.5) % 1 == 0):
        raise ValueError('a recorded tangent marker lies on a CIC knot')
    centre, dof, value = [], [], []
    for key, factors, bits in basis(position, n, spacing):
        for d in range(3):
            gradient = ((2*bits[d]-1)/spacing * factors[:, (d+1) % 3]
                        * factors[:, (d+2) % 3])
            keep = active[key] & (gradient != 0)
            centre.append(key[keep])
            dof.append(3*np.flatnonzero(keep) + d)
            value.append(charge[keep]*gradient[keep]/spacing**3)
    return sparse.coo_matrix((np.concatenate(value), (np.concatenate(centre), np.concatenate(dof))),
                             shape=(n**3, 3*len(position))).tocsr()


def deposit(position, charge, n, spacing):
    # Re-evaluate the full piecewise-linear shape at each endpoint. This is
    # also valid across a centre knot or periodic face. Stationary species
    # drop out of the after-minus-before density at fixed fields.
    rho = np.zeros(n**3)
    for key, factors, _ in basis(position, n, spacing):
        np.add.at(rho, key, charge*np.prod(factors, axis=1)/spacing**3)
    return rho


def fields(lines, tag):
    for line in lines:
        if line.startswith(tag + ' '):
            yield dict(re.findall(r'(\w+)=([^ ]+)', line))


def moment_rows(lines):
    """Read both species from the repeated ux, uy, uz and variance columns."""
    tag = 'FO_GAUSS_PILOT_MOMENTS '
    columns = ('ux', 'uy', 'uz', 'variance')
    expected = ['step', 'Rhalf', 'Rgamma', 's0_W', *columns, 's1_W', *columns]
    names = ['step', 'Rhalf', 'Rgamma', 's0_W', *('s0_'+c for c in columns),
             's1_W', *('s1_'+c for c in columns)]
    for line in lines:
        if line.startswith(tag):
            tokens = [token.split('=', 1) for token in line[len(tag):].split()]
            if any(len(item) != 2 for item in tokens) or [k for k, v in tokens] != expected:
                raise ValueError('incomplete or misordered species moment columns')
            values = [float(v) for k, v in tokens]
            if not np.isfinite(values).all():
                raise ValueError('nonfinite species moment or Gauss norm')
            yield dict(zip(names, values))


def history(lines):
    events = list(fields(lines, 'FO_GAUSS_EVENT'))
    counts = Counter(e['status'] for e in events)
    if [int(e['step']) for e in events] != list(range(1, 129)):
        raise ValueError('incomplete production exposure history')
    moments = [line for line in lines if line.startswith('FO_GAUSS_PILOT_MOMENTS ')]
    if len(moments) != 129:
        raise ValueError('incomplete moment history')
    admissions = [line for line in lines if line.startswith('FO_GAUSS_BUDGET ')]
    return events, moments, admissions, dict(counts)


def audit(path, archived_log):
    lines = (path/'run.log').read_text().splitlines()
    receipt, = fields(lines, 'FO_GAUSS_LINEAR_AUDIT_V1')
    n, ranks = int(receipt['mesh']), int(receipt['ranks'])
    spacing, cap = float(receipt['spacing']), float(receipt['cap'])
    if (n, ranks, spacing, cap) != (16, 4, 0.5, 1/64):
        raise ValueError('the audit contract is for the frozen 16³ taper')
    events, moments, admissions, counts = history(lines)
    old_events, old_moments, old_admissions, _ = history(archived_log.read_text().splitlines())
    # The capture is read-only. Compare the step ordering, applied/refused
    # decisions and moment stream to the independent run without the hook.
    same_decisions = [e['status'] for e in events] == [e['status'] for e in old_events]
    same_moments = moments == old_moments
    same_admissions = [x.split('decision=')[1] for x in admissions] == [x.split('decision=')[1] for x in old_admissions]
    rowsets = read_centres(path/'gauss-linear-centres.bin', n)
    particles = [read_markers(path/f'gauss-linear-markers-r{r}.bin') for r in range(ranks)]
    xindex = np.arange(n**3) % n
    rows = []
    norm = np.linalg.norm
    for step, centres, *owners in zip_longest(STEPS, rowsets, *particles):
        if step is None or centres is None or any(owner is None for owner in owners):
            raise ValueError('inconsistent centre and marker snapshot counts')
        requested, image, active = centres
        data = np.concatenate(owners)
        position, charge, dx = data[:, :3], data[:, 3], data[:, 4:]
        j = jacobian(position, charge, n, spacing, active)
        # Row ownership is independent of the numerical rank. Connections
        # reflect shared particle displacement degrees of freedom. A
        # component can have nonzero gradients but a conservation null mode
        # because each column sums to zero over that component.
        graph = j.copy()
        graph.data[:] = 1
        components, labels = connected_components((graph @ graph.T)[active][:, active], directed=False)
        b = np.where(active, requested, 0.)
        bnorm = norm(b)
        own_image = j @ dx.ravel()
        # Solve the projection independently with bidiagonalization rather
        # than the production CGLS normal residual iteration. Whiten the
        # columns using sqrt(V/|Q|) so both codes use the same displacement
        # metric. Orthogonal projection aims at the same column space.
        metric = np.repeat(np.sqrt(spacing**3/np.abs(charge)), 3)
        a = j.multiply(metric).tocsr()
        solver = lsmr(a, b, atol=1e-14, btol=1e-14, maxiter=8192)
        projected = a @ solver[0]
        residual = b - projected
        weights = np.bincount(labels)
        component_mean = (np.bincount(labels, weights=b[active])/weights)[labels]
        # A physical displacement cannot change net represented charge.
        # Removing unsupported centre rows can leave a nonzero signed mean
        # in the remaining request even when the request on the complete
        # periodic box has zero mean. Report that balance in charge units.
        component_mode_error = norm(residual[active] - component_mean)/bnorm
        # A captured direction is not authorized for movement here. Compute
        # the endpoint density hypothetically at the global 1/64-cell cap,
        # applying the original quadratic model only for comparison.
        fraction = np.max(np.abs(dx))/spacing
        scale = min(1., cap/fraction) if fraction else 1.
        nonlinear = (deposit(position + scale*dx, charge, n, spacing)
                     - deposit(position, charge, n, spacing))
        region_data = {}
        for name, (lo, hi) in LAYERS.items():
            in_region = (xindex >= lo) & (xindex < hi)
            rows_active = in_region & active
            # Summed 2-norm uses the same sqrt(cell volume) as admission.
            volume_scale = spacing**1.5
            region_data[name] = dict(
                active=int(np.sum(rows_active)), total=int(np.sum(in_region)),
                request=float(volume_scale*norm(b[rows_active])),
                projected=float(volume_scale*norm(projected[rows_active])),
                incompatible=float(volume_scale*norm(residual[rows_active])),
                excluded=float(volume_scale*norm(requested[in_region & ~active])),
                capped_redeposit_remainder=float(volume_scale*norm((nonlinear-scale*own_image)[rows_active])))
        rows.append(dict(step=step, status=events[step-1]['status'], markers=len(charge),
                         active=int(active.sum()), touched=int(np.count_nonzero(j.getnnz(axis=1))),
                         components=components, component_mean_relative=float(norm(component_mean)/bnorm),
                         component_mode_error=float(component_mode_error),
                         signed_active_request=float(spacing**3*np.sum(b)),
                         signed_excluded_request=float(spacing**3*np.sum(requested[~active])),
                         signed_full_request=float(spacing**3*np.sum(requested)),
                         unresolved_relative=float(norm(residual)/bnorm),
                         recorded_direction_error=float(norm(own_image-image)/bnorm),
                         independent_projection_error=float(norm(projected-image)/bnorm),
                         relative_normal_residual=float(norm(a.T@residual)/(bnorm*np.max(np.abs(a.data)))),
                         lsmr_termination=int(solver[1]), lsmr_iterations=int(solver[2]),
                         displacement_scale=scale, layers=region_data))
    numerical = (len(rows) == len(STEPS) and all(
        r['recorded_direction_error'] <= 1e-10 and r['independent_projection_error'] <= 1e-8
        and r['touched'] == r['active'] for r in rows))
    return dict(status='PASS' if numerical and same_decisions and same_moments and same_admissions else 'FAIL',
                production_status=counts, same_decisions=same_decisions, same_moments=same_moments,
                same_regional_decisions=same_admissions, snapshots=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('archived_log', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = audit(args.run, args.archived_log)
    with args.output.open('x') as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write('\n')
    return int(result['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
