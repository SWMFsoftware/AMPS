"""Construct and verify a displacement on the archived step-99 periodic taper.

The linked regional optimizer stopped just outside the left-bulk allowance.
This offline calculation tests existence on that same state. The proposed
endpoint never replaces a committed particle or changes the physical run.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import lsmr

from fo_gauss_bounded import (NAMES, REQUEST_BUDGET_SHA256, audit_direction,
                              norm, require)
from fo_gauss_linear_audit import (LAYERS, deposit, fields, history, jacobian,
                                   read_centres, read_markers)
from fo_gauss_linked_direction_audit import budgets_and_scales
from fo_gauss_support import checksum


def solve(case, budget_file, admit, trial, move_file):
    step = 99
    lines = (case / 'run.log').read_text().splitlines()
    mesh, = fields(lines, 'FO_GAUSS_LINEAR_AUDIT_V1')
    setup, = fields(lines, 'FO_GAUSS_CONFIG_V1')
    n, ranks, h, cap = int(mesh['mesh']), int(mesh['ranks']), float(mesh['spacing']), float(mesh['cap'])
    require((n, ranks, h, cap) == (16, 4, .5, 1/64) and setup['active'] == 'periodic'
            and setup['compatibility'] == 'calibrated' and setup['body'] == 'none',
            'requires the four-rank calibrated 16-cubed periodic taper')
    require(tuple(float(setup[k]) for k in ('eta', 'gamma', 'ratio', 'halvings', 'cap'))
            == (.5, .51, .25, 6, cap), 'receipt differs from the production policy replay')
    events, _, _, _ = history(lines)
    ledger, trial_scales = budgets_and_scales(lines)
    linked = ledger[step]
    require(events[step-1]['status'] == 'pilot-refusal' and not trial_scales[step]
            and [(r['phase'], r['region']) for r in linked] == [('linear', k) for k in LAYERS],
            'wrong event or missing linked admissions')
    receipt, = [r for r in fields(lines, 'FO_GAUSS_PILOT_REQUEST') if int(r['event']) == step]
    error = float(receipt['error'])
    budget = json.loads(budget_file.read_text())
    budgets = budget['budgets']
    require(checksum(budget_file) == REQUEST_BUDGET_SHA256 and budget['relative_limit'] == .05
            and {r['name']: (float(r['absolute']), float(r['relative']))
                 for r in fields(lines, 'FO_GAUSS_REGION')} == {k: (v, .05) for k,v in budgets.items()},
            'frozen or applied regional budgets differ')
    centre_file = case / 'gauss-99-centres.bin'
    owner_files = [case / f'gauss-99-markers-r{rank}.bin' for rank in range(ranks)]
    (raw, original_image, active), = read_centres(centre_file, n, (step,))
    owners = []
    for path in owner_files:
        local, = read_markers(path, (step,))
        owners.append(local)
    records = np.concatenate(owners)
    x, q, returned = records[:, :3], records[:, 3], records[:, 4:]
    require(len(q) == 3584 and np.all(q < 0) and active.sum() == 3840 and error > 0,
            'unexpected marker or row population')
    require(np.max(np.abs(returned)) <= h*cap, 'captured direction exceeded the linked cap')

    # sqrt(V) folds the physical volume element into the Euclidean norm. The
    # full request (including inactive rows) remains the objective for the
    # full-domain descent check. The tangent rows are those touched by at
    # least one derivative of a movable marker at its original position.
    sqrt_v = h**1.5
    request = sqrt_v*raw
    b = np.where(active, request, 0.)
    computed_j = jacobian(x, q, n, h, np.ones(n**3, dtype=bool))
    require(np.array_equal(computed_j.getnnz(axis=1) != 0, active), 'support mismatch')
    require(abs(norm(request)-float(receipt['norm'])) <= error, 'wrong physical request')
    image_error = norm(sqrt_v*(computed_j@returned.ravel()-original_image))
    require(image_error <= 1e-10*norm(b), 'wrong captured direction or tangent')
    ix = np.arange(n**3) % n
    rows = [active & (lo <= ix) & (ix < hi) for lo, hi in LAYERS.values()]
    radii = np.array([min(budgets[k], .05*norm(b[r])) for k,r in zip(LAYERS, rows)])
    counts = np.array([r.sum() for r in rows])
    require(np.array_equal(np.sum(rows[1:], axis=0), active) and np.all(radii > 0),
            'layers must partition the nonempty active request')
    args = (request, b, rows, budgets, error, x, q, deposit(x, q, n, h), n, h, computed_j)
    original = audit_direction(*args, returned, 1., admit, trial)
    for ref, rec in zip(linked, original['linear_regions']):
        require(NAMES[int(ref['decision'])] == rec['decision'] and
                abs(float(ref['unsupported'])-rec['remainder']) <= rec['error_bound'],
                'could not reproduce original linear admission')
    require([r['region'] for r in original['linear_regions'] if r['decision'] == 'refuse']
            == ['left-bulk'], 'expected one resolved left-bulk refusal')

    # Each column of the CIC derivative sums to zero (partition of unity).
    # A candidate residual e must therefore retain the signed active request.
    # A constant on layer r has the smallest volume norm for a given layer
    # integral. Set e_i = f R_r/sqrt(N_r) so every disjoint layer uses the
    # same fraction |f| of its ceiling. Check the overlapping domain as an
    # independent constraint. This construction is only a choice of target
    # for finding a direction; all policy checks below score the ORIGINAL b.
    fraction = float(np.sum(b, dtype=np.longdouble))/(radii[1:] @ np.sqrt(counts[1:]))
    residual = np.zeros_like(b)
    for take, radius, count in zip(rows[1:], radii[1:], counts[1:]):
        residual[take] = fraction*radius/np.sqrt(count)
    desired = b-residual

    # Find a physical displacement whose derivative is the desired
    # zero-integral image. Whitening gives the inherited represented-charge
    # displacement metric. A small solver residual alone proves neither
    # feasibility at the h/64 cap nor a valid finite move across CIC knots.
    # Evaluate the production tests below with separately re-deposited charge.
    metric = np.repeat(np.sqrt(h**3/np.abs(q)), 3)
    a = computed_j.multiply(sqrt_v*metric).tocsr()
    fit = lsmr(a, desired, atol=1e-14, btol=1e-14, maxiter=8192)
    dx = (metric*fit[0]).reshape(-1, 3)
    witness = audit_direction(*args, dx, 1., admit, trial)
    reverse = audit_direction(*args, -dx, 1., admit, trial)
    within_cap = bool(np.max(np.abs(dx)) <= cap*h)
    genuine = (within_cap and witness['whole_policy_admissible']
               and witness['search'][-1]['full'][0] > 0.)
    primary = (genuine and witness['search'][-1]['scale'] == 1.
               and not reverse['whole_policy_admissible'])
    result = dict(status='PASS' if primary else 'FAIL', step=step,
                  existence='demonstrated' if genuine else 'undetermined',
                  linked_event=events[step-1]['status'], charge_units='Gaussian NORM',
                  rank_particle_counts=[len(owner) for owner in owners],
                  max_displacement_over_h=float(np.max(np.abs(dx)))/h,
                  component_cap_over_h=cap, inside_cap=within_cap,
                  signed_active_charge=sqrt_v*float(np.sum(b, dtype=np.longdouble)),
                  assigned_signed_fraction_of_layer_allowances=fraction,
                  assigned_fraction_of_domain_allowance=norm(residual)/radii[0],
                  lsmr_iterations=int(fit[2]), lsmr_code=int(fit[1]),
                  target_image_error=norm(a@fit[0]-desired),
                  original_image_error=image_error, declared_radii=dict(zip(LAYERS, radii)),
                  original=original, witness=witness, reversed_witness=reverse,
                  packet_sha256={p.name: checksum(p) for p in
                                 (centre_file, *owner_files, case/'run.log', budget_file, admit, trial)})
    # The captured files enumerate unique owners in MPI-rank order. Saving the
    # offsets and ordering ties this candidate unambiguously to those files,
    # even when a reader has a different MPI layout or BLAS implementation.
    with move_file.open('xb') as stream:
        np.savez_compressed(stream, delta_x=dx, owner_offsets=np.cumsum([0]+result['rank_particle_counts']),
                            target_residual_sqrtV=residual)
    result['witness_sha256'] = checksum(move_file)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('case', 'budget', 'admit', 'trial', 'move_file', 'output'):
        parser.add_argument(name, type=lambda p: Path(p).resolve())
    a = parser.parse_args()
    result = solve(a.case, a.budget, a.admit, a.trial, a.move_file)
    with a.output.open('x') as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write('\n')
    print(result['status'], result['existence'], 'max |dx|/h', result['max_displacement_over_h'])
    return int(result['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
