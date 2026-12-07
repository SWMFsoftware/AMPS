"""Constrained reference for a fixed, offline 2:1 Maxwell interface.

Use the original periodized AMPS leaf geometry and divergence maps. Enforce
both discrete identities by an energy-metric projection of the composite
curl. The resulting reference can be dense. This study does not dispatch
AMPS onto a coarse-fine field update or qualify a particle interface.
"""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from fo_amr_maxwell_operators import (ARITHMETIC_LIMIT, CORNERS, FINE_WIDTH, TILES,
                                     assemble, corners, leaves, maxabs)


def row_basis(constraint):
    # Using a Gram-matrix inverse would square the condition number. SVD
    # gives an orthonormal basis of the constraint row space and discards
    # only singular values within the arithmetic rank threshold. Preserve
    # both sides of the singular-value gap for verification in the report.
    _, values, vh = linalg.svd(constraint.toarray(), full_matrices=False, check_finite=True)
    cutoff = 8*np.finfo(float).eps*max(constraint.shape)*values[0]
    keep = values > cutoff
    return vh[keep], dict(rank=int(np.count_nonzero(keep)), cutoff=float(cutoff),
                          min_retained=float(values[keep][-1]), max_discarded=maxabs(values[~keep]))


def interface_axes(point, levels):
    # A node touches a directional level jump when one pair of its
    # adjacent finest voxels differs across the named coordinate plane.
    # Wrap each voxel independently to match the periodic matrix model.
    point = np.asarray(point)
    grid = levels.reshape((TILES,)*3)
    axes = set()
    for axis in range(3):
        other = [d for d in range(3) if d != axis]
        for a, b in product((-1, 0), repeat=2):
            high = point.copy()
            high[other] += (a, b)
            low = high.copy()
            low[axis] -= 1
            if grid[tuple((high % TILES)[::-1])] != grid[tuple((low % TILES)[::-1])]:
                axes.add(axis)
    return axes


def group_defects(entries, categories, positions):
    witness = {}
    maxima = np.max(np.abs(entries), axis=1)
    for label in ('away-from-interface', 'face', 'edge', 'corner'):
        rows = np.flatnonzero(categories == label)
        if not len(rows):
            continue
        peak = rows[np.argmax(maxima[rows])]
        witness[label] = dict(rows=int(len(rows)),
                              affected=int(np.count_nonzero(maxima[rows] > ARITHMETIC_LIMIT)),
                              largest=float(maxima[peak]), position_tiles=positions[peak].tolist())
    return witness


def classify(cells, vertices, levels):
    # D_B rows are at independent vertices. D_E rows belong to leaves;
    # classify a leaf by the union of jump normals touching its corners.
    # A row categorized as away can still see an interface through its
    # wider two-operator stencil. The counts make that distinction visible.
    names = ('away-from-interface', 'face', 'edge', 'corner')
    axes = {tuple(point): interface_axes(point, levels) for cell in cells for point in corners(cell)}
    node = [names[len(axes[tuple(point)])] for point in vertices]
    leaf = [names[len(set().union(*(axes[p] for p in corners(cell))))] for cell in cells]
    return np.asarray(node), np.asarray(leaf)


def actions(c, model):
    # Ampere is always rederived as the weighted transpose of the tested
    # Faraday matrix. A separate approximate Ampere correction would lose
    # cancellation of electric and magnetic vacuum work.
    ampere = c.T*model.vb[None, :]/model.ge[:, None]
    b_identity, e_identity = model.db @ c, model.de @ ampere
    rng = np.random.default_rng(2419)
    e, b = rng.uniform(-1., 1., c.shape[1]), rng.uniform(-1., 1., c.shape[0])
    work = float(np.dot(model.vb*(c@e), b)-np.dot(model.ge*e, ampere@b))
    const = []
    for component in np.eye(3):
        const.extend((maxabs(c@np.repeat(component, c.shape[1]//3)),
                      maxabs(ampere@np.repeat(component, c.shape[0]//3))))
    return dict(magnetic_identity=maxabs(b_identity), electric_identity=maxabs(e_identity),
                work_defect=abs(work), constant_field_defect=max(const)), b_identity, e_identity


def smooth_witness(base, projected, model, cells):
    # These analytic transverse vacuum fields probe the size of the change
    # on resolved modes. Their continuum curl is sampled at the actual leaf
    # centres. The errors include native sampling dispersion and are a
    # consistency diagnostic, not a reflected-wave amplitude or a gate.
    x = FINE_WIDTH*model.independent
    y = FINE_WIDTH*(np.asarray([p for p, _ in cells])+0.5*np.asarray([w for _, w in cells])[:, None])
    answer = []
    for mode in ((1, 0, 0), (2, 1, 1)):
        k = 2*np.pi/(FINE_WIDTH*TILES)*np.asarray(mode)
        polarization = np.cross(k, [0., 0., 1.])
        polarization /= np.linalg.norm(polarization)
        e = (polarization[:, None]*np.sin(x@k)[None, :]).ravel()
        target = (np.cross(k, polarization)[:, None]*np.cos(y@k)[None, :]).ravel()
        denom = np.linalg.norm(np.sqrt(model.vb)*target)
        original, updated = base@e, projected@e
        answer.append(dict(mode=mode,
                           baseline_relative_error=float(np.linalg.norm(np.sqrt(model.vb)*(original-target))/denom),
                           projected_relative_error=float(np.linalg.norm(np.sqrt(model.vb)*(updated-target))/denom),
                           relative_curl_change=float(np.linalg.norm(np.sqrt(model.vb)*(updated-original))/denom)))
    return answer


def locality(projected, base, electric, magnetic):
    # Truncation is a diagnostic for a proposed sparse implementation. Two
    # coarse cells correspond to four finest-tile lengths. Keep the periodic
    # Chebyshev radius fixed before examining the correction. Compare the
    # full matrix against the same matrix with only its distant *changes*
    # removed; baseline couplings are untouched.
    difference = projected-base
    truncated = projected.copy()
    entries = beyond = 0
    max_far = 0.
    for i, point in enumerate(magnetic):
        distances = np.max(np.abs((electric-point+TILES/2.) % TILES-TILES/2.), axis=1)
        far = np.tile(distances > 4., 3)
        for offset in (0, len(magnetic), 2*len(magnetic)):
            row = i+offset
            mask = np.abs(difference[row]) > ARITHMETIC_LIMIT
            entries += int(np.count_nonzero(mask))
            beyond += int(np.count_nonzero(mask & far))
            max_far = max(max_far, maxabs(difference[row, far]))
            truncated[row, far] = base[row, far]
    return truncated, dict(radius_tiles=4, changed_entries=entries, changed_beyond_radius=beyond,
                           largest_distant_change=max_far, base_entries=int(np.count_nonzero(base)),
                           corrected_entries=int(np.count_nonzero(np.abs(projected) > ARITHMETIC_LIMIT)))


def evaluate(levels, refined):
    cells = leaves(levels)
    model = assemble(cells)
    old = model.faraday.toarray()
    e_scale, b_scale = np.sqrt(model.ge), np.sqrt(model.vb)

    # Write e_hat = G_E^(1/2) e and b_hat = V_B^(1/2) b so Euclidean work
    # in transformed variables is physical discrete field work. Then the
    # two homogeneous divergence constraints act through
    # L_E = D_E G_E^(-1/2) and L_B = D_B V_B^(-1/2).
    # With Pi = I - Q^T Q, where Q spans the constraint row space,
    # C_hat' = Pi_B C_hat Pi_E is the Frobenius-nearest admissible matrix
    # to C_hat in those energy coordinates. This sets D_B C'=0 and also
    # D_E A'=0 when Ampere uses the weighted adjoint of the *same* C'.
    qb, rank_b = row_basis(model.db @ sparse.diags(1/b_scale))
    qe, rank_e = row_basis(model.de @ sparse.diags(1/e_scale))
    whitened = b_scale[:, None]*old/e_scale[None, :]
    left = whitened-qb.T@(qb@whitened)
    combined = left-(left@qe.T)@qe
    scale_back = e_scale[None, :]/b_scale[:, None]
    corrected = combined*scale_back
    baseline, old_b, old_e = actions(old, model)
    certified, new_b, new_e = actions(corrected, model)
    result = dict(baseline=baseline, two_sided=certified, uniform_matrix_change=maxabs(corrected-old),
                  constraint_ranks=dict(magnetic=rank_b, electric=rank_e))
    if refined:
        left_only, _, _ = actions(left*scale_back, model)
        node_type, leaf_type = classify(cells, model.independent, levels)
        locations = np.asarray([p for p, _ in cells])
        magnetic = locations+0.5*np.asarray([w for _, w in cells])[:, None]
        short, nonlocality = locality(corrected, old, model.independent, magnetic)
        limited, _, _ = actions(short, model)
        result.update(magnetic_only=left_only, truncated=limited, locality=nonlocality,
                      original_localization=dict(magnetic=group_defects(old_b, node_type, model.independent),
                                                 electric=group_defects(old_e, leaf_type, locations)),
                      projected_localization=dict(magnetic=group_defects(new_b, node_type, model.independent),
                                                  electric=group_defects(new_e, leaf_type, locations)),
                      smooth_field_diagnostics=smooth_witness(old, corrected, model, cells))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('one_rank_map', type=Path)
    parser.add_argument('four_rank_map', type=Path)
    parser.add_argument('output', type=Path)
    arguments = parser.parse_args()
    maps = [np.loadtxt(file, dtype=int) for file in (arguments.one_rank_map, arguments.four_rank_map)]
    if not np.array_equal(*maps) or maps[0].size != TILES**3 or len(np.unique(maps[0])) != 2:
        raise ValueError('inconsistent one/four-rank 2:1 topology')
    uniform = evaluate(np.ones_like(maps[0]), refined=False)
    refined = evaluate(maps[0], refined=True)
    passed = (uniform['uniform_matrix_change'] <= ARITHMETIC_LIMIT
              and all(v <= ARITHMETIC_LIMIT for r in (uniform, refined) for v in r['two_sided'].values())
              and refined['magnetic_only']['magnetic_identity'] <= ARITHMETIC_LIMIT
              and refined['magnetic_only']['electric_identity'] > ARITHMETIC_LIMIT
              and refined['locality']['changed_beyond_radius'] > 0)
    result = dict(status='PASS' if passed else 'FAIL', scope='offline projected reference',
                  linked_amr='SKIPPED', uniform=uniform, refined=refined)
    with arguments.output.open('x') as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write('\n')
    return int(not passed)


if __name__ == '__main__':
    raise SystemExit(main())
