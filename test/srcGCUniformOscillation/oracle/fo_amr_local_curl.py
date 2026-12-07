"""Fit a compact two-sided curl on the offline, fixed 2:1 AMPS geometry."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import lsmr

from fo_amr_compatible_curl import classify, group_defects, interface_axes, smooth_witness
from fo_amr_maxwell_operators import ARITHMETIC_LIMIT, FINE_WIDTH, TILES, assemble, leaves, maxabs


MAX_ITERATIONS = 1600
SOLVER_TOLERANCE = ARITHMETIC_LIMIT / 100
MOMENTS = 4  # constant and three locally unwrapped linear coordinates


def wrapped_difference(left, right):
    return (left - right + TILES / 2) % TILES - TILES / 2


def cell_centres(cells):
    return np.asarray([location for location, _ in cells]) + np.asarray(
        [width / 2 for _, width in cells])[:, None]


def interface_vertices(model, levels):
    return np.asarray([point for point in model.vertices if interface_axes(point, levels)]).reshape(-1, 3)


def nearby_variables(magnetic, electric, interface, radius):
    # Radius is in finest tiles. A fit can alter a Faraday row only inside
    # the interface band. Within such a row, the E corner must also lie
    # inside the radius of that row's centre. Use a Chebyshev neighbourhood
    # to express a fixed maximum neighbour reach along each coordinate.
    is_near = np.any(np.max(abs(wrapped_difference(
        magnetic[:, None, :], interface)), axis=2) <= radius, axis=1)
    distances = np.max(abs(wrapped_difference(magnetic[:, None, :], electric)), axis=2)
    row, col = np.nonzero(is_near[:, None] & (distances <= radius))
    nmag, nele = len(magnetic), len(electric)
    return (np.concatenate([row + comp * nmag for comp in range(3) for _ in range(3)]),
            np.concatenate([col + comp * nele for _ in range(3) for comp in range(3)]),
            is_near)


def moment_entries(row, col, output_positions, input_positions):
    num_out, num_in = len(output_positions), len(input_positions)
    # A globally sampled ramp on this torus would have a jump at its seam.
    # Each local moment instead uses a displacement in that row's chart.
    # Multiply by h_f to differentiate with respect to physical length.
    dx = FINE_WIDTH * wrapped_difference(input_positions[col % num_in],
                                         output_positions[row % num_out])
    key = (row * 3 + col // num_in) * MOMENTS
    return key, np.column_stack((np.ones(len(row)), dx))


def moment_defect(matrix, output_positions, input_positions):
    entries = matrix.tocoo()
    key, moment = moment_entries(entries.row, entries.col, output_positions, input_positions)
    count = matrix.shape[0] * 3 * MOMENTS
    values = np.bincount((key[:, None] + np.arange(MOMENTS)).ravel(),
                         weights=(moment * entries.data[:, None]).ravel(), minlength=count)
    # curl(x_d e_j) = e_d cross e_j. Both physical curls have this sign.
    defect = values.reshape(3, len(output_positions), 3, MOMENTS)
    basis = np.eye(3)
    for field_comp, unit_field in enumerate(basis):
        for axis, unit_axis in enumerate(basis):
            defect[:, :, field_comp, axis + 1] -= np.cross(unit_axis, unit_field)[:, None]
    return defect


def adjoint(curl, model):
    return (sparse.diags(1 / model.ge) @ curl.T @ sparse.diags(model.vb)).tocsr()


def identity_defects(curl, model, magnetic):
    ampere = adjoint(curl, model)
    return (model.db @ curl, model.de @ ampere,
            moment_defect(curl, magnetic, model.independent),
            moment_defect(ampere, model.independent, magnetic))


def divergence_equations(operator, source, other, n_other, scale):
    # For one variable C_ij, a D_B row receives D_B[a,i] C_ij.
    # For the electric identity, D_E[a,j] contributes
    # D_E[a,j] (V_B[i]/G_E[j]) C_ij. In both cases the CSC column
    # enumerates only affected scalar rows, and the packed index labels
    # the other component column of the relevant divergence product.
    counts = np.diff(operator.indptr)[source]
    variable = np.repeat(np.arange(len(source), dtype=np.int32), counts)
    local_index = np.arange(len(variable)) - np.repeat(np.cumsum(counts) - counts, counts)
    index = operator.indptr[source[variable]] + local_index
    key = operator.indices[index] * n_other + other[variable]
    return key, variable, operator.data[index] * scale[variable]


def moment_equations(row, col, output_positions, input_positions, scale):
    key, moment = moment_entries(row, col, output_positions, input_positions)
    return ((key[:, None] + np.arange(MOMENTS)).ravel(),
            np.repeat(np.arange(len(row), dtype=np.int32), MOMENTS),
            (moment * scale[:, None]).ravel())


def defect_entries(defect):
    if sparse.issparse(defect):
        entries = defect.tocoo()
        return entries.row * defect.shape[1] + entries.col, entries.data
    values = defect.ravel()
    indices = np.flatnonzero(values)
    return indices, values[indices]


def constraint_block(equations, defect, variables):
    keys, variable, values = equations
    defect_keys, residual = defect_entries(defect)
    # Include every nonzero RHS equation, even if it has no free coefficient.
    # Otherwise a defect outside the chosen stencil could be hidden.
    touched, inverse = np.unique(np.concatenate((keys, defect_keys)), return_inverse=True)
    matrix = sparse.coo_matrix((values, (inverse[:len(keys)], variable)),
                               shape=(len(touched), variables)).tocsr()
    matrix.eliminate_zeros()
    rhs = np.zeros(len(touched))
    rhs[inverse[len(keys):]] = -residual
    return matrix, rhs


def build_constraints(model, magnetic, row, col):
    unit = np.ones(len(row))
    v_over_g = model.vb[row] / model.ge[col]
    defects = identity_defects(model.faraday, model, magnetic)
    equations = (divergence_equations(model.db.tocsc(), row, col, model.faraday.shape[1], unit),
                 divergence_equations(model.de.tocsc(), col, row, model.faraday.shape[0], v_over_g),
                 moment_equations(row, col, magnetic, model.independent, unit),
                 moment_equations(col, row, model.independent, magnetic, v_over_g))
    matrix, rhs = zip(*(constraint_block(block, defect, len(row))
                       for block, defect in zip(equations, defects)))
    return sparse.vstack(matrix, format='csr'), np.concatenate(rhs)


def score(curl, model, magnetic):
    b_defect, e_defect, c_moments, a_moments = identity_defects(curl, model, magnetic)
    # This inner-product check is separate from the two divergence tests.
    # Keeping one weighted transpose makes volume-integrated vacuum work
    # cancel between the two fields for arbitrary E and B.
    rng = np.random.default_rng(2419)
    e, b = rng.uniform(-1., 1., curl.shape[1]), rng.uniform(-1., 1., curl.shape[0])
    ampere = adjoint(curl, model)
    work = np.dot(model.vb * (curl @ e), b) - np.dot(model.ge * e, ampere @ b)
    return dict(magnetic_identity=maxabs(b_defect.data), electric_identity=maxabs(e_defect.data),
                faraday_constant=maxabs(c_moments[..., 0]), ampere_constant=maxabs(a_moments[..., 0]),
                faraday_affine=maxabs(c_moments[..., 1:]), ampere_affine=maxabs(a_moments[..., 1:]),
                work_defect=abs(float(work))), b_defect, e_defect


def compact_trial(model, magnetic, cells, levels, groups, radius):
    interface = interface_vertices(model, levels)
    row, col, band = nearby_variables(magnetic, model.independent, interface, radius)
    system, rhs = build_constraints(model, magnetic, row, col)
    # Equilibrate columns before LSMR. Keep moment and divergence equations
    # in their original normalized coordinate units for this feasibility
    # trial. The approximation metric matters when feasibility is missed.
    column_norm = np.sqrt(np.asarray(system.power(2).sum(axis=0)).ravel())
    inverse = np.divide(1., column_norm, out=np.ones_like(column_norm), where=column_norm > 0.)
    normalized = system @ sparse.diags(inverse)
    transformed, stop, steps, _, _, _, cond, _ = lsmr(
        normalized, rhs, atol=SOLVER_TOLERANCE, btol=SOLVER_TOLERANCE, maxiter=MAX_ITERATIONS)
    correction = inverse * transformed
    delta = sparse.csr_matrix((correction, (row, col)), shape=model.faraday.shape)
    curl = model.faraday + delta
    result, b_defect, e_defect = score(curl, model, magnetic)
    fitted = system @ correction - rhs
    untouched_residual = maxabs(rhs[np.diff(system.indptr) == 0])
    normal = system.T @ fitted
    # For an error bounded by epsilon, any trial dual vector y gives
    # ||delta||_inf ||A^T y||_1 >= |y^T b| - epsilon ||y||_1.
    # The least-squares residual provides one choice of y. This reported
    # estimate uses double arithmetic and does not exclude arbitrary
    # coefficient sizes or certify exact numerical infeasibility.
    dual_numerator = abs(np.dot(fitted, rhs)) - ARITHMETIC_LIMIT * np.linalg.norm(fitted, 1)
    dual_denominator = np.linalg.norm(normal, 1)
    min_coefficient = max(0., dual_numerator / dual_denominator) if dual_denominator else None
    # Check a second assembly of the actual sparse operator's moments and
    # identities against the packed constraint evaluation. This catches
    # ordering, adjoint-scale and sign errors in the fitted variables.
    witness = max(value for name, value in result.items() if name != 'work_defect')
    if abs(maxabs(fitted) - witness) > ARITHMETIC_LIMIT:
        raise ValueError('fitted equations disagree with reconstructed sparse operators')
    source_sparse = curl.tocoo()
    far = np.max(abs(wrapped_difference(magnetic[source_sparse.row % len(magnetic)],
                                         model.independent[source_sparse.col % len(model.independent)])), axis=1)
    changed = abs(correction) > ARITHMETIC_LIMIT
    passed = all(value <= ARITHMETIC_LIMIT for value in result.values())
    return dict(status='PASS' if passed else 'FAIL', radius_tiles=radius,
                equations=system.shape[0], coefficients=system.shape[1],
                system_nonzero=system.nnz, leaf_rows_in_band=int(np.count_nonzero(band)),
                changed_entries=int(np.count_nonzero(changed)), matrix_entries=curl.nnz,
                max_matrix_radius_tiles=maxabs(far), metrics=result,
                fit=dict(iterations=steps, stop_code=stop, condition_estimate=cond,
                         rhs_l2=float(np.linalg.norm(rhs)), residual_l2=float(np.linalg.norm(fitted)),
                         max_equation_residual=maxabs(fitted), max_coefficient_change=maxabs(correction),
                         max_residual_without_free_coefficients=untouched_residual,
                         normal_residual_inf=maxabs(normal),
                         dual_coefficient_lower_estimate=min_coefficient),
                localization=dict(magnetic=group_defects(b_defect.toarray(), groups[0], model.independent),
                                  electric=group_defects(e_defect.toarray(), groups[1],
                                                         np.asarray([p for p, _ in cells]))),
                smooth_field_diagnostics=smooth_witness(model.faraday, curl, model, cells))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('one_rank_map', type=Path)
    parser.add_argument('four_rank_map', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--radius', choices=(2, 3), type=int, action='append')
    options = parser.parse_args()
    paths = (options.one_rank_map, options.four_rank_map)
    one, four = (np.loadtxt(path, dtype=int) for path in paths)
    if not np.array_equal(one, four) or one.size != TILES**3 or len(np.unique(one)) != 2:
        raise ValueError('inconsistent one/four-rank 2:1 topology')
    uniform_cells = leaves(np.ones_like(one))
    uniform_model = assemble(uniform_cells)
    # A uniform map has no level-jump vertices, hence the fit has an empty
    # support and the native uniform matrix is used exactly.
    uniform_magnetic = cell_centres(uniform_cells)
    uniform_rows, _, _ = nearby_variables(
        uniform_magnetic, uniform_model.independent,
        interface_vertices(uniform_model, np.ones_like(one)), max(options.radius or (2, 3)))
    if uniform_rows.size:
        raise ValueError('uniform control incorrectly admits interface changes')
    uniform = score(uniform_model.faraday, uniform_model, uniform_magnetic)[0]
    uniform['matrix_entries_changed'] = 0
    if any(value > ARITHMETIC_LIMIT for value in uniform.values()):
        raise ValueError('uniform control misses the arithmetic criterion')
    cells = leaves(one)
    model = assemble(cells)
    magnetic = cell_centres(cells)
    baseline = score(model.faraday, model, magnetic)[0]
    groups = classify(cells, model.independent, one)
    runs = [compact_trial(model, magnetic, cells, one, groups, radius)
            for radius in (options.radius or (2, 3))]
    result = dict(scope='offline compact interface coefficient fit', linked_amr='SKIPPED',
                  map_sha256=[hashlib.sha256(path.read_bytes()).hexdigest() for path in paths],
                  arithmetic_limit=ARITHMETIC_LIMIT, baseline_entries=model.faraday.nnz,
                  dense_entries=int(np.prod(model.faraday.shape)), uniform=uniform,
                  baseline=baseline, trials=runs)
    with options.output.open('x') as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write('\n')
    return int(not all(run['status'] == 'PASS' for run in runs))


if __name__ == '__main__':
    raise SystemExit(main())
