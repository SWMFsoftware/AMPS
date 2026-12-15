#!/usr/bin/env python3
"""B1 wall feasibility using production AMPS geometry exports and a dense vacuum advance.

Gaussian NORM with c=1. The drive stays fixed. Only the electrostatic
gradient may change the normal boundary field. No particles are pushed.
The path current and its charge change are prescribed numerical inputs.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from p3_enriched_nodal import (
    AXES, CORNERS, Mesh, TOL, check_scalar_complex, maxabs, rank_and_gap,
    test_dispersion, transverse_columns,
)

HALF_BOX = 16.
NORM_CHARGE = 4*np.pi
PATCH_FACE_X = {"uniform": -8., "central": -8., "shifted": 0., "wall": 0.}
DT = (1/8, 1/16)
PROBE_FRACTIONS = (.21, .43, .67, .85)


def require_small(value, check):
    if not np.isfinite(value) or value > TOL:
        raise ArithmeticError(f"{check}: {value:g} exceeds {TOL:g}")


def unit_stiffness():
    """Assemble the unit-cube scalar stiffness without volume quadrature.

    A unit line segment has Q1 mass entries (2,1;1,2)/6 and derivative
    entries (1,-1;-1,1). In three dimensions each directional term has
    one derivative matrix, two mass matrices, and a physical factor h.
    """
    line_mass = np.array([[2., 1.], [1., 2.]])/6
    derivative = np.array([[1., -1.], [-1., 1.]])
    idx = [np.ix_(CORNERS[:, d], CORNERS[:, d]) for d in AXES]
    element = np.zeros((8, 8))
    for direction in AXES:
        term = np.ones((8, 8))
        for d in AXES:
            term *= (derivative if d == direction else line_mass)[idx[d]]
        element += term
    return element


def exact_stiffness(mesh):
    """Use the exported corner trace on both sides of each leaf matrix."""
    element = unit_stiffness()
    stiffness = np.zeros((mesh.ns, mesh.ns))
    for h, trace in zip(mesh.h, mesh.corner):
        stiffness += h*(trace.T @ element @ trace)
    return stiffness


def boundary_samples(mesh):
    """Sample the bilinear normal trace exactly and integrate surface flux.

    Gauss points integrate the physical flux on each leaf face. A face's
    corners separately span its bilinear trace for the null-space check.
    Keep signed face weights for the outward normal at the low wall.
    """
    constraints, tangential, flux = [], [], np.zeros((6, mesh.ns))
    g2 = ((1-1/np.sqrt(3))/2, (1+1/np.sqrt(3))/2)
    for i, (lo, h) in enumerate(zip(mesh.lower, mesh.h)):
        for d in AXES:
            tangent = [j for j in AXES if j != d]
            for side in (0, 1):
                if abs(lo[d]+side*h) != HALF_BOX:
                    continue
                local = np.empty(3)
                local[d] = side
                for uv in product((0., 1.), repeat=2):
                    local[tangent] = uv
                    _, g = mesh.evaluate(i, lo+h*local)
                    constraints.append(g[d, mesh.free_s])
                    tangential.append(g[tangent][:, mesh.free_s])
                for uv in product(g2, repeat=2):
                    local[tangent] = uv
                    _, g = mesh.evaluate(i, lo+h*local)
                    flux[2*d+side] -= (2*side-1)*h**2*g[d]/4
    return np.array(constraints), np.array(tangential), flux


def source_paths(fixture):
    face = PATCH_FACE_X[fixture]
    # The wall-touching patch occupies the low-x side of this plane.
    edge_y0, edge_y1 = (7.25, 8.75) if fixture == "wall" else (8.75, 7.)
    return {
        "interface-face": (np.array([face-1.75, .5, .375]),
                           np.array([face+.625, 1.125, .625])),
        "interface-edge": (np.array([face-1.5, edge_y0, 6.25]),
                           np.array([face+1., edge_y1, 7.25])),
        "wall-entry": (np.array([-16., .75, 1.125]),
                       np.array([-13., 1.5, 1.875])),
    }


def shape_at(mesh, point):
    return mesh.evaluate(mesh.leaf(point), point)[0]


def force_check(mesh, phi, stiffness, charge, fine, fine_factor, fine_charge, points, U):
    """Check the gathered field on a unit witness against potential differences.

    Keep the source fixed while moving the witness, so the interaction
    energy of the witness is 1 * phi(x), with no factor of one half.
    The reference uses the independently assembled tensor stiffness.
    Use symmetric differences inside one open leaf; Q1 is linear along
    each Cartesian segment with the two transverse positions fixed.
    """
    counter = linalg.solve(U.T @ stiffness @ U, NORM_CHARGE*U.T @ charge, assume_a="pos")
    saved = np.zeros(mesh.ns)
    saved[mesh.free_s] = U @ counter
    fine_phi = np.zeros(fine.ns)
    fine_phi[fine.free_s] = NORM_CHARGE*linalg.cho_solve(fine_factor, fine_charge)
    gathered, fine_fields, max_error = [], [], 0.
    for x in points:
        leaf = mesh.leaf(x)
        _, g = mesh.evaluate(leaf, x)
        _, gf = fine.evaluate(fine.leaf(x), x)
        field = -g @ phi
        numerical = []
        for d in AXES:
            h = min(x[d]-mesh.lower[leaf, d], mesh.lower[leaf, d]+mesh.h[leaf]-x[d])/4
            if h <= 0:
                raise ValueError(f"Witness difference at a leaf knot {x}")
            offset = h*np.eye(3)[d]
            w0 = mesh.evaluate(leaf, x-offset)[0]
            w1 = mesh.evaluate(leaf, x+offset)[0]
            numerical.append(-(w1-w0) @ saved/(2*h))
        max_error = max(max_error, maxabs(field-numerical))
        gathered.append(field)
        fine_fields.append(-gf @ fine_phi)
    require_small(max_error, "independent witness force")
    gathered, fine_fields = np.asarray(gathered), np.asarray(fine_fields)
    error = linalg.norm(gathered-fine_fields)/linalg.norm(fine_fields)
    return dict(discrete_witness_force_abs_error=max_error,
                relative_l2_witness_force_difference_uniform_fine=float(error),
                witness_positions=np.asarray(points).tolist(),
                witness_forces=gathered.tolist(), uniform_fine_forces=fine_fields.tolist())


def midpoint(metric, curl, metric_reference, dt):
    """Factor both the reduced electric solve and the independent coupled oracle."""
    s = dt/2
    reduced = linalg.cho_factor(metric+s*s*(curl.T @ curl))
    # In the direct block solve the magnetic unknown is the midpoint b.
    # It obeys b_m + s C e_m = b^n. Eliminate it and the upper equation
    # becomes the reduced electric system. Compare both on the first kick.
    block = np.block([[metric_reference, -s*curl.T],
                      [s*curl, np.eye(curl.shape[0])]])
    factor = linalg.lu_factor(block)

    def integrate(source):
        e = np.zeros(curl.shape[1])
        b = np.zeros(curl.shape[0])
        work = rows = error = 0.
        scale = 0.
        history = []
        for k in range(9):
            impulse = source if k == 0 else 0*source
            em = linalg.cho_solve(reduced, metric @ e+s*curl.T @ b-2*np.pi*impulse)
            e_next, b_next = 2*em-e, b-dt*curl @ em
            bm = .5*(b+b_next)
            if k == 0:
                direct = linalg.lu_solve(factor, np.r_[metric_reference @ e-2*np.pi*impulse, b])
                error = linalg.norm(direct-np.r_[em, bm])/(linalg.norm(direct) or 1.)
                scale = (e_next @ metric_reference @ e_next+b_next @ b_next) or 1.
            ampere = metric_reference @ (e_next-e)-dt*curl.T @ bm+NORM_CHARGE*impulse
            faraday = b_next-b+dt*curl @ em
            rows = max(rows, linalg.norm(np.r_[ampere, faraday])/
                       (max(linalg.norm(metric_reference @ e_next), NORM_CHARGE*linalg.norm(source)) or 1.))
            change = (e_next @ metric_reference @ e_next+b_next @ b_next-
                      e @ metric_reference @ e-b @ b)
            work = max(work, abs(change+8*np.pi*(em @ impulse))/scale)
            e, b = e_next, b_next
            history.append(e)
        require_small(max(work, rows, error), "midpoint work, original rows or direct solve")
        return np.column_stack(history), dict(work_relative_error=float(work),
                                             original_row_relative_error=float(rows),
                                             direct_block_relative_error=float(error))
    return integrate


def evaluate(mesh, fine, fine_factor, fixture, baseline):
    N, G, _, weight, curl_check = mesh.assemble(2)
    N_alt, G_alt, _, weight_alt, curl_check_alt = mesh.assemble(3)
    f = mesh.free_s
    K_ref = exact_stiffness(mesh)
    K = (G.T @ G.multiply(weight[:, None])).toarray()
    require_small(maxabs(K-K_ref)/maxabs(K_ref), "Q1 scalar stiffness")
    require_small(max(maxabs(mesh.curl-curl_check), maxabs(mesh.curl-curl_check_alt)),
                  "geometric curl export")
    normal, tangential, flux = boundary_samples(mesh)
    require_small(maxabs(tangential), "free-gradient tangential wall trace")
    U_pinned = linalg.null_space(normal, rcond=TOL)
    require_small(maxabs(normal @ U_pinned), "pinned normal trace null space")
    x, y, z = (mesh.xyz/HALF_BOX).T
    lift = x + x*y + .5*y*z
    shape_bump = (1-x*x)*(1-y*y)*(1-z*z)
    # The driven background represents a fixed electrostatic trace. The
    # perturbed gradient changes the normal field without altering this
    # tangential drive. A missing lift is visible on prescribed columns.
    lift_data = lift.copy()
    lift_data[f] = 0.
    target = lift + shape_bump
    weak_load = K_ref[f] @ target
    ff = K[f][:, f]
    driven = lift_data.copy()
    driven[f] = linalg.solve(ff, weak_load-K[f] @ lift_data, assume_a="pos")
    forgotten = np.zeros(mesh.ns)
    forgotten[f] = linalg.solve(ff, weak_load, assume_a="pos")
    manufactured = maxabs(G @ (driven-target))
    dropped_lift = maxabs(G @ (forgotten-target))
    require_small(manufactured, "driven scalar lift")
    if dropped_lift <= 100*TOL:
        raise ArithmeticError("missing prescribed scalar columns escaped")
    # Keep the original all-component wind trace on the transverse
    # subspace. Any released normal E comes only from the scalar gradient.
    L = mesh.curl[:, mesh.wind_free]*np.repeat(np.sqrt(mesh.v), 3)[:, None]
    T, (nt, _, _) = transverse_columns(L, mesh.d[mesh.wind_free])
    curl_T = L @ T
    new_modes = {}
    loss = {}
    for name, U in (("all-components-pinned", U_pinned), ("gradient-normal-response", np.eye(f.sum()))):
        ng = U.shape[1]
        free_grad = G[:, f] @ U
        free_alt = G_alt[:, f] @ U
        trial = np.column_stack([N[:, mesh.wind_free] @ T, free_grad])
        trial_alt = np.column_stack([N_alt[:, mesh.wind_free] @ T, free_alt])
        metric = trial.T @ (weight[:, None]*trial)
        metric_ref = trial_alt.T @ (weight_alt[:, None]*trial_alt)
        require_small(maxabs(metric-metric_ref)/maxabs(metric_ref), "electric Gram")
        curl = np.column_stack([curl_T, np.zeros((L.shape[0], ng))])
        rank_m, *_ = rank_and_gap(linalg.svdvals(metric))
        rank_g, *_ = rank_and_gap(linalg.svdvals(weight[:, None]**.5*free_grad))
        rank_c, *_ = rank_and_gap(linalg.svdvals(curl))
        if rank_m != len(metric) or rank_g != ng or curl.shape[1]-rank_c != ng:
            raise ArithmeticError("spurious null modes or loss of scalar columns")
        if name == "gradient-normal-response":
            new_modes = test_dispersion(curl_T, T.T @ (mesh.d[mesh.wind_free,None]*T), metric, nt)
        reports = []
        n_missing = 0
        for dt in DT:
            advance = midpoint(metric, curl, metric_ref, dt)
            omitted, _ = advance(np.zeros(len(metric)))
            omitted_charge = -G_alt[:, f].T @ (weight_alt*(trial_alt @ omitted[:, -1]))/NORM_CHARGE
            mass_gg = U.T @ ff @ U
            for path, (start, stop) in source_paths(fixture).items():
                vec, grad = mesh.path(start, stop)
                end_shape = shape_at(mesh, stop)
                q = end_shape-shape_at(mesh, start)
                require_small(maxabs(grad-q), "prescribed trajectory incidence")
                levels = mesh.h[[mesh.leaf(start), mesh.leaf(stop)]]
                if fixture in ("central", "shifted", "wall") and path.startswith("interface") and levels[0]==levels[1]:
                    raise ValueError(f"{fixture} {path} misses the 2:1 interface")
                clipped = q[f]
                # The inlet start is on a prescribed wall. It contributes
                # to incidence but the plasma charge added to the box by
                # entry is the endpoint deposit. The other paths transport
                # charge between two interior locations.
                physical_charge = end_shape if path == "wall-entry" else q
                require_small(maxabs(physical_charge[f]-clipped), "inlet source trace")
                full_scale = linalg.norm(linalg.solve(K_ref[f][:, f],
                                                     NORM_CHARGE*clipped, assume_a="pos"))
                j = np.r_[T.T @ vec[mesh.wind_free], U.T @ grad[f]]
                qref = (shape_at(fine, stop)-shape_at(fine, start))[fine.free_s]
                for sign in (-1, 1):
                    history, receipt = advance(sign*j)
                    e = history[:, -1]
                    # Integrate Grad(w_free)^T E with the independent
                    # samples, including the cross term with transverse E.
                    # Its negative divided by 4 pi is the represented q.
                    free_rows = G_alt[:, f].T @ (weight_alt[:, None]*(trial_alt @ history))
                    hold = -free_rows/NORM_CHARGE
                    rel = max(linalg.norm(hold-sign*clipped[:, None], axis=0))/linalg.norm(clipped)
                    expected_reduced = linalg.solve(U.T @ K_ref[f][:, f] @ U,
                                                    -NORM_CHARGE*sign*U.T @ clipped, assume_a="pos")
                    recovered = linalg.solve(mass_gg, metric[nt:] @ e, assume_a="pos")
                    # The pinned trace can remove the whole response.
                    # Use the full-space potential norm for both arms.
                    reduced_error = linalg.norm(recovered-expected_reduced)/full_scale
                    require_small(reduced_error, "held scalar field vs independent Poisson")
                    omitted_error = linalg.norm(omitted_charge-sign*clipped)/linalg.norm(clipped)
                    if name == "gradient-normal-response":
                        require_small(rel, "held charge on all original free scalar rows")
                        if omitted_error < 100*TOL:
                            raise ArithmeticError("omitted current has no measurable effect")
                    else:
                        n_missing += int(rel>TOL)
                    phi = np.zeros(mesh.ns)
                    phi[f] = -U @ recovered
                    reaction = K_ref @ phi/NORM_CHARGE - sign*physical_charge
                    # The reaction on prescribed scalar rows carries
                    # the remaining weak balance. The raw strong face
                    # integral is diagnostic and may differ from it.
                    whole = abs(sum(reaction[~f])+sign*sum(physical_charge))
                    if name == "gradient-normal-response":
                        require_small(whole, "integrated wall reaction")
                    flux_by_face = (flux @ phi)/NORM_CHARGE
                    if sign == 1 and dt == DT[0]:
                        probes = np.array([start+t*(stop-start) for t in PROBE_FRACTIONS])
                        receipt.update(force_check(mesh, phi, K_ref[f][:, f], clipped, fine,
                                                   fine_factor, qref, probes, U))
                    reports.append(dict(path=path, dt=dt, signed_charge=sign,
                                        widths=levels.tolist(), full_relative_held_charge_error=float(rel),
                                        held_potential_error_over_full_reference_norm=float(reduced_error),
                                        max_normal_held_field=maxabs(normal @ phi[f]),
                                        integrated_weak_charge_balance_error=float(whole),
                                        integrated_weak_wall_reaction=float(sum(reaction[~f])),
                                        raw_outward_electric_flux_by_face=flux_by_face.tolist(),
                                        charge_entered_at_wall=sign if path=="wall-entry" else 0,
                                        omitted_current_relative_charge_error=float(omitted_error),
                                        **receipt))
        if name == "all-components-pinned" and not n_missing:
            raise ArithmeticError("pinned wall control left no missing charge")
        loss[name] = dict(scalar_rank=ng, electric_rank=rank_m, electric_curl_nullity=ng,
                          full_row_fail_count=n_missing, tests=reports,
                          free_normal_trace=maxabs(normal @ U))
    return dict(
        scalar_columns=int(f.sum()), scalar_trace_rank_all_components_pinned=int(f.sum()-U_pinned.shape[1]),
        scalar_chain=check_scalar_complex(mesh), omitted_prescribed_lift_field_error=dropped_lift,
        manufactured_field_abs_error=manufactured, pinned_baseline_pec_rank=baseline["gradient_rank"],
        max_scalar_tangential_wall_trace=maxabs(tangential), dispersion=new_modes, result=loss,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exports", type=Path, help="directory with the AMPS exports and PEC baseline")
    args = ap.parse_args()
    fine = Mesh(args.exports/"fine.tsv", 4)
    stiffness = exact_stiffness(fine)
    fine_factor = linalg.cho_factor(stiffness[fine.free_s][:, fine.free_s])
    baseline = json.loads((args.exports/"pec-baseline.json").read_text())
    results = {}
    for fixture in PATCH_FACE_X:
        if baseline[fixture]["pec_algebra_status"] != "PASS":
            raise ValueError(f"{fixture}: invalid historical PEC control")
        if fixture != "uniform" and baseline[fixture]["hanging_fault_error"] <= 100*TOL:
            raise ValueError(f"{fixture}: failed hanging fault witness")
        results[fixture] = evaluate(Mesh(args.exports/f"{fixture}.tsv", 4),
                                    fine, fine_factor, fixture, baseline[fixture])
    print(json.dumps(dict(local_prescribed_path_status="PASS", linked_wind_qualification="SKIPPED",
                          meshes=results), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

