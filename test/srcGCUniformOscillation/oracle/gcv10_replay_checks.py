#!/usr/bin/env python3
"""Development controls for the independent periodic GCV-10 replay."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

import gcv10_replay as replay
from gcv10_order_support import metric_pair, order_interval


def curl_control(grid):
    k = (2*np.pi/8)*np.array([1, 2, 3])
    e_mode = np.array([0.25, -0.35, 0.72])
    corner_phase = np.exp(1j*(grid.ijk@k))[:, None]
    centre_phase = np.exp(1j*((grid.ijk+0.5)@k))[:, None]
    derivative = np.array([
        2*np.sin(k[i]/2)*np.cos(k[(i+1)%3]/2)*np.cos(k[(i+2)%3]/2)
        for i in range(3)])
    rotation = 1j*np.cross(derivative, e_mode)
    curl = grid.curl(1.0)
    errors = [float(np.max(np.abs(op @ (old_phase*e_mode).ravel() -
                                  (new_phase*rotation).ravel())))
              for op, old_phase, new_phase in ((curl, corner_phase, centre_phase),
                                               (curl.T, centre_phase, corner_phase))]
    if max(errors) > 1e-13:
        raise ValueError("periodic curl did not reproduce its corner/centre Fourier symbol")
    return errors


def interpolation_control(grid):
    # Cross both ordinary cell knots and the low periodic face.
    x = np.array([[0.9, 1.3, -3.8], [1.2, 0.7, -4.2]])
    field = np.random.default_rng(401).normal(size=(8**3, 3))
    errors = []
    for stencil, order in ((lambda p: grid.cic(p, gradient=True), 2), (grid.s2, 3)):
        integral = replay.integrated_gather_delta(grid, *x, stencil, field, order)
        a, b = replay.gather(stencil(x), field)
        difference = float(np.max(np.abs(integral-(b-a))))
        if difference > 1e-13:
            raise ValueError("piecewise line integral disagrees with endpoint interpolation")
        errors.append(difference)
    return errors


def residual_control():
    # A nearly cancelling sparse row with an exact rational oracle.
    m = csr_matrix(np.array([[1, 1], [0, 1]], dtype=float))
    x = np.array([0.5, 2**-45])
    b = np.array([0.5+2**-46, 2**-45])
    measured, upper = replay.certified_stored_residual(m, b, x)
    dense = m.toarray()
    r = [Fraction(b[i])-sum(Fraction(a)*Fraction(v) for a, v in zip(dense[i], x))
         for i in range(len(b))]
    actual_squared = sum(v*v for v in r)/sum(Fraction(v)**2 for v in b)
    if Fraction(upper)**2 < actual_squared or abs(measured*2**45-1) > 1e-12:
        raise ValueError("stored-residual enclosure failed the exact dyadic control")
    return [measured, upper]


def linear_mirror_control(grid):
    # Axis of the divergence-free linear mirror. The analytic staggered
    # remainder is -mu² (d|B|/dz)² dt²/(2m) at every transition.
    dt = 0.125
    background = np.array([0., 0., 1.])
    centre = grid.lower+grid.h*(grid.ijk+0.5)
    magnetic = centre*np.array([-0.125, -0.125, 0.25])
    electric = np.zeros((8**3, 3))
    x = np.array([[0., 0., 0.1]])
    vp, mu = np.array([0.5]), np.array([1.])
    stencil = grid.s2(x)
    geo = replay.gc_geometry(stencil, magnetic, background)
    p_hat, _, vbar, _, _, _ = replay.gc_response(
        geo, -1., 1., dt, False, vp, mu, np.zeros_like(x))
    endpoint = x.copy()
    endpoint[0, 2] += dt*(2*p_hat[0]-vp[0])
    answer = replay.remainder_terms(grid, x, endpoint, vbar, dt, magnetic, magnetic,
        background, electric, geo, stencil, np.zeros_like(x), mu, 0.5)["R_tr"]
    target = -(0.25*dt)**2/2
    if abs(answer-target) > 1e-15:
        raise ValueError("transport ledger disagrees with the analytic linear mirror")
    return [answer, target]


def polarization_control():
    # Check the joint E and B directional differential without using
    # the replay's P_b decomposition. The exact energy factor is
    # |E×B|²/|B|^4, so decimal arithmetic needs no square roots.
    b = np.array([[0.3, 0.5, -0.7]])
    e = np.array([[0.1, -0.4, 0.6]])
    db = np.array([[0.17, -0.24, 0.29]])
    de = np.array([[-0.09, 0.33, 0.19]])
    mag = np.linalg.norm(b, axis=1)
    answer = replay.polar_energy_change(e, (b, mag, b/mag[:, None]), db, de)[0]
    with localcontext() as context:
        context.prec = 90
        eps = Decimal("1e-25")
        bd, ed, dbd, ded = ([Decimal(str(t)) for t in a[0]] for a in (b, e, db, de))
        energies = []
        for sign in (1, -1):
            bz = [t+sign*eps*dt for t, dt in zip(bd, dbd)]
            ez = [t+sign*eps*dt for t, dt in zip(ed, ded)]
            perp = [ez[(j+1)%3]*bz[(j+2)%3]-ez[(j+2)%3]*bz[(j+1)%3]
                    for j in range(3)]
            energies.append(sum(t*t for t in perp)/sum(t*t for t in bz)**2)
        target = float((energies[0]-energies[1])/(2*eps))
    error = abs(answer-target)
    if error > 1e-15:
        raise ValueError("polarization directional variation disagrees with the decimal control")
    return error


def order_control():
    # The exact orders for [8, 9]/[3, 4] lie in [1, log2(3)].
    # Discrete order bounds must round outwards and require a nominated
    # separating fault. These values only exercise scorer arithmetic.
    enclosure = order_interval((8., 9.), (3., 4.))
    if enclosure[0] > 1 or enclosure[1] < np.log2(3):
        raise ValueError("order interval failed to enclose the exact extrema")
    coarse, fine = {"metrics": {"S_tr": 8.}}, {"metrics": {"S_tr": 4.}}
    fault = "omit_term"
    bounds = [{"reference": {"S_tr": [v, v]}, "faults": {fault: [3., 3.]}}
              for v in (8., 4.)]
    controls = [{"S_tr": {fault: 3.}}]*2
    unresolved = metric_pair("S_tr", coarse, fine, [None, None], bounds, controls, None)
    supported = metric_pair("S_tr", coarse, fine, [None, None], bounds, controls, fault)
    if unresolved["support_status"] != "ERROR" or supported["support_status"] != "SUPPORTED":
        raise ValueError("order support ignored the fault declaration or its separation")
    return list(enclosure)


def first_matrix_control(directory):
    # Keep the trace outside the solver. The call wrapper captures
    # the independently formed A when it reaches the sparse direct solve.
    params = replay.read_params(directory/"gcv05.params")
    params["n_steps"] = ["1"]
    original_solver = replay.splu
    matrices = []

    def capture(matrix, **options):
        matrices.append(matrix.tocsr())
        return original_solver(matrix, **options)

    try:
        replay.splu = capture
        replay.run(params)
    finally:
        replay.splu = original_solver
    linked = []
    with (directory/"gcv10_preflight.trace").open() as trace:
        for line in trace:
            if line.startswith("F 1 "):
                break
            if line.startswith("M "):
                _, cr, vr, cc, vc, _, value = line.split()
                linked.append((3*int(cr)+int(vr), 3*int(cc)+int(vc), float.fromhex(value)))
    rows, columns, values = zip(*linked)
    own, = matrices
    assembled = csr_matrix((values, (rows, columns)), shape=own.shape)
    error = float(np.max(np.abs((own-assembled).data), initial=0.)/
                  np.max(np.abs(assembled.data)))
    if assembled.nnz != own.nnz or error > 5e-14:
        raise ValueError("replay first matrix disagrees with the archived assembly")
    return error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="archived norm-L0 and si-L0 runs")
    args = parser.parse_args()
    grid = replay.Grid(8, -4., 1.)
    result = {
        "curl_Fourier_absolute_errors": curl_control(grid),
        "CIC_and_S2_crossing_absolute_errors": interpolation_control(grid),
        "stored_residual_measurement_and_enclosure": residual_control(),
        "linear_mirror_R_tr_prediction_and_target": linear_mirror_control(grid),
        "polarization_directional_derivative_absolute_error": polarization_control(),
        "order_interval_outward_rounding": order_control(),
    }
    if args.archive:
        result["archived_first_matrix_relative_errors"] = {
            unit: first_matrix_control(args.archive/f"{unit}-L0") for unit in ("norm", "si")}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
