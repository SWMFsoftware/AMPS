#!/usr/bin/env python3
"""Prescribed-field G-2b design replay in dimensionless particle units.

The original GCV-17 card lacks a signed cyclotron ratio, an integer-time
position and an e2 electric-field direction. The recorded defaults are
explicit diagnostic choices, pending G-2b review. This executable has no
dependency on the AMPS mover, field arrays or acceptance results.
"""

import argparse
import json
import math
from pathlib import Path

from gcv04_oracle import add, cross, dot, nrm, scl, sub


FINAL_TIME = 8.0 * math.pi
STEP_COUNTS = (128, 256, 512, 1024)
AXES = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])
ZERO = [0.0, 0.0, 0.0]
INITIAL_PARALLEL = 0.5


def rotate(phase, vector):
    x, y, z = vector
    cos_phase, sin_phase = math.cos(phase), math.sin(phase)
    return [cos_phase * x - sin_phase * y, sin_phase * x + cos_phase * y, z]


def perpendicular(b, vector):
    return sub(vector, scl(dot(b, vector), b))


def sinc(value):
    return math.sin(value) / value


def electric_field(forcing, b, phase, e0, x):
    if forcing == "inductive":
        return add(scl(-0.5, cross(cross(AXES[2], b), x)), e0)
    # This planar control has curl(E) = -b' and E dot b = 0 for all x
    # and all time samples. The uniform part does not enter Faraday.
    return [0.0, 0.0, dot(b, x) - INITIAL_PARALLEL * math.sin(phase) + e0[2] * math.cos(phase)]


def matvec(matrix, vector):
    return [math.fsum(a * b for a, b in zip(row, vector)) for row in matrix]


def matmul(left, right):
    return [list(column) for column in zip(*(matvec(left, column) for column in zip(*right)))]


def matrix_sum(left, right):
    return [[a + b for a, b in zip(row, other)] for row, other in zip(left, right)]


def matrix_scale(factor, matrix):
    return [[factor * value for value in row] for row in matrix]


def matrix_power(matrix, count, identity):
    result = identity
    while count:
        if count % 2:
            result = matmul(matrix, result)
        count //= 2
        if count:
            matrix = matmul(matrix, matrix)
    return result


def exponential_series(matrix, order, identity):
    result, term = identity, identity
    for i in range(1, order + 1):
        term = matrix_scale(1.0 / i, matmul(matrix, term))
        result = matrix_sum(result, term)
    return result


def continuum_reference(b0, sigma, e0, initial, steps, with_dbdt, method):
    """Propagate the autonomous linear ODE in the frame rotating about z.

    Positions and laboratory e0 rotate together in this frame. The ODE
    consists of the three position components, v_parallel and the three
    components of R(-s)e0. On a constant matrix M, classical RK4 equals
    I + Mh + (Mh)^2/2! + (Mh)^3/3! + (Mh)^4/4!.
    """
    b_prime = cross(AXES[2], b0)
    b_second = cross(AXES[2], b_prime)

    def rhs(state):
        x, velocity, rotating_e0 = state[:3], state[3], state[4:]
        electric = add(scl(-0.5, cross(b_prime, x)), rotating_e0)
        electric_effective = sub(electric, scl(velocity / sigma, b_prime)) if with_dbdt else electric
        # The Eulerian partial-time derivative holds x and the laboratory
        # e0 fixed before transforming the result to the rotating frame.
        polarization = scl(-0.5 / sigma, perpendicular(b0, cross(b_second, x)))
        transport = add(add(scl(velocity, b0), cross(electric_effective, b0)), polarization)
        acceleration = sigma * dot(b0, electric)
        return (sub(transport, cross(AXES[2], x)) + [acceleration]
                + cross(scl(-1.0, AXES[2]), rotating_e0))

    identity = [[float(i == j) for j in range(7)] for i in range(7)]
    matrix = [list(column) for column in zip(*(rhs(axis) for axis in identity))]
    dt = FINAL_TIME / steps
    if method == "rk4":
        substeps_half = 500
        half_generator = matrix_scale(0.5 * dt / substeps_half, matrix)
        half_step = matrix_power(exponential_series(half_generator, 4, identity), substeps_half, identity)
    else:
        # An independent exponential check evaluates enough terms that the
        # series remainder below norm 1/2 is < 3e-23 before squaring.
        half_generator = matrix_scale(0.5 * dt, matrix)
        norm_inf = max(math.fsum(map(abs, row)) for row in half_generator)
        subdivisions = 2**max(0, math.ceil(math.log2(2.0 * norm_inf)))
        half_step = matrix_power(exponential_series(
            matrix_scale(1.0 / subdivisions, half_generator), 18, identity), subdivisions, identity)
    full_step = matmul(half_step, half_step)
    integer_state = initial + e0
    half_state = matvec(half_step, integer_state)
    positions, velocities = [], []
    for n in range(steps + 1):
        positions.append(rotate((n + 0.5) * dt, half_state[:3]))
        velocities.append(integer_state[3])
        if n == steps:
            return positions, velocities, rotate(FINAL_TIME, integer_state[:3])
        integer_state = matvec(full_step, integer_state)
        half_state = matvec(full_step, half_state)


def planar_reference(sigma, electric_amplitude, steps, with_dbdt):
    """Exact solution from X(0) = 0 and v_parallel(0) = INITIAL_PARALLEL."""
    dt = FINAL_TIME / steps

    def position(phase):
        sine, cosine = math.sin(phase), math.cos(phase)
        rotating = [INITIAL_PARALLEL * sine + electric_amplitude * (1.0 - cosine),
                    INITIAL_PARALLEL * (cosine - 1.0) + electric_amplitude * sine,
                    0.0 if with_dbdt else -INITIAL_PARALLEL * phase / sigma]
        return rotate(phase, rotating)

    return ([position((n + 0.5) * dt) for n in range(steps + 1)],
            [INITIAL_PARALLEL] * (steps + 1), position(FINAL_TIME))


def field_samples(forcing, b0, e0, n, dt, sample):
    phase = n * dt
    mid_phase = (n + 0.5) * dt
    b = rotate(phase, b0)
    b_mid = rotate(mid_phase, b0)
    b_next = rotate(phase + dt, b0)
    magnetic_increment = sub(b_next, b)

    def old(x):
        return electric_field(forcing, b, phase, e0, x)

    if sample == "midpoint":
        half = lambda x: electric_field(forcing, b_mid, mid_phase, e0, x)
    elif sample == "endpoint":
        half = lambda x: scl(0.5, add(
            old(x), electric_field(forcing, b_next, phase + dt, e0, x)))
    elif forcing == "inductive":
        half = lambda x: add(scl(-0.5 / dt, cross(magnetic_increment, x)), e0)
    else:
        # Every term in the planar field is a first harmonic in time.
        half = lambda x: scl(sinc(0.5 * dt), electric_field(forcing, b_mid, mid_phase, e0, x))
    return b, magnetic_increment, old, half


def replay(b0, sigma, forcing, e0, initial, steps, mode, sample):
    dt = FINAL_TIME / steps
    x, velocity = initial
    positions, velocities = [x], [velocity]
    series_work = []
    max_work_identity_error = 0.0
    max_predictor_radius = 0.0
    max_faraday_residual = 0.0
    db_start = cross(AXES[2], b0)
    startup_field = electric_field(forcing, b0, 0.0, e0, x)
    if mode != "off":
        startup_field = sub(startup_field, scl(velocity / sigma, db_start))
    lagged_velocity = add(scl(velocity, b0), cross(startup_field, b0))

    for n in range(steps):
        b, increment, en, ehalf = field_samples(forcing, b0, e0, n, dt, sample)
        # The electric fields are affine. Three unit differences recover
        # their spatial derivatives exactly apart from floating point.
        half_origin = ehalf(ZERO)
        derivative = [sub(ehalf(axis), half_origin) for axis in AXES]
        curl = [derivative[1][2] - derivative[2][1],
                derivative[2][0] - derivative[0][2],
                derivative[0][1] - derivative[1][0]]
        max_faraday_residual = max(max_faraday_residual, nrm(add(increment, scl(dt, curl))) / nrm(increment))
        chord = sub(b, rotate((n - 1) * dt, b0))
        sdot = ZERO if mode == "off" else scl(
            1.0 / dt, perpendicular(b, chord) if mode == "tangent" else chord)

        def effective(position, v_input):
            return sub(ehalf(position), scl(v_input / sigma, sdot))

        def gc_velocity(position, v_stream, v_input):
            return add(scl(v_stream, b), cross(effective(position, v_input), b))

        def v_pol(position):
            return scl(2.0 / (dt * sigma), perpendicular(b, sub(ehalf(position), en(position))))

        # R1 deposit response and parallel kick use the old position and
        # parallel input v^n. The predictor transports v^{n+1}, but its
        # effective field also uses v^n. The response at the resulting
        # midpoint uses v^{n+1} in both places and keeps stored sdot fixed.
        delta_velocity = dt * sigma * dot(b, effective(x, velocity))
        next_velocity = velocity + delta_velocity
        mean_velocity = velocity + 0.5 * delta_velocity
        response = gc_velocity(x, mean_velocity, velocity)
        predictor = add(x, scl(0.5 * dt, add(gc_velocity(x, next_velocity, velocity), v_pol(x))))
        transport = gc_velocity(predictor, next_velocity, next_velocity)

        # Field gain uses the projected forward increment. Particle loss
        # uses the old-position midpoint response and the stored lag.
        moving_moment_gain = velocity * dot(lagged_velocity, perpendicular(b, increment))
        particle_loss = dt * velocity * dot(sdot, response)
        series_work.append(moving_moment_gain - particle_loss)
        electric_work = dt * sigma * dot(ehalf(x), response)
        parallel_gain = mean_velocity * delta_velocity
        scale = abs(parallel_gain) + abs(electric_work) + abs(particle_loss)
        residual = abs(parallel_gain - electric_work + particle_loss)
        # For exact-zero channels normalize by the represented mass times
        # v_perp0 squared, the same energy unit used for reported work.
        max_work_identity_error = max(max_work_identity_error, residual / max(1.0, scale))

        x = add(x, scl(dt, add(transport, v_pol(predictor))))
        max_predictor_radius = max(max_predictor_radius, nrm(predictor))
        lagged_velocity = transport
        velocity = next_velocity
        positions.append(x)
        velocities.append(velocity)
    work = {
        "startup_residual": series_work[0],
        "max_abs_step_residual": max(map(abs, series_work)),
        "sum_abs_residual": math.fsum(map(abs, series_work)),
        "sum_signed_residual": math.fsum(series_work),
        "local_work_identity_normalized_residual": max_work_identity_error,
    }
    return positions, velocities, work, max_predictor_radius, max_faraday_residual


def growth_rate(b0, sigma):
    # In the original uncorrected applied field E0=0, order the rotating
    # coordinates as (x,z) and (y,v). The squared exponents are the
    # eigenvalues of A B for the off-diagonal blocks A and B.
    a, _, c = b0
    det_a = c + a*a / (2.0 * sigma)
    det_b = a*a * (sigma + c) / 4.0
    trace_ab = -1.0 + a*a*c / (2.0 * sigma) - a**4 / (4.0 * sigma**2)
    discriminant = trace_ab**2 - 4.0 * det_a * det_b
    if discriminant < 0.0:
        return None
    exponent_squared = 0.5 * (trace_ab + math.sqrt(discriminant))
    return math.sqrt(exponent_squared) if exponent_squared > 0.0 else 0.0


def compare_case(b0, sigma, forcing, initial, e0):
    rows = []
    for steps in STEP_COUNTS:
        dt = FINAL_TIME / steps
        if forcing == "inductive":
            ref_x, ref_v, ref_x_t = continuum_reference(b0, sigma, e0, initial, steps, True, "rk4")
            _, _, ref_off_x_t = continuum_reference(b0, sigma, e0, initial, steps, False, "rk4")
            check_x, check_v, check_x_t = continuum_reference(b0, sigma, e0, initial, steps, True, "exp")
            position_checks = [nrm(sub(x, y)) / max(1.0, nrm(y))
                               for x, y in zip(ref_x + [ref_x_t], check_x + [check_x_t])]
            parallel_checks = [abs(u - v) / max(1.0, abs(v)) for u, v in zip(ref_v, check_v)]
            reference_check = {"rk4_relative_position_check": max(position_checks),
                               "rk4_relative_parallel_check": max(parallel_checks)}
        else:
            ref_x, ref_v, ref_x_t = planar_reference(sigma, e0[2], steps, True)
            _, _, ref_off_x_t = planar_reference(sigma, e0[2], steps, False)
            reference_check = {"reference": "exact planar solution"}
        denominator = nrm(sub(ref_x_t, ref_off_x_t))
        max_parallel_field, max_perp_field = 0.0, 0.0
        for n, x in enumerate(ref_x):
            phase = (n + 0.5) * dt
            b = rotate(phase, b0)
            field = electric_field(forcing, b, phase, e0, x)
            max_parallel_field = max(max_parallel_field, abs(dot(b, field)))
            max_perp_field = max(max_perp_field, nrm(perpendicular(b, field)))
        row = {
            "steps": steps,
            "omega_dt": dt,
            "cyclotron_dt": abs(sigma) * dt,
            "reference_dbdt_displacement_T": denominator,
            "reference_max_parallel_speed": max(map(abs, ref_v)),
            "reference_max_radius": max(map(nrm, ref_x)),
            "reference_max_parallel_e_over_Bvperp0": max_parallel_field,
            "reference_max_perp_e_over_Bvperp0": max_perp_field,
            "reference_check": reference_check,
            "replicas": {},
        }
        if denominator <= 0.0:
            raise ValueError("the reference drift displacement vanishes")
        off_endpoints = {}
        for mode in ("off", "chord", "tangent"):
            row["replicas"][mode] = {}
            averaged_pos, averaged_v = None, None
            for sample in ("average", "endpoint", "midpoint"):
                positions, velocities, work, radius, faraday_residual = replay(
                    b0, sigma, forcing, e0, (ref_x[0], initial[3]), steps, mode, sample)
                if sample == "average":
                    averaged_pos, averaged_v = positions, velocities
                result = {
                    "e_db": nrm(sub(positions[-1], ref_x[-1])) / denominator,
                    "e_v": max(abs(u - v) for u, v in zip(velocities, ref_v)),
                    "max_parallel_speed": max(map(abs, velocities)),
                    "max_predictor_radius": radius,
                    "max_relative_faraday_increment_residual": faraday_residual,
                    "endpoint_shift_from_average": nrm(sub(positions[-1], averaged_pos[-1])),
                    "max_parallel_shift_from_average": max(abs(u - v) for u, v in zip(velocities, averaged_v)),
                    "work": work,
                }
                if sample == "average" and faraday_residual > 1.0e-10:
                    raise ArithmeticError("the averaged electric buffer does not produce the declared B increment")
                if forcing == "planar":
                    retention = 1.0 - b0[0]**2 * (1.0 - math.cos(dt)) if mode == "chord" else 1.0
                    result["closed_form_parallel_error"] = max(
                        abs(v - initial[3] * retention**n) for n, v in enumerate(velocities))
                    if result["closed_form_parallel_error"] > 1.0e-10:
                        raise ArithmeticError("zero-parallel-impulse replay disagrees with the closed-form recurrence")
                    if mode == "off":
                        off_endpoints[sample] = positions[-1]
                    elif mode == "tangent":
                        # The field depends only on the two in-plane
                        # coordinates, whose discrete paths coincide for
                        # tangent and OFF. Their difference in z equals
                        # the sum of the isolated direction-drift terms.
                        paired_displacement = sub(positions[-1], off_endpoints[sample])
                        reference_displacement = initial[3] * FINAL_TIME / sigma
                        exact_discrete_displacement = [0.0, 0.0, reference_displacement * sinc(dt)]
                        result["paired_axial_shift"] = paired_displacement[2]
                        result["paired_relative_error"] = nrm(sub(
                            paired_displacement, [0.0, 0.0, reference_displacement])) / abs(reference_displacement)
                        result["paired_discrete_identity_error"] = nrm(sub(
                            paired_displacement, exact_discrete_displacement)) / abs(reference_displacement)
                        if result["paired_discrete_identity_error"] > 1.0e-10:
                            raise ArithmeticError("the paired drift disagrees with its closed form")
                row["replicas"][mode][sample] = result
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sigma", type=float, default=-48.0, help="signed ratio Omega_e / omega")
    parser.add_argument("--x0", type=float, nargs=3, default=[0.0, 0.0, 0.0],
                        help="dimensionless integer-time start, scaled by omega / v_perp0")
    args = parser.parse_args()
    if not math.isfinite(args.sigma) or args.sigma > -STEP_COUNTS[-1] / FINAL_TIME:
        parser.error("the electron ratio must give abs(Omega_e)*dt >= 1 at the finest level")
    if not all(map(math.isfinite, args.x0)):
        parser.error("the integer-time position must be finite")
    b0 = [2.0 / math.sqrt(5.0), 0.0, 1.0 / math.sqrt(5.0)]
    initial = args.x0 + [INITIAL_PARALLEL]
    results = {
        "classification": "design replay, no production qualification",
        "sigma": args.sigma,
        "theta": 0.5,
        "dimensionless_horizon": FINAL_TIME,
        "initial_half_position": "sampled from the ON continuum reference for all replica branches",
        "inductive_unstable_exponent_over_omega": growth_rate(b0, args.sigma),
        "cases": {},
    }
    fixtures = (
        ("inductive", b0, initial, [0.0, 0.05, 0.0]),
        ("planar", AXES[0], ZERO + [INITIAL_PARALLEL], [0.0, 0.0, 0.05]),
    )
    for forcing, initial_b, initial_state, electric_nonzero in fixtures:
        for case, e0 in (("e1", ZERO), ("e2", electric_nonzero)):
            results["cases"][f"{forcing}-{case}"] = {
                "dimensionless_initial_state_at_t0": initial_state,
                "dimensionless_b0": initial_b,
                "e0_lab_at_t0": e0,
                "levels": compare_case(initial_b, args.sigma, forcing, initial_state, e0),
            }
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
