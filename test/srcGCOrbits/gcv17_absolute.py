#!/usr/bin/env python3
"""Independent absolute-trajectory planner for a proposed GCV-17 fixture."""

import argparse
import json
import math
from decimal import Decimal as D, localcontext
from pathlib import Path

from gcv17_replay import AXES, STEP_COUNTS, ZERO, add, cross, dot, nrm, perpendicular, rotate, scl, sub


SIGMA = -672
U0 = 1.0 / 512.0
BOX_HALF_WIDTH = 0.02
MODES = ("tangent", "off", "reverse", "chord", "no-predictor")


def atan_inverse(denominator, terms):
    inverse = 1 / D(denominator)
    power = inverse
    value = D(0)
    for i in range(terms):
        value += power / (2 * i + 1)
        power *= -inverse * inverse
    return value


def small_angle(phase, terms):
    sine = sin_term = phase
    cosine = cos_term = D(1)
    for i in range(1, terms):
        factor = -phase * phase / (2 * i)
        cos_term *= factor / (2 * i - 1)
        sin_term *= factor / (2 * i + 1)
        sine += sin_term
        cosine += cos_term
    return sine, cosine


def absolute_oracle(steps, mode, precision):
    """Scalar R1 map using the basis that rotates with B at integer times."""
    with localcontext() as context:
        context.prec = precision
        # Machin's identity. The error of each arctan series is at most
        # its first omitted term. The small-angle series use |h| < 0.013.
        T = 8 * atan_inverse(5, precision) - 2 * atan_inverse(239, precision)
        h = T / steps
        sine, cosine = small_angle(h, precision)
        half_sine, half_cosine = small_angle(h / 2, precision)
        # At the start of each step the old electric field is Z*r.
        # The half buffer is its interval mean, Z*(A*r + C*q).
        A, C = sine / h, (1 - cosine) / h
        u0 = D(1) / 512
        u = u0
        initial_radial = u * (T / 2 - h / 2)
        initial_azimuth = -2 * u
        r = half_cosine * initial_radial - half_sine * initial_azimuth
        q = half_sine * initial_radial + half_cosine * initial_azimuth
        z = -u * h / (2 * SIGMA)
        direction_sign = {"off": 0, "reverse": -1}.get(mode, 1)

        max_parallel_error = D(0)
        for _ in range(steps):
            next_u = cosine * u if mode == "chord" else u
            rstar, qstar = r, q
            if mode != "no-predictor":
                rstar += h * next_u / 2
                qstar += h * (A * r + C * q) / 2
            # Advance in the old basis, then shift to the new one.
            rnew = r + h * next_u
            qnew = q + h * (A * rstar + C * qstar)
            r, q = cosine * rnew + sine * qnew, -sine * rnew + cosine * qnew
            z += (direction_sign * next_u * sine + 2 * ((A - 1) * rstar + C * qstar)) / SIGMA
            u = next_u
            max_parallel_error = max(max_parallel_error, abs(u - u0))

        # Compare with the exact ON orbit at T+h/2 in the integer T basis.
        final_radial = -u0 * (T / 2 + h / 2)
        final_azimuth = -2 * u0
        r_reference = half_cosine * final_radial - half_sine * final_azimuth
        q_reference = half_sine * final_radial + half_cosine * final_azimuth
        z_reference = -u0 * (T + h / 2) / SIGMA
        error = ((r - r_reference)**2 + (q - q_reference)**2 + (z - z_reference)**2).sqrt()
        signal = abs(u0 * T / SIGMA)
        return (r, q, z), error / signal, max_parallel_error


def laboratory_replay(steps, mode):
    """Vector R1 equations in the laboratory frame for a separate check."""
    T = math.pi / 2.0
    h = T / steps
    x = rotate(h / 2.0, [U0 * (T / 2.0 - h / 2.0), -2.0 * U0, -U0 * h / (2.0 * SIGMA)])
    u = U0
    b0 = AXES[0]
    startup_effective = sub([0.0, 0.0, x[0]], scl(u / SIGMA, AXES[1]))
    lagged_vgc = add(scl(u, b0), cross(startup_effective, b0))
    max_radius = nrm(x)
    max_e = 0.0
    work = []
    for n in range(steps):
        phase = n * h
        old_b, next_b = rotate(phase, b0), rotate(phase + h, b0)
        chord = sub(old_b, rotate(phase - h, b0))
        if mode == "off":
            lag = ZERO
        elif mode == "chord":
            lag = chord
        else:
            lag = scl(-1.0 if mode == "reverse" else 1.0, perpendicular(old_b, chord))
        half_b = scl(math.sin(h / 2.0) / (h / 2.0), rotate(phase + h / 2.0, b0))

        def speed(position, stream, input_u):
            e = [0.0, 0.0, dot(half_b, position)]
            effective = sub(e, scl(input_u / (SIGMA * h), lag))
            gc = add(scl(stream, old_b), cross(effective, old_b))
            pol = [0.0, 0.0, 2.0 * (e[2] - dot(old_b, position)) / (SIGMA * h)]
            return gc, pol

        # Electric fields are along z, so the frozen direction derivative
        # is the only possible parallel contribution in this fixture.
        next_u = u * (1.0 - dot(old_b, lag))
        predictor = x
        if mode != "no-predictor":
            start_gc, start_pol = speed(x, next_u, u)
            predictor = add(x, scl(h / 2.0, add(start_gc, start_pol)))
        response, _ = speed(x, (u + next_u) / 2.0, u)
        transport, polarization = speed(predictor, next_u, next_u)
        work_residual = 0.0 if mode == "off" else u * (
            dot(lagged_vgc, perpendicular(old_b, sub(next_b, old_b))) - dot(lag, response))
        work.append(work_residual)
        x = add(x, scl(h, add(transport, polarization)))
        max_radius = max(max_radius, nrm(x), nrm(predictor))
        max_e = max(max_e, abs(dot(half_b, predictor)))
        lagged_vgc = transport
        u = next_u
    diagnostics = {
        "max_marker_or_predictor_radius": max_radius,
        "max_predictor_half_e_over_Bvperp0": max_e,
        "moving_magnetization_startup_residual": work[0],
        "moving_magnetization_max_abs_step_residual": max(map(abs, work)),
        "moving_magnetization_sum_abs_residual": math.fsum(map(abs, work)),
    }
    return rotate(-T, x), diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    T = math.pi / 2.0
    signal = abs(U0 * T / SIGMA)
    # Proposed linked integrity budgets. A future scorer checks these
    # independently from the field snapshots and the stage records.
    # The response-velocity allowance below includes the parallel kick.
    velocity_allowance = 1.0e-11
    parallel_allowance = 9.0e-12
    initial_position_allowance = 1.0e-13
    lipschitz = 1.002
    position_allowance = (math.exp(lipschitz * T) * initial_position_allowance
                          + velocity_allowance * math.expm1(lipschitz * T) / lipschitz) / signal
    results = {
        "classification": "design replay",
        "sigma": SIGMA,
        "dimensionless_final_time": T,
        "dimensionless_initial_position": [U0 * T / 2.0, -2.0 * U0, 0.0],
        "dimensionless_initial_parallel_velocity": U0,
        "dimensionless_box_half_width": BOX_HALF_WIDTH,
        "suggested_uniform_cells_per_dimension": 16,
        "dimensionless_dbdt_displacement_reference_T": signal,
        "proposed_linked_integrity_allowances": {
            "initial_position": initial_position_allowance,
            "parallel_velocity": parallel_allowance,
            "R1_stage_velocity_including_parallel": velocity_allowance,
            "relative_endpoint_perturbation": position_allowance,
        },
        "proposed_roundoff_parallel_gate": 1.0e-10,
        "levels": [],
    }
    previous_error = None
    for steps in STEP_COUNTS:
        h = T / steps
        level = {"steps": steps, "omega_dt": h, "cyclotron_dt": abs(SIGMA) * h, "modes": {}}
        for mode in MODES:
            endpoint, error, parallel = absolute_oracle(steps, mode, 76)
            _, coarse_error, _ = absolute_oracle(steps, mode, 52)
            lab_endpoint, diagnostics = laboratory_replay(steps, mode)
            cross_check = nrm(sub(lab_endpoint, list(map(float, endpoint)))) / signal
            precision_difference = abs(float(error - coarse_error))
            if cross_check > 5.0e-10 or precision_difference > 1.0e-42:
                raise ArithmeticError("independent reference cross-check failed")
            level["modes"][mode] = {
                "e_db": float(error),
                "e_v_exact_arithmetic": float(parallel),
                "relative_position_cross_check": cross_check,
                "e_db_precision_refinement_difference": precision_difference,
                **diagnostics,
            }
        error = level["modes"]["tangent"]["e_db"]
        level["tangent_e_db_over_omega_dt"] = error / h
        level["tangent_e_db_upper_with_linked_allowance"] = error + position_allowance
        level["a_priori_support_limit"] = h
        level["proposed_gate_limit"] = 2.0 * h
        if (error + position_allowance > h or level["cyclotron_dt"] < 1.0
                or level["modes"]["tangent"]["max_marker_or_predictor_radius"] >= BOX_HALF_WIDTH):
            raise ArithmeticError("the proposed tangent trajectory lacks fixture support")
        if level["modes"]["off"]["e_db"] < 0.5:
            raise ArithmeticError("the OFF control lacks separation")
        if any(level["modes"][mode]["e_db"] <= 2.0 * h for mode in ("reverse", "chord", "no-predictor")):
            raise ArithmeticError("a planted incorrect update passed the proposed absolute gate")
        if previous_error is not None:
            level["tangent_observed_order"] = math.log2(previous_error / error)
            lower_order = math.log2((previous_error - position_allowance) / (error + position_allowance))
            level["tangent_order_lower_with_linked_allowance"] = lower_order
            if lower_order < 0.9:
                raise ArithmeticError("the proposed trajectory lacks the required convergence")
        previous_error = error
        results["levels"].append(level)
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
