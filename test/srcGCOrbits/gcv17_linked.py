#!/usr/bin/env python3
"""Score the linked GCV-17 quarter-turn fixture and its recorded operators."""

import argparse
import json
import math
from pathlib import Path

from gcv17_absolute import BOX_HALF_WIDTH, SIGMA, U0
from gcv17_replay import AXES, STEP_COUNTS, ZERO, add, cross, dot, nrm, perpendicular, rotate, scl, sub


T = math.pi / 2.0
SIGNAL = abs(U0 * T / SIGMA)
POSITION_TOL = 1.0e-13
ROUND_OFF_V = 1.0e-13


class NumericFailure(Exception):
    """A complete, interpretable fixture missed a numerical gate."""


def require(condition, reason, error=NumericFailure):
    if not condition:
        raise error(reason)


def vector_rows(path):
    with path.open() as stream:
        return [list(map(float, line.split())) for line in stream if not line.startswith("#") and line.strip()]


def read_trace(path):
    buffers, records, moments = {}, {}, {}
    with path.open() as stream:
        _, test, unit, count, h, vel, length = next(stream).split()
        require(test == "GCV-17", "unexpected trace header", ValueError)
        for line in stream:
            kind, step, *values = line.split()
            index, values = int(step), list(map(float, values))
            if kind == "B" and len(values) == 1:
                key, container = index, buffers
            elif kind == "M" and len(values) == 4:
                key, container = index, moments
            elif kind == "R" and len(values) == 28 and values[0] in (0.0, 1.0):
                key, container = (index, int(values[0])), records
                values = values[1:]
            else:
                raise ValueError(f"malformed trace row {line.strip()}")
            require(key not in container and all(map(math.isfinite, values)),
                    "repeated or nonfinite trace row", ValueError)
            container[key] = values
    return unit, int(count), float(h), float(vel), float(length), buffers, records, moments


def trajectory_reference(phase):
    return rotate(phase, [U0 * (T / 2.0 - phase), -2.0 * U0, -U0 * phase / SIGMA])


def fields_reference(phase, h):
    b = rotate(phase, AXES[0])
    half_b = scl(math.sin(h / 2.0) / (h / 2.0), rotate(phase + h / 2.0, AXES[0]))
    direction_rate = scl(math.sin(h) / h, rotate(phase, AXES[1]))
    return b, half_b, direction_rate


def independent_response(field, gradient, eold, ehalf, rate, vinput, vstream, h):
    beta = nrm(field)
    b = scl(1.0 / beta, field)
    grad_beta = [dot(b, row) for row in gradient]
    db = [scl(1.0 / beta, perpendicular(b, row)) for row in gradient]
    curl = [db[1][2]-db[2][1], db[2][0]-db[0][2], db[0][1]-db[1][0]]
    star = add(field, scl(vinput / SIGMA, curl))
    star_parallel = dot(star, b)
    direction = scl(1.0 / star_parallel, star)
    effective = sub(ehalf, add(scl(0.5 / SIGMA, grad_beta), scl(vinput / SIGMA, rate)))
    gc = add(scl(vstream, direction), scl(1.0 / star_parallel, cross(effective, b)))
    pol = scl(2.0 / (SIGMA * h * beta * beta), perpendicular(b, sub(ehalf, eold)))
    return add(gc, pol), gc, h * SIGMA * dot(direction, effective), grad_beta, curl, star_parallel


def audit_stage(row, b_ref, half_b, rate_ref, vinput, vstream, h):
    x, B, g = row[:3], row[3:6], [row[6:9], row[9:12], row[12:15]]
    eold, ehalf, rate, velocity = row[15:18], row[18:21], row[21:24], row[24:27]
    require(nrm(x) < BOX_HALF_WIDTH - 2.0 * (2.0 * BOX_HALF_WIDTH / 16.0),
            "marker or predictor is outside the interior interpolation region")
    beta = nrm(B)
    b = scl(1.0 / beta, B)
    old_ref, half_ref = scl(dot(b_ref, x), AXES[2]), scl(dot(half_b, x), AXES[2])
    require(b[2] == 0.0 and abs(beta - 1.0) <= 1.0e-12 and nrm(sub(b, b_ref)) <= 1.0e-12,
            "magnetic gather does not match the absolute fixture")
    require(eold[:2] == [0.0, 0.0] and ehalf[:2] == [0.0, 0.0]
            and max(nrm(sub(eold, old_ref)), nrm(sub(ehalf, half_ref))) <= 1.0e-13,
            "electric gather does not match the frozen time levels")
    require(nrm(sub(rate, rate_ref)) <= 1.5e-9 and abs(dot(rate, b)) <= 1.0e-12,
            "stored magnetic rate violates the tangent allowance")
    v_pred, gc, kick, grad_beta, curl, star_parallel = independent_response(B, g, eold, ehalf, rate,
                                                                            vinput, vstream, h)
    require(nrm(grad_beta) <= 1.0e-11 and nrm(curl) <= 1.5e-9 and abs(star_parallel - 1.0) <= 1.0e-12,
            "magnetic gradients lack the roundoff support of the planar fixture")
    require(nrm(sub(v_pred, velocity)) <= ROUND_OFF_V, "transport differs from the independent old-field response")
    ideal, _, _, _, _, _ = independent_response(b_ref, [ZERO, ZERO, ZERO], old_ref, half_ref, rate_ref, U0, U0, h)
    velocity_error = nrm(sub(velocity, ideal))
    require(velocity_error <= 1.0e-11, "transport does not satisfy the linked error allowance")
    return x, b, beta, gc, kick, velocity, velocity_error


def score_case(directory, expected_steps, enabled):
    unit, steps, h, vunit, xunit, buffers, records, moments = read_trace(directory / "gcv17.dat")
    trajectory = vector_rows(directory / "traj.dat")
    require(steps == expected_steps and abs(steps * h - T) <= 1.0e-15, "incorrect phase extent", ValueError)
    require(len(trajectory) == steps + 1 and set(buffers) == set(range(steps + 1)),
            "incomplete linked trajectory", ValueError)
    # A complete row reporting a lost marker is a failed trajectory. A short,
    # non-finite or misnumbered row does not provide a trajectory to score.
    require(all(len(row) == 17 and row[0] == i and all(map(math.isfinite, row))
                for i, row in enumerate(trajectory)), "invalid trajectory row", ValueError)
    require(all(len(row) == 17 and row[0] == i and row[16] == 1 and all(map(math.isfinite, row))
                for i, row in enumerate(trajectory)), "invalid trajectory row or lost marker")
    require(vunit > 0.0 and xunit > 0.0, "invalid trajectory scaling", ValueError)
    require(max(row[0] for row in buffers.values()) <= 1.0e-12, "magnetic buffer integrity failed")
    positions = [scl(1.0 / xunit, row[2:5]) for row in trajectory]
    parallel = [row[5] / vunit for row in trajectory]
    require(nrm(sub(positions[0], trajectory_reference(h / 2.0))) <= 1.0e-13
            and abs(parallel[0] - U0) <= 1.0e-14, "incorrect staggered initial state")
    e_db = nrm(sub(positions[-1], trajectory_reference(T + h / 2.0))) / SIGNAL
    e_v = max(abs(u - U0) for u in parallel)
    result = {"unit": unit, "steps": steps, "e_db": e_db, "e_v": e_v, "max_field_buffer_error": max(row[0] for row in buffers.values())}
    if not enabled:
        require(not records and not moments and e_db >= 0.5, "OFF build did not expose the missing direction drift")
        return result

    require(e_db <= 2.0 * h and e_v <= 1.0e-10, "absolute or parallel trajectory gate failed")
    require(len(records) == 2 * steps and len(moments) == steps,
            "incomplete lagged stage or magnetization trace", ValueError)
    lagged = [U0, positions[0][0], U0 / SIGMA]
    sum_kick_error = 0.0
    max_velocity_error, max_moment_error, max_adjoint_error = 0.0, 0.0, 0.0
    work_residual = []
    for n in range(steps):
        phase, step = n*h, n+1
        b, half_b, rate_ref = fields_reference(phase, h)
        old, predictor = records[step, 0], records[step, 1]
        require(old[21:24] == predictor[21:24], "the predictor changed the frozen particle rate")
        old_x, old_b, old_beta, _, kick, vprime, old_v_error = audit_stage(
            old, b, half_b, rate_ref, parallel[n], parallel[n+1], h)
        pred_x, _, _, vgc, _, transport, pred_v_error = audit_stage(
            predictor, b, half_b, rate_ref, parallel[n+1], parallel[n+1], h)
        require(nrm(sub(old_x, positions[n])) <= POSITION_TOL, "old response used the wrong marker")
        require(nrm(sub(pred_x, add(old_x, scl(h / 2.0, vprime)))) <= POSITION_TOL, "predictor position does not match R1")
        require(nrm(sub(positions[n+1], add(old_x, scl(h, transport)))) <= h * ROUND_OFF_V,
                "committed displacement does not match R1")
        require(nrm(sub(transport, scl(1.0 / vunit, trajectory[n+1][7:10]))) <= ROUND_OFF_V,
                "the particle record does not contain the selected transport velocity")
        sum_kick_error += abs(parallel[n+1] - parallel[n] - kick)
        max_velocity_error = max(max_velocity_error, old_v_error, pred_v_error)

        # Both magnetic moments are physical centre sums in w*m*vperp^2/B0.
        # The actual old-position direction projects the velocity committed
        # at the previous transport predictor, excluding polarization.
        moving, observed_field_work = moments[step][:3], moments[step][3]
        expected_moment = scl(parallel[n] / old_beta, perpendicular(old_b, lagged))
        max_moment_error = max(max_moment_error, nrm(sub(moving, expected_moment)))
        delta_b = sub(rotate(phase+h, AXES[0]), b)
        expected_work = dot(add(moving, scl(-0.5, old_b)), delta_b)
        max_adjoint_error = max(max_adjoint_error, abs(expected_work - observed_field_work))
        _, measured_gc_response, _, _, _, _ = independent_response(
            old[3:6], [old[6:9], old[9:12], old[12:15]], old[15:18], old[18:21], old[21:24],
            parallel[n], (parallel[n]+parallel[n+1])/2.0, h)
        work_residual.append(dot(moving, delta_b) - parallel[n]*h*dot(old[21:24], measured_gc_response))
        lagged = vgc
    require(sum_kick_error <= 5.0e-14, "cumulative parallel arithmetic allowance")
    require(max_moment_error <= 2.0e-14, "moving moment differs from the independently reconstructed D34 state")
    require(max_adjoint_error <= 2.0e-14, "centre moment and field magnetization work have inconsistent sign or normalization")
    result.update({"max_stage_velocity_error": max_velocity_error, "max_moving_moment_error": max_moment_error,
                   "max_adjoint_work_error": max_adjoint_error, "sum_kick_error": sum_kick_error,
                   "work_startup": work_residual[0], "max_abs_work": max(map(abs, work_residual)),
                   "sum_abs_work": math.fsum(map(abs, work_residual))})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("--unit", choices=("norm", "si"), required=True)
    parser.add_argument("--mode", choices=("lagged", "off"), default="lagged")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        rows = [score_case(args.runs/f"{args.unit}-{args.mode}-L{level}", steps, args.mode == "lagged")
                for level, steps in enumerate(STEP_COUNTS)]
        require(all(row["unit"] == args.unit.upper() for row in rows), "unexpected unit system", ValueError)
        orders = [math.log2(a["e_db"] / b["e_db"]) for a, b in zip(rows, rows[1:])]
        if args.mode == "lagged":
            require(min(orders) >= 0.9, "linked GCV-17 convergence order")
        result = {"status": "PASS", "rows": rows, "orders": orders}
    except NumericFailure as exc:
        result = {"status": "FAIL", "reason": str(exc)}
    except (ValueError, ArithmeticError, OSError, IndexError, KeyError, StopIteration) as exc:
        result = {"status": "ERROR", "reason": str(exc) or type(exc).__name__}
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    raise SystemExit({"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]])


if __name__ == "__main__":
    main()
