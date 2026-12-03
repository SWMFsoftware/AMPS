#!/usr/bin/env python3
"""Score the opt-in GC S2 production deposit, gather and stored curl."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from check_center_halo import BLOCK, BLOCK_ORIGINS, PHYSICAL, SIDE, canonical, spline


LIMIT = 1.0e-12
ZERO = Fraction(0)
LIGHT_SPEED_SI = 299792458
MARKERS = {
    0: (Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 8), Fraction(2)),
    1: (Fraction(15, 4), Fraction(15, 4), Fraction(15, 4), Fraction(3, 16), Fraction(3)),
    2: (Fraction(17, 4), Fraction(15, 4), Fraction(17, 4), Fraction(1, 4), Fraction(3, 2)),
    3: (Fraction(31, 4), Fraction(31, 4), Fraction(31, 4), Fraction(5, 16), Fraction(5, 2)),
}


def numbers(words):
    return tuple(Fraction(float(word)) for word in words)


def derivative(distance):
    radius = abs(distance)
    if radius < Fraction(1, 2):
        return -2 * distance
    if radius < Fraction(3, 2):
        return (Fraction(3, 2) - radius) * (1 if distance < 0 else -1)
    return ZERO


def read_run(directory, ranks, periodic, physical_unit=None, storage=None):
    constants = None
    markers, moments, currents, gathers, rows = {}, {}, {}, {}, {}
    configs = {"P": (1, 5, markers), "G": (1, 6, gathers), "M": (6, 3, moments),
               "J": (6, 6, currents), "R": (5, 1, rows)}
    if storage is not None:
        configs["S"] = (6, 2, storage)
    for rank in range(ranks):
        path = directory / f"center-production-rank-{rank:03}.txt"
        with path.open() as file:
            header = file.readline().split()
            if header[:4] != ["I", str(rank), str(ranks), str(int(periodic))] or len(header) != 7:
                raise ValueError(f"invalid rank or build configuration in {path.name}")
            observed = numbers(header[4:])
            if constants is not None and constants != observed:
                raise ValueError("inconsistent solver units across ranks")
            constants = observed
            if physical_unit:
                dt = 0.125 / LIGHT_SPEED_SI if physical_unit == "si" else 0.125
                field = 1.0e-4 if physical_unit == "si" else 1.0
                tag, measured_dt, measured_field = file.readline().split()
                if tag != "U" or float(measured_dt) != dt or float(measured_field) != field:
                    raise ValueError("physical smoke did not use the equivalent time step and field reference")
            for line in file:
                tag, *words = line.split()
                if tag not in configs:
                    raise ValueError(f"unexpected record {line.rstrip()}")
                key_count, value_count, table = configs[tag]
                if len(words) != key_count + value_count:
                    raise ValueError(f"malformed record {line.rstrip()}")
                key = tuple(map(int, words[:key_count]))
                if tag in ("P", "G"):
                    key = key[0]
                if tag == "R" and periodic:
                    key = tuple(axis % SIDE for axis in key[:3]) + key[3:]
                if key in table:
                    raise ValueError(f"duplicate {tag} record at {key}")
                values = numbers(words[key_count:])
                if tag == "S" and values[0] != rank:
                    raise ValueError(f"corner storage rank disagrees with {path.name}")
                table[key] = values
    return constants, markers, moments, currents, gathers, rows


def deposit_reference(markers, periodic, conversion, h):
    # B=(0,0,1), and only the z component of M is nonzero. Use the same
    # reference weights to evaluate the trial gather and its derivative.
    moments = dict.fromkeys(PHYSICAL, ZERO)
    trial = {}
    for number, (*xyz, mu, weight) in markers.items():
        gather = [ZERO] * 4
        supports = [range(int(x) - 1, int(x) + 2) for x in xyz]
        for raw in product(*supports):
            displacement = [x - (index + Fraction(1, 2)) for x, index in zip(xyz, raw)]
            sx, sy, sz = map(spline, displacement)
            target = canonical(raw, periodic)
            shape = sx * sy * sz
            moments[target] -= mu * weight * conversion * shape / h**3
            if target == (0, 0, 0):
                gather[0] += shape
                gather[1] += derivative(displacement[0]) * sy * sz
                gather[2] += sx * derivative(displacement[1]) * sz
                gather[3] += sx * sy * derivative(displacement[2])
        trial[number] = (ZERO, ZERO, *gather)
    return moments, trial


def curl_reference(moments, periodic, h, light_speed):
    # At corner n, each derivative is the difference between the average
    # over four centres on its upper face and those on its lower face.
    # With only M_z, curl M=(d_y M_z,-d_x M_z,0). At physical boundaries
    # the declared face operator contains only real centres.
    def value(cell):
        if periodic:
            return moments[canonical(cell, True)]
        return moments.get(cell, ZERO)

    def face(n, axis, side):
        spans = [(side,) if d == axis else (-1, 0) for d in range(3)]
        return sum(value(tuple(a + b for a, b in zip(n, shift))) for shift in product(*spans)) / 4

    corner_side = SIDE if periodic else SIDE + 1
    return {
        n: ((face(n, 1, 0) - face(n, 1, -1)) * light_speed / h,
            (face(n, 0, -1) - face(n, 0, 0)) * light_speed / h, ZERO)
        for n in product(range(corner_side), repeat=3)
    }


def expected_views(periodic, centres):
    step = range(-1, BLOCK + 1) if centres else range(BLOCK + 1)
    result = set()
    for block in BLOCK_ORIGINS:
        for shift in product(step, repeat=3):
            raw = tuple(a + b for a, b in zip(block, shift))
            if periodic or not centres or raw in PHYSICAL:
                result.add(block + raw)
    return result


def score(directory, periodic, ranks, physical_unit=None, compare_norm=None):
    units, markers, moments, currents, gathers, rows = read_run(directory, ranks, periodic, physical_unit)
    expected_units = (1000, 100, 100 * LIGHT_SPEED_SI) if physical_unit == "si" else (1, 1, 1)
    if units != expected_units:
        raise ValueError("smoke requires declared solver units")
    if physical_unit:
        mu_scale = Fraction(1000 if physical_unit == "si" else 1, 2**60)
        weight_scale = 2**60
        markers = {key: (*v[:3], v[3] / mu_scale, v[4] / weight_scale) for key, v in markers.items()}
    if markers != MARKERS:
        raise ValueError("smoke requires all four declared GC marker states and weights")
    if gathers.keys() != MARKERS.keys() or moments.keys() != expected_views(periodic, True):
        raise ValueError("missing marker gather or assembled centre view")
    if currents.keys() != expected_views(periodic, False):
        raise ValueError("missing stored current view")

    # For the declared SI counterpart h=100 cm, B0=1 G, and c=100 c_SI
    # cm/s. Thus M_G/B0 has the same numeric value and J_G / (c B0 / h)
    # flows back to the dimensionless reference. B and its gradient are
    # recorded in input units. The m-to-code length ratio is exactly one.
    if physical_unit == "si":
        currents = {key: tuple(v / LIGHT_SPEED_SI for v in vector) for key, vector in currents.items()}
        rows = {key: (vector[0] / LIGHT_SPEED_SI,) for key, vector in rows.items()}
        gathers = {key: tuple(10000 * v for v in vector) for key, vector in gathers.items()}
    expected_m, expected_g = deposit_reference(markers, periodic, Fraction(1), Fraction(1))
    expected_j = curl_reference(expected_m, periodic, Fraction(1), Fraction(1))
    moment_scale = max(map(abs, expected_m.values()))
    current_scale = max(abs(component) for vector in expected_j.values() for component in vector)
    if not moment_scale or not current_scale or not any(expected_j[4, 4, 4]):
        raise ValueError("production smoke has no current at the shared central vertex")
    upper = Fraction(22 if periodic else 31, 32) ** 3
    if expected_g[0][2] != upper:
        raise ValueError("trial gather does not exercise the stated low-corner coefficient")

    def max_delta(actual, expected):
        return max(abs(x - y) for x, y in zip(actual, expected, strict=True))

    moment_error = max(max_delta(value, (ZERO, ZERO, expected_m[canonical(key[3:], periodic)]))
                       for key, value in moments.items()) / moment_scale
    diagnostic_error = 0
    store_error = 0
    for key, value in currents.items():
        xyz = canonical(key[3:], True) if periodic else key[3:]
        expected = expected_j[xyz]
        diagnostic_error = max(diagnostic_error, max_delta(value[:3], expected))
        store_error = max(store_error, max_delta(value[3:], expected))
    diagnostic_error /= current_scale
    store_error /= current_scale
    gather_error = max(max_delta(gathers[marker], expected_g[marker]) for marker in markers)
    reference_work = moments[0, 0, 0, 0, 0, 0][2]
    marker_work = -sum(v[3] * v[4] * gathers[marker][2] for marker, v in markers.items())
    work_error = abs(reference_work - marker_work) / (abs(reference_work) + abs(marker_work))

    row_count = SIDE**3 * 3
    interior = range(SIDE) if periodic else range(1, SIDE)
    ampere_rows = set(product(interior, interior, interior, range(3)))
    if len(rows) != row_count or {key[:4] for key in rows if key[-1] == 1} != ampere_rows:
        raise ValueError("incorrect Ampère row coverage or duplicate current taps")
    rhs_error = max(abs(value[0] - expected_j[xyz[:3]][xyz[3]])
                    for xyz, value in rows.items() if xyz[-1] == 1) / current_scale

    metrics = {"relative_moment_error": moment_error, "relative_diagnostic_current_error": diagnostic_error,
               "relative_stored_current_error": store_error, "relative_rhs_current_error": rhs_error,
               "absolute_trial_gather_gradient_error": gather_error, "relative_adjoint_trial_error": work_error}
    if compare_norm:
        _, _, norm_m, norm_j, norm_g, norm_rows = read_run(compare_norm, ranks, periodic, "norm")
        metrics.update(relative_si_norm_moment_error=max(max_delta(moments[key], norm_m[key]) for key in moments) / moment_scale,
                       relative_si_norm_current_error=max(max_delta(currents[key], norm_j[key]) for key in currents) / current_scale,
                       relative_si_norm_rhs_error=max(max_delta(rows[key], norm_rows[key]) for key in rows) / current_scale,
                       absolute_si_norm_gather_error=max(max_delta(gathers[key], norm_g[key]) for key in gathers))
    return {"status": "PASS" if max(metrics.values()) <= LIMIT else "FAIL",
            "moments": len(moments), "corner_views": len(currents), "ampere_rows": len(ampere_rows),
            "low_corner_trial_gather": float(gathers[0][2]), "central_corner_expected_current":
                [float(x) for x in expected_j[4, 4, 4]],
            **{name: float(value) for name, value in metrics.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("boundary", choices=("bounded", "periodic"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    parser.add_argument("--physical-unit", choices=("norm", "si"))
    parser.add_argument("--compare-norm", type=Path, help="matching physically equivalent normalized run")
    args = parser.parse_args()
    result = {"scope": "GCV-02 production S2 smoke", "boundary": args.boundary, "ranks": args.ranks}
    try:
        result.update(score(args.directory, args.boundary == "periodic", args.ranks, args.physical_unit, args.compare_norm))
    except (KeyError, ValueError, OSError, OverflowError, ZeroDivisionError) as error:
        result.update(status="ERROR", reason=str(error))
    artifact = "unit_comparison.json" if args.compare_norm else "result.json"
    (args.directory / artifact).write_text(json.dumps(result, indent=2) + "\n")
    print(f"production {args.boundary} np{args.ranks}: {result['status']}", result.get("reason", ""))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
