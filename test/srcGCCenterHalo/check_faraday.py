#!/usr/bin/env python3
"""Independent periodic S2/Faraday and bounded quiet-lattice references."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import struct

from check_center_halo import BLOCK, PHYSICAL, SIDE, canonical, spline
from check_production import expected_views


EPSILON = 2**-53
MARKER_COUNT = 4096
SEED = 0x8b972c40d63f2985
UNIT_VECTOR = (0.0, 0.0, 1.0)


def read_case(directory, ranks, periodic, unit="norm"):
    records = {tag: {} for tag in ("P", "M", "J", "D", "E", "W")}
    sizes = {"P": (1, 5), "M": (6, 3), "J": (6, 6), "D": (6, 6), "E": (3, 3), "W": (1, 6)}
    time = None
    si = unit == "si"
    c_si = 299792458.0
    t_b = 1e-4
    normalized_step = 0.125
    expected_units = (1e3, 100.0, 100.0*c_si) if si else (1.0, 1.0, 1.0)
    expected_step = normalized_step/c_si if si else normalized_step
    for rank in range(ranks):
        path = directory / f"center-production-rank-{rank:03}.txt"
        with path.open() as file:
            header = file.readline().split()
            if header[:4] != ["I", str(rank), str(ranks), str(int(periodic))] or tuple(map(float, header[4:])) != expected_units:
                raise ValueError(f"fixture {path.name} requires its declared unit system and MPI layout")
            if si:
                tag, step, reference = file.readline().split()
                if tag != "U" or (float(step), float(reference)) != (expected_step, t_b):
                    raise ValueError("invalid SI Faraday or quiet reference scales")
            if periodic:
                tag, step, electric, magnetic, scale, seed = file.readline().split()
                row = (float(step), float(electric), float(magnetic), int(scale), int(seed))
                if si:
                    if row[:3] != (expected_step, 1e6/(100.0*c_si), 1e4):
                        raise ValueError("unexpected SI Faraday time step or field conversion")
                    row = (normalized_step, 1.0, 1.0, row[3], row[4])
                if tag != "T" or (time is not None and row != time):
                    raise ValueError("inconsistent Faraday time step, units, scale or seed")
                time = row
            for line in file:
                tag, *words = line.split()
                if tag not in sizes:
                    raise ValueError(f"unknown record {tag}")
                key_count, value_count = sizes[tag]
                if len(words) != key_count + value_count:
                    raise ValueError(f"malformed record {line.rstrip()}")
                key = tuple(map(int, words[:key_count]))
                if tag == "E":
                    key = canonical(key, True)
                values = tuple(map(float, words[key_count:]))
                if not all(map(math.isfinite, values)):
                    raise ValueError(f"non-finite record {line.rstrip()}")
                if si:
                    if tag == "P":
                        values = (*values[:3], values[3]/math.ldexp(1e3,-60), math.ldexp(values[4],-60))
                    elif tag in ("W", "D"):
                        values = tuple(x/t_b for x in values)
                    elif tag == "E":
                        values = tuple(x/(c_si*t_b) for x in values)
                    elif tag == "J":
                        values = tuple(x/c_si for x in values)  # c_G B0/L0 in statA/cm^2
                table = records[tag]
                if key in table and (tag != "E" or table[key] != values):
                    raise ValueError(f"duplicate or inconsistent {tag} record at {key}")
                table[key] = values
    if records["P"].keys() != {(marker,) for marker in range(MARKER_COUNT)}:
        raise ValueError("missing marker inputs")
    if records["M"].keys() != expected_views(periodic, True) or records["J"].keys() != expected_views(periodic, False):
        raise ValueError("missing moment or current workspace views")
    return records, time


def owner_moments(records):
    return {xyz: records[tuple(i // BLOCK * BLOCK for i in xyz) + xyz] for xyz in PHYSICAL}


def owner_currents(records):
    return {xyz: records[tuple(i // BLOCK * BLOCK for i in xyz) + xyz][:3] for xyz in PHYSICAL}


def corners_of(cell, axis, side):
    axes = [(side,) if d == axis else (0, 1) for d in range(3)]
    return [canonical(tuple(a + b for a, b in zip(cell, shift)), True) for shift in product(*axes)]


def upper_minus_lower(field, cell, axis, component):
    return math.fsum(field[corner][component] / 4 for corner in corners_of(cell, axis, 1)) - math.fsum(
        field[corner][component] / 4 for corner in corners_of(cell, axis, 0))


def curl_e(field, cell):
    return tuple(upper_minus_lower(field, cell, a, b) - upper_minus_lower(field, cell, b, a)
                 for a, b in ((1, 2), (2, 0), (0, 1)))


def curl_m_at_corner(field, corner):
    # Centre-to-corner derivative from the four adjacent centres on each
    # side of the corner. Evaluate C2 directly from the independent M grid.
    def face(axis, side, component):
        spans = [(side,) if d == axis else (-1, 0) for d in range(3)]
        return math.fsum(field[canonical(tuple(a + b for a, b in zip(corner, shift)), True)][component] / 4
                         for shift in product(*spans))

    def derivative_at(axis, component):
        return face(axis, 0, component) - face(axis, -1, component)

    return tuple(derivative_at(a, b) - derivative_at(b, a) for a, b in ((1, 2), (2, 0), (0, 1)))


def dot(left, right):
    return math.fsum(a * b for a, b in zip(left, right, strict=True))


def max_component(vectors):
    return max(abs(c) for vector in vectors for c in vector)


def work_residual(left, right, absolute_scale):
    if absolute_scale == 0:
        raise ValueError("work fixture has vanishing input terms")
    return abs(left - right) / absolute_scale


def reference_shapes(xyz):
    per_axis = []
    for x in xyz:
        coordinate = Fraction(x)
        per_axis.append([(i, spline(coordinate - i - Fraction(1, 2)))
                         for i in range(math.floor(x) - 1, math.floor(x) + 2)])
    for (x, wx), (y, wy), (z, wz) in product(*per_axis):
        weight = wx * wy * wz
        if weight:
            yield canonical((x, y, z), True), float(weight)


def periodic_result(record, constants, expected_scale):
    dt, e_conv, b_conv, scale, seed = constants
    if (dt, e_conv, b_conv, scale, seed) != (0.125, 1.0, 1.0, expected_scale, SEED):
        raise ValueError("invalid periodic time, conversion, weight scale or seed")
    field_e = record["E"]
    views_bc = record["D"]
    if field_e.keys() != PHYSICAL or views_bc.keys() != record["M"].keys() or record["W"].keys() != record["P"].keys():
        raise ValueError("missing field levels or marker work records")

    owned_bc = owner_moments(views_bc)
    initial = {cell: values[:3] for cell, values in owned_bc.items()}
    if min(math.hypot(*v) for v in initial.values()) < 0.5:
        raise ValueError("periodic fixture has an invalid magnetic magnitude")
    delta = {cell: tuple(b - a for a, b in zip(v[:3], v[3:])) for cell, v in owned_bc.items()}
    curl = {cell: curl_e(field_e, cell) for cell in PHYSICAL}
    delta_scale = max_component(delta.values())
    if not delta_scale:
        raise ValueError("periodic fixture has vanishing Faraday increments")
    faraday_error = max(abs(values[d + 3] - values[d] + dt * curl[canonical(key[3:], True)][d])
                        for key, values in views_bc.items() for d in range(3)) / delta_scale

    contributors = defaultdict(list)
    marker_terms = []
    gather_error = 0.0
    for marker, (*xyz, mu, weight) in record["P"].items():
        if not all(0 < x < SIDE for x in xyz) or not 1 / 16 <= mu <= 3 / 16 or not scale <= weight <= 3 * scale:
            raise ValueError(f"marker {marker} outside the declared support")
        shapes = list(reference_shapes(xyz))
        gathered = tuple(math.fsum(s * initial[cell][d] for cell, s in shapes) for d in range(3))
        gathered_delta = tuple(math.fsum(s * delta[cell][d] for cell, s in shapes) for d in range(3))
        gather_error = max(gather_error, *(abs(v - w) for v, w in zip(record["W"][marker], gathered + gathered_delta)))
        abs_b = math.hypot(*gathered)
        direction = tuple(component / abs_b for component in gathered)
        for cell, shape in shapes:
            contributors[cell].append(tuple(-mu * weight * shape * b for b in direction))

        # Use the production gather on ΔB and the production old field
        # direction. The independent reference above verifies both gathers.
        production = record["W"][marker]
        direction = tuple(component / math.hypot(*production[:3]) for component in production[:3])
        marker_terms.append(mu * weight * dot(direction, production[3:]))

    reference = {cell: tuple(math.fsum(m[d] for m in contributors[cell]) for d in range(3)) for cell in PHYSICAL}
    moment_scale = max_component(reference.values())
    moment_error = max(abs(observed[d] - reference[canonical(key[3:], True)][d])
                       for key, observed in record["M"].items() for d in range(3)) / moment_scale
    max_contributors = max(map(len, contributors.values()))
    max_abs_sum = max(math.fsum(abs(term[d]) for term in terms) for terms in contributors.values() for d in range(3))
    operations = 80 + 2 * max_contributors
    error_bound = operations * EPSILON / (1 - operations * EPSILON) * max_abs_sum / moment_scale
    if error_bound > 1.0e-13:
        raise ValueError(f"periodic centre-reference roundoff bound exceeds 1e-13 ({error_bound})")

    currents = owner_currents(record["J"])
    current_scale = max_component(currents.values())
    if not current_scale:
        raise ValueError("periodic fixture has vanishing magnetization current")
    curl_reference = {corner: curl_m_at_corner(reference, corner) for corner in PHYSICAL}
    current_error = max_component(tuple(x - y for x, y in zip(currents[key], curl_reference[key]))
                                  for key in PHYSICAL) / max_component(curl_reference.values())
    replica_error = max(abs(v[d] - currents[canonical(key[3:], True)][d])
                        for key, v in record["J"].items() for d in range(3)) / current_scale
    divergence = max(abs(math.fsum(upper_minus_lower(currents, cell, d, d) for d in range(3)))
                     for cell in PHYSICAL) / current_scale

    moments = owner_moments(record["M"])
    grid_terms = [dot(field_e[cell], currents[cell]) for cell in PHYSICAL]
    curl_terms = [dot(moments[cell], curl[cell]) for cell in PHYSICAL]
    delta_terms = [dot(moments[cell], delta[cell]) for cell in PHYSICAL]
    grid_work, curl_work = map(math.fsum, (grid_terms, curl_terms))
    particle_work, delta_work = map(math.fsum, (marker_terms, delta_terms))
    grid_abs, curl_abs, delta_abs, particle_abs = [math.fsum(map(abs, x)) for x in (grid_terms, curl_terms, delta_terms, marker_terms)]
    i1 = work_residual(grid_work, curl_work, grid_abs + curl_abs)
    i3 = work_residual(particle_work, -delta_work, particle_abs + delta_abs)
    i4 = work_residual(particle_work, dt * grid_work, particle_abs + dt * grid_abs)
    limits = ((faraday_error, 1e-12), (moment_error, 1e-12), (current_error, 1e-12), (replica_error, 1e-12),
              (gather_error, 1e-12), (i1, 1e-10), (divergence, 1e-12), (i3, 1e-10), (i4, 1e-10))
    return {"status": "PASS" if all(value <= limit for value, limit in limits) else "FAIL", "max_contributors": max_contributors,
            "relative_moment_roundoff_bound": error_bound, "relative_moment_error": moment_error,
            "relative_faraday_error": faraday_error, "relative_curl_error": current_error,
            "relative_corner_replica_error": replica_error,
            "max_absolute_gather_error": gather_error, "rho_I1": i1, "rho_I2": divergence, "rho_I3": i3, "rho_I4": i4,
            "grid_work": dt * grid_work, "particle_work": particle_work, "negative_magnetization_work": -delta_work}


def bounded_result(record):
    for (index,), (*x, mu, weight) in record["P"].items():
        subcell = (index % 16, index // 16 % 16, index // 256)
        if tuple(x) != tuple(0.25 + 0.5 * i for i in subcell) or mu != 0.125 or weight != 1.0:
            raise ValueError("quiet-lattice marker does not match the frozen load")

    # For integer K, a uniform S2 quiet lattice sums to its cell density.
    # Here n=8, mu=1/8 and B=z-hat, so M=-z-hat exactly. D25 folds the
    # missing lattice contribution onto the reflected cell at every face.
    moment_error = max(abs(v[d] + UNIT_VECTOR[d]) for v in record["M"].values() for d in range(3))
    interior = [v for key, v in record["J"].items() if all(0 < i < SIDE for i in key[3:])]
    diagnostic = max_component(v[:3] for v in interior)
    stored = max_component(v[3:] for v in interior)
    limits = ((moment_error, 1e-12), (diagnostic, 1e-12), (stored, 1e-12))
    return {"status": "PASS" if all(value <= limit for value, limit in limits) else "FAIL",
            "relative_moment_error": moment_error, "rho_B": diagnostic,
            "scaled_stored_interior_current": stored, "interior_corner_views": len(interior)}


def check_weight_scaling(normal, doubled):
    # Sign-preserving power-of-two scaling must be bitwise for the measured
    # M and diagnostic J_M. Velocity current has its own separate contract.
    comparisons = 0
    for tag in ("M", "J"):
        table, reference = doubled[tag], normal[tag]
        if table.keys() != reference.keys():
            raise ValueError("mismatched matrix view set for bitwise scaling")
        for key, values in table.items():
            for observed, original in zip(values[:3], reference[key][:3]):
                if struct.pack("d", observed) != struct.pack("d", 2 * original):
                    return "FAIL", comparisons
                comparisons += 1
    return "PASS", comparisons


def check_decomposition(first, second):
    if first["P"] != second["P"] or first["E"] != second["E"] or first["D"] != second["D"]:
        raise ValueError("reproducibility layouts have different inputs or Faraday increments")

    def difference(tag):
        if first[tag].keys() != second[tag].keys():
            raise ValueError(f"{tag} layout records differ in coverage")
        absolute = max_component(tuple(x - y for x, y in zip(values[:3], second[tag][key][:3]))
                                 for key, values in first[tag].items())
        scale = max_component(value[:3] for value in first[tag].values())
        return absolute / scale if scale else absolute

    moment_error, current_error = map(difference, ("M", "J"))
    return {"decomposition_status": "PASS" if max(moment_error, current_error) <= 1e-12 else "FAIL",
            "relative_moment_layout_error": moment_error, "relative_current_layout_error": current_error}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("boundary", choices=("bounded", "periodic"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    parser.add_argument("--baseline", type=Path, help="same-rank unscaled Faraday run for the doubling test")
    parser.add_argument("--compare-np1", type=Path, help="matching one-rank run for the layout comparison")
    parser.add_argument("--physical-unit", choices=("norm", "si"), default="norm")
    args = parser.parse_args()
    periodic = args.boundary == "periodic"
    result = {"scope": "GCV-02 periodic Faraday" if periodic else "GCV-02 quiet D25 fold",
              "boundary": args.boundary, "ranks": args.ranks, "unit": args.physical_unit}
    try:
        record, constants = read_case(args.directory, args.ranks, periodic, args.physical_unit)
        if periodic:
            result.update(periodic_result(record, constants, 2 if args.baseline else 1))
            if args.baseline:
                original, _ = read_case(args.baseline, args.ranks, periodic, args.physical_unit)
                scaling, comparisons = check_weight_scaling(original, record)
                result.update(weight_scaling=scaling, bitwise_comparisons=comparisons)
                if scaling != "PASS":
                    result["status"] = "FAIL"
        else:
            result.update(bounded_result(record))
        if args.compare_np1:
            original, original_constants = read_case(args.compare_np1, 1, periodic, args.physical_unit)
            if original_constants != constants:
                raise ValueError("reproducibility layouts have different solver constants")
            result.update(check_decomposition(original, record))
            if result["decomposition_status"] != "PASS":
                result["status"] = "FAIL"
    except (KeyError, OSError, ValueError, ZeroDivisionError, OverflowError) as error:
        result.update(status="ERROR", reason=str(error))
    artifact = "layout_comparison.json" if args.compare_np1 else "result.json"
    (args.directory / artifact).write_text(json.dumps(result, indent=2) + "\n")
    print(f"{result['scope']} np{args.ranks}: {result['status']}", result.get("reason", ""))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
