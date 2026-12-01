#!/usr/bin/env python3
"""Independent oracle for the ECSIM corner current and matrix assembly."""
import argparse
from collections import defaultdict
from decimal import Decimal as D, localcontext
from itertools import product
import json
import math
from pathlib import Path


N = 8
# Small fixed-size oracle. Convert the printed binary64 values back exactly.
UNIT_ROUNDOFF = D.from_float(2.0 ** -53)
RELATIVE_LIMIT = D("1e-12")


def exact(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite number {value}")
    return D.from_float(result)


def canonical(point, periodic):
    return tuple(value % N for value in point) if periodic else tuple(point)


def solve_rotation(beta):
    """Inverse of I - (v -> v × beta) by pivoted Gauss-Jordan elimination.

    For the Lorentz midpoint update, vbar - vbar × beta = v^n plus the
    electric increment, where beta = q B dt/(2 m c).
    """
    bx, by, bz = beta
    table = [[D(1), -bz, by], [bz, D(1), -bx], [-by, bx, D(1)]]
    for i, row in enumerate(table):
        row.extend(D(i == j) for j in range(3))
    for i in range(3):
        pivot = max(range(i, 3), key=lambda idx: abs(table[idx][i]))
        table[i], table[pivot] = table[pivot], table[i]
        table[i] = [val / table[i][i] for val in table[i]]
        for j in range(3):
            if j != i:
                table[j] = [val - table[j][i] * new for val, new in zip(table[j], table[i])]
    return [row[3:] for row in table]


def add(sample, summand):
    sample[0] += summand
    sample[1] += abs(summand)
    sample[2] += 1


def oracle(particles, constants, periodic):
    # Each cell has normalized volume one. A represented ion of weight w
    # contributes w q W_c alpha v^n and w q^2 dt/(2m) W_c W_d alpha.
    # Fractions from the seed are dyadic, so all CIC weights are exact.
    q, m, dt, c, theta, bx, by, bz, *_ = constants
    alpha = solve_rotation([q * dt * B / (2 * m * c) for B in (bx, by, bz)])
    currents = defaultdict(lambda: [D(0), D(0), 0])
    masses = defaultdict(lambda: [D(0), D(0), 0])
    for cell, (fraction, velocity, weight) in particles.items():
        corners = []
        for bits in product(range(2), repeat=3):
            point = canonical((cell[i] + bits[i] for i in range(3)), periodic)
            cic = math.prod(fraction[i] if bits[i] else 1 - fraction[i] for i in range(3))
            corners.append((point, cic))
        midpoint = [sum(a * v for a, v in zip(row, velocity)) for row in alpha]
        for x, wx in corners:
            for j in range(3):
                add(currents[(*x, j)], weight * q * wx * midpoint[j])
            for y, wy in corners:
                factor = weight * q * q * dt / (2 * m) * wx * wy
                for j, k in product(range(3), repeat=2):
                    add(masses[(*x, j, *y, k)], factor * alpha[j][k])
    return currents, masses


def read_records(run, ranks, periodic):
    common = None
    blocks = {}
    particles = {}
    rows = {}
    rhs_mass = {}
    matrix = {}

    def unique(table, key, value):
        if key in table:
            raise ValueError(f"duplicate record {key}")
        table[key] = value

    paths = sorted(run.glob("gcv24-rank-*.txt"))
    if len(paths) != ranks:
        raise ValueError(f"expected {ranks} rank files, found {len(paths)}")
    for rank, path in enumerate(paths):
        with path.open() as stream:
            tag, r, n, bc, *data = next(stream).split()
            if (tag, int(r), int(n), int(bc)) != ("I", rank, ranks, periodic):
                raise ValueError(f"rank/boundary manifest mismatch in {path.name}")
            constants = tuple(map(exact, data))
            if common is None:
                common = constants
            elif common != constants:
                raise ValueError("rank-varying input")
            for line in stream:
                tag, *words = line.split()
                if tag == "B":
                    unique(blocks, tuple(map(int, words)), rank)
                elif tag == "P":
                    *position, vx, vy, vz, weight = map(exact, words)
                    cell = tuple(map(int, position))
                    fraction = tuple(p - i for p, i in zip(position, cell))
                    unique(particles, cell, (fraction, (vx, vy, vz), weight))
                elif tag == "R":
                    key = tuple(map(int, words[:4]))
                    unique(rows, key, (int(words[4]), exact(words[5]), exact(words[6])))
                elif tag == "H":
                    unique(rhs_mass, tuple(map(int, words[:8])), exact(words[8]))
                elif tag == "M":
                    unique(matrix, tuple(map(int, words[:8])), tuple(map(exact, words[8:])))
                else:
                    raise ValueError(f"unknown record {tag}")
    if set(blocks) != set(product((0, 4), repeat=3)):
        raise ValueError("expected eight distinct physical blocks")
    if set(particles) != set(product(range(N), repeat=3)):
        raise ValueError("expected one physical ion in every cell")
    return common, blocks, particles, rows, rhs_mass, matrix


def contributors(point, blocks, periodic):
    cells = (canonical(cell, periodic)
             for cell in product(*(range(i - 1, i + 1) for i in point)))
    return {blocks[tuple((i // 4) * 4 for i in cell)]
            for cell in cells if all(0 <= i < N for i in cell)}


def bound(sample):
    # At most eight marker contributions. The local alpha formula uses
    # |beta| < 1/8 on this fixture with no severely cancelled coefficient.
    # Reserve 80 roundings for the per-marker arithmetic, 16 for reductions
    # and 8 for binary64 input/output and additional assembly products.
    # The scale is the sum of magnitudes of the physical contributions.
    _, magnitude, count = sample
    nu = (104 + 2 * count) * UNIT_ROUNDOFF
    return nu / (1 - nu) * magnitude


def evaluate(run, ranks, periodic):
    constants, blocks, particles, rows, rhs_mass, matrix = read_records(run, ranks, periodic)
    q, m, dt, c, theta, bx, by, bz, *electric = constants
    if (len(electric) != 3 or min(map(abs, electric)) == 0
            or q <= 0 or m <= 0 or c != 1 or dt != D("0.125") or theta != D("0.5")
            or sum((q * dt * B / (2 * m * c)) ** 2 for B in (bx, by, bz)) >= D(1) / 64):
        raise ValueError("build/physical fixture outside stated round-off envelope")

    currents, masses = oracle(particles, constants, periodic)
    zero = [D(0), D(0), 0]
    pi = D("3.14159265358979323846264338327950288419716939937510")
    coupling = 4 * pi * dt * theta
    domain = range(N) if periodic else range(N + 1)
    interior = range(N) if periodic else range(1, N)
    expected_rows = set(product(interior, interior, interior, range(3)))
    current_rows = {key for key, record in rows.items() if record[0] != 0}
    if current_rows != expected_rows:
        missing = sorted(expected_rows - current_rows)[:3]
        extras = sorted(current_rows - expected_rows)[:3]
        raise ValueError(f"wrong Ampère row set, missing examples {missing}, extra examples {extras}")
    # BuildMatrix enumerates lower/cell-index corners of all physical
    # cells. Upper physical nodes still appear in RHS support.
    if set(rows) != set(product(range(N), range(N), range(N), range(3))):
        raise ValueError("wrong number or location of constraint/electric rows")

    rank_classes = defaultdict(lambda: {"corners": set(), "failures": {}, "max_absolute": {}})
    failures = []

    def compare(name, key, seen, expected, tolerance):
        category = rank_classes[len(contributors(key[:3], blocks, periodic))]
        category["corners"].add(key[:3])
        error = abs(seen - expected)
        category["max_absolute"][name] = max(
            category["max_absolute"].get(name, 0.0), float(error))
        if error > tolerance:
            category["failures"][name] = category["failures"].get(name, 0) + 1
            if len(failures) < 20:
                failures.append({"type": name, "key": key, "observed": float(seen),
                                 "expected": float(expected), "bound": float(tolerance)})

    current_scale = max(abs(currents[key][0]) for key in expected_rows)
    mass_scale = max(abs(value[0]) for value in masses.values())
    if (max(map(bound, currents.values())) > RELATIVE_LIMIT * current_scale / 10
            or max(map(bound, masses.values())) > RELATIVE_LIMIT * mass_scale / 10):
        raise ValueError("test round-off support exceeds one tenth of its limit")

    expected_rhs_mass = set()
    expected_matrix = set()
    for key in expected_rows:
        if rows[key][0] != 1:
            raise ValueError(f"bad current support length for {key}")
        reference = currents[key]
        if reference[0] == 0:
            raise ValueError(f"fixture produced no known nonzero current at {key}")
        compare("J_rhs", key, rows[key][1], reference[0], bound(reference))
        for shift in product((-1, 0, 1), repeat=3):
            y = canonical((x + s for x, s in zip(key, shift)), periodic)
            if not all(i in domain for i in y):
                continue
            for k in range(3):
                tap = (*key, *y, k)
                expected_rhs_mass.add(tap)
                if all(i in interior for i in y):
                    expected_matrix.add(tap)
    if expected_rhs_mass != set(rhs_mass):
        missing = sorted(expected_rhs_mass - rhs_mass.keys())[:3]
        extras = sorted(rhs_mass.keys() - expected_rhs_mass)[:3]
        raise ValueError(f"wrong RHS mass taps, missing examples {missing}, extra examples {extras}")
    if expected_matrix != set(matrix):
        missing = sorted(expected_matrix - matrix.keys())[:3]
        extras = sorted(matrix.keys() - expected_matrix)[:3]
        raise ValueError(f"wrong matrix mass taps, missing examples {missing}, extra examples {extras}")

    for key, observed in rhs_mass.items():
        reference = masses.get(key, zero)
        electric_component = electric[key[-1]]
        compare("M_times_E_rhs", key, observed, reference[0] * electric_component,
                abs(electric_component) * bound(reference))
    for key, (raw, vacuum, assembled) in matrix.items():
        reference = masses.get(key, zero)
        compare("M_matrix", key, raw, reference[0], bound(reference))
        expected = vacuum + coupling * reference[0]
        binary64_exponent = math.frexp(float(expected))[1]
        assembly_ulp = D.from_float(math.ldexp(1.0, max(-1074, binary64_exponent - 53)))
        compare("A_matrix", key, assembled, expected,
                2 * assembly_ulp + abs(coupling) * bound(reference))

    for row in rank_classes.values():
        row["corners"] = len(row["corners"])
    if not periodic and max(rank_classes) != ranks:
        raise ValueError(f"fixture does not span an interface shared by {ranks} ranks: {list(rank_classes)}")
    return {
        "status": "FAIL" if failures else "PASS",
        "boundary": "periodic" if periodic else "bounded",
        "ranks": ranks,
        "rows": len(rows),
        "ampere_rows": len(expected_rows),
        "rhs_mass_taps": len(rhs_mass),
        "matrix_mass_taps": len(matrix),
        "max_total_relative_J_bound": float(max(map(bound, currents.values())) / current_scale),
        "max_total_relative_M_bound": float(max(map(bound, masses.values())) / mass_scale),
        "by_rank_multiplicity": dict(rank_classes),
        "failure_examples": failures,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("boundary", choices=("bounded", "periodic"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    args = parser.parse_args()
    try:
        with localcontext() as ctx:
            ctx.prec = 60
            result = evaluate(args.run_dir, args.ranks, args.boundary == "periodic")
    except (ValueError, OSError, StopIteration, ArithmeticError) as error:
        result = {"status": "ERROR", "reason": str(error), "ranks": args.ranks, "boundary": args.boundary}
    serialized = json.dumps(result, indent=2, sort_keys=True) + "\n"
    (args.run_dir / "result.json").write_text(serialized)
    print(f"{result['boundary']} np{result['ranks']} {result['status']} "
          f"{result.get('reason', '')}", flush=True)
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
