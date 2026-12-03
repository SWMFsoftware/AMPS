#!/usr/bin/env python3
"""Certify the recorded ECSIM increment using exact binary64 input values."""

import argparse
from contextlib import ExitStack
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import zip_longest
import json
import math
from pathlib import Path


def hex_float(token):
    # The capture writes C %a. A decimal token would change the arithmetic
    # contract of the trace even if float.fromhex accepted its characters.
    if not token.lstrip("+-").startswith("0x") or "p" not in token:
        raise ValueError(f"invalid hexadecimal binary64 value {token}")
    value = float.fromhex(token)
    if not math.isfinite(value):
        raise ValueError(f"non-finite binary64 value {token}")
    return value


def physical_key(tokens):
    corner, component = map(int, tokens)
    if corner < 0 or component not in range(3):
        raise ValueError(f"invalid physical row or column {tokens}")
    return 3 * corner + component


def fields(stream, tag, size=None):
    words = stream.readline().split()
    if not words or words[0] != tag or (size is not None and len(words) != size):
        raise ValueError(f"{stream.name}: expected {tag}, found {words[:4]}")
    return words[1:]


def read_header(stream):
    if stream.readline().strip() != "# PHASE2_SOLVE_TRACE 1":
        raise ValueError(f"{stream.name}: bad solve trace header")
    identity = fields(stream, "I", 8)
    rank, ranks, cells_per_dim, steps = map(int, identity[:4])
    electric_conversion, theta, correction = map(hex_float, identity[4:])
    if rank not in range(ranks) or cells_per_dim <= 0 or steps <= 0:
        raise ValueError(f"{stream.name}: invalid trace dimensions")
    if electric_conversion <= 0 or theta != 0.5 or correction != 0:
        raise ValueError(f"{stream.name}: invalid solve configuration")
    return rank, ranks, cells_per_dim, steps, electric_conversion


def read_frames(stream, steps):
    topology = {}
    snapshots = set()
    completed = set()
    assembled = {}
    published = set()
    previous = None
    seen_steps = 0
    for line in stream:
        tokens = line.split()
        if tokens[:2] == ["#", "PHASE2_SOLVE_COMPLETED"]:
            if tokens != ["#", "PHASE2_SOLVE_COMPLETED", str(steps)] or seen_steps != steps:
                raise ValueError(f"{stream.name}: incomplete solve trace")
            if previous is None or previous[:2] not in published or stream.readline():
                raise ValueError(f"{stream.name}: invalid solve trace termination")
            yield previous
            return
        if len(tokens) == 4 and tokens[0] == "G":
            step, deposit = map(int, tokens[1:3])
            if step not in range(steps) or deposit <= 0:
                raise ValueError(f"{stream.name}: invalid stage key {tokens[1:3]}")
            stage = tokens[3]
            if stage == "snapshot":
                if deposit in snapshots:
                    raise ValueError(f"{stream.name}: duplicate snapshot for deposit {deposit}")
                snapshots.add(deposit)
            elif stage == "complete":
                if deposit not in snapshots or deposit in completed:
                    raise ValueError(f"{stream.name}: missing snapshot or duplicate completion for deposit {deposit}")
                completed.add(deposit)
            elif stage == "assemble":
                if step in assembled or not completed or deposit != max(completed):
                    raise ValueError(f"{stream.name}: stale or duplicate assembly for step {step}")
                assembled[step] = deposit
            elif stage == "publish":
                if previous is None or previous[:2] != (step, deposit) or (step, deposit) in published:
                    raise ValueError(f"{stream.name}: mispaired or duplicate published field")
                published.add((step, deposit))
            else:
                raise ValueError(f"{stream.name}: unknown stage {stage}")
            continue

        if len(tokens) != 5 or tokens[0] != "S":
            raise ValueError(f"{stream.name}: unexpected solve record {tokens[:4]}")
        step, deposit, count = map(int, tokens[1:4])
        tolerance = hex_float(tokens[4])
        if step != seen_steps or step not in range(steps) or count < 0 or tolerance <= 0:
            raise ValueError(f"{stream.name}: invalid solve dimensions or tolerance")
        if assembled.get(step) != deposit:
            raise ValueError(f"{stream.name}: solve and assembly deposits differ")
        if previous is not None:
            if previous[:2] not in published:
                raise ValueError(f"{stream.name}: missing published field for step {previous[0]}")
            yield previous
        rows = {}
        for _ in range(count):
            key = None
            if step == 0:
                record = fields(stream, "T")
                key = physical_key(record[:2])
                if key in topology or len(record) <= 2 or (len(record) - 2) % 3:
                    raise ValueError(f"{stream.name}: duplicate or malformed topology row {key}")
                columns = tuple(physical_key(record[i:i+2]) for i in range(2, len(record), 3))
                if len(set(columns)) != len(columns):
                    raise ValueError(f"{stream.name}: duplicate column in row {key}")
                for value in record[4::3]:
                    hex_float(value)  # the time-independent part is retained separately
                topology[key] = columns
            record = fields(stream, "R")
            row = physical_key(record[:2])
            if row in rows or row not in topology or (key is not None and key != row):
                raise ValueError(f"{stream.name}: mispaired or duplicate row {row}")
            x, rhs, production_residual = (hex_float(value) for value in record[2:5])
            coefficients = tuple(hex_float(value) for value in record[5:])
            if len(coefficients) != len(topology[row]):
                raise ValueError(f"{stream.name}: coefficient count changed for row {row}")
            rows[row] = (x, rhs, production_residual, topology[row], coefficients)
        if rows.keys() != topology.keys():
            raise ValueError(f"{stream.name}: row ownership changed in a fixed-grid trace")
        previous = step, deposit, tolerance, rows
        seen_steps += 1
    raise ValueError(f"{stream.name}: missing solve trace completion record")


def run_frames(directory):
    paths = sorted(directory.glob("phase2-solve-rank-*.trace"))
    if not paths:
        raise ValueError(f"{directory}: solve trace files are missing")
    with ExitStack() as stack:
        streams = [stack.enter_context(path.open()) for path in paths]
        headers = [read_header(stream) for stream in streams]
        _, ranks, cells, steps, electric_conversion = headers[0]
        if {h[0] for h in headers} != set(range(ranks)) or len(headers) != ranks:
            raise ValueError(f"{directory}: incomplete or duplicate ranks")
        if any(header[1:] != headers[0][1:] for header in headers):
            raise ValueError(f"{directory}: rank headers disagree")
        expected = set(range(3*cells**3))
        for rank_frames in zip_longest(*(read_frames(stream, steps) for stream in streams)):
            if any(frame is None for frame in rank_frames):
                raise ValueError(f"{directory}: ranks have different numbers of solves")
            step, deposit, tolerance, _ = rank_frames[0]
            rows = {}
            for local_step, local_deposit, local_tol, local_rows in rank_frames:
                if (local_step, local_deposit, local_tol) != (step, deposit, tolerance):
                    raise ValueError(f"{directory}: ranks disagree on solve key or tolerance")
                if rows.keys() & local_rows.keys():
                    raise ValueError(f"{directory}: duplicate physical solver rows")
                rows.update(local_rows)
            if rows.keys() != expected or any(set(row[3]) - expected for row in rows.values()):
                raise ValueError(f"{directory}: incomplete physical rows or invalid column keys")
            yield step, deposit, tolerance, electric_conversion, rows


def squared_norm(values):
    return sum((value * value for value in values), Fraction(0))


def display_sqrt(squared):
    # Take the root before conversion to binary64. A tiny but representable
    # norm need not have a square that fits in a binary64 value.
    with localcontext() as context:
        context.prec = 45
        return float((Decimal(squared.numerator)/Decimal(squared.denominator)).sqrt())


def certify(rows, source, tolerance):
    # Every finite binary64 operand is a dyadic rational. Fraction makes
    # both sum(A_ij*x_j) and sum(r_i**2) exact, including cancellations.
    # Compare squared norms so even the stopping decision needs no sqrt.
    unknown = {key: Fraction(row[0]) for key, row in source.items()}
    rhs_squared = squared_norm(Fraction(row[1]) for row in rows.values())
    residuals = [
        Fraction(rhs) - sum(Fraction(a) * unknown[column] for column, a in zip(columns, coefficients))
        for _, rhs, _, columns, coefficients in rows.values()
    ]
    residual_squared = squared_norm(residuals)
    production_squared = squared_norm(Fraction(row[2]) for row in rows.values())
    certified = residual_squared <= Fraction(tolerance)**2 * rhs_squared
    return {
        "within_tolerance": certified,
        "relative_residual": display_sqrt(residual_squared/rhs_squared) if rhs_squared else None,
        "production_relative_residual": display_sqrt(production_squared/rhs_squared) if rhs_squared else None,
        "zero_rhs": rhs_squared == 0,
        "rhs_norm_squared_exact": str(rhs_squared),
        "residual_norm_squared_exact": str(residual_squared),
    }


def compare_unknown(rows, reference):
    old = {key: Fraction(row[0]) for key, row in reference.items()}
    delta_squared = squared_norm(Fraction(row[0])-old[key] for key, row in rows.items())
    baseline_squared = squared_norm(old.values())
    return {
        "absolute_l2_difference": display_sqrt(delta_squared),
        "relative_l2_difference": (display_sqrt(delta_squared/baseline_squared)
                                  if baseline_squared else None),
        "reference_l2_scale": display_sqrt(baseline_squared),
    }


def evaluate(run, reference=None):
    results = []
    if reference is None:
        for step, deposit, tolerance, conversion, rows in run_frames(run):
            results.append({"step": step, "deposit": deposit, "tolerance": tolerance,
                            "electric_conversion": conversion, "direct": certify(rows, rows, tolerance)})
    else:
        for candidate, baseline in zip_longest(run_frames(run), run_frames(reference)):
            if candidate is None or baseline is None:
                raise ValueError("candidate and reference have different numbers of solves")
            if candidate[:4] != baseline[:4]:
                raise ValueError("candidate and reference solve keys or settings differ")
            step, deposit, tolerance, conversion, rows = candidate
            reference_rows = baseline[4]
            cross = certify(reference_rows, rows, tolerance)
            # A cross residual is for a different operator. It is an
            # input to the layout bound and has no linear stopping gate.
            del cross["within_tolerance"]
            del cross["production_relative_residual"]
            results.append({"step": step, "deposit": deposit, "tolerance": tolerance,
                            "electric_conversion": conversion,
                            "direct": certify(rows, rows, tolerance),
                            "reference": certify(reference_rows, reference_rows, tolerance),
                            "cross_on_reference": cross,
                            "unknown_comparison": compare_unknown(rows, reference_rows)})
    return {"scope": "exact residual development evidence", "solves": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--reference", type=Path, help="apply its operator to the candidate solution as well")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(args.run, args.reference)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
