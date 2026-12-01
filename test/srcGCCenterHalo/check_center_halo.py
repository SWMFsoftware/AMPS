#!/usr/bin/env python3
"""Score the GCV-02 centre halo component against independent exact sums."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


SIDE = 8
BLOCK = 4
SENTINEL = -1024
PHYSICAL = set(product(range(SIDE), repeat=3))
BLOCK_ORIGINS = set(product(range(0, SIDE, BLOCK), repeat=3))


def spline(distance):
    radius = abs(distance)
    if radius < Fraction(1, 2):
        return Fraction(3, 4) - radius * radius
    if radius < Fraction(3, 2):
        return (Fraction(3, 2) - radius) ** 2 / 2
    return 0


def canonical(raw, periodic):
    if periodic:
        return tuple(axis % SIDE for axis in raw)
    return tuple(min(max(axis, 0), SIDE - 1) for axis in raw)


def reference(sources, cycle, periodic):
    """Apply the analytic B-spline independently on a global physical grid."""
    components = 3 * (cycle + 1)
    assembled = {cell: [Fraction(0)] * components for cell in PHYSICAL}
    displacements = list(product(range(-1, 2), repeat=3))
    for source, vector in sources.items():
        for displacement in displacements:
            weight = 1
            for axis in displacement:
                weight *= spline(Fraction(axis) - Fraction(cycle, 4))
            target = canonical(tuple(a + b for a, b in zip(source, displacement)), periodic)
            for component, value in enumerate(vector):
                assembled[target][component] += weight * value
    return assembled


def read_run(directory, periodic, ranks):
    sources = [{}, {}]
    views = [{}, {}]
    for rank in range(ranks):
        path = directory / f"center-halo-rank-{rank:03}.txt"
        with path.open() as file:
            if file.readline().split() != ["I", str(rank), str(ranks), str(int(periodic))]:
                raise ValueError(f"{path.name} has unexpected rank or configuration")
            for line in file:
                kind, cycle, *data = line.split()
                cycle = int(cycle)
                if cycle not in (0, 1):
                    raise ValueError(f"unexpected cycle {cycle}")
                if kind == "S" and len(data) == 3 + 3 * (cycle + 1):
                    cell = tuple(map(int, data[:3]))
                    if cell in sources[cycle]:
                        raise ValueError(f"duplicate source in cell {cell}")
                    sources[cycle][cell] = tuple(Fraction(float(value)) for value in data[3:])
                elif kind == "H" and len(data) == 13:
                    block = tuple(map(int, data[:3]))
                    raw = tuple(map(int, data[3:6]))
                    if (block, raw) in views[cycle]:
                        raise ValueError(f"duplicate working set view {(block, raw)}")
                    object_id = (rank, int(data[6]))
                    values = tuple(Fraction(float(value)) for value in data[7:])
                    views[cycle][block, raw] = object_id, values
                else:
                    raise ValueError(f"invalid record {line.rstrip()}")
    return sources, views


def score_cycle(sources, views, expected_views, periodic, cycle, ranks):
    if sources.keys() != PHYSICAL or views.keys() != expected_views:
        raise ValueError("physical source or working set view coverage is incomplete")
    assembled = reference(sources, cycle, periodic)
    components = 3 * (cycle + 1)
    owners = {}
    for cell in PHYSICAL:
        owner_block = tuple(axis // BLOCK * BLOCK for axis in cell)
        owners[cell] = views[owner_block, cell]
    if len({object_id for object_id, _ in owners.values()}) != len(PHYSICAL):
        raise ValueError("physical owners unexpectedly alias")
    owner_ranks = {object_id[0] for object_id, _ in owners.values()}
    if ranks > 1 and len(owner_ranks) < 2:
        raise ValueError("parallel fixture has no distributed physical ownership")

    max_error = Fraction(0)
    object_targets = {}
    coverage = Counter()
    for (block, raw), (object_id, values) in views.items():
        key = canonical(raw, periodic)
        if object_id in object_targets and object_targets[object_id] != key:
            raise ValueError(f"rank-local pointer alias has two physical owners at {raw}")
        object_targets[object_id] = key
        owner_id, _ = owners[key]
        if object_id != owner_id:
            axes = sum(index < origin or index >= origin + BLOCK for index, origin in zip(raw, block))
            scope = "remote" if object_id[0] != owner_id[0] else "same_rank"
            witness = ("face", "edge", "corner")[axes - 1]
            coverage[f"{scope}_{witness}"] += 1
        if not all(0 <= axis < SIDE for axis in raw):
            seams = sum(axis < 0 or axis >= SIDE for axis in raw)
            coverage[f"periodic_{('face', 'edge', 'corner')[seams - 1]}"] += 1
        desired = assembled[key] + [SENTINEL] * (6 - components)
        max_error = max(max_error, *(abs(c - a) for c, a in zip(values, desired)))

    if periodic and any(coverage[f"periodic_{where}"] == 0 for where in ("face", "edge", "corner")):
        raise ValueError("fixture did not cover a periodic face, edge or corner")
    if ranks == 8 and any(coverage[f"remote_{where}"] == 0 for where in ("face", "edge", "corner")):
        raise ValueError("eight-rank fixture did not cover a remote face, edge or corner")
    if ranks == 1 and len(object_targets) == len(views):
        raise ValueError("one-rank fixture did not cover local aliasing")

    # Sum physical owners only. The box has unit cell volume and the S2
    # weights sum to one before and after folding, so the totals are equal.
    owner_sum = [sum(values[d] for _, values in owners.values()) for d in range(components)]
    source_sum = [sum(values[d] for values in sources.values()) for d in range(components)]
    return {
        "cycle": cycle,
        "components": components,
        "physical_owners": len(owners),
        "physical_owner_ranks": len(owner_ranks),
        "working_set_views": len(views),
        "distinct_rank_local_objects": len(object_targets),
        "repeated_alias_views": len(views) - len(object_targets),
        "replica_views": dict(coverage),
        "max_absolute_error": float(max_error),
        "integrated_owner_sum": list(map(float, owner_sum)),
        "integrated_reference_sum": list(map(float, source_sum)),
        "status": "PASS" if max_error == 0 and owner_sum == source_sum else "FAIL",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("boundary", choices=("periodic", "bounded"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    args = parser.parse_args()
    periodic = args.boundary == "periodic"
    result = {"scope": "GCV-02 centre halo component", "ranks": args.ranks, "boundary": args.boundary}
    try:
        sources, views = read_run(args.directory, periodic, args.ranks)
        shifts = list(product(range(-1, BLOCK + 1), repeat=3))
        expected_views = set()
        for block in BLOCK_ORIGINS:
            for shift in shifts:
                raw = tuple(origin + offset for origin, offset in zip(block, shift))
                if periodic or raw in PHYSICAL:
                    expected_views.add((block, raw))
        result["cycles"] = [score_cycle(sources[cycle], views[cycle], expected_views, periodic, cycle, args.ranks)
                            for cycle in range(2)]
        result["status"] = "PASS" if all(cycle["status"] == "PASS" for cycle in result["cycles"]) else "FAIL"
    except (OSError, ValueError, OverflowError) as error:
        result.update(status="ERROR", reason=str(error))
    (args.directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"{args.boundary} np{args.ranks}: {result['status']}", result.get("reason", ""))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
