"""Score AMPS-linked cochain action against independently assembled sparse matrices."""

import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

import fo_amr_cochain_transfer as oracle


NAMES = ("grad_transfer", "curl_transfer", "div_transfer", "curl_grad", "div_curl",
         "affine_curl", "magnetic_divergence", "weak_electric_divergence", "weighted_work",
         "planted_edge_weight", "planted_scatter")
COLUMNS = (0, 4, 3, 0)


def parse(path):
    leaves, fields, traces = {}, [{} for _ in range(4)], {}
    counts = Counter()
    for line in path.read_text().splitlines():
        kind, *p = line.split()
        counts[kind] += 1
        if kind == "meta":
            meta = tuple(map(int, p))
        elif kind == "leaf":
            *lo, width, owner = map(int, p)
            key = (tuple(lo), width)
            if len(lo) != 3 or key in leaves:
                raise ValueError("Duplicate or invalid physical leaf")
            leaves[key] = owner
        elif kind == "trace":
            d, size, hanging, shared = map(int, p)
            if d in traces:
                raise ValueError("Repeated field degree")
            traces[d] = (size, hanging, shared)
        elif kind == "dof":
            d, mask, x, y, z, step, owner = map(int, p[:7])
            key = (tuple(i for i in range(3) if mask & (1 << i)), (x, y, z), step)
            values = tuple(map(float, p[7:]))
            if (len(key[0]) != d or key in fields[d] or len(values) != COLUMNS[d]
                    or not np.isfinite(values).all()):
                raise ValueError("Duplicate or malformed independent field row")
            fields[d][key] = (owner, values)
        elif kind == "checks":
            checks = dict(zip(NAMES, map(float, p)))
        elif kind == "crosswalk":
            crosswalk = tuple(map(float, p))
        else:
            raise ValueError("Unknown linked operator record")
    if (counts["meta"] != 1 or counts["checks"] != 1 or counts["crosswalk"] != 1
            or len(traces) != 4 or len(checks) != len(NAMES) or len(crosswalk) != 2
            or not np.isfinite([*checks.values(), *crosswalk]).all()):
        raise ValueError("Incomplete or nonfinite linked receipt")
    return meta, leaves, fields, traces, checks, crosswalk


def mesh_geometry(refined):
    # Eight width-one parent cells per axis, with the fixed physical [0,4)^3
    # octant refined. Coordinates are integer quarter-unit ticks.
    leaves = []
    for base in product(range(0, 32, 4), repeat=3):
        if refined and max(base) < 16:
            leaves.extend(oracle.Leaf(tuple(x+d for x, d in zip(base, off)), 2, "fine")
                          for off in product((0, 2), repeat=3))
        else:
            leaves.append(oracle.Leaf(base, 4, "coarse"))
    return sorted(leaves, key=lambda leaf: leaf.lower)


def input_value(key):
    a, (x, y, z), s = key
    return ((29*x + 13*y + 17*z + 23*sum(2**d for d in a) + 19*s
             + 3*x*y + 5*y*z + 7*x*z) % 127 - 63) / 32


def reference(refined):
    leaves = mesh_geometry(refined)
    trace = [oracle.transfers(leaves, d) for d in range(4)]
    derivative, _, defects = oracle.differentials(leaves, trace)
    G, C, D = derivative
    if (max(defects) != 0. or oracle.matrix_max(C @ G) != 0.
            or oracle.matrix_max(D @ C) != 0.):
        raise ValueError("Independent topology failed its own compatibility checks")
    keys = [d[1] for d in trace]
    E = np.array([input_value(x) for x in keys[1]])
    B = np.array([input_value(x) for x in keys[2]])
    M1 = oracle.metric(leaves, trace[1][0], 1, .25)
    M2 = oracle.metric(leaves, trace[2][0], 2, .25)
    M2B = M2 @ B
    ampere_rhs = C.T @ M2B
    ampere = splu(M1.astype(float)).solve(np.asarray(ampere_rhs, dtype=float))
    ref = (None, np.column_stack((E, M1 @ E, ampere_rhs, ampere)),
           np.column_stack((B, M2B, C @ E)), None)
    return leaves, keys, ref


def score(path, ranks, refined, expected):
    leaf, keys, ref = expected
    meta, owners, dofs, traces, checks, crosswalk = parse(path)
    if (meta[:3] != (ranks, int(refined), len(leaf)) or meta[3] < 1
            or set(owners) != {(f.lower, f.size) for f in leaf}
            or set(owners.values()) != set(range(ranks))):
        raise ValueError(f"Unexpected real AMPS ownership or geometry in {path}")
    measurements, ordered = [], []
    for k in range(4):
        sharers, first = {}, {}
        for f in leaf:
            owner = owners[f.lower, f.size]
            for key in oracle.physical_entities(f, k):
                sharers.setdefault(key, set()).add(owner)
                first.setdefault(key, owner)
        expected_trace_counts = (
            len(keys[k]), len(sharers) - len(keys[k]), sum(len(sharers[x]) > 1 for x in keys[k]))
        if (set(dofs[k]) != set(keys[k]) or traces[k] != expected_trace_counts
                or any(dofs[k][x][0] != first[x] for x in keys[k])):
            raise ValueError(f"Field degree {k} has inconsistent representative ownership or transfer size")
        if ref[k] is None:
            ordered.append(None)
            continue
        actual = np.array([dofs[k][x][1] for x in keys[k]])
        ordered.append(actual)
        errors = np.max(np.abs(actual - ref[k]), axis=0) / np.maximum(1., np.max(np.abs(ref[k]), axis=0))
        measurements.extend(float(e) for e in errors)
    if max(measurements) > oracle.TOL:
        raise ValueError(f"Linked and independent operator actions disagree: {measurements}")
    if (max(abs(checks[n]) for n in NAMES[:5]) != 0.
            or max(*crosswalk, *(checks[n] for n in NAMES[5:9])) > oracle.TOL):
        raise ValueError("Linked algebra/manufactured check failed")
    if refined and min(checks[n] for n in NAMES[9:]) <= oracle.TOL:
        raise ValueError("An injected coarse-interface fault escaped")
    return dict(ranks=ranks, leaves=len(leaf), counts=traces, metric_cg_iterations=meta[3],
                normalized_action_errors=measurements, linked_checks=checks, native_affine_crosswalk=crosswalk,
                physical_leaves_per_rank=dict(Counter(owners.values())),
                receipt_sha256=hashlib.sha256(path.read_bytes()).hexdigest()), ordered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = {}
    for name in ("uniform", "mixed"):
        refined = name == "mixed"
        ref = reference(refined)
        arms = [score(args.packet / f"{name}-{r}" / "linked-cochain.tsv", r, refined, ref) for r in (1, 4)]
        comparison = [float(np.max(np.abs(a-b)) / max(1., np.max(np.abs(a))))
                      for a, b in zip(arms[0][1], arms[1][1]) if a is not None]
        if max(comparison) > oracle.TOL:
            raise ValueError(f"Linked rank layouts disagree: {comparison}")
        result[name] = dict(cases=[a[0] for a in arms], normalized_rank_layout_differences=comparison)
    out = dict(status="PASS", linked_operator_checks=result,
               qualification=dict(production_amr="SKIPPED", waves="SKIPPED", particles="SKIPPED"))
    with args.output.open("x") as stream:
        json.dump(out, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
