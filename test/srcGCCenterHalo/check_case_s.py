#!/usr/bin/env python3
"""Score the bounded GCV-02 shared-storage case against S2 and C2."""
import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from check_case_l import gamma
from check_production import (BLOCK, BLOCK_ORIGINS, LIGHT_SPEED_SI, PHYSICAL,
                              SIDE, curl_reference, deposit_reference, expected_views, read_run)


LIMIT = 1e-12
SUPPORT = LIMIT/10
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def logical(xyz):
    x, y, z = xyz
    return z, y, SIDE-x


def logical_cell(xyz):
    # A cell index i denotes its centre i+1/2, which reflects to L-i-1/2.
    i, j, k = xyz
    return k, j, SIDE-1-i


def physical_vector(xyz):
    x, y, z = xyz
    return -z, y, x


def trigonometric_grid():
    # Positions are the odd quarters. The phase is pi*(2*i+1)/16.
    # Taylor terms through degree 100 leave a remainder below 1e-75
    # at these phases. Decimal working precision dominates that error.
    with localcontext() as context:
        context.prec = 54
        sine, cosine = [], []
        for i in range(2*SIDE):
            phase = PI*(2*i+1)/16
            u = -phase*phase
            s = st = phase
            c = ct = Decimal(1)
            for k in range(1, 51):
                st *= u / ((2*k)*(2*k+1))
                ct *= u / ((2*k-1)*(2*k))
                s += st
                c += ct
            sine.append(F(s))
            cosine.append(F(c))
    return sine, cosine


def max_delta(left, right):
    return max(abs(a-b) for a, b in zip(left, right))


def load(directory, ranks, unit):
    storage = {}
    constants, markers, moments, currents, gathers, rows = read_run(directory, ranks, False, unit, storage)
    si = unit == "si"
    require(constants == ((1000, 100, 100*LIGHT_SPEED_SI) if si else (1, 1, 1)),
            "incorrect solver units")
    require(not gathers and moments.keys() == expected_views(False, True), "incomplete centre views")
    require(currents.keys() == storage.keys() == expected_views(False, False), "incomplete corner views")
    mu_scale = F(1000 if si else 1, 2**60)
    current_scale = LIGHT_SPEED_SI if si else 1
    markers = {i: (*row[:3], row[3]/mu_scale, row[4]/2**60) for i, row in markers.items()}
    currents = {key: tuple(x/current_scale for x in row) for key, row in currents.items()}
    rows = {key: row[0]/current_scale for key, row in rows.items()}
    return markers, moments, currents, rows, storage


def reference(markers):
    lattice = 2*SIDE
    require(set(markers) == set(range(lattice**3)), "incorrect quiet-lattice marker IDs")
    sine, cosine = trigonometric_grid()
    declared = {}
    for index, (x, y, z, mu, weight) in markers.items():
        i, j, k = index%lattice, index//lattice%lattice, index//lattice**2
        require((x, y, z) == tuple(F(2*a+1, 4) for a in (i, j, k)) and weight == 1,
                "marker is not on the declared equal-weight quiet lattice")
        expected_mu = (1+sine[k]*cosine[j]/2)/8
        require(abs(mu-expected_mu) <= gamma(24)*expected_mu,
                "loaded magnetic moment violates the analytic sinusoid allowance")
        declared[index] = (*logical((x, y, z)), expected_mu, weight)
    moments, _ = deposit_reference(declared, False, F(1), F(1))
    currents = curl_reference(moments, False, F(1), F(1))
    return moments, currents


def budget(moments, currents):
    # S2 quarter-cell weights and their first derivatives are dyadic. Each
    # physical centre receives at most 27*8 same-sign terms, even after
    # folding. Account for the evaluated sinusoid, unit factors, products,
    # gather normalization and block/rank sums with a gamma_280 envelope.
    # Propagate absolute centre errors through |C2| before normalizing by
    # Jmax, including boundary rows that contain only real centres.
    moment_error = gamma(280)*max(map(abs, moments.values()))
    # Each curl component sums eight quarter coefficients. Bounding both
    # sides by the measured-independent sup norm also covers physical faces.
    curl_support = 2*moment_error+2*gamma(16)*max(map(abs, moments.values()))
    # Uniform B gives zero analytic gradient. The sum of absolute S2 first
    # derivatives is <=2/h and the 27-term cancellation leaves an error
    # <=2*gamma(32)*B_ref/h per direction. In q*n*v_gradB the signed charge
    # cancels, leaving c*sum(mu*w*S_CIC)/V times grad|B|/|B|. The CIC density
    # is <=8 per cell and the largest marker mu is 3/16 in normalized units.
    velocity_support = 2*gamma(32)/(1-gamma(32))*F(3, 2)*(1+gamma(32))
    jmax = max(abs(x) for row in currents.values() for x in row)
    require(jmax > 0, "fixture has no reference current")
    # Particle creation and the block-local accumulator use the same order
    # for a block in every layout. Their rounding is common to the layouts.
    # A centre meets at most eight blocks, while a corner curl has at most
    # eight real-centre terms. Allow each sum twice for local and remote
    # reductions and compare the layouts with the two order bounds added.
    # Keep the complete two-sided absolute velocity-current allowance.
    cross_support = (4*(gamma(16)+gamma(16))*max(map(abs, moments.values()))*(1+gamma(280))
                     +2*velocity_support)/jmax
    return jmax, (curl_support+velocity_support)/jmax, cross_support


def score(directory, ranks, unit, comparison):
    markers, moments, currents, rows, storage = load(directory, ranks, unit)
    expected_m, expected_j = reference(markers)
    jmax, support, cross_support = budget(expected_m, expected_j)
    require(max(support, cross_support) <= SUPPORT, "round-off or layout support exceeds the frozen budget")
    groups = defaultdict(list)
    objects = defaultdict(set)
    block_ranks = defaultdict(set)
    for key, value in currents.items():
        origin, point = key[:3], key[3:]
        rank, object_id = storage[key]
        require(rank.denominator == object_id.denominator == 1 and 0 <= rank < ranks and object_id >= 0,
                "invalid corner storage identity")
        groups[point].append((rank, object_id, value))
        objects[rank, object_id].add(point)
        block_ranks[origin].add(rank)
    require(all(len(points) == 1 for points in objects.values()), "one corner object has several coordinates")
    require(set(block_ranks) == BLOCK_ORIGINS and all(len(ids) == 1 for ids in block_ranks.values()),
            "a physical block has no unique rank")
    require(set().union(*block_ranks.values()) == set(range(ranks)), "one or more ranks have no physical block")
    if ranks == 2:
        low, high = ({next(iter(ids)) for block, ids in block_ranks.items() if block[2] == z}
                     for z in (0, BLOCK))
        require(len(low) == len(high) == 1 and low.isdisjoint(high), "missing two-rank fixture x-plane split")

    metrics = defaultdict(lambda: {"views": 0, "peak_signal": F(0), "diagnostic": F(0), "stored": F(0)})
    for point, group in groups.items():
        multiplicity = 2**sum(x == BLOCK for x in point)
        rank_ids = {rank for rank, _, _ in group}
        require(len(group) == multiplicity and len({(r, i) for r, i, _ in group}) == len(rank_ids),
                f"incorrect shared corner multiplicity at {point}")
        boundary = "face" if any(x in (0, SIDE) for x in point) else "interior"
        label = f"{boundary}/{multiplicity}/{'replicas' if len(rank_ids) > 1 else 'local'}"
        expected = physical_vector(expected_j[logical(point)])
        entry = metrics[label]
        entry["views"] += len(group)
        entry["peak_signal"] = max(entry["peak_signal"], max(map(abs, expected))/jmax)
        for _, _, observed in group:
            entry["diagnostic"] = max(entry["diagnostic"], max_delta(observed[:3], expected)/jmax)
            entry["stored"] = max(entry["stored"], max_delta(observed[3:], expected)/jmax)
    for multiplicity in (1, 2, 4, 8):
        interior = [entry for label, entry in metrics.items() if label.startswith(f"interior/{multiplicity}/")]
        require(interior and max(entry["peak_signal"] for entry in interior) > 0,
                f"missing nonzero interior multiplicity {multiplicity}")
    if ranks > 1:
        require(any(label.endswith("/replicas") and row["peak_signal"] > 0 for label, row in metrics.items()),
                "multi-rank case lacks nonzero replica current")

    moment_scale = max(map(abs, expected_m.values()))
    moment_error = max(max_delta(row, physical_vector((0, 0, expected_m[logical_cell(key[3:])])))
                       for key, row in moments.items())/moment_scale
    ampere = set(product(range(1, SIDE), range(1, SIDE), range(1, SIDE), range(3)))
    require(len(rows) == 3*SIDE**3 and {key[:4] for key in rows if key[-1] == 1} == ampere,
            "missing or repeated Ampère current tap")
    rhs_error = max(abs(value-physical_vector(expected_j[logical(key[:3])])[key[3]])
                    for key, value in rows.items() if key[-1] == 1)/jmax
    cross_error = F(0)
    if comparison:
        _, base_moments, base_currents, base_rows, _ = load(comparison, 1, unit)
        cross_error = max(max(max_delta(row, base_currents[key])/jmax for key, row in currents.items()),
                          max(max_delta(row, base_moments[key])/moment_scale for key, row in moments.items()),
                          max(abs(row-base_rows[key])/jmax for key, row in rows.items()))
    worst_current = max(max(row["diagnostic"], row["stored"]) for row in metrics.values())
    return {"status": "PASS" if max(moment_error, rhs_error, cross_error, worst_current) <= LIMIT else "FAIL",
            "support": float(support), "cross_support": float(cross_support),
            "moment_error": float(moment_error), "rhs_error": float(rhs_error),
            "layout_error": float(cross_error), "worst_current_error": float(worst_current),
            "corners_by_class": {name: {k: int(v) if k == "views" else float(v) for k, v in row.items()}
                                 for name, row in sorted(metrics.items())}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("ranks", type=int, choices=(1, 2, 4))
    parser.add_argument("--physical-unit", required=True, choices=("norm", "si"))
    parser.add_argument("--compare-np1", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = score(args.directory, args.ranks, args.physical_unit, args.compare_np1)
    except (ArithmeticError, KeyError, OSError, ValueError) as error:
        result = {"status": "ERROR", "reason": str(error)}
    result.update(scope="GCV-02 bounded shared storage", unit=args.physical_unit, ranks=args.ranks)
    args.out.write_text(json.dumps(result, indent=2)+"\n")
    print(f"Case S {args.physical_unit} np{args.ranks}: {result['status']}", result.get("reason", ""))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
