#!/usr/bin/env python3
"""Check compact compatible cochain exports with independent linear algebra."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg


def audit(path):
    """Require both exact-chain identities and numerical free-space exactness.

    For the dyadic exported trace coefficients the compact matrix products
    in this test have exactly representable partial sums. Numerical ranks
    use independent dense singular values, and must be resolved at both
    cutoffs. A zero chain by itself would allow static modes outside the
    scalar charge space, hence the separate dimension comparison.
    """
    with path.open() as stream:
        _, ns, ne, nb = stream.readline().split()
        g = np.zeros((int(ne), int(ns)))
        c = np.zeros((int(nb), int(ne)))
        fixed = [np.zeros(int(ns), dtype=bool), np.zeros(int(ne), dtype=bool)]
        for row in stream:
            key, degree, i, *rest = row.split()
            degree, i = int(degree), int(i)
            if key == "fixed":
                fixed[degree][i] = True
            elif key == "entry":
                j, value = rest
                (g, c)[degree][i, int(j)] = float(value)
            else:
                raise ValueError(f"{path}: unknown operator record {key}")

    wall_s, wall_e = fixed
    gff = g[np.ix_(~wall_e, ~wall_s)]
    cf = c[:, ~wall_e]
    full_chain = float(np.max(np.abs(c @ g)))
    homogeneous = float(np.max(np.abs(cf @ gff)))
    wall_leak = float(np.max(np.abs(g[np.ix_(wall_e, ~wall_s)])))
    if max(full_chain, homogeneous, wall_leak) != 0:
        raise AssertionError(f"{path}: nonzero wall or free gradient defect")

    def rank(matrix):
        sv = linalg.svdvals(matrix)
        ranks = [int(np.count_nonzero(sv > tolerance * sv[0])) for tolerance in (1e-11, 1e-9)]
        if ranks[0] != ranks[1]:
            raise AssertionError(f"{path}: unresolved numerical rank {ranks}")
        return ranks[0]

    gradient_rank = rank(gff)
    nullity = cf.shape[1] - rank(cf)
    if gradient_rank != gff.shape[1] or gradient_rank != nullity:
        raise AssertionError(f"{path}: static free space is not exactly the gradient space")

    # Change only one wall column on a tangential boundary edge with a
    # nonzero wall-face incidence. The homogeneous chain remains exact.
    # The affected wall face has no free-edge contribution, so its nonzero
    # circulation is a direct incompatibility witness for the wall trace.
    boundary_faces = np.all(cf == 0, axis=1)
    row, edge = np.argwhere(boundary_faces[:, None] & wall_e[None, :] & (c != 0))[0]
    fault = g.copy()
    column = np.flatnonzero(wall_s)[0]
    fault[edge, column] += 1 / 8
    witness = float(c[row] @ fault[:, column])
    if not np.array_equal(fault[:, ~wall_s], g[:, ~wall_s]) or witness == 0:
        raise AssertionError(f"{path}: wall-only fault escaped the chain")
    return {
        "status": "PASS",
        "free_edges": cf.shape[1],
        "gradient_rank": gradient_rank,
        "curl_nullity": nullity,
        "full_chain": full_chain,
        "free_chain": homogeneous,
        "wall_leak": wall_leak,
        "wall_fault_circulation": witness,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports", type=Path, nargs="+")
    args = parser.parse_args()
    print(json.dumps({path.stem: audit(path) for path in args.exports}, indent=2))


if __name__ == "__main__":
    main()
