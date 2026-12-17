#!/usr/bin/env python3
"""Periodic WK structural preflight on the production hanging-corner trace.

This calculation checks the mean-zero scalar gauge, the three independent
constant vector fields, and the curl kernel after enforcing cell-mean
divergence. It uses the actual periodic nodal operator through a chart export.
A wave trajectory still requires a linked periodic enriched field advance.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from p3_b1_forms import CORNERS, fold, tensor_blocks


TOL = 1e-11


def chart_records(path):
    with path.open() as stream:
        chart = None
        for line in stream:
            tag, *values = line.split()
            if tag == 'CHART':
                if chart is not None:
                    raise ValueError('new periodic chart before END')
                chart = {key: [] for key in 'NLPC'}
                side, base = map(int, values)
            elif tag == 'END':
                if chart is None:
                    raise ValueError('unexpected END')
                yield side, base, chart
                chart = None
            else:
                if chart is None or tag not in chart:
                    raise ValueError('invalid periodic chart record')
                chart[tag].append(tuple(map(float, values)))
        if chart is not None:
            raise ValueError('truncated periodic chart')


def sparse_rows(entries, shape):
    row, col, value = np.asarray(entries).T
    return sparse.csr_matrix((value, (row.astype(int), col.astype(int))), shape=shape)


def rank_and_gap(matrix):
    sigma = linalg.svdvals(matrix.toarray())
    threshold = TOL*sigma[0]
    keep = sigma > threshold
    if np.any((sigma >= threshold/10) & (sigma <= threshold*10)):
        raise ValueError('periodic rank threshold has no certified separation')
    return int(keep.sum()), float(sigma[keep][-1])


def evaluate(side, base, data):
    nodes, leaves = map(np.asarray, (data['N'], data['L']))
    ns, nc = len(nodes), len(leaves)
    xyz, lump = nodes[:, :3], nodes[:, 3]
    width = leaves[:, 3]
    trace = sparse_rows(data['P'], (8*nc, ns))
    trace.eliminate_zeros()
    actual_curl = sparse_rows(data['C'], (3*nc, 3*ns))

    # Lift each seam master into the unwrapped corner's chart before
    # testing the affine constraint. A direct average of canonical
    # coordinates could appear non-affine across a valid periodic seam.
    corner = (leaves[:, None, :3]+width[:, None, None]*CORNERS).reshape(-1, 3)
    row, col = trace.nonzero()
    delta = xyz[col]-corner[row]
    delta -= side*np.rint(delta/side)
    lifted = np.column_stack([np.bincount(row, weights=trace.data*delta[:, d],
                                         minlength=8*nc) for d in range(3)])
    shape_error = float(np.max(abs(lifted)))
    lump_error = float(np.max(abs(trace.T@np.repeat(width**3/8, 8)-lump)))
    if (shape_error or lump_error or
            np.any(np.asarray(trace.sum(axis=1)).ravel() != 1) or lump.sum() != side**3):
        raise ValueError('invalid periodic nodal trace or volume partition')

    # Independent derivatives integrate a trilinear face over its four
    # corners. Cell curl uses the antisymmetric part of this same mean
    # gradient, while the new divergence rows take its trace on all leaves.
    signs = 2*CORNERS-1
    mean = [sparse.kron(sparse.diags(1/(4*width)), signs[:, d], format='csr')@trace
            for d in range(3)]
    axes = np.eye(3)
    divergence = sum(sparse.kron(mean[d], axes[d:d+1], format='csr') for d in range(3))
    curl = sparse.csr_matrix(actual_curl.shape)
    for d in range(3):
        a, b = (d+1)%3, (d+2)%3
        curl += sparse.kron(mean[a], np.outer(axes[d], axes[b]), format='csr')
        curl -= sparse.kron(mean[b], np.outer(axes[d], axes[a]), format='csr')
    diff = curl-actual_curl
    curl_error = float(np.max(abs(diff.data), initial=0))
    harmonic = np.tile(axes, (ns, 1))
    harmonic_error = max(float(np.max(abs(curl@harmonic))), float(np.max(abs(divergence@harmonic))))
    global_divergence = float(np.max(abs(width**3@divergence)))

    # The energy metric of gradients has one exact gauge null mode.
    # Keep every scalar direction with zero volume-weighted mean. The
    # positive singular-value gap is diagnostic for this compact chart.
    _, stiffness, _ = tensor_blocks()
    scalar = fold(trace, stiffness, width)
    scalar_rank, scalar_gap = rank_and_gap(scalar)
    scalar_gauge_error = float(np.max(abs(scalar @ np.ones(ns))))
    curl_rank, curl_gap = rank_and_gap(curl)
    div_rank, div_gap = rank_and_gap(divergence)
    joint_rank, joint_gap = rank_and_gap(sparse.vstack((curl, divergence)))
    curl_nullity = 3*ns-curl_rank
    vector_static = 3*ns-joint_rank
    if base == 1:
        zero_modes = 1 if side%2 else 3*side-1
        if curl_nullity != ns+2*zero_modes or vector_static != 3*zero_modes:
            raise ValueError('periodic nullity disagrees with the uniform Fourier symbol')
    if (max(curl_error, harmonic_error, global_divergence, scalar_gauge_error)>TOL or
            scalar_rank != ns-1 or vector_static < 3):
        raise ValueError('periodic structural gate failed')
    return dict(side=side, coarse_width=base, masters=ns, leaves=nc,
                curl_nullity=curl_nullity, divergence_rows=nc, divergence_rank=div_rank,
                constrained_vector_static=vector_static, scalar_gradient_directions=scalar_rank,
                static_total=vector_static+scalar_rank, constant_vector_error=harmonic_error,
                curl_error=curl_error, scalar_gauge_error=scalar_gauge_error,
                global_divergence_error=global_divergence,
                nonzero_gaps=dict(curl=curl_gap, divergence=div_gap, joint=joint_gap,
                                  scalar_energy=scalar_gap))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('charts', type=Path)
    args = parser.parse_args()
    results = [evaluate(*record) for record in chart_records(args.charts)]
    if len(results)!=4:
        raise ValueError('missing periodic chart')
    print(json.dumps(dict(status='PASS', scope='periodic operator preflight', charts=results,
                          linked_propagation='SKIPPED'), indent=2))


if __name__ == '__main__':
    main()
