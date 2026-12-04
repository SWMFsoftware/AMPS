"""Evaluate killed-chain survival from the actual B pitch-link generator."""

import sys

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import expm_multiply


CUTS = (0.02, 0.05, 0.10, 0.20)
X0 = 0.413


def discrete_survival(n, time):
    """Convolve the first incident links with the exact regular-chain modes."""
    # A point on the off-grid interval starts a distinct exponential holding
    # time. After its first jump it enters the unmodified N-link regular grid.
    # S_j(t) on that grid is the integral of the discrete sine heat kernel.
    j = int(n * X0)
    dl, dr = X0 - j / n, (j + 1) / n - X0
    left, right = 2 / ((dl + dr) * dl), 2 / ((dl + dr) * dr)
    total = left + right
    mode = np.arange(1, n)
    angle = np.pi * mode / n
    decay = 4 * n**2 * np.sin(angle / 2)**2
    weight = (2 / n) * np.sin(np.outer(angle, mode)).sum(axis=1)
    # Integral from 0 to t of exp(-total*u - decay*(t-u)) du.
    delta = np.abs(total - decay)
    convolution = np.full_like(decay, time)
    np.divide(-np.expm1(-delta * time), delta, where=delta != 0, out=convolution)
    convolution *= np.exp(-np.minimum(total, decay) * time)
    return np.exp(-total * time) + np.dot(
        weight * (left * np.sin(angle * j) + right * np.sin(angle * (j + 1))),
        convolution)


def main(path):
    rows = np.loadtxt(path)
    levels = (16, 32, 64, 128)
    if rows.shape != (sum(levels), 6):
        raise ValueError("incomplete compiled first-exit receipt")
    # Continuum survival integrates the absorbing heat kernel over x in
    # (0,1); terms past k=99 contribute below double precision at all cuts.
    kpi = np.pi * np.arange(1, 100, 2)
    continuum = np.exp(-np.outer(CUTS, kpi**2)) @ (4*np.sin(kpi*X0)/kpi)
    errors = []
    for n in levels:
        group = rows[rows[:, 0] == n]
        if not np.array_equal(group[:, 1], np.arange(1, n+1)):
            raise ValueError("missing, duplicated or unordered transient state")
        # q acts on COLUMN occupations: outgoing transitions debit the full
        # diagonal even when a destination is one of the absorbing ends.
        # Interior nodes have code 1..n-1; code n labels the off-grid start
        # only as a source. Destination n means the right-hand endpoint.
        q = np.zeros((n, n))
        for _, source, left, rl, right, rr in group:
            col = int(source) - 1
            q[col, col] = -rl - rr
            for dest, rate in ((int(left), rl), (int(right), rr)):
                if 0 < dest < n:
                    q[dest-1, col] += rate
        initial = np.zeros(n)
        initial[-1] = 1.
        q = csc_matrix(q)
        survival = np.array([expm_multiply(t*q, initial).sum() for t in CUTS])
        spectral = np.array([discrete_survival(n, t) for t in CUTS])
        # This is an arithmetic check against the exact DISCRETE chain and
        # is independent of its O(1/N^2) difference from continuum physics.
        if not np.all(np.isfinite(survival)) or np.max(abs(survival-spectral)) > 2e-11:
            raise AssertionError("compiled first-exit survival differs from the declared killed chain")
        error = np.max(abs(survival-continuum))
        errors.append(error)
        print(f"N={n} survival={survival.tolist()} max_continuum_error={error:.10g}")
    # Retain the proposal's existing four maximum errors and tolerances.
    np.testing.assert_allclose(errors, [.00354321, .000874915, .000222350, .0000560000],
                               rtol=2e-5, atol=1e-11)


if __name__ == "__main__":
    main(sys.argv[1])
