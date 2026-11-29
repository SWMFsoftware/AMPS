#!/usr/bin/python3 -I
"""
GCV-06 v3 (provisional label) -- a-priori GMRES iteration model behind the declared solver budget
(README section 14.8).  Information only: no criterion uses it.

Model.  The field matrix of a case on the declared periodic grid at t = 0 is block-circulant; its
Fourier symbol (gcv06_oracle.full_grid_symbol: 3x3 block per grid wave vector, LHS curl-curl plus the
quiet-start mass matrix, and the BlockJacobiMass block P) gives an exact block-diagonal representation.
Right-preconditioned GMRES (A P^-1, CGS2 Arnoldi, Givens rotations) is run with restarts by iterative
refinement exactly as declared for the production solver (PHASE1B_SOLVER_DESIGN.md section 2.2): each call
solves A d = r with a zero guess to the relative tolerance tau of its own right-hand side, x += d, and the
true residual decides.  Right-hand side: complex white noise over all modes (seed fixed), i.e. the worst
case in which round-off-level x-y non-uniform content has to be resolved completely.  The production RHS
is the k mode plus small non-uniform content, so real counts are lower while that content stays below
tau |b| (v2: 12-16 matvecs per solve in the first steps of the stiff cases, about 100 at r10 w1).

Usage: gcv06_v3_gmres_model.py [--tol T --per-call M --restarts R] [--no-precond] CASE [CASE ...]
       (defaults: the declared v3 tau of each case and the declared budget V3 of gcv06_oracle.py)
Prints: matvecs, restarts used, final true relative residual.  OMP_NUM_THREADS=1 recommended.
"""
import argparse
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gcv06_oracle as G  # noqa: E402


def gmres_call(Aop, b, tol, maxit):
    """one GMRES call, zero initial guess, stops at |r_k| <= tol |b| (Givens estimate) or maxit."""
    n = b.size
    beta = float(np.linalg.norm(b))
    V = np.zeros((maxit + 1, n), dtype=complex)
    H = np.zeros((maxit + 1, maxit), dtype=complex)
    cs = np.zeros(maxit, dtype=complex)
    sn = np.zeros(maxit, dtype=complex)
    g = np.zeros(maxit + 1, dtype=complex)
    g[0] = beta
    V[0] = b / beta
    j = 0
    for j in range(maxit):
        w = Aop(V[j])
        for _ in range(2):  # classical Gram-Schmidt with one re-orthogonalization
            hc = np.conj(V[:j + 1] @ np.conj(w))
            w = w - hc @ V[:j + 1]
            H[:j + 1, j] += hc
        hn = float(np.linalg.norm(w))
        H[j + 1, j] = hn
        if hn > 0:
            V[j + 1] = w / hn
        for i in range(j):
            t = cs[i] * H[i, j] + sn[i] * H[i + 1, j]
            H[i + 1, j] = -np.conj(sn[i]) * H[i, j] + np.conj(cs[i]) * H[i + 1, j]
            H[i, j] = t
        a_, b_ = H[j, j], H[j + 1, j]
        r_ = math.sqrt(abs(a_) ** 2 + abs(b_) ** 2)
        c_, s_ = (a_ / r_, b_ / r_) if r_ > 0 else (1.0, 0.0)
        cs[j], sn[j] = np.conj(c_), np.conj(s_)
        H[j, j] = cs[j] * a_ + sn[j] * b_
        H[j + 1, j] = 0.0
        g[j + 1] = -np.conj(sn[j]) * g[j]
        g[j] = cs[j] * g[j]
        if abs(g[j + 1]) <= tol * beta:
            break
    k = j + 1
    y = np.linalg.solve(np.triu(H[:k, :k]), g[:k])
    return k, V[:k].T @ y


def run(cid, tol, per_call, restarts, precond=True, seed=1):
    cs = G.parse_case_id(cid)
    us = G.unit_system(cs["unit"])
    pp = G.physical_parameters(us, cs["ratio"], cs["kde"], cs["wcdt"])
    model = G.build_model(us, pp, cs["electron"], cs["pol"])
    blocks, P, _ = G.full_grid_symbol(model)
    M = np.einsum("kij,jl->kil", blocks, np.linalg.inv(P)) if precond else blocks
    Aop = lambda x: np.einsum("kij,kj->ki", M, x.reshape(-1, 3)).ravel()  # noqa: E731
    rng = np.random.RandomState(seed)
    b = rng.randn(blocks.shape[0] * 3) + 1j * rng.randn(blocks.shape[0] * 3)
    nb = float(np.linalg.norm(b))
    y = np.zeros_like(b)
    r = b.copy()
    tot = 0
    rho = 1.0
    for c in range(restarts + 1):
        it, d = gmres_call(Aop, r, tol, per_call)
        tot += it
        y = y + d
        r = b - Aop(y)
        rho = float(np.linalg.norm(r)) / nb
        if rho <= tol:
            return tot, c, rho
    return tot, restarts, rho


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tol", type=float)
    ap.add_argument("--per-call", type=int, default=G.V3["max_iter_per_call"])
    ap.add_argument("--restarts", type=int, default=G.V3["max_restarts"])
    ap.add_argument("--no-precond", action="store_true")
    ap.add_argument("cases", nargs="+")
    a = ap.parse_args()
    for cid in a.cases:
        t0 = time.time()
        tol = a.tol if a.tol is not None else G.oracle_case(cid, "v3")["solver_declared"]["tol"]
        tot, c, rho = run(cid, tol, a.per_call, a.restarts, not a.no_precond)
        print("%-48s %s tol=%.2e per_call=%d restarts<=%d: matvecs=%d restarts_used=%d true_rho=%.2e %s (%.0f s)" % (
            cid, "-" if a.no_precond else "P", tol, a.per_call, a.restarts, tot, c, rho,
            "CONVERGED" if rho <= tol else "NOT CONVERGED", time.time() - t0), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
