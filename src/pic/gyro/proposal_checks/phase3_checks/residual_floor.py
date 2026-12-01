#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).  Phase-3 design, section 3b: the automatic tolerance floor.
The roadmap rule is tau >= C kappa_est eps.  kappa is a worst case: what limits the attainable TRUE relative residual
rho = ||b - A x||/||b|| of a computed solution is the rounding of the residual evaluation and of the solution update,
       rho_floor ~ u (|| |A||x| ||_2 + ||b||_2) / ||b||_2            (Higham, Accuracy and Stability, ch. 7 and 12),
and || |A||x| ||/||b|| <= || |A| || ||A^-1|| can be far below kappa for the right-hand sides that occur.
The quantity needs one extra product with |A| and the computed x; it needs no estimate of sigma_min.

Model operator: dense real matrix of  L = I + a^2 K + M  on a periodic 6^3 grid (648 unknowns), K from the Fourier symbol
of the composed ECSIM curls (as preconditioner_spectrum.py), M the uniform local block of the nominal regime times n/n0.
For each regime and density, and for two right-hand sides (b = L x with white x; white b):
   kappa_2(L), the residual of a backward-stable solve (LU, numpy.linalg.solve) in double precision,
   F = (|| |L||x| ||_2 + ||b||_2)/||b||_2, the ratio rho/(u F), and kappa*eps for comparison.
u = 2^-53, eps = 2^-52.  NumPy only.
"""
import numpy as np

cases = {
    "Moon solar wind":   dict(cdt_h=206.0, wpe_dt=434.0, We_dt=3.0,  mi_me=1836.0),
    "Moon plasma sheet": dict(cdt_h=32.0,  wpe_dt=66.0,  We_dt=1.9,  mi_me=1836.0),
    "Enceladus":         dict(cdt_h=505.0, wpe_dt=796.0, We_dt=96.0, mi_me=18 * 1836.0),
}
N, theta = 6, 0.5
I3 = np.eye(3); b_ = np.array([0.0, 0.0, 1.0]); bb = np.outer(b_, b_)
Xb = np.array([[0, b_[2], -b_[1]], [-b_[2], 0, b_[0]], [b_[1], -b_[0], 0]])
kh = 2 * np.pi * np.fft.fftfreq(N)
KX, KY, KZ = np.meshgrid(kh, kh, kh, indexing="ij")
s = [np.sin(q / 2) for q in (KX, KY, KZ)]; c = [np.cos(q / 2) for q in (KX, KY, KZ)]
D = 2j * np.stack([s[0] * c[1] * c[2], c[0] * s[1] * c[2], c[0] * c[1] * s[2]], axis=-1)
D2 = np.sum(np.abs(D) ** 2, axis=-1)
Kk = D2[..., None, None] * I3 - np.conj(D)[..., :, None] * D[..., None, :]
n = 3 * N ** 3


def dense_K():
    A = np.zeros((n, n))
    for j in range(n):
        e = np.zeros(n); e[j] = 1.0
        v = e.reshape(N, N, N, 3)
        A[:, j] = np.real(np.fft.ifftn(np.einsum("...ij,...j->...i", Kk, np.fft.fftn(v, axes=(0, 1, 2))), axes=(0, 1, 2))).ravel()
    return A


Kd = dense_K()
u, eps = 2.0 ** -53, 2.0 ** -52
rng = np.random.RandomState(20261130)
xw = rng.standard_normal(n); bw = rng.standard_normal(n)
print("REPLICA CHECK - attainable true residual against u(|| |A||x| || + ||b||)/||b|| and against kappa*eps (periodic %d^3)" % N)
print("  %-34s %10s %-9s %10s %10s %10s %10s" % ("regime, density", "kappa_2", "rhs", "rho(LU)", "F", "rho/(uF)", "kappa*eps"))
worst = 0.0
for name, p in cases.items():
    a = theta * p["cdt_h"]
    Me = (p["wpe_dt"] ** 2 / 4) * bb - (p["wpe_dt"] ** 2 / (2 * p["We_dt"])) * Xb + (p["wpe_dt"] / p["We_dt"]) ** 2 * (I3 - bb)
    Mi = (p["wpe_dt"] ** 2 / p["mi_me"] / 4) * I3
    for nf in (1.0, 1e-3, 0.0):
        L = np.eye(n) + a * a * Kd + np.kron(np.eye(N ** 3), nf * (Me + Mi))
        sv = np.linalg.svd(L, compute_uv=False); kappa = sv[0] / sv[-1]
        for tag, rhs in (("b = L x", L.dot(xw)), ("white b", bw)):
            x = np.linalg.solve(L, rhs)
            r = rhs.astype(np.longdouble) - np.dot(L.astype(np.longdouble), x.astype(np.longdouble))     # residual in extended precision
            rho = float(np.linalg.norm(r)) / np.linalg.norm(rhs)
            F = (np.linalg.norm(np.abs(L).dot(np.abs(x))) + np.linalg.norm(rhs)) / np.linalg.norm(rhs)
            worst = max(worst, rho / (u * F))
            print("  %-34s %10.3e %-9s %10.2e %10.3e %10.2f %10.2e" % ("%s, n/n0 = %g" % (name, nf), kappa, tag, rho, F, rho / (u * F), kappa * eps))
print("  largest rho/(u F) = %.2f" % worst)
