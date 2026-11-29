#!/usr/bin/env python3
"""
Deterministic (noise-free) version of check_magnetization.py.

Guiding centres are placed on a regular sub-cell lattice with weights w = n(X) dV,
n(X) = n0 (1 + a X), uniform B = B0 z, electrons q=-1, m=1.  The full-orbit
reference deposits q v of K equally spaced gyrophases with CIC weights.

Closures compared at interior nodes (x-planes fully inside the loaded region):
  oracle : full-orbit CIC deposit
  A      : source algorithm (per-cell partial M=+mu b, interior Q1 trace, summed)
  B      : A with the physical sign M=-mu b
  C      : assembled nodal M=-mu b (full CIC), centred difference
  D      : M=-mu b deposited to CELL CENTRES (CIC between centres), corner curl
           with the 2x2 face-average used by ECSIM for curl(B) (centre->corner)
  E      : per-particle dipole (Galerkin) deposit  J_c = sum_p (m_p x grad S_c(X_p))/V,
           m_p = -mu w b, S_c the CIC corner weight -- the algorithm now used by the
           non-AVX ECSIM::ProcessCell (PIC::DepositionKernels::DepositMagnetizationCurrent);
           re-implemented here independently of the C++ code
"""
import numpy as np

nc = np.array([16, 4, 4]); h = 1.0; V = h**3
q, m, B0 = -1.0, 1.0, 1.0
Omega = q * B0 / m
vperp = 0.3                     # rho = 0.3 h
mu = 0.5 * m * vperp**2 / B0
n0, a = 1.0, 0.04
sub = np.array([40, 8, 8])      # lattice points per cell
K = 32                          # gyrophases per GC

x_lo, x_hi = 3.0, 13.0          # loaded GC region (whole cells)
xs = x_lo + (np.arange(int((x_hi - x_lo) * sub[0])) + 0.5) / sub[0]
ys = (np.arange(nc[1] * sub[1]) + 0.5) / sub[1]
zs = (np.arange(nc[2] * sub[2]) + 0.5) / sub[2]
Xx, Xy, Xz = [g.ravel() for g in np.meshgrid(xs, ys, zs, indexing="ij")]
dVsub = V / sub.prod()
w = n0 * (1 + a * Xx) * dVsub
ref = mu * n0 * a               # analytic J_y = +mu dn/dx

nn = nc + 1
def cic(x):
    s = x / h; i0 = np.floor(s).astype(int); f = s - i0
    for cz in (0, 1):
        for cy in (0, 1):
            for cx in (0, 1):
                ww = (np.where(cx, f[:, 0], 1 - f[:, 0]) * np.where(cy, f[:, 1], 1 - f[:, 1]) *
                      np.where(cz, f[:, 2], 1 - f[:, 2]))
                yield i0, (cx, cy, cz), ww

def dep_nodes(x, vals):
    G = np.zeros((nn[0], nc[1], nc[2], vals.shape[1]))
    for i0, (cx, cy, cz), ww in cic(x):
        idx = (i0[:, 0] + cx, (i0[:, 1] + cy) % nc[1], (i0[:, 2] + cz) % nc[2])
        for c in range(vals.shape[1]):
            np.add.at(G[..., c], idx, ww * vals[:, c])
    return G / V

# oracle
J_or = np.zeros((nn[0], nc[1], nc[2], 3))
for k in range(K):
    psi = 2 * np.pi * (k + 0.5) / K
    vx, vy = vperp * np.cos(psi), -vperp * np.sin(psi)
    rx, ry = (vperp / Omega) * np.sin(psi), (vperp / Omega) * np.cos(psi)
    xp = np.stack([Xx + rx, (Xy + ry) % nc[1], Xz], 1)
    J_or += dep_nodes(xp, np.stack([q * vx * w / K, q * vy * w / K, 0 * w], 1))

Xg = np.stack([Xx, Xy, Xz], 1)

def closure_source(sign):
    Mpart = np.zeros((nc[0], nc[1], nc[2], 2, 2, 2))
    for i0, (cx, cy, cz), ww in cic(Xg):
        np.add.at(Mpart[..., cx, cy, cz], (i0[:, 0], i0[:, 1] % nc[1], i0[:, 2] % nc[2]), sign * mu * ww * w)
    Mpart /= V
    J = np.zeros((nn[0], nc[1], nc[2], 3))
    corners = [(u, v, t) for t in (0, 1) for v in (0, 1) for u in (0, 1)]
    for tc in corners:
        Jy = np.zeros(nc)
        for sc in corners:
            if sc[1] == tc[1] and sc[2] == tc[2]:
                dNdx = (1.0 if sc[0] == 1 else -1.0) / h
                Jy += -dNdx * Mpart[..., sc[0], sc[1], sc[2]]
        ix, iy, iz = np.broadcast_arrays(np.arange(nc[0])[:, None, None] + tc[0],
                                         (np.arange(nc[1])[None, :, None] + tc[1]) % nc[1],
                                         (np.arange(nc[2])[None, None, :] + tc[2]) % nc[2])
        np.add.at(J[..., 1], (ix, iy, iz), Jy)
    return J

J_A = closure_source(+1.0)
J_B = closure_source(-1.0)

Mn = dep_nodes(Xg, np.stack([0 * w, 0 * w, -mu * w], 1))
J_C = np.zeros_like(J_or)
J_C[1:-1, :, :, 1] = -(Mn[2:, :, :, 2] - Mn[:-2, :, :, 2]) / (2 * h)

# D: deposit to cell centres (centre i at x=(i+0.5)h), then 2x2 face-average derivative
Xs = Xg - 0.5 * h            # shift so centres sit on integer lattice
Mc = np.zeros((nc[0] + 1, nc[1], nc[2]))   # index i <-> centre x=(i-0.5)h after +1 offset
for i0, (cx, cy, cz), ww in cic(Xs):
    np.add.at(Mc, (i0[:, 0] + cx + 1, (i0[:, 1] + cy) % nc[1], (i0[:, 2] + cz) % nc[2]), -mu * ww * w)
Mc /= V
# corner (i,j,k) at x=i h: d/dx using centres x=(i-0.5)h,(i+0.5)h -> Mc idx i, i+1;
# 2x2 average over the y,z centre neighbours (j-1,j),(k-1,k)
J_D = np.zeros_like(J_or)
for i in range(1, nn[0] - 1):
    d = (Mc[i + 1] - Mc[i]) / h
    davg = 0.25 * (d + np.roll(d, 1, 0) + np.roll(d, 1, 1) + np.roll(np.roll(d, 1, 0), 1, 1))
    J_D[i, :, :, 1] = -davg

# E: per-particle dipole deposit with the gradient of the CIC shape at the particle,
#    (m x grad S_c)_y = m_z dS_c/dx - m_x dS_c/dz ; here m = -mu w z, so J_y = -mu w dS_c/dx / V
def cic_grad_x(x):
    s = x / h; i0 = np.floor(s).astype(int); f = s - i0
    for cz in (0, 1):
        for cy in (0, 1):
            for cx in (0, 1):
                gx = (1.0 if cx else -1.0) / h
                ww = (gx * np.where(cy, f[:, 1], 1 - f[:, 1]) *
                      np.where(cz, f[:, 2], 1 - f[:, 2]))
                yield i0, (cx, cy, cz), ww
J_E = np.zeros_like(J_or)
for i0, (cx, cy, cz), gx in cic_grad_x(Xg):
    idx = (i0[:, 0] + cx, (i0[:, 1] + cy) % nc[1], (i0[:, 2] + cz) % nc[2])
    np.add.at(J_E[..., 1], idx, -mu * w * gx / V)

sl = slice(6, 11)            # node planes x=6..10, all support cells inside [3,13]
print(f"analytic J_y = +mu dn/dx = {ref:+.6e}")
for name, J in [("oracle: full-orbit CIC deposit", J_or),
                ("A: source closure (M=+mu b)", J_A),
                ("B: source closure, sign fixed", J_B),
                ("C: assembled nodal M, centred diff", J_C),
                ("D: centre M + ECSIM 2x2 face-avg curl", J_D),
                ("E: dipole deposit m x grad S (new code)", J_E)]:
    Jy = J[sl, :, :, 1]
    print(f"{name:40s} J_y mean = {Jy.mean():+.6e}  ratio = {Jy.mean()/ref:+.4f}  "
          f"(min {Jy.min()/ref:+.4f}, max {Jy.max()/ref:+.4f})")

# full-precision deviation from the analytic value at the interior nodes (all components)
print()
for name, J in [("oracle", J_or), ("C", J_C), ("D", J_D), ("E (new code)", J_E)]:
    dev_y = np.max(np.abs(J[sl, :, :, 1] / ref - 1.0))
    off = np.max(np.abs(J[sl, :, :, [0, 2]])) / ref
    print(f"{name:14s} max|J_y/ref-1| = {dev_y:.3e}   max|J_x,J_z|/ref = {off:.3e}")
