#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).
Phase-2 option D/a: centre-deposited magnetization with the ECSIM 2x2 face-averaged curls.

Grid: 3-D periodic, corner E at x_i = i h, centre B/M at (i+1/2) h, anisotropic h.
  C1: corner -> centre curl (ECSIM Faraday operator, face-averaged differences)
  C2: centre -> corner curl (ECSIM curl(B) in the E equation, face-averaged differences)
Checks:
  (1) summation by parts  sum_c B.(C1 E) = sum_n E.(C2 B)                     (adjoint pair)
  (2) div_h(C2 M) = 0 at centres with the corner->centre face-averaged divergence
  (3) particle identity   sum_p mu w b.dB_h(X_p) = -V sum_c M_c.dB_c,
      M_c = -(1/V) sum_p mu w b S_c(X_p), B_h(X) = sum_c S_c(X) B_c (trilinear centre weights)
  (4) full chain: dB = -c dt C1 E, J_M = c C2 M  =>  dt V sum_n J_M.E = sum_p mu w b.dB_h(X_p)
  (5) contrast: the Phase-0/1 corner dipole deposit (option E) is NOT adjoint to (C1, S_c):
      mismatch for a random E (O(1)) and for a smooth single mode at two resolutions (O(h^2)).
"""
import numpy as np
rng = np.random.default_rng(20261128)

def ops(N, h):
    Nx, Ny, Nz = N
    def sh(a, d, s): return np.roll(a, -s, axis=d)      # a[i+s]
    def avg2(a, d1, d2, s):                              # average over the 2x2 neighbours in d1,d2 (s=+1 forward, -1 backward)
        return 0.25*(a + sh(a, d1, s) + sh(a, d2, s) + sh(sh(a, d1, s), d2, s))
    def D_c(a, d):  # corner -> centre derivative along d, averaged over the other two dims (forward)
        o = [x for x in range(3) if x != d]
        return avg2((sh(a, d, 1) - a)/h[d], o[0], o[1], +1)
    def D_n(a, d):  # centre -> corner derivative along d, averaged over the other two dims (backward)
        o = [x for x in range(3) if x != d]
        return avg2((a - sh(a, d, -1))/h[d], o[0], o[1], -1)
    def curl(F, D):
        return np.stack([D(F[2], 1) - D(F[1], 2), D(F[0], 2) - D(F[2], 0), D(F[1], 0) - D(F[0], 1)])
    C1 = lambda E: curl(E, D_c)
    C2 = lambda B: curl(B, D_n)
    div_c = lambda J: D_c(J[0], 0) + D_c(J[1], 1) + D_c(J[2], 2)
    return C1, C2, div_c

def centre_weights(X, N, h):
    """trilinear weights to the 8 centres around X (centres at (i+1/2)h), periodic."""
    s = X/h - 0.5
    i0 = np.floor(s).astype(int); f = s - i0
    out = []
    for cx in (0, 1):
        for cy in (0, 1):
            for cz in (0, 1):
                w = (np.where(cx, f[:,0], 1-f[:,0])*np.where(cy, f[:,1], 1-f[:,1])*np.where(cz, f[:,2], 1-f[:,2]))
                idx = ((i0[:,0]+cx) % N[0], (i0[:,1]+cy) % N[1], (i0[:,2]+cz) % N[2])
                out.append((idx, w))
    return out

def corner_grad_weights(X, N, h):
    """gradient of trilinear corner weights (corners at i h), periodic; returns (idx, grad[3])."""
    s = X/h; i0 = np.floor(s).astype(int); f = s - i0
    out = []
    for cx in (0, 1):
        for cy in (0, 1):
            for cz in (0, 1):
                wx = np.where(cx, f[:,0], 1-f[:,0]); wy = np.where(cy, f[:,1], 1-f[:,1]); wz = np.where(cz, f[:,2], 1-f[:,2])
                gx = (1 if cx else -1)/h[0]; gy = (1 if cy else -1)/h[1]; gz = (1 if cz else -1)/h[2]
                g = np.stack([gx*wy*wz, wx*gy*wz, wx*wy*gz], 1)
                idx = ((i0[:,0]+cx) % N[0], (i0[:,1]+cy) % N[1], (i0[:,2]+cz) % N[2])
                out.append((idx, g))
    return out

def corner_interp_curl(E, X, N, h):
    """(curl E_h)(X) for the trilinear corner interpolant E_h."""
    s = X/h; i0 = np.floor(s).astype(int); f = s - i0
    G = np.zeros((X.shape[0], 3, 3))   # G[p, i, j] = d_i E_j
    for (idx, g) in corner_grad_weights(X, N, h):
        for j in range(3):
            G[:, :, j] += g*E[j][idx][:, None]
    return np.stack([G[:,1,2]-G[:,2,1], G[:,2,0]-G[:,0,2], G[:,0,1]-G[:,1,0]], 1)

def run(N, h, E=None, P=400, cdt=0.37):
    C1, C2, div_c = ops(N, h); V = np.prod(h)
    L = np.array(N)*h
    if E is None: E = rng.standard_normal((3,)+tuple(N))
    B = rng.standard_normal((3,)+tuple(N))
    X = rng.random((P, 3))*L
    muw = rng.random(P) + 0.5
    b = rng.standard_normal((P, 3)); b /= np.linalg.norm(b, axis=1)[:, None]
    # (1) adjoint
    lhs = np.sum(B*C1(E)); rhs = np.sum(E*C2(B)); r1 = abs(lhs-rhs)/(abs(lhs)+abs(rhs))
    # centre magnetization
    M = np.zeros((3,)+tuple(N))
    W = centre_weights(X, N, h)
    for (idx, w) in W:
        for d in range(3): np.add.at(M[d], idx, -muw*b[:, d]*w/V)
    # (2) div_h J_M
    JM = C2(M)
    r2 = np.max(np.abs(div_c(JM)))/np.max(np.abs(JM))*min(h)
    # (3)+(4)
    dB = -cdt*C1(E)
    dBh = np.zeros((P, 3))
    for (idx, w) in W:
        for d in range(3): dBh[:, d] += w*dB[d][idx]
    part = np.sum(muw*np.sum(b*dBh, 1))
    grid = -V*np.sum(M*dB)
    r3 = abs(part-grid)/(abs(part)+abs(grid))
    work = cdt*V*np.sum(JM*E)            # dt*V*sum J_M.E with J_M = c C2 M, c dt = cdt
    r4 = abs(work-part)/(abs(work)+abs(part))
    # (5) option E (corner dipole deposit): field work = c dt sum_p m_p.(curl E_h)(X_p), m_p = -mu w b
    workE = cdt*np.sum((-muw[:, None]*b)*corner_interp_curl(E, X, N, h))
    r5 = abs(workE-part)/(abs(workE)+abs(part))
    # pointwise: (curl E_h)(X_p) [option E coupling] vs sum_c S_c(X_p)(C1 E)_c [what the particle's B_h sees]
    cE = np.zeros((P, 3)); c1 = C1(E)
    for (idx, w) in W:
        for d in range(3): cE[:, d] += w*c1[d][idx]
    pw = np.max(np.abs(corner_interp_curl(E, X, N, h) - cE))/np.max(np.abs(cE))
    return r1, r2, r3, r4, r5, pw

print("REPLICA CHECK — centre-deposited magnetization (option D/a) with ECSIM face-averaged curls")
h = np.array([1.0, 0.8, 1.3])
r = run((6, 5, 4), h)
print(f"(1) adjoint sum_c B.C1E vs sum_n E.C2B      rel diff = {r[0]:.2e}")
print(f"(2) max|div_h(C2 M)| * h / max|C2 M|          = {r[1]:.2e}")
print(f"(3) particle vs grid magnetization identity  rel diff = {r[2]:.2e}")
print(f"(4) field work of J_M vs particle mu b.dB_h  rel diff = {r[3]:.2e}")
print(f"(5) option E (corner dipole) vs particle mu b.dB_h, random E: rel diff = {r[4]:.2e}  (not an identity)")
# smooth single-mode E: option E mismatch should fall as h^2
for n in (8, 16, 32):
    N = (n, n, n); hh = np.array([1.0, 1.0, 1.0])*(8.0/n)
    ii = np.indices(N)*hh[:, None, None, None]
    k = 2*np.pi/8.0
    E = np.stack([np.sin(k*ii[1])*np.cos(k*ii[2]), np.cos(k*ii[0])*np.sin(k*ii[2]), np.sin(k*ii[0])*np.cos(k*ii[1])])
    r = run(N, hh, E=E, P=2000)
    print(f"    smooth E, h = {hh[0]:.3f}: option E pointwise max|curl E_h(X) - S.(C1 E)|/max = {r[5]:.3e};  option D/a identities (1),(3),(4) = {r[0]:.1e}, {r[2]:.1e}, {r[3]:.1e}")
