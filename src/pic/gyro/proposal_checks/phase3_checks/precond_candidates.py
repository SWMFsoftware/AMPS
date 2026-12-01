#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).  Phase-3 design, section 3c: sizing of preconditioner candidates for

    L = I + a^2 K + M(x),      a = theta c dt / h,   theta = 1/2,   Gaussian units,

on a periodic uniform N^3 grid with a NON-UNIFORM density (a wake-like hole), which the Fourier-symbol sizing of the
roadmap (A.3, preconditioner_spectrum.py) cannot represent.

  K     : curl-curl of the composed ECSIM face-averaged curls, applied through its Fourier symbol
          K(k) = |D|^2 I - conj(D) D^T,  D = 2i (s_x c_y c_z, c_x s_y c_z, c_x c_y s_z),  s = sin(k h/2), c = cos(k h/2)
          (the symbol of preconditioner_spectrum.py);
  M(x)  : n(x)/n0 times the LOCAL 3x3 block of the nominal regime (Phase-1 GC electron response in uniform B along z plus
          cold ions), i.e. a lumped mass matrix.  The production mass matrix couples neighbouring corners; this is a
          sizing model.
Density: n/n0 = 1 outside a sphere of radius N/4, n_in inside, with a tanh transition two cells wide.

Part 1 (identity used by candidate V).  Exactly, for every k,
          (I + a^2 K)^{-1} = (1 + a^2 |D|^2)^{-1} (I + a^2 conj(D) D^T):
          the vacuum operator is inverted by one scalar screened-Poisson solve per component, applied to
          r + a^2 grad(div r).  Checked over the whole grid.
Part 2 (kernel of K).  Number of Fourier modes on which K vanishes identically (|D| = 0: two or more components of k
          at the Nyquist value) besides the gradient direction: these are not gradients, and K is blind to them.
Part 3 (iteration counts).  Right-preconditioned GMRES with a Krylov space of 200 vectors per call and restarts, as the
          production solve (nKrylov = MaxIterPerCall, default EFieldIter = 200; restart by a new call), relative
          residual 1e-8, random right-hand side (fixed seed).  Counted: applications of L, including the one inside a
          two-stage preconditioner.  Cap 2000.  (A first version with GMRES(50) stagnated in several P0 cases; the
          short restart, not the preconditioner, caused that.)
     none : no preconditioner
     P0   : (I + M(x))^{-1}, the local mass block (exists in production as BlockJacobiMass)
     V    : (I + a^2 K)^{-1}, the vacuum operator (exact, by FFT here)
     P0*V : two-stage multiplicative, z1 = P0^{-1} r, z = z1 + V (r - L z1)
     Ref  : (I + a^2 K + M_ref)^{-1} with the uniform block of the mean density (exact, by FFT here)
Regimes: the nominal (illustrative) values of proposal Table 2 used by preconditioner_spectrum.py.
NumPy only.
"""
import numpy as np

cases = {
    "Moon solar wind":   dict(cdt_h=206.0, wpe_dt=434.0, We_dt=3.0,  mi_me=1836.0),
    "Moon plasma sheet": dict(cdt_h=32.0,  wpe_dt=66.0,  We_dt=1.9,  mi_me=1836.0),
    "Enceladus":         dict(cdt_h=505.0, wpe_dt=796.0, We_dt=96.0, mi_me=18 * 1836.0),
}
N, theta, RESTART, TOL, CAP = 16, 0.5, 200, 1e-8, 2000
I3 = np.eye(3)
b = np.array([0.0, 0.0, 1.0]); bb = np.outer(b, b)
Xb = np.array([[0, b[2], -b[1]], [-b[2], 0, b[0]], [b[1], -b[0], 0]])

kh = 2 * np.pi * np.fft.fftfreq(N)
KX, KY, KZ = np.meshgrid(kh, kh, kh, indexing="ij")
s = [np.sin(q / 2) for q in (KX, KY, KZ)]; c = [np.cos(q / 2) for q in (KX, KY, KZ)]
D = 2j * np.stack([s[0] * c[1] * c[2], c[0] * s[1] * c[2], c[0] * c[1] * s[2]], axis=-1)      # (N,N,N,3), times 1/h
D2 = np.sum(np.abs(D) ** 2, axis=-1)
Kk = D2[..., None, None] * I3 - np.conj(D)[..., :, None] * D[..., None, :]                   # (N,N,N,3,3)


def apply_k(op, v):                                   # op: (N,N,N,3,3) Fourier symbol; v: (N,N,N,3) real
    vh = np.fft.fftn(v, axes=(0, 1, 2))
    return np.real(np.fft.ifftn(np.einsum("...ij,...j->...i", op, vh), axes=(0, 1, 2)))


def gmres(Lop, Pinv, rhs, extra):
    """restarted right-preconditioned GMRES; returns (L applications, converged)."""
    n_apply = 0
    x = np.zeros_like(rhs); bn = np.linalg.norm(rhs)
    while n_apply < CAP:
        r = rhs - (Lop(x) if n_apply else 0.0)
        if n_apply: n_apply += 1
        beta = np.linalg.norm(r)
        if beta / bn <= TOL: return n_apply, True
        V = [r / beta]; Z = []; H = np.zeros((RESTART + 1, RESTART)); g = np.zeros(RESTART + 1); g[0] = beta
        cs = np.zeros(RESTART); sn = np.zeros(RESTART); k_used = 0
        for k in range(RESTART):
            z = Pinv(V[k]); Z.append(z)
            w = Lop(z); n_apply += 1 + extra
            for i in range(k + 1):
                H[i, k] = np.vdot(V[i], w).real; w = w - H[i, k] * V[i]
            H[k + 1, k] = np.linalg.norm(w)
            for i in range(k):
                t = cs[i] * H[i, k] + sn[i] * H[i + 1, k]; H[i + 1, k] = -sn[i] * H[i, k] + cs[i] * H[i + 1, k]; H[i, k] = t
            den = np.hypot(H[k, k], H[k + 1, k]); cs[k] = H[k, k] / den; sn[k] = H[k + 1, k] / den
            H[k, k] = den; H[k + 1, k] = 0.0
            g[k + 1] = -sn[k] * g[k]; g[k] = cs[k] * g[k]; k_used = k + 1
            if abs(g[k + 1]) / bn <= TOL or n_apply >= CAP: break
            V.append(w / np.linalg.norm(w))
        y = np.linalg.solve(np.triu(H[:k_used, :k_used]), g[:k_used])
        for i in range(k_used): x = x + y[i] * Z[i]
        if abs(g[k_used]) / bn <= TOL:
            return n_apply, np.linalg.norm(rhs - Lop(x)) / bn <= 10 * TOL
    return n_apply, False


print("REPLICA CHECK - Phase-3 preconditioner candidates, periodic %d^3, theta = 1/2, GMRES(%d), tol %.0e" % (N, RESTART, TOL))

# ---- Part 1: the vacuum identity ----
dev = 0.0
for a in (16.0, 103.0, 252.5):
    lhs = np.linalg.inv(I3 + a * a * Kk)
    rhs_ = (I3 + a * a * np.conj(D)[..., :, None] * D[..., None, :]) / (1.0 + a * a * D2)[..., None, None]
    dev = max(dev, np.max(np.abs(lhs - rhs_)))
print("(1) max |(I + a^2 K)^-1 - (1 + a^2|D|^2)^-1 (I + a^2 conj(D) D^T)| over all k, a = 16, 103, 252.5: %.1e" % dev)

# ---- Part 2: modes on which K vanishes identically ----
zero = D2 < 1e-24
nyq = [np.isclose(np.abs(q), np.pi) for q in (KX, KY, KZ)]
two = (nyq[0].astype(int) + nyq[1].astype(int) + nyq[2].astype(int)) >= 2
print("(2) Fourier modes with |D| = 0: %d of %d (k = 0: 1; two or more components at Nyquist: %d); on each, K = 0 for all "
      "three field components" % (zero.sum(), N ** 3, (zero & two).sum()))

# ---- Part 3: iteration counts ----
x_ = (np.arange(N) + 0.5) - N / 2
R = np.sqrt(x_[:, None, None] ** 2 + x_[None, :, None] ** 2 + x_[None, None, :] ** 2)
rng = np.random.RandomState(20261130)
rhs = rng.standard_normal((N, N, N, 3))
print("(3) applications of L to reach the tolerance (>%d: not converged)" % CAP)
print("    %-40s %7s %7s %7s %7s %7s" % ("regime, density", "none", "P0", "V", "P0*V", "Ref"))
for name, p in cases.items():
    a = theta * p["cdt_h"]
    Me = (p["wpe_dt"] ** 2 / 4) * bb - (p["wpe_dt"] ** 2 / (2 * p["We_dt"])) * Xb + (p["wpe_dt"] / p["We_dt"]) ** 2 * (I3 - bb)
    Mi = (p["wpe_dt"] ** 2 / p["mi_me"] / 4) * I3
    Mloc = Me + Mi
    Vk = (I3 + a * a * np.conj(D)[..., :, None] * D[..., None, :]) / (1.0 + a * a * D2)[..., None, None]
    for label, n_in, uniform in (("uniform n/n0 = 1", 1.0, 1.0), ("uniform n/n0 = 1e-3", 1e-3, 1e-3), ("vacuum", 0.0, 0.0),
                                 ("hole, n_in/n0 = 1e-3", 1e-3, None), ("hole, n_in = 0", 0.0, None)):
        nf = np.full((N, N, N), uniform) if uniform is not None else n_in + (1.0 - n_in) * 0.5 * (1.0 + np.tanh((R - N / 4) / 2.0))
        Mx = nf[..., None, None] * Mloc
        P0inv = np.linalg.inv(I3 + Mx)
        Refk = np.linalg.inv(I3 + a * a * Kk + nf.mean() * Mloc)
        Lop = lambda v: v + a * a * apply_k(Kk, v) + np.einsum("...ij,...j->...i", Mx, v)
        p0 = lambda v: np.einsum("...ij,...j->...i", P0inv, v)
        vac = lambda v: apply_k(Vk, v)
        ref = lambda v: apply_k(Refk, v)
        def p0v(v):
            z1 = p0(v); return z1 + vac(v - Lop(z1))
        out = []
        for P, extra in ((lambda v: v, 0), (p0, 0), (vac, 0), (p0v, 1), (ref, 0)):
            n, ok = gmres(Lop, P, rhs, extra)
            out.append("%d" % n if ok else ">%d" % CAP)
        print("    %-40s %7s %7s %7s %7s %7s" % (name + ", " + label, *out))
