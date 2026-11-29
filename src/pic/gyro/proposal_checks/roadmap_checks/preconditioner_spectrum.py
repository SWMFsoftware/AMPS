#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).
Sizing of the Phase-3 preconditioner for the ECSIM + implicit-GC field operator
    L(k) = I + (theta c dt)^2 K(k) + 4 pi theta dt (M_e + M_i)
for a uniform plasma on a periodic uniform grid (Fourier symbols), Gaussian units, theta = 1/2.
  K(k)  : curl-curl symbol of the composed ECSIM 2x2 face-averaged curls,
          D_x = (2i/h) sin(k_x h/2) cos(k_y h/2) cos(k_z h/2), etc.;  K v = D x (conj(D) x v) (Hermitian >= 0)
  4 pi theta dt M_e (GC electrons, Phase-1 response, uniform B along z):
          (w_pe dt)^2/4 bb + (w_pe dt)^2/(2 Omega_e dt) X_b + S_e (I - bb),  S_e = (w_pe/Omega_e)^2
  4 pi theta dt M_i (full-orbit ions, Omega_i dt << 1):  (w_pi dt)^2/4 * alpha_i,  alpha_i ~ I (approximation)
Preconditioners:
  P0 = I + 4 pi theta dt M_loc                          (local 3x3 mass block only)
  P1 = P0 + (theta c dt / h)^2 I                         (block-Jacobi incl. the stencil diagonal of curl-curl:
                                                          the zone average of K_xx is 1/h^2 for this stencil)
Reported: 2-norm condition number of L over all k of an N^3 grid (max sigma / min sigma over k), and the eigenvalue
spread max|lambda|/min|lambda| of P^{-1}L (GMRES-relevant indicator only; the operator is non-normal).
Inputs: the nominal (ILLUSTRATIVE) regimes of proposal Table 2 at the transit-limited implicit dt, true c.
"""
import numpy as np
cases = {
  "Moon solar wind": dict(cdt_h=206.0, wpe_dt=434.0, We_dt=3.0,  mi_me=1836.0),
  "Moon plasma sheet": dict(cdt_h=32.0, wpe_dt=66.0, We_dt=1.9,  mi_me=1836.0),
  "Enceladus":       dict(cdt_h=505.0, wpe_dt=796.0, We_dt=96.0, mi_me=18*1836.0),
}
N = 16; theta = 0.5
b = np.array([0.0, 0.0, 1.0])
Xb = np.array([[0, b[2], -b[1]], [-b[2], 0, b[0]], [b[1], -b[0], 0]])
bb = np.outer(b, b); I3 = np.eye(3)
ks = 2*np.pi*np.fft.fftfreq(N)      # k h
def curlcurl(kh):
    s = np.sin(kh/2); c = np.cos(kh/2)
    D = 2j*np.array([s[0]*c[1]*c[2], c[0]*s[1]*c[2], c[0]*c[1]*s[2]])      # times 1/h
    Dc = np.conj(D)
    # K v = D x (Dc x v)  =  Dc (D.v) - (D.Dc) v   with sign: curl curl = grad div - lap ->  -(D (D.v)) + |D|^2 v for real-space ops
    return (np.vdot(D, D).real)*I3 - np.outer(Dc, D)                          # Hermitian PSD, times 1/h^2
print("REPLICA CHECK — ECSIM+GC field-operator spectrum (uniform plasma, periodic N=16^3, true c, theta=1/2)")
# density factors: 1 (nominal), 1e-3 and 0 (near-vacuum, e.g. the lunar wake core); the plasma terms scale with n
runs = []
for name, p in cases.items():
    for f in (1.0, 1e-3, 0.0):
        q = dict(p); q["nf"] = f; runs.append((f"{name}, n/n0 = {f:g}", q))
for name, p in runs:
    a = theta*p["cdt_h"]
    nf = p["nf"]
    Se = nf*(p["wpe_dt"]/p["We_dt"])**2
    Me = nf*((p["wpe_dt"]**2/4)*bb + (p["wpe_dt"]**2/(2*p["We_dt"]))*Xb*np.sign(-1.0)) + Se*(I3 - bb)   # electrons: q<0 flips X_b sign
    wpi_dt = p["wpe_dt"]/np.sqrt(p["mi_me"])
    Mi = nf*(wpi_dt**2/4)*I3
    Mloc = Me + Mi
    P0 = I3 + Mloc; P1 = P0 + a*a*I3
    smax = 0; smin = np.inf; e0 = []; e1 = []
    for kx in ks:
        for ky in ks:
            for kz in ks:
                Lk = I3 + a*a*curlcurl(np.array([kx, ky, kz])) + Mloc
                sv = np.linalg.svd(Lk, compute_uv=False); smax = max(smax, sv[0]); smin = min(smin, sv[-1])
                e0 += list(np.abs(np.linalg.eigvals(np.linalg.solve(P0, Lk))))
                e1 += list(np.abs(np.linalg.eigvals(np.linalg.solve(P1, Lk))))
    e0 = np.array(e0); e1 = np.array(e1)
    print(f"  {name}: (theta c dt/h)^2 = {a*a:.2e}, n(w_pe dt)^2/4 = {nf*p['wpe_dt']**2/4:.2e}, S_e = {Se:.2e}")
    print(f"     cond_2(L) over k          = {smax/smin:.3e}")
    print(f"     spread |lambda(P0^-1 L)|   = {e0.max()/e0.min():.3e}   (local mass block only)")
    print(f"     spread |lambda(P1^-1 L)|   = {e1.max()/e1.min():.3e}   (block-Jacobi incl. curl-curl diagonal)")
    print(f"     GMRES floor estimate kappa*eps ~ {smax/smin*2.2e-16:.1e} (relative residual attainable, order of magnitude)")
