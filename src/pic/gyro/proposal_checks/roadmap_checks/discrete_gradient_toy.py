#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).
Phase-4 energy-exact option: a 1-D toy of the parallel GC motion in a mirror field,
    m dv/dt = -mu dB/dx ,  dx/dt = v ,   W = m v^2/2 + mu B(x),
with B given (a) analytically, B = B0 (1 + (x/L)^2 + 0.3 (x/L)^4), and (b) as the piecewise-linear
interpolant of grid values (the S1 shape), h = L/8.
Schemes (all second order):
  LF : leapfrog / explicit midpoint kick at x^{n+1/2} (Phase-1-like, positions staggered)
  IM : implicit midpoint, force at (x^n + x^{n+1})/2, fixed-point iteration
  DG : discrete gradient (average-vector-field), force = -mu (B(x^{n+1}) - B(x^n))/(x^{n+1} - x^n),
       fixed-point iteration; exact energy by construction:
       m v_bar (v^{n+1} - v^n) = -mu v_bar dt dB/dx_disc = -mu (B^{n+1} - B^n).
Report max_t |W - W0|/W0 over 20 bounce periods and the Picard iteration counts.
"""
import numpy as np
m, mu, B0, L = 1.0, 1.0, 1.0, 1.0
x0, v0 = 0.3*L, 0.0
wb = np.sqrt(2*mu*B0/(m*L*L))
T = 2*np.pi/wb
xg = np.linspace(-2*L, 2*L, 33)                 # h = L/8
Bg = B0*(1 + (xg/L)**2 + 0.3*(xg/L)**4)

def B_an(x): return B0*(1 + (x/L)**2 + 0.3*(x/L)**4)        # non-quadratic: IM is not exact in general
def dB_an(x): return B0*(2*x/L**2 + 1.2*x**3/L**4)
def B_s1(x): return np.interp(x, xg, Bg)
def dB_s1(x):
    i = np.clip(np.searchsorted(xg, x) - 1, 0, len(xg) - 2)
    return (Bg[i+1] - Bg[i])/(xg[i+1] - xg[i])

def run(scheme, B, dB, dt, nper=20, tol=1e-13, itmax=60):
    n = int(round(nper*T/dt)); x, v = x0, v0
    W0 = 0.5*m*v*v + mu*B(x); err = 0.0; its = []
    if scheme == 'LF':
        x = x0 + 0.5*dt*v0            # stagger
        for _ in range(n):
            v_new = v - dt*mu*dB(x)/m
            x = x + dt*v_new; v = v_new
            W = 0.5*m*v*v + mu*B(x - 0.5*dt*v)  # energy at the integer time level (x^{n} approx)
            err = max(err, abs(W - W0)/W0)
        return err, 0
    for _ in range(n):
        xn, vn = x, v; xn1 = x + dt*v; vn1 = v; k = 0
        while True:
            k += 1
            if scheme == 'IM':
                F = -mu*dB(0.5*(xn + xn1))
            else:
                dx = xn1 - xn
                F = -mu*(B(xn1) - B(xn))/dx if abs(dx) > 1e-300 else -mu*dB(xn)
            vnew = vn + dt*F/m
            xnew = xn + 0.5*dt*(vn + vnew)
            conv = abs(xnew - xn1) <= tol*L and abs(vnew - vn1) <= tol*max(1.0, abs(vnew))   # round-off-level tolerance
            xn1, vn1 = xnew, vnew
            if conv or k >= itmax: break
        its.append(k); x, v = xn1, vn1
        W = 0.5*m*v*v + mu*B(x); err = max(err, abs(W - W0)/W0)
    return err, max(its)

print("REPLICA CHECK — 1-D mirror: energy error over 20 bounce periods (Picard tol 1e-13, max 60 iterations; 60 = not converged)")
for name, B, dB in (("analytic B", B_an, dB_an), ("S1 interpolant h=L/8", B_s1, dB_s1)):
    print(f"  {name}:")
    for wdt in (0.4, 0.2, 0.1, 0.05):
        dt = wdt/wb
        r = {s: run(s, B, dB, dt) for s in ("LF", "IM", "DG")}
        print(f"    w_b dt = {wdt:4.2f}:  LF max|dW/W| = {r['LF'][0]:.2e}   IM = {r['IM'][0]:.2e} (Picard<= {r['IM'][1]})"
              f"   DG = {r['DG'][0]:.2e} (Picard<= {r['DG'][1]})")
