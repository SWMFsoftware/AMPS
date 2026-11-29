"""Second review of PHASE2_DESIGN.md (2026-11-29), finding R2-2.  R_disp of PHASE2_DESIGN.md 8.1 (= R_tr there: on the axis v_pol = 0) on the axis of static mirror fields, exact rational arithmetic.
On the axis (b = z, curl b = 0, E = 0) the production push reduces to kick-drift leapfrog:
  vbar = v^n - (dt/2)(mu/m) U'(X^{n+1/2}),  v^{n+1} = 2 vbar - v^n,  X^{n+3/2} = X^{n+1/2} + dt v^{n+1},
with U(z) = |B(z)|.  G channel (exact): m vbar (v^{n+1}-v^n) = -mu vbar U' dt.
R_disp (design) = mu[U(X^{n+3/2}) - U(X^{n+1/2})] - mu vbar U'(X^{n+1/2}) dt  (V_bar = vbar z on the axis).
Sum_n R_disp telescopes to W_stag^N - W_stag^0,  W_stag^n = m (v^n)^2/2 + mu U(X^{n+1/2})  (the functional of 8.1).
Also reported: the time-centred functional W_c^n = m (v^n)^2/2 + mu [U(X^{n-1/2}) + U(X^{n+1/2})]/2."""
import math
from fractions import Fraction as F
m, mu, B0 = F(1), F(1), F(1)
fixtures = {
  "linear  |B| = B0(1 + z/L), L = 4":      (lambda z: B0*(1 + z/4),        lambda z: B0/4),
  "bottle  |B| = B0(1 + z^2/L^2), L = 4":  (lambda z: B0*(1 + z*z/16),     lambda z: B0*2*z/16),
}
T = F(8)
for name, (U, dU) in fixtures.items():
    print(name, "  z(t^{1/2}) = 1, v^0 = 1/2, T =", T)
    prev = None
    for k in range(5):
        dt = F(1, 2**(k+2)); N = int(T/dt)
        v, X = F(1, 2), F(1)
        Xm = X - dt*v                       # X^{-1/2} for the centred functional (consistent start)
        Ws0 = m*v*v/2 + mu*U(X); Wc0 = m*v*v/2 + mu*(U(Xm)+U(X))/2
        S, Smax, Wc_dev = F(0), F(0), F(0)
        for n in range(N):
            vb = v - dt/2*mu/m*dU(X); vn1 = 2*vb - v; Xn = X + dt*vn1
            Rd = mu*(U(Xn) - U(X)) - mu*vb*dU(X)*dt
            S += Rd; Smax = max(Smax, abs(S))
            Wc = m*vn1*vn1/2 + mu*(U(X)+U(Xn))/2; Wc_dev = max(Wc_dev, abs(Wc - Wc0))
            v, X = vn1, Xn
        Ws = m*v*v/2 + mu*U(X)
        assert S == Ws - Ws0                 # telescoping (exact)
        o = "" if prev is None else "  order(max) %.3f" % math.log2(float(prev)/float(Smax))
        print("  dt=%-6s  sum R_disp(T) = %+.6e   max_t|sum| = %.6e%s   centred functional max dev = %.3e"
              % (dt, float(S), float(Smax), o, float(Wc_dev)))
        prev = Smax
