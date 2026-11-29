"""Planning references for phase A3 of SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md.

Independent of every srcSEP source: written only from the equations of the
A3 plan (A3_TWO_BIN_INTERFACE_PLAN.md, sections 2-5). It computes

  1. the sharp two-bin stopped references (closed-form hit probability,
     Green-function exit time) for the aligned fixture F1;
  2. the discrete chain of the proposed edge rule on h = 1/64, 1/128, 1/256,
     its errors and observed orders, and the same chain for the negative
     controls C1-C5 of FWE13;
  3. the regularized-edge limit that identifies the transmission law;
  4. the reflecting-boundary fixtures F3 (90-degree gap edge) and F4 (empty
     middle band), and the negative-pitch mirrors F6 (transmission) and F7
     (reflection), with the sign-aware scale primitive;
  5. the two-edge fixture F2, whose second edge is off every mesh, and the
     narrow-bin fixture F5, whose two edges have unequal steps on every mesh.

Run from the repository root:  python3 -B srcSEP/validation/physics/a3_two_bin_interface_reference.py
Requires mpmath (all references) and numpy (fixture F2 only). About 9 minutes,
mostly the nested quadrature of the regularized-edge check.

In this script "L"/"R" and "left"/"right" mean the lower- and upper-pitch
side of an edge (the plan's "-" and "+"), never a helicity.
The printed values are planning predictions. Task A3.7 freezes the gates.
"""
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 40

# ---------------------------------------------------------------------------
# Section 2.1 of the A3 plan: the A2 orbit, unchanged (SI units).
# ---------------------------------------------------------------------------
M_P = mp.mpf("1.67262192369e-27")      # kg
Q_P = mp.mpf("1.602176634e-19")        # C
C_L = mp.mpf("299792458")              # m/s
MU0 = mp.mpf("1.256637062e-6")         # H/m
B0 = mp.mpf("5e-9")                    # T
U = mp.mpf("4e5")                      # m/s, along-B branch
VOL = mp.mpf("1e6")                    # m^3
V_P = mp.mpf("2e7")                    # m/s
MU = mp.mpf("0.4")                     # plasma-frame pitch of the orbit source
WEIGHT = mp.mpf("1e6")                 # represented physical particles

GAM = 1 / mp.sqrt(1 - (U / C_L) ** 2)
GP = 1 / mp.sqrt(1 - (V_P / C_L) ** 2)
P_PLASMA = GP * M_P * V_P
E_PLASMA = GP * M_P * C_L**2
PPAR_W = GAM * (P_PLASMA * MU - U * E_PLASMA / C_L**2)
PPERP_W = P_PLASMA * mp.sqrt(1 - MU**2)
PW = mp.sqrt(PPAR_W**2 + PPERP_W**2)                 # p'
EW = mp.sqrt((M_P * C_L**2) ** 2 + (PW * C_L) ** 2)  # E'
KSTAR = GAM * Q_P * B0 / PW                          # k_res = k*/|zeta|
A_SLOPE = WEIGHT * GAM * U * PW / 2                  # a [magnetic J per unit zeta]


def jac(z):
    """J(zeta) = Gamma^2 p'(E' + u p' zeta)/c^2."""
    return GAM**2 * PW * (EW + U * PW * z) / C_L**2


def f(z):
    """f = (1 - zeta^2)/|zeta| > 0 on either pitch sign (J d = A0 f)."""
    return (1 - z**2) / abs(z)


def fprime(z):
    """f' = -sgn(zeta)(1 + zeta^2)/zeta^2, so beta = f'/f has the sign of -zeta."""
    return -mp.sign(z) * (1 + z**2) / z**2


def sigma(z):
    """Primitive of 1/f = |zeta|/(1 - zeta^2) on one pitch sign:
    -sgn(zeta) log(1 - zeta^2)/2. Without sgn it would decrease for zeta < 0
    (A3 plan section 3.5, third review). Every connected interval lies on one
    side of the 90-degree gap, so sgn is constant on it."""
    return -mp.sign(z) * mp.log(1 - z**2) / 2


def a0(width_over_kstar):
    """A0 = pi mu0 q^2/(V Delta k) [kg/m] for a bin of width Delta k."""
    return mp.pi * MU0 * Q_P**2 / (VOL * width_over_kstar * KSTAR)


class Piecewise:
    """Consecutive bins on a pitch interval, each with its own A0 and affine W.

    edges: increasing pitch breakpoints z_0 < ... < z_n (bin i is [z_i, z_{i+1}]).
    a0s:   A0 of each bin.  wedge: W_i at its own right edge z_{i+1}.
    W_i(z) = W_i(z_{i+1}) - a (z - z_{i+1}) on bin i (section 2.2, clamp identity).
    """

    def __init__(self, edges, a0s, wright):
        self.edges, self.a0s, self.wright = edges, a0s, wright

    def bin(self, z):
        for i in range(len(self.a0s)):
            if z <= self.edges[i + 1]:
                return i
        return len(self.a0s) - 1

    def w(self, i, z):
        return self.wright[i] - A_SLOPE * (z - self.edges[i + 1])

    def d_coef(self, i, z):
        """D = W A0 f/J and b_fixed = W A0 f'/J in bin i."""
        w = self.w(i, z)
        return w * self.a0s[i] * f(z) / jac(z), w * self.a0s[i] * fprime(z) / jac(z)


# ---------------------------------------------------------------------------
# Section 3: the sharp transmission references.
# ---------------------------------------------------------------------------
def scale_factors(pw, law="B"):
    """Constants g_i with S'(z) = 1/(g_i f(z)) in bin i (A3 plan eq. 3.4).

    Law B (adopted, eq. 3.1): D_{i-1}(e) P'(e-) = D_i(e) P'(e+) at each shared
    edge e, i.e. g_i/g_{i-1} = A0_i W_i(e)/(A0_{i-1} W_{i-1}(e)).
    Law A (negative control C4): the same with every W removed."""
    factors = [pw.a0s[0]]
    for i in range(1, len(pw.a0s)):
        e = pw.edges[i]
        left, right = pw.a0s[i - 1], pw.a0s[i]
        if law == "B":
            left, right = left * pw.w(i - 1, e), right * pw.w(i, e)
        factors.append(factors[-1] * right / left)
    return factors


def scale(pw, z, factors):
    """S(z) - S(z_0), with S' = 1/(g_i f) and the primitive sigma of 1/f."""
    total = mp.mpf(0)
    for i in range(len(pw.a0s)):
        lo, hi = pw.edges[i], pw.edges[i + 1]
        if z <= lo:
            break
        total += (sigma(min(z, hi)) - sigma(lo)) / factors[i]
    return total


def speed(pw, z, factors):
    """M'(z) = g_i J/(A0_i W_i(z)), so that d/dM d/dS = (W_i/J)(J d_i d/dz)' (eq. 3.4)."""
    i = pw.bin(z)
    return factors[i] * jac(z) / (pw.a0s[i] * pw.w(i, z))


def references(pw, z0, law="B"):
    """Upper-stop hit probability and mean exit time from z0 (eq. 3.4)."""
    fac = scale_factors(pw, law)
    s_r = scale(pw, pw.edges[-1], fac)
    s0 = scale(pw, z0, fac)
    pts = sorted(set([pw.edges[0], z0, pw.edges[-1]] + list(pw.edges[1:-1])))

    def green(y):
        sy = scale(pw, y, fac)
        lo, hi = (sy, s0) if y <= z0 else (s0, sy)
        return lo * (s_r - hi) / s_r

    exit_time = mp.quad(lambda y: green(y) * speed(pw, y, fac), pts)
    return s0 / s_r, exit_time


# ---------------------------------------------------------------------------
# Section 4: the discrete chain of the edge rule on an edge-aligned mesh.
# ---------------------------------------------------------------------------
def thomas(lower, diag, upper, rhs):
    n = len(diag)
    c, d = [mp.mpf(0)] * n, [mp.mpf(0)] * n
    c[0], d[0] = upper[0] / diag[0], rhs[0] / diag[0]
    for k in range(1, n):
        den = diag[k] - lower[k] * c[k - 1]
        c[k] = upper[k] / den if k < n - 1 else 0
        d[k] = (rhs[k] - lower[k] * d[k - 1]) / den
    x = [mp.mpf(0)] * n
    x[-1] = d[-1]
    for k in range(n - 2, -1, -1):
        x[k] = d[k] - c[k] * x[k + 1]
    return x


def edge_rates(pw, i_left, e, hl, hr, control=None):
    """One-sided moment matching at a transmission edge (A3 plan eq. 4.1)."""
    beta = fprime(e) / f(e)
    dl = pw.w(i_left, e) * pw.a0s[i_left] * f(e) / jac(e)
    dr = pw.w(i_left + 1, e) * pw.a0s[i_left + 1] * f(e) / jac(e)
    if control == "C1-arithmetic":
        dl = dr = (dl + dr) / 2
    elif control == "C3-rc-bin-at-edge":
        # RC's upper_bound assigns an exact k edge to the higher-k bin.
        # On the negative side k_star/|zeta| increases with pitch, so its
        # higher-k bin is at higher pitch. At positive pitch it is lower.
        dl = dr = dl if e > 0 else dr
    elif control == "C4-wave-free":
        wl, wr = pw.w(i_left, e), pw.w(i_left + 1, e)
        mean = (wl + wr) / 2
        dl, dr = dl * mean / wl, dr * mean / wr
    qr = dr * (2 + beta * hl) / (hr * (hl + hr))
    ql = dl * (2 - beta * hr) / (hl * (hl + hr))
    if control == "C5-sticky":
        qr, ql = qr / 2, ql / 2
    if control == "S1-swap-edge-steps":     # planted defect: h_- and h_+ exchanged
        qr = dr * (2 + beta * hr) / (hl * (hl + hr))
        ql = dl * (2 - beta * hl) / (hr * (hl + hr))
    return ql, qr


def aligned_chain(pw, h, z0, control=None):
    """Hit probability of the upper stop and mean exit time at z0."""
    lo, hi = pw.edges[0], pw.edges[-1]
    n = int((hi - lo) / h)
    nodes = [lo + k * h for k in range(n + 1)]
    edge_index = {int((e - lo) / h): j for j, e in enumerate(pw.edges[1:-1])}
    lower, diag, upper = [], [], []
    for k in range(1, n):
        z = nodes[k]
        if k in edge_index:
            ql, qr = edge_rates(pw, edge_index[k], z, h, h, control)
        else:
            dd, bb = pw.d_coef(pw.bin(z), z)   # edge neighbors are ordinary in-bin stencils
            qr = (2 * dd + bb * h) / (2 * h * h)
            ql = (2 * dd - bb * h) / (2 * h * h)
        assert ql > 0 and qr > 0, (z, ql, qr)
        lower.append(-ql)
        diag.append(ql + qr)
        upper.append(-qr)
    rhs_p = [mp.mpf(0)] * (n - 1)
    rhs_p[-1] = -upper[-1]               # P_n = 1
    prob = thomas(lower, diag, upper, rhs_p)
    time = thomas(lower, diag, upper, [mp.mpf(1)] * (n - 1))
    k0 = int((z0 - lo) / h)
    return prob[k0 - 1], time[k0 - 1]


# ---------------------------------------------------------------------------
# Section 3.3: regularized-edge limit (identifies the transmission law).
# ---------------------------------------------------------------------------
def regularized_probability(pw, z0, eps):
    """Two-bin fixture with the sharp edge replaced by a C2 smoothstep chi_R.

    The A2 interior law (fixed-W derivative at the current W) is applied in the
    transition region [e-eps, e+eps]. With Y = sum_i W_i A0_i chi_i f and the
    exact partition W_i(z) = W_i(e) - a int_e^z chi_i,
        b_fixed/D = Y'/Y + g,   g = a sum_i A0_i chi_i^2 f / Y,
    so s'(z) = exp(-Phi(z))/Y(z) with Phi = int_e^z g. Outside the transition
    region g = a/W_i and both s' and its integral are closed-form (plan section 3.3)."""
    e = pw.edges[1]
    lo, hi = pw.edges[0], pw.edges[-1]
    a0l, a0r = pw.a0s
    wl_e, wr_e = pw.w(0, e), pw.w(1, e)

    def big_f(s):                      # primitive of the smoothstep in s
        return s**6 - 3 * s**5 + mp.mpf(5) / 2 * s**4

    def s_of(z):
        t = min(max((z - e) / eps, mp.mpf(-1)), mp.mpf(1))
        return (t + 1) / 2

    def chi_r(z):
        s = s_of(z)
        return s**3 * (s * (6 * s - 15) + 10)

    def int_chi_r(z):                  # int_e^z chi_R
        if z >= e + eps:
            return 2 * eps * (big_f(1) - big_f(mp.mpf(1) / 2)) + (z - e - eps)
        return 2 * eps * (big_f(s_of(z)) - big_f(mp.mpf(1) / 2))

    def state(z):
        cr = chi_r(z)
        cl = 1 - cr
        ir = int_chi_r(z)
        wl = wl_e - A_SLOPE * ((z - e) - ir)
        wr = wr_e - A_SLOPE * ir
        y = (wl * a0l * cl + wr * a0r * cr) * f(z)
        g = A_SLOPE * (a0l * cl * cl + a0r * cr * cr) * f(z) / y
        return y, g, wl, wr

    def phi(z):
        return mp.quad(lambda x: state(x)[1], [e, z])

    def sprime(z):
        return mp.exp(-phi(z)) / state(z)[0]

    left_end, right_end = e - eps, e + eps
    _, _, wl_end, _ = state(left_end)
    _, _, _, wr_end = state(right_end)
    outer_left = mp.exp(-phi(left_end)) / (wl_end * a0l) * (sigma(left_end) - sigma(lo))
    outer_right = mp.exp(-phi(right_end)) / (wr_end * a0r) * (sigma(hi) - sigma(right_end))
    inner_left = mp.quad(sprime, [left_end, e])
    inner_right = mp.quad(sprime, [e, right_end])
    assert z0 == e
    return (outer_left + inner_left) / (outer_left + inner_left + inner_right + outer_right)


# ---------------------------------------------------------------------------
# Sections 3.6 and 4.4: reflecting boundary at a zero-power edge.
# ---------------------------------------------------------------------------
def reflecting_reference(gap, top, z0, a0_bin):
    """One bin, reflecting at gap, depletion stop at top: T(z0)."""
    def w(z):
        return A_SLOPE * (top - z)

    def m(z):
        return jac(z) / w(z)

    s_top = sigma(top) / a0_bin
    return mp.quad(lambda y: m(y) * (s_top - sigma(max(y, z0)) / a0_bin), [gap, z0, top])


def reflecting_top_reference(low, top, z0, a0_bin, w_top):
    """One bin, absorbing stop at `low`, reflecting at the upper end `top`
    (e.g. an empty band above). W(z) = w_top - a (z - top) stays positive.
    T(z0) = integral_low^top M'(y) [S(min(y, z0)) - S(low)] dy."""
    def w(z):
        return w_top - A_SLOPE * (z - top)

    def m(z):
        return jac(z) / w(z)

    return mp.quad(lambda y: m(y) * (sigma(min(y, z0)) - sigma(low)) / a0_bin, [low, z0, top])


def reflecting_top_chain(low, top, z0, a0_bin, w_top, h):
    """Discrete chain: absorbing node at `low`, reflecting rule 4.3 at `top`."""
    n = int((top - low) / h)
    nodes = [low + k * h for k in range(n + 1)]
    lower, diag, upper = [], [], []
    for k in range(1, n + 1):
        z = nodes[k]
        w = w_top - A_SLOPE * (z - top)
        dd = w * a0_bin * f(z) / jac(z)
        bb = w * a0_bin * fprime(z) / jac(z)
        if k == n:
            ql, qr = 2 * dd / (h * h), mp.mpf(0)          # reflecting rule (eq. 4.3)
        else:
            qr = (2 * dd + bb * h) / (2 * h * h)
            ql = (2 * dd - bb * h) / (2 * h * h)
        lower.append(-ql)
        diag.append(ql + qr)
        upper.append(-qr)
    time = thomas(lower, diag, upper, [mp.mpf(1)] * n)
    return time[int((z0 - low) / h) - 1]


def reflecting_chain(gap, top, z0, a0_bin, h):
    n = int((top - gap) / h)
    nodes = [gap + k * h for k in range(n + 1)]
    lower, diag, upper = [], [], []
    for k in range(0, n):
        z = nodes[k]
        w = A_SLOPE * (top - z)
        dd = w * a0_bin * f(z) / jac(z)
        bb = w * a0_bin * fprime(z) / jac(z)
        if k == 0:
            ql, qr = mp.mpf(0), 2 * dd / (h * h)        # reflecting rule (eq. 4.3)
        else:
            qr = (2 * dd + bb * h) / (2 * h * h)
            ql = (2 * dd - bb * h) / (2 * h * h)
        lower.append(-ql)
        diag.append(ql + qr)
        upper.append(-qr)
    time = thomas(lower, diag, upper, [mp.mpf(1)] * n)
    return time[int((z0 - gap) / h)]


# ---------------------------------------------------------------------------
# Fixture F2 (plan section 5): two transmission edges, the second off every mesh.
# ---------------------------------------------------------------------------
def dynamic_lattice_chain(pw, h, z0, edges_exact, lo, hi, control=None):
    """States reached by A2 targets truncated at edges and stops (no crossing).

    Positions (h, z0, edges, stops lo/hi) are exact Fractions; coefficients
    are evaluated with mpmath and the linear systems are solved in float64."""
    import numpy as np

    stops = {lo, hi}
    breaks = sorted(set(edges_exact))

    def targets(x):
        below = max([lo] + [e for e in breaks if e < x])
        above = min([hi] + [e for e in breaks if e > x])
        return max(x - h, below), min(x + h, above)

    start = Fraction(z0)
    seen, todo = {start}, [start]
    while todo:
        x = todo.pop()
        if x in stops:
            continue
        for t in targets(x):
            if t not in seen:
                seen.add(t)
                todo.append(t)
    states = sorted(seen)
    index = {x: k for k, x in enumerate(states)}
    n = len(states)
    mat = np.zeros((n, n))
    rhs_p = np.zeros(n)
    rhs_t = np.zeros(n)
    for x in states:
        k = index[x]
        if x in stops:
            mat[k, k] = 1.0
            rhs_p[k] = 1.0 if x == hi else 0.0
            continue
        m_, p_ = targets(x)
        hm, hp = float(x - m_), float(p_ - x)
        z = mp.mpf(float(x))
        if x in breaks:
            j = breaks.index(x)
            ql, qr = edge_rates(pw, j, z, mp.mpf(hm), mp.mpf(hp), control)
        else:
            i = pw.bin(z)
            dd, bb = pw.d_coef(i, z)
            qr = (2 * dd + bb * hm) / (hp * (hp + hm))
            ql = (2 * dd - bb * hp) / (hm * (hp + hm))
        ql, qr = float(ql), float(qr)
        assert ql > 0 and qr > 0
        mat[k, k] = -(ql + qr)
        mat[k, index[m_]] += ql
        mat[k, index[p_]] += qr
        rhs_t[k] = -1.0
    prob = np.linalg.solve(mat, rhs_p)
    time = np.linalg.solve(mat, rhs_t)
    return prob[index[start]], time[index[start]], n


def piecewise_constant_identities(dm, dp, hm, hp):
    """Plan section 4.3 property 2: with constant D_- and D_+ (beta = 0) the
    edge rule 4.1 reproduces the skew diffusion's exact probability of reaching
    e + h_+ before e - h_- and its exact mean exit time from (e - h_-, e + h_+).
    Returns both differences, which must vanish identically."""
    qp = 2 * dp / (hp * (hm + hp))
    qm = 2 * dm / (hm * (hm + hp))
    exact_up = (hm / dm) / (hm / dm + hp / dp)
    exact_time = hm * hp * (hm + hp) / (2 * (hp * dm + hm * dp))
    return qp / (qp + qm) - exact_up, 1 / (qp + qm) - exact_time


def order(e1, e2):
    return mp.log(e1 / e2) / mp.log(2)


def main():
    print("A2 orbit: p' = %s kg m/s, k* = %s 1/m, a = %s J"
          % (mp.nstr(PW, 16), mp.nstr(KSTAR, 16), mp.nstr(A_SLOPE, 16)))

    # ---- Fixture F1: bins [k*,2k*] (zeta in [1/2,1]) and [2k*,8k*] ([1/8,1/2]).
    half, quarter, three_q = mp.mpf(1) / 2, mp.mpf(1) / 4, mp.mpf(3) / 4
    a0_low_k, a0_high_k = a0(1), a0(6)        # bin [k*,2k*] and bin [2k*,8k*]
    wr_edge = A_SLOPE * (three_q - half)      # R depletes at r = 3/4
    print("\nF1 survey: W_L(e) = lam W_R(e); law B vs law A (C4) at zeta0 = e")
    for lam in (mp.mpf(1) / 4, 1, 4, 6, 24):
        pw = Piecewise([quarter, half, three_q], [a0_high_k, a0_low_k],
                       [lam * wr_edge, mp.mpf(0)])
        pb, tb = references(pw, half, "B")
        pa, _ = references(pw, half, "A")
        ratio = (wr_edge * a0_low_k) / (lam * wr_edge * a0_high_k)
        print("  lam=%-6s D_R/D_L=%-8s P_B=%s  P_A=%s  T_B=%s s"
              % (mp.nstr(lam, 4), mp.nstr(ratio, 6), mp.nstr(pb, 12), mp.nstr(pa, 12),
                 mp.nstr(tb, 10)))

    lam = mp.mpf(1) / 4                       # adopted in the plan (section 5.1)
    f1 = Piecewise([quarter, half, three_q], [a0_high_k, a0_low_k],
                   [lam * wr_edge, mp.mpf(0)])
    pb, tb = references(f1, half, "B")
    print("\nF1 (lam = 1/4): P(e) = %s   T(e) = %s s" % (mp.nstr(pb, 25), mp.nstr(tb, 22)))
    se = mp.sqrt(pb * (1 - pb) / 65536)
    print("    one binomial SE at 65,536 paths = %s" % mp.nstr(se, 4))
    # flux identity at the edge from the closed form (section 3.4)
    fac = scale_factors(f1, "B")
    s_r = scale(f1, three_q, fac)
    dpl = 1 / (fac[0] * f(half)) / s_r
    dpr = 1 / (fac[1] * f(half)) / s_r
    dl = f1.w(0, half) * a0_high_k * f(half) / jac(half)
    dr = f1.w(1, half) * a0_low_k * f(half) / jac(half)
    print("    flux identity |D_L P'(e-) - D_R P'(e+)|/|D_L P'(e-)| = %s"
          % mp.nstr(abs(dl * dpl - dr * dpr) / abs(dl * dpl), 3))

    print("\nF1 discrete chain, edge rule (A3 eq. 4.1):")
    errs = []
    for inv in (64, 128, 256):
        ph, th = aligned_chain(f1, mp.mpf(1) / inv, half)
        errs.append((abs(ph - pb), abs(th - tb)))
        print("  1/h=%d  P_h=%s err=%s   T_h=%s err=%s s"
              % (inv, mp.nstr(ph, 16), mp.nstr(errs[-1][0], 8), mp.nstr(th, 14),
                 mp.nstr(errs[-1][1], 8)))
    for k in range(2):
        print("  orders %d->%d: P %s   T %s" % (64 * 2**k, 128 * 2**k,
              mp.nstr(order(errs[k][0], errs[k + 1][0]), 8),
              mp.nstr(order(errs[k][1], errs[k + 1][1]), 8)))
    c1 = pb * jac(three_q) / (2 * A_SLOPE * a0_low_k * f(three_q))
    print("  (T-T_h)/h over the depletion coefficient P s'(r) J(r)/(2a) = %s s: %s"
          % (mp.nstr(c1, 10), ", ".join(mp.nstr(e[1] * inv / c1, 6) for e, inv in zip(errs, (64, 128, 256)))))
    pc6, _ = references(Piecewise([quarter, half, three_q], [a0_high_k, a0_low_k],
                                  [6 * wr_edge, mp.mpf(0)]), half, "B")
    print("  continuity check: lam = 6 (D continuous at e) gives P = %s" % mp.nstr(pc6, 20))

    print("\nF1 negative controls (h = 1/64, 1/256): |P_h - P| and |T_h - T|")
    for control in ("C1-arithmetic", "C3-rc-bin-at-edge", "C4-wave-free", "C5-sticky"):
        row = []
        for inv in (64, 256):
            ph, th = aligned_chain(f1, mp.mpf(1) / inv, half, control)
            row.append("1/%d: %s, %s s" % (inv, mp.nstr(abs(ph - pb), 6), mp.nstr(abs(th - tb), 6)))
        print("  %-18s %s" % (control, " | ".join(row)))

    diffs = [piecewise_constant_identities(mp.mpf(dm), mp.mpf(dp), mp.mpf(1) / hm, mp.mpf(1) / hp)
             for dm, dp, hm, hp in ((1, 24, 64, 64), (24, 1, 64, 192), (3, 7, 100, 37))]
    print("\nEdge rule with piecewise-constant D (section 4.3 property 2): max differences "
          "%s (probability), %s (time)" % (mp.nstr(max(abs(d[0]) for d in diffs), 3),
                                          mp.nstr(max(abs(d[1]) for d in diffs), 3)))

    print("\nRegularized edge (section 3.3): P_eps(e) -> law B?")
    pa, _ = references(f1, half, "A")
    for eps in (mp.mpf(1) / 64, mp.mpf(1) / 256, mp.mpf(1) / 1024):
        pe = regularized_probability(f1, half, eps)
        print("  eps=1/%d  P_eps=%s  |P_eps-P_B|=%s  |P_eps-P_A|=%s"
              % (int(1 / eps), mp.nstr(pe, 14), mp.nstr(abs(pe - pb), 4), mp.nstr(abs(pe - pa), 4)))

    print("\nF3 reflecting gap edge at 1/8, bin [k*,8k*], depletion stop 3/4, zeta0 = 1/4:")
    a0_a2 = a0(7)
    eighth = mp.mpf(1) / 8
    tr = reflecting_reference(eighth, three_q, quarter, a0_a2)
    print("  T(1/4) = %s s" % mp.nstr(tr, 22))
    terr = []
    for inv in (64, 128, 256):
        th = reflecting_chain(eighth, three_q, quarter, a0_a2, mp.mpf(1) / inv)
        terr.append(abs(th - tr))
        print("  1/h=%d  T_h=%s err=%s s" % (inv, mp.nstr(th, 14), mp.nstr(terr[-1], 8)))
    print("  orders: %s %s" % (mp.nstr(order(terr[0], terr[1]), 8), mp.nstr(order(terr[1], terr[2]), 8)))
    c3 = jac(three_q) / (2 * A_SLOPE * a0_a2 * f(three_q))
    print("  (T-T_h)/h over the depletion coefficient J(r)/(2 a A0 f(r)) = %s s: %s"
          % (mp.nstr(c3, 10), ", ".join(mp.nstr(e * inv / c3, 6) for e, inv in zip(terr, (64, 128, 256)))))

    print("\nF4 empty middle band: R = [1/2,1] (Delta k = k*) reflecting at 1/2, stop 3/4, zeta0 = 5/8:")
    five_e = mp.mpf(5) / 8
    t4 = reflecting_reference(half, three_q, five_e, a0_low_k)
    print("  T(5/8) = %s s   (P(stop) = 1; bins [1/8,1/4] and [1/4,1/2] never change)" % mp.nstr(t4, 22))
    t4err = []
    for inv in (64, 128, 256):
        th = reflecting_chain(half, three_q, five_e, a0_low_k, mp.mpf(1) / inv)
        t4err.append(abs(th - t4))
        print("  1/h=%d  T_h=%s err=%s s" % (inv, mp.nstr(th, 14), mp.nstr(t4err[-1], 8)))
    print("  orders: %s %s" % (mp.nstr(order(t4err[0], t4err[1]), 8), mp.nstr(order(t4err[1], t4err[2]), 8)))

    print("\nF2 two transmission edges, e2 = 3/8 - 1/192 off every mesh (float64 chain):")
    e2 = Fraction(3, 8) - Fraction(1, 192)
    z_e2 = mp.mpf(e2.numerator) / e2.denominator
    a0_mid = a0(1 / z_e2 - 2)          # bin [2k*, k*/e2]
    a0_left = a0(8 - 1 / z_e2)         # bin [k*/e2, 8k*]
    w_mid_e1 = lam * wr_edge           # middle bin at e1 as F1's left bin
    w_mid_e2 = w_mid_e1 - A_SLOPE * (z_e2 - half)
    w_left_e2 = 4 * w_mid_e2           # left bin at e2
    f2 = Piecewise([quarter, z_e2, half, three_q], [a0_left, a0_mid, a0_low_k],
                   [w_left_e2, w_mid_e1, mp.mpf(0)])
    pb2, tb2 = references(f2, half, "B")
    print("  reference: P(1/2) = %s   T(1/2) = %s s" % (mp.nstr(pb2, 16), mp.nstr(tb2, 14)))
    prev = None
    for inv in (64, 128, 256):
        ph, th, count = dynamic_lattice_chain(f2, Fraction(1, inv), Fraction(1, 2),
                                              [e2, Fraction(1, 2)], Fraction(1, 4),
                                              Fraction(3, 4))
        ep, et = abs(ph - float(pb2)), abs(th - float(tb2))
        extra = "" if prev is None else "  orders P %.3f T %.3f" % (
            float(order(mp.mpf(prev[0]), mp.mpf(ep))), float(order(mp.mpf(prev[1]), mp.mpf(et))))
        print("  1/h=%d states=%d  P err=%.4e  T err=%.4e s%s" % (inv, count, ep, et, extra))
        prev = (ep, et)

    print("\nF5 narrow middle bin [1/2 - 1/384, 1/2]: both edges have h_- != h_+ on every mesh")
    e3 = Fraction(1, 2) - Fraction(1, 384)
    z_e3 = mp.mpf(e3.numerator) / e3.denominator
    a0_narrow = a0(1 / z_e3 - 2)        # bin [2k*, k*/e3]
    a0_below = a0(8 - 1 / z_e3)         # bin [k*/e3, 8k*]
    f5 = Piecewise([quarter, z_e3, half, three_q], [a0_below, a0_narrow, a0_low_k],
                   [A_SLOPE / 4, A_SLOPE / 1536, mp.mpf(0)])
    d_up = f5.w(2, half) * a0_low_k
    d_mid_e1, d_mid_e3 = f5.w(1, half) * a0_narrow, f5.w(1, z_e3) * a0_narrow
    d_low = f5.w(0, z_e3) * a0_below
    print("  D jumps (J and f cancel): D_+/D_- at 1/2 = %s, at e3 = %s"
          % (mp.nstr(d_up / d_mid_e1, 6), mp.nstr(d_mid_e3 / d_low, 6)))
    pb5, tb5 = references(f5, half, "B")
    print("  reference: P(1/2) = %s   T(1/2) = %s s" % (mp.nstr(pb5, 16), mp.nstr(tb5, 14)))
    prev = None
    for inv in (64, 128, 256):
        ph, th, count = dynamic_lattice_chain(f5, Fraction(1, inv), Fraction(1, 2),
                                              [e3, Fraction(1, 2)], Fraction(1, 4),
                                              Fraction(3, 4))
        ps, ts, _ = dynamic_lattice_chain(f5, Fraction(1, inv), Fraction(1, 2),
                                          [e3, Fraction(1, 2)], Fraction(1, 4),
                                          Fraction(3, 4), "S1-swap-edge-steps")
        ep, et = abs(ph - float(pb5)), abs(th - float(tb5))
        extra = "" if prev is None else "  orders P %.3f T %.3f" % (
            float(order(mp.mpf(prev[0]), mp.mpf(ep))), float(order(mp.mpf(prev[1]), mp.mpf(et))))
        print("  1/h=%d states=%d  P err=%.4e  T err=%.4e s%s | swapped edge steps: P err=%.4e  T err=%.4e s"
              % (inv, count, ep, et, extra, abs(ps - float(pb5)), abs(ts - float(tb5))))
        prev = (ep, et)

    print("\nF6 mirrored transmission: left-handed bins at negative pitch, edge -1/2,"
          " stops -3/4 and -1/4 (depletion), zeta0 = -1/2:")
    m_half, m_quarter, m_three_q = -half, -quarter, -three_q
    f6 = Piecewise([m_three_q, m_half, m_quarter], [a0_low_k, a0_high_k],
                   [A_SLOPE, mp.mpf(0)])     # lower bin [k*,2k*] W(-1/2) = a; upper bin depletes at -1/4
    print("  D_-(e)/D_+(e) = %s" % mp.nstr(f6.w(0, m_half) * a0_low_k / (f6.w(1, m_half) * a0_high_k), 6))
    p6, t6 = references(f6, m_half, "B")
    p6a, _ = references(f6, m_half, "A")
    print("  reference: P(-1/2) = %s (W-free law %s)   T(-1/2) = %s s"
          % (mp.nstr(p6, 22), mp.nstr(p6a, 10), mp.nstr(t6, 20)))
    err6 = []
    for inv in (64, 128, 256):
        ph, th = aligned_chain(f6, mp.mpf(1) / inv, m_half)
        err6.append((abs(ph - p6), t6 - th))
        print("  1/h=%d  P_h=%s err=%s   T_h=%s  T-T_h=%s s"
              % (inv, mp.nstr(ph, 16), mp.nstr(err6[-1][0], 8), mp.nstr(th, 14), mp.nstr(err6[-1][1], 8)))
    print("  orders: P %s %s   T %s %s" % (mp.nstr(order(err6[0][0], err6[1][0]), 8), mp.nstr(order(err6[1][0], err6[2][0]), 8),
                                         mp.nstr(order(err6[0][1], err6[1][1]), 8), mp.nstr(order(err6[1][1], err6[2][1]), 8)))
    signed_diff = sigma(-mp.mpf(1) / 4) - sigma(-mp.mpf(1) / 2)
    unsigned_diff = -mp.log(1 - mp.mpf(1) / 16) / 2 + mp.log(1 - mp.mpf(1) / 4) / 2
    quad_diff = mp.quad(lambda x: 1 / f(x), [-mp.mpf(1) / 2, -mp.mpf(1) / 4])
    print("  scale on [-1/2,-1/4]: sign-aware %s, unsigned %s, quadrature of 1/f %s"
          % (mp.nstr(signed_diff, 10), mp.nstr(unsigned_diff, 10), mp.nstr(quad_diff, 10)))
    print("  mirror identity P(F6) + P(F1) - 1 = %s" % mp.nstr(p6 + pb - 1, 3))
    # The negative-pitch C3 choice differs from C1 in time even though
    # replacing both interface coefficients gives the same hit probability.
    for control in ("C1-arithmetic", "C3-rc-bin-at-edge", "C4-wave-free", "C5-sticky"):
        pc, tc = aligned_chain(f6, mp.mpf(1)/64, m_half, control)
        print("  F6 %s at 1/64: P_h=%s T_h=%s s" %
              (control, mp.nstr(pc, 12), mp.nstr(tc, 12)))

    print("\nF7 mirrored reflection: bin [-1,-1/2] = [k*,2k*], empty band above -1/2,"
          " stop -3/4, W(-1/2) = a/16, zeta0 = -5/8:")
    m_five_e = -mp.mpf(5) / 8
    t7 = reflecting_top_reference(m_three_q, m_half, m_five_e, a0_low_k, A_SLOPE / 16)
    print("  T(-5/8) = %s s   (P(stop) = 1)" % mp.nstr(t7, 22))
    t7err = []
    for inv in (64, 128, 256):
        th = reflecting_top_chain(m_three_q, m_half, m_five_e, a0_low_k, A_SLOPE / 16, mp.mpf(1) / inv)
        t7err.append(t7 - th)
        print("  1/h=%d  T_h=%s T-T_h=%s s" % (inv, mp.nstr(th, 14), mp.nstr(t7err[-1], 8)))
    print("  orders: %s %s" % (mp.nstr(order(abs(t7err[0]), abs(t7err[1])), 8),
                               mp.nstr(order(abs(t7err[1]), abs(t7err[2])), 8)))

    print("\nWeak mark after a no-depletion landing (section 2.3): F1 edge, lower bin"
          " arrives with W_-(e) = a 2^-56, upper W_+(e) = a/4, h = 1/64:")
    beta_e = fprime(half) / f(half)
    ratio = (mp.mpf(2) ** -56 * a0_high_k) / (mp.mpf(1) / 4 * a0_low_k)     # D_-/D_+
    hh = mp.mpf(1) / 64
    q_ratio = ratio * (2 - beta_e * hh) / (2 + beta_e * hh)                    # q_-/q_+ by eq. 4.1
    print("  minus-mark probability %s; keyed RNG grid step 2^-53 = %s"
          % (mp.nstr(q_ratio / (1 + q_ratio), 6), mp.nstr(mp.mpf(2) ** -53, 6)))


if __name__ == "__main__":
    main()
