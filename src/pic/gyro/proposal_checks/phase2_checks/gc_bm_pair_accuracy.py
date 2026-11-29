#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK -- NOT PRODUCTION EVIDENCE.

Phase-2 design support for work item 2a (decision D7: the B-interpolation / magnetization-deposit pair of the
GC electrons), src/pic/gyro/PHASE2_DESIGN.md section 5.  Three candidate gradient operators for the B
interpolated to a GC marker from the cell-centred B are compared:

  P1  Phase-1 L1 function (GetGCMagneticFieldAndGradient): trilinear (S1) interpolant of the centre values,
      gradient by centred differences with half-cell probes x +- (h/2) e_i;
  DA  option D/a of the roadmap: the exact derivative of the S1 interpolant (piecewise constant along each
      direction, discontinuous across the planes of the centre lattice);
  S2  option b of the roadmap: the quadratic B-spline (S2) quasi-interpolant sum_c B_c S2(x - x_c) of the
      centre values and its exact derivative (C1, 27 centres in 3-D).

Part A  1-D point-wise accuracy of value and gradient (orders under h refinement).
Part B  Replica of the frozen GCV-04 case d1 (test/srcGCOrbits/README.md sections 5, 10-12: on-axis bounce in
        the bottle |B| = B0 (1 + z^2/L^2), h = L/8, omega_b dt = 0.2 ... 0.025, leapfrog map of the R1 push on
        the axis) with each operator, evaluated with the frozen d1 criteria D1-map, DT_bound, DT_order,
        DE_bound, DE_order, DE_bounded.
Part C  Replica of the frozen GCV-04 case c (vacuum field B = B0 R0/r phi_hat, Omega0 dt = 1, v_par = v_perp,
        h/R0 = 1/16 ... 1/128): drift error at the corner P (criterion C1, C2) and at the 8 transport points
        of the orbit (criterion C3, bound 2*0.51*(h/R0)^2).  The P1 value e0/(h/R0)^2 is compared with the
        GCV-04 README section 11.2 derivation (1/6) as a self-validation of this replica.
Part D  Is the gradient field conservative?  Loop integral of G.dl for a smooth scalar (2-D); P1 is the gradient
        of no single scalar, DA and S2 are exact gradients of their interpolants.
Part E  Replica of the frozen GCV-01 fixture (test/srcGCMagnetizationCurrent/README.md section 5: K = 3 markers
        per cell, linear density with the periodic sawtooth sheet) in exact rational arithmetic: node current
        of the Phase-1 option E deposit (the GCV-01 oracle), of the centre deposit S1 + ECSIM curl (D) and of
        the centre deposit S2 + ECSIM curl.
Part F  Centre deposit next to a non-periodic face (exact rationals): uniform quiet GC density, boundary models
        'renorm' (drop + renormalize), 'zero' (drop), 'fold' (even extension, proposed D25) for S1 and S2, and
        option E; magnetization at the first centres and the current at the first interior corners (exact 0).

Pure Python (fractions for Part E), fixed seeds.  Run:
  /usr/bin/python3 -I gc_bm_pair_accuracy.py > gc_bm_pair_accuracy.out.txt
"""
import math
import random
from fractions import Fraction

U = 2.0 ** -53


# ----------------------------------------------------------------------------------------------------------
# 1-D interpolants of centre values f_k at x_k = (k + 1/2) h  (k integer; periodic or analytic sampling)
# ----------------------------------------------------------------------------------------------------------
def s1_value_grad(fc, x, h):
    """S1 (linear) interpolant and its exact derivative; fc(k) returns the centre value."""
    t = x / h - 0.5
    k = math.floor(t)
    s = t - k
    f0, f1 = fc(k), fc(k + 1)
    return f0 * (1.0 - s) + f1 * s, (f1 - f0) / h


def s1_value(fc, x, h):
    return s1_value_grad(fc, x, h)[0]


def p1_grad(fc, x, h):
    """Phase-1: centred difference of the S1 interpolant with half-cell probes."""
    return (s1_value(fc, x + 0.5 * h, h) - s1_value(fc, x - 0.5 * h, h)) / h


def b2(t):
    a = abs(t)
    if a <= 0.5:
        return 0.75 - t * t
    if a <= 1.5:
        return 0.5 * (1.5 - a) ** 2
    return 0.0


def b2p(t):
    a = abs(t)
    if a <= 0.5:
        return -2.0 * t
    if a <= 1.5:
        return -(1.5 - a) * (1.0 if t > 0 else -1.0)
    return 0.0


def s2_value_grad(fc, x, h):
    t = x / h - 0.5
    k0 = math.floor(t + 0.5)  # nearest centre index
    v = 0.0
    g = 0.0
    for k in (k0 - 1, k0, k0 + 1):
        u = t - k
        v += fc(k) * b2(u)
        g += fc(k) * b2p(u) / h
    return v, g


# ----------------------------------------------------------------------------------------------------------
print("REPLICA / MODEL CHECK -- not production evidence (PHASE2_DESIGN.md section 5, D7)")
print()
print("Part A. 1-D point-wise accuracy, f(x) = sin(2 pi x/L) + 0.3 cos(4 pi x/L + 0.7), L = 1, 4000 random points (seed 7)")
L = 1.0


def f_exact(x):
    return math.sin(2 * math.pi * x / L) + 0.3 * math.cos(4 * math.pi * x / L + 0.7)


def fp_exact(x):
    return (2 * math.pi / L) * math.cos(2 * math.pi * x / L) - 0.3 * (4 * math.pi / L) * math.sin(4 * math.pi * x / L + 0.7)


rng = random.Random(7)
pts = [rng.uniform(0.0, L) for _ in range(4000)]
prev = None
print("  %-6s %-11s %-11s %-11s %-11s %-11s" % ("N", "S1 value", "S2 value", "P1 grad", "DA grad", "S2 grad"))
rows = []
for N in (8, 16, 32, 64, 128, 256):
    h = L / N
    fc = lambda k, h=h: f_exact((k + 0.5) * h)
    ev = [0.0] * 5
    for x in pts:
        v1, gda = s1_value_grad(fc, x, h)
        v2, gs2 = s2_value_grad(fc, x, h)
        gp1 = p1_grad(fc, x, h)
        ev[0] = max(ev[0], abs(v1 - f_exact(x)))
        ev[1] = max(ev[1], abs(v2 - f_exact(x)))
        ev[2] = max(ev[2], abs(gp1 - fp_exact(x)))
        ev[3] = max(ev[3], abs(gda - fp_exact(x)))
        ev[4] = max(ev[4], abs(gs2 - fp_exact(x)))
    rows.append((N, ev))
    print("  %-6d %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e" % (N, ev[0], ev[1], ev[2], ev[3], ev[4]))
print("  observed orders (log2 of consecutive ratios):")
for i in range(1, len(rows)):
    o = [math.log2(rows[i - 1][1][j] / rows[i][1][j]) for j in range(5)]
    print("  %4d->%-4d %-11.2f %-11.2f %-11.2f %-11.2f %-11.2f" % (rows[i - 1][0], rows[i][0], o[0], o[1], o[2], o[3], o[4]))
print("  => P1 gradient: 2nd order; DA (exact S1 derivative): 1st order point-wise; S2 gradient: 2nd order.")
print()

# ----------------------------------------------------------------------------------------------------------
# Part B: GCV-04 d1 replica
# ----------------------------------------------------------------------------------------------------------
print("Part B. GCV-04 d1 replica: on-axis bounce, |B|/B0 = 1 + z^2/L^2 sampled at centres z_k = (k+1/2)h, h = L/8,")
print("        L = 1, v_perp0 = 1 (omega_b = 1, T0 = 2 pi), mu B0/m = 1/2, z^{1/2} = 0, v^0 = 0.5, leapfrog map of the")
print("        R1 push on the axis: v^{n+1} = v^n - dt (mu/m) G(z^{n+1/2}),  z^{n+3/2} = z^{n+1/2} + dt v^{n+1}.")
print("        Frozen d1 criteria (GCV-04 README 12.4): D1-map <= 1e-12; DT_bound |e_T| <= 2 (w dt)^2/24; DT_order >= 1.8;")
print("        DE_bound d_eps <= 2 f_HO tan^2(asin(w dt/2)) (f_HO = 0.2); DE_order >= 1.8; DE_bounded last <= 1.1 first + 1e-14.")
hB = 1.0 / 8.0
gB = lambda k: 1.0 + ((k + 0.5) * hB) ** 2  # |B|/B0 at the centres


def grad_absB(op, z):
    if op == "P1":
        return p1_grad(gB, z, hB)
    if op == "DA":
        return s1_value_grad(gB, z, hB)[1]
    if op == "S2":
        return s2_value_grad(gB, z, hB)[1]
    if op == "exact":
        return 2.0 * z
    raise ValueError(op)


def cubic_root(ts, zs):
    """root of the cubic through 4 samples (ts, zs) bracketed by zs[1] < 0 <= zs[2] (Lagrange + bisection)."""
    def p(t):
        s = 0.0
        for i in range(4):
            li = 1.0
            for j in range(4):
                if j != i:
                    li *= (t - ts[j]) / (ts[i] - ts[j])
            s += zs[i] * li
        return s
    a, b = ts[1], ts[2]
    pa = p(a)
    for _ in range(200):
        c = 0.5 * (a + b)
        pc = p(c)
        if (pc < 0.0) == (pa < 0.0):
            a, pa = c, pc
        else:
            b = c
    return 0.5 * (a + b)


def run_d1(op, wdt):
    dt = wdt
    nsteps = int(math.ceil(9.25 * 2.0 * math.pi / wdt))
    z = 0.0
    v = 0.5
    muB_over_m = 0.5
    zs = [z]
    vs = [v]
    rv = 0.0
    eps_ref = 0.5 * v * v + 0.5 * (1.0 + z * z)
    deps = []
    for n in range(nsteps):
        G = grad_absB(op, z)
        vnew = v - dt * muB_over_m * G
        rv = max(rv, abs(vnew - v + dt * z) / (1.0 * 0.5))  # exact harmonic force w^2 z, normalized by w z_m
        vbar = 0.5 * (v + vnew)
        eps = 0.5 * vbar * vbar + 0.5 * (1.0 + z * z)  # analytic |B| at X^{n+1/2}
        deps.append(abs(eps / eps_ref - 1.0))
        z = z + dt * vnew
        v = vnew
        zs.append(z)
        vs.append(v)
    # period from upward zero crossings of z(t_k), t_k = k dt
    cross = []
    for k in range(1, len(zs) - 2):
        if zs[k] < 0.0 <= zs[k + 1]:
            cross.append(cubic_root([(k - 1) * dt, k * dt, (k + 1) * dt, (k + 2) * dt], zs[k - 1:k + 3]))
    T = (cross[-1] - cross[0]) / (len(cross) - 1)
    eT = T / (2.0 * math.pi) - 1.0
    nper = int(round(2.0 * math.pi / dt))
    first = max(deps[:nper])
    last = max(deps[-nper:])
    return rv, eT, max(deps), first, last


levels = (0.2, 0.1, 0.05, 0.025)
for op in ("P1", "DA", "S2"):
    res = [run_d1(op, w) for w in levels]
    print("  operator %s:" % op)
    status = []
    for i, w in enumerate(levels):
        rv, eT, de, first, last = res[i]
        DTb = 2.0 * w * w / 24.0
        sup = 0.2 * math.tan(math.asin(w / 2.0)) ** 2
        DEb = 2.0 * sup
        ok_map = rv <= 1e-12
        ok_dt = abs(eT) <= DTb
        ok_de = de <= DEb
        ok_bd = last <= 1.1 * first + 1e-14
        status += [ok_map, ok_dt, ok_de, ok_bd]
        print("    w dt=%-6g D1-map=%-9.2e(%s)  e_T=%-10.3e bound %-9.2e(%s)  d_eps=%-9.2e bound %-9.2e(%s)  last/first=%-7.3f(%s)"
              % (w, rv, "ok" if ok_map else "FAIL", eT, DTb, "ok" if ok_dt else "FAIL", de, DEb, "ok" if ok_de else "FAIL",
                 last / first if first > 0 else float('nan'), "ok" if ok_bd else "FAIL"))
    for i in range(1, len(levels)):
        oT = math.log2(abs(res[i - 1][1]) / abs(res[i][1])) if res[i][1] != 0 else float('inf')
        oE = math.log2(res[i - 1][2] / res[i][2])
        status += [oT >= 1.8, oE >= 1.8]
        print("    orders %g->%g: DT_order=%.3f(%s)  DE_order=%.3f(%s)" % (levels[i - 1], levels[i], oT, "ok" if oT >= 1.8 else "FAIL",
                                                                       oE, "ok" if oE >= 1.8 else "FAIL"))
    print("    => d1 replica verdict under the frozen criteria: %s" % ("PASS" if all(status) else "FAIL"))
print()

# ----------------------------------------------------------------------------------------------------------
# Part C: GCV-04 case c replica (2-D, field independent of z)
# ----------------------------------------------------------------------------------------------------------
print("Part C. GCV-04 c replica: B = B0 R0/r phi_hat, axis through (-R0, 0), R0 = 100 rho0, m = 1, q = -1, B0 = 1,")
print("        v_par = v_perp0 = 1, mu = 1/2, origin P = a cell corner; centres at ((i+1/2)h, (j+1/2)h).")
print("        Drift from the Phase-1 kernel at E = 0: V = [v_par B* - (mu/q)(grad|B| x b)]/B*_par, B* = B + (m v_par/q) curl b.")
print("        Metric e = V_z,h/V_z,exact - 1, V_z,exact = (m/(q|B| r))(v_par^2 + mu|B|/m) (README 6.2 c).")
print("        Frozen criteria: C1 |e0| <= 2(1/6)(h/R0)^2; C2 order >= 1.8; C3 orbit max <= 2*0.51*(h/R0)^2.")
R0 = 100.0
q, m, mu, vpar = -1.0, 1.0, 0.5, 1.0


def B_exact(x, y):
    xp, yp = x + R0, y
    r2 = xp * xp + yp * yp
    return (-R0 * yp / r2, R0 * xp / r2)


def interp2(op, Bc, x, y, h):
    """Return B (3), gradB[i][j] = dB_j/dx_i (3x3) of the 2-D interpolant (z-independent field)."""
    tx, ty = x / h - 0.5, y / h - 0.5
    B = [0.0, 0.0, 0.0]
    G = [[0.0] * 3 for _ in range(3)]
    if op in ("DA", "P1"):
        def bil(xx, yy):
            ux, uy = xx / h - 0.5, yy / h - 0.5
            i0, j0 = math.floor(ux), math.floor(uy)
            sx, sy = ux - i0, uy - j0
            out = [0.0, 0.0]
            gx = [0.0, 0.0]
            gy = [0.0, 0.0]
            for (di, wx, dwx) in ((0, 1 - sx, -1.0 / h), (1, sx, 1.0 / h)):
                for (dj, wy, dwy) in ((0, 1 - sy, -1.0 / h), (1, sy, 1.0 / h)):
                    bc = Bc(i0 + di, j0 + dj)
                    for c in range(2):
                        out[c] += wx * wy * bc[c]
                        gx[c] += dwx * wy * bc[c]
                        gy[c] += wx * dwy * bc[c]
            return out, gx, gy
        v, gx, gy = bil(x, y)
        B[0], B[1] = v
        if op == "DA":
            for c in range(2):
                G[0][c] = gx[c]
                G[1][c] = gy[c]
        else:
            vp, _, _ = bil(x + 0.5 * h, y)
            vm, _, _ = bil(x - 0.5 * h, y)
            for c in range(2):
                G[0][c] = (vp[c] - vm[c]) / h
            vp, _, _ = bil(x, y + 0.5 * h)
            vm, _, _ = bil(x, y - 0.5 * h)
            for c in range(2):
                G[1][c] = (vp[c] - vm[c]) / h
    elif op == "S2":
        i0, j0 = math.floor(tx + 0.5), math.floor(ty + 0.5)
        for i in (i0 - 1, i0, i0 + 1):
            ux = tx - i
            wx, dwx = b2(ux), b2p(ux) / h
            for j in (j0 - 1, j0, j0 + 1):
                uy = ty - j
                wy, dwy = b2(uy), b2p(uy) / h
                bc = Bc(i, j)
                for c in range(2):
                    B[c] += wx * wy * bc[c]
                    G[0][c] += dwx * wy * bc[c]
                    G[1][c] += wx * dwy * bc[c]
    elif op == "exact":
        B[0], B[1] = B_exact(x, y)
        d = 1e-5 * h
        bp = B_exact(x + d, y)
        bm = B_exact(x - d, y)
        G[0][0], G[0][1] = (bp[0] - bm[0]) / (2 * d), (bp[1] - bm[1]) / (2 * d)
        bp = B_exact(x, y + d)
        bm = B_exact(x, y - d)
        G[1][0], G[1][1] = (bp[0] - bm[0]) / (2 * d), (bp[1] - bm[1]) / (2 * d)
    return B, G


def drift_z(B, G):
    absB = math.sqrt(sum(c * c for c in B))
    b = [c / absB for c in B]
    gA = [b[0] * G[i][0] + b[1] * G[i][1] + b[2] * G[i][2] for i in range(3)]
    db = [[(G[i][j] - b[j] * gA[i]) / absB for j in range(3)] for i in range(3)]
    curl = [db[1][2] - db[2][1], db[2][0] - db[0][2], db[0][1] - db[1][0]]
    cs = m * vpar / q
    Bs = [B[k] + cs * curl[k] for k in range(3)]
    Bsp = b[0] * Bs[0] + b[1] * Bs[1] + b[2] * Bs[2]
    gxb_z = gA[0] * b[1] - gA[1] * b[0]
    return (vpar * Bs[2] - (mu / q) * gxb_z) / Bsp


def vz_exact(x, y):
    Bx, By = B_exact(x, y)
    absB = math.hypot(Bx, By)
    r = math.hypot(x + R0, y)
    return (m / (q * absB * r)) * (vpar * vpar + mu * absB / m)


print("  %-5s %-8s %-11s %-12s %-11s %-12s %-12s %-11s" % ("op", "h/R0", "e0", "e0/(h/R0)^2", "C1 bound", "orbit max", "C3 bound", "verdict"))
for op in ("P1", "DA", "S2"):
    e0s = []
    verdicts = []
    for k, hr in enumerate((1 / 16, 1 / 32, 1 / 64, 1 / 128)):
        h = hr * R0
        Bc = lambda i, j, h=h: B_exact((i + 0.5) * h, (j + 0.5) * h)
        Bv, Gv = interp2(op, Bc, 0.0, 0.0, h)
        e0 = drift_z(Bv, Gv) / vz_exact(0.0, 0.0) - 1.0
        e0s.append(e0)
        # 8 transport points of the orbit: P rotated about the axis by n*v_par*dt/R0 (dt = 1/Omega0 = 1)
        emax = 0.0
        for n in range(8):
            ang = n * vpar * 1.0 / R0
            x = -R0 + R0 * math.cos(ang)
            y = R0 * math.sin(ang)
            Bv, Gv = interp2(op, Bc, x, y, h)
            emax = max(emax, abs(drift_z(Bv, Gv) / vz_exact(x, y) - 1.0))
        c1 = 2.0 * (1.0 / 6.0) * hr * hr
        c3 = 2.0 * 0.51 * hr * hr
        ok = (abs(e0) <= c1) and (emax <= c3)
        verdicts.append(ok)
        print("  %-5s 1/%-6d %-11.3e %-12.4f %-11.3e %-12.3e %-12.3e %-11s" % (op, round(1 / hr), e0, e0 / hr / hr, c1, emax, c3,
                                                                          "ok" if ok else "FAIL"))
    orders = [math.log2(abs(e0s[i - 1]) / abs(e0s[i])) if e0s[i] != 0 else float('inf') for i in range(1, 4)]
    okC2 = all(o >= 1.8 for o in orders)
    print("        C2 orders of e0: %s  (%s)  => c replica verdict: %s" % (", ".join("%.2f" % o for o in orders),
                                                                         "ok" if okC2 else "FAIL",
                                                                         "PASS" if (okC2 and all(verdicts)) else "FAIL"))
print("  (P1 must reproduce GCV-04 README 11.2: e0/(h/R0)^2 = 0.1673, 0.1668, 0.1667, 0.1667 and the R1 orbit max")
print("   1.87e-3 ... 2.63e-5 of README addendum A1; the orbit points here are on the exact circle, a proxy of X*_n.)")
print()

# ----------------------------------------------------------------------------------------------------------
# Part D: is G a gradient?  loop integral of G.dl
# ----------------------------------------------------------------------------------------------------------
print("Part D. Loop integral of G.dl around a square of side 2.3h (random origin, seed 11), f = sin(2pi x)cos(2pi y)")
print("        + 0.5 sin(2pi(x+2y)), L = 1; relative to side*max|grad f|.  An exact gradient gives quadrature error only.")
rng = random.Random(11)


def fs(x, y):
    return math.sin(2 * math.pi * x) * math.cos(2 * math.pi * y) + 0.5 * math.sin(2 * math.pi * (x + 2 * y))


def grad2(op, x, y, h):
    fcx = None
    if op == "DA" or op == "P1":
        def val(xx, yy):
            ux, uy = xx / h - 0.5, yy / h - 0.5
            i0, j0 = math.floor(ux), math.floor(uy)
            sx, sy = ux - i0, uy - j0
            v = gx = gy = 0.0
            for (di, wx, dwx) in ((0, 1 - sx, -1.0 / h), (1, sx, 1.0 / h)):
                for (dj, wy, dwy) in ((0, 1 - sy, -1.0 / h), (1, sy, 1.0 / h)):
                    c = fs((i0 + di + 0.5) * h, (j0 + dj + 0.5) * h)
                    v += wx * wy * c
                    gx += dwx * wy * c
                    gy += wx * dwy * c
            return v, gx, gy
        if op == "DA":
            _, gx, gy = val(x, y)
            return gx, gy
        return ((val(x + 0.5 * h, y)[0] - val(x - 0.5 * h, y)[0]) / h,
                (val(x, y + 0.5 * h)[0] - val(x, y - 0.5 * h)[0]) / h)
    tx, ty = x / h - 0.5, y / h - 0.5
    i0, j0 = math.floor(tx + 0.5), math.floor(ty + 0.5)
    gx = gy = 0.0
    for i in (i0 - 1, i0, i0 + 1):
        for j in (j0 - 1, j0, j0 + 1):
            c = fs((i + 0.5) * h, (j + 0.5) * h)
            gx += b2p(tx - i) / h * b2(ty - j) * c
            gy += b2(tx - i) * b2p(ty - j) / h * c
    return gx, gy


gmax = 2 * math.pi * (1.0 + 0.5 * math.sqrt(5.0))
GL = ((-math.sqrt(3.0 / 5.0), 5.0 / 9.0), (0.0, 8.0 / 9.0), (math.sqrt(3.0 / 5.0), 5.0 / 9.0))  # exact to degree 5


def seg_integral(op, ax, ay, dx, dy, side, h):
    """Exact (to round-off) integral of G.t along an axis-aligned segment: the integrand is a polynomial of
    degree <= 2 between the lines x = j h/2 (centre lines, corner lines and the P1 probe shifts), so a 3-point
    Gauss rule on every sub-interval between consecutive breakpoints is exact."""
    s0 = ax if dx != 0 else ay
    s1 = s0 + side * (dx if dx != 0 else dy)
    lo, hi = min(s0, s1), max(s0, s1)
    br = [lo]
    j = math.floor(lo / (0.5 * h)) + 1
    while j * 0.5 * h < hi:
        br.append(j * 0.5 * h)
        j += 1
    br.append(hi)
    tot = 0.0
    for a_, b_ in zip(br[:-1], br[1:]):
        mid, half = 0.5 * (a_ + b_), 0.5 * (b_ - a_)
        for (t, wgt) in GL:
            s = mid + half * t
            x, y = (s, ay) if dx != 0 else (ax, s)
            gx, gy = grad2(op, x, y, h)
            tot += wgt * half * (gx if dx != 0 else gy)
    sign = 1.0 if (s1 >= s0) else -1.0
    return sign * tot


for N in (8, 16, 32, 64):
    h = 1.0 / N
    x0, y0 = rng.uniform(0, 1), rng.uniform(0, 1)
    side = 2.3 * h
    line = []
    for op in ("P1", "DA", "S2"):
        tot = 0.0
        for (ax, ay, dx, dy) in ((x0, y0, 1, 0), (x0 + side, y0, 0, 1), (x0 + side, y0 + side, -1, 0), (x0, y0 + side, 0, -1)):
            tot += seg_integral(op, ax, ay, dx, dy, side, h)
        line.append(abs(tot) / (side * gmax))
    print("  N=%-3d  P1: %.3e   DA: %.3e   S2: %.3e" % (N, line[0], line[1], line[2]))
print("  (piecewise 3-point Gauss between the h/2 lines: exact for these piecewise quadratics, so DA and S2 show")
print("   round-off only; the P1 value is the circulation of a field that is not the gradient of any one scalar)")
print()

# ----------------------------------------------------------------------------------------------------------
# Part E: GCV-01 fixture replica (exact rationals)
# ----------------------------------------------------------------------------------------------------------
print("Part E. GCV-01 replica (1-D reduction of the frozen fixture: 16 cells of h = 1 on [-8, 8), periodic, K = 3")
print("        markers per cell at xi = (k+1/2)/3, weight w = (n0 h/K)(1 + a x), n0 = 2, a = 1/16, b = z, gradient x;")
print("        node current J_y in units of c mu: E (option E, corner CIC Galerkin dipole: the GCV-01 oracle),")
print("        D (S1 centre deposit + ECSIM 2x2 face-averaged curl), S2 (S2 centre deposit + the same curl).")
print("        GCV-01 oracle: interior n0 a = 1/8; periodic sheet node x = -8: -15/8.")
Ncell = 16
K = 3
n0 = Fraction(2)
a = Fraction(1, 16)
xmin = Fraction(-8)
markers = []
for c in range(Ncell):
    for k in range(K):
        x = xmin + c + Fraction(2 * k + 1, 2 * K)
        markers.append((x, n0 / K * (1 + a * x)))


def wrap(d):
    # minimum image on the periodic box of length 16
    while d >= 8:
        d -= 16
    while d < -8:
        d += 16
    return d


def hat(d):
    d = abs(d)
    return 1 - d if d < 1 else Fraction(0)


def hatp(d):
    if d == 0:
        raise ValueError("on a node")
    if abs(d) >= 1:
        return Fraction(0)
    return Fraction(-1) if d > 0 else Fraction(1)


def b2f(t):
    t = abs(t)
    if t <= Fraction(1, 2):
        return Fraction(3, 4) - t * t
    if t <= Fraction(3, 2):
        return Fraction(1, 2) * (Fraction(3, 2) - t) ** 2
    return Fraction(0)


nodes = [xmin + n for n in range(Ncell)]
centres = [xmin + c + Fraction(1, 2) for c in range(Ncell)]
JE = []
for xn in nodes:
    s = Fraction(0)
    for (xp, w) in markers:
        s += w * hatp(wrap(xp - xn))
    JE.append(-s)  # J_y = -c mu sum w dS_n/dx / V  (V = h = 1)
nD = []
nS2 = []
for xc in centres:
    s1 = Fraction(0)
    s2 = Fraction(0)
    for (xp, w) in markers:
        d = wrap(xp - xc)
        s1 += w * hat(d)
        s2 += w * b2f(d)
    nD.append(s1)
    nS2.append(s2)
JD = [nD[n] - nD[n - 1] for n in range(Ncell)]  # centre n at x_n + 1/2, centre n-1 at x_n - 1/2
JS2 = [nS2[n] - nS2[n - 1] for n in range(Ncell)]
oracle = [Fraction(-15, 8) if n == 0 else Fraction(1, 8) for n in range(Ncell)]
print("  node x  |  E (oracle)    |  D (S1 + curl)        rel.err vs oracle |  S2 + curl            rel.err vs oracle")
for n in range(Ncell):
    eD = float((JD[n] - oracle[n]) / oracle[n])
    eS = float((JS2[n] - oracle[n]) / oracle[n])
    print("  %5s   | %-14s | %-21s %-17.3e | %-21s %-12.3e" % (nodes[n], JE[n], JD[n], eD, JS2[n], eS))
print("  sums over all nodes: E %s, D %s, S2 %s (periodic: the total magnetization current vanishes)" % (sum(JE), sum(JD), sum(JS2)))
for (lab, J) in (("D", JD), ("S2", JS2)):
    bad = [str(nodes[n]) for n in range(Ncell) if J[n] != oracle[n]]
    print("  %s differs from the GCV-01 per-node oracle at nodes x = %s" % (lab, ", ".join(bad) if bad else "none"))
print("  Interpretation: the centre deposits reproduce the interior value exactly away from the sheet but spread the")
print("  sheet over the neighbouring nodes; the frozen GCV-01 per-node criteria (A1 interior, A3 sheet, <= 1e-10) are")
print("  therefore not met by D or S2 at the nodes listed, a priori.  The node sums (sheet integral) agree.")
print()

# ----------------------------------------------------------------------------------------------------------
# Part F: centre deposit next to a non-periodic face (exact rationals)
# ----------------------------------------------------------------------------------------------------------
print("Part F. Uniform GC density next to a non-periodic face at x = 0 (domain x >= 0, h = 1, quiet lattice of K markers")
print("        per cell at xi = (k+1/2)/K, unit weight per cell, b = z, mu = 1): centre magnetization M_c (units mu n) and the")
print("        interior-corner current J_y at x = 1, 2, 3 (units c mu n/h; exact value 0). Corner x = 0 is the boundary row.")
print("        Boundary models of the centre deposit (the B interpolant uses the same weights):")
print("          renorm : drop centres outside the domain, renormalize the remaining weights (S1: what CellCentered::Linear does)")
print("          zero   : drop them without renormalization (no plasma outside: the physical surface current of a plasma edge)")
print("          fold   : add the weight of an outside centre to its mirror centre (even extension; proposed model D25)")
print("        and option E (corner Galerkin dipole, Phase 1) for comparison.")


def s1w(t):
    t = abs(t)
    return 1 - t if t < 1 else Fraction(0)


def deposit_face(kernel, model, K, ncell=8):
    # centres c = 0..ncell-1 at c + 1/2 inside; outside centre c = -1 at -1/2 (and -2 at -3/2 for S2)
    xs = [Fraction(c) + Fraction(2 * k + 1, 2 * K) for c in range(ncell) for k in range(K)]
    w = Fraction(1, K)
    M = {c: Fraction(0) for c in range(-2, ncell)}
    for x in xs:
        ws = {}
        for c in range(-2, ncell):
            d = x - (c + Fraction(1, 2))
            v = kernel(d)
            if v != 0:
                ws[c] = v
        inside = {c: v for c, v in ws.items() if c >= 0}
        outside = {c: v for c, v in ws.items() if c < 0}
        if model == "renorm":
            tot = sum(inside.values())
            use = {c: v / tot for c, v in inside.items()}
        elif model == "zero":
            use = dict(inside)
        elif model == "fold":
            use = dict(inside)
            for c, v in outside.items():
                cm = -1 - c  # mirror of centre c across x = 0
                use[cm] = use.get(cm, Fraction(0)) + v
        else:
            raise ValueError(model)
        for c, v in use.items():
            M[c] += w * v
    J = [M[n] - M[n - 1] for n in (1, 2, 3)]  # corner n between centres n-1 and n (1-D ECSIM curl)
    return [M[c] for c in range(0, 4)], J


def optionE_face(K, ncell=8):
    xs = [Fraction(c) + Fraction(2 * k + 1, 2 * K) for c in range(ncell) for k in range(K)]
    w = Fraction(1, K)
    J = []
    for n in (1, 2, 3):
        s = Fraction(0)
        for x in xs:
            s += w * hatp(x - n) if x != n else 0
        J.append(-s)
    return J


for K in (2, 3):
    print("  K = %d markers per cell:" % K)
    for (lab, ker) in (("S1", s1w), ("S2", b2f)):
        for model in ("renorm", "zero", "fold"):
            M, J = deposit_face(ker, model, K)
            print("    %s %-6s M_0..M_3 = %-34s J(x=1,2,3) = %s" % (lab, model, ", ".join(str(v) for v in M), ", ".join(str(v) for v in J)))
    print("    option E           J(x=1,2,3) = %s" % ", ".join(str(v) for v in optionE_face(K)))
print("  Interpretation: S1 renorm and every fold give J = 0 at the interior corners (no spurious current); S2 renorm and")
print("  'zero' leave a current at x = 1 (and S2 at x = 2), i.e. inside the Ampere rows; 'zero' is the physical edge current")
print("  only if the plasma really ends at the face.")
