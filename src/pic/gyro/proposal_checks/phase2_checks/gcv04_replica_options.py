#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK -- NOT PRODUCTION EVIDENCE.

A-priori prediction of the frozen GCV-04 criteria (test/srcGCOrbits/README.md sections 10-12 and addendum A1)
for the three candidate B/grad-B operators of Phase-2 work item 2a (src/pic/gyro/PHASE2_DESIGN.md section 5):

  P1  the Phase-1 L1 operator (trilinear interpolation, centred half-cell differences)   -- the declared Phase-1 scheme
  DA  exact derivative of the trilinear interpolant (roadmap option D/a)
  S2  quadratic B-spline quasi-interpolant of the centre values and its exact derivative (roadmap option b)

The replica of the declared push (kernel_response, replica_step with transport rule R1, the fixtures, the analytic
fields and the period/energy metrics) is imported read-only from test/srcGCOrbits/gcv04_oracle.py; only the
lattice operator is replaced.  The adapted start of case c (addendum A1) is re-solved with each operator's own V'.
NORM unit mode (the fixture is dimensionless and identical in SI).  The checks are re-implemented here from the
frozen README criteria (C1-C3, D1-map, D1-axis, DT_bound, DT_order, DE_bound, DE_order, DE_bounded).

Run:  /usr/bin/python3 -I gcv04_replica_options.py > gcv04_replica_options.out.txt   (from this directory)
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORACLE_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "test", "srcGCOrbits"))
sys.dont_write_bytecode = True  # never write __pycache__ into the test directory
sys.path.insert(0, ORACLE_DIR)
import gcv04_oracle as G  # noqa: E402  (read-only use)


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


class LatticeDA(G.Lattice):
    """Exact derivative of the trilinear interpolant (option D/a)."""

    def B_gradB(self, x):
        f = [(x[d] - self.lo[d]) / self.h - 0.5 for d in range(3)]
        i0 = [int(math.floor(f[d])) for d in range(3)]
        s = [f[d] - i0[d] for d in range(3)]
        B = [0.0, 0.0, 0.0]
        g = [[0.0] * 3 for _ in range(3)]
        for di in (0, 1):
            wx, dwx = (s[0], 1.0) if di else (1.0 - s[0], -1.0)
            for dj in (0, 1):
                wy, dwy = (s[1], 1.0) if dj else (1.0 - s[1], -1.0)
                for dk in (0, 1):
                    wz, dwz = (s[2], 1.0) if dk else (1.0 - s[2], -1.0)
                    v = self.node(i0[0] + di, i0[1] + dj, i0[2] + dk)
                    w = wx * wy * wz
                    gw = (dwx * wy * wz / self.h, wx * dwy * wz / self.h, wx * wy * dwz / self.h)
                    for j in range(3):
                        B[j] += w * v[j]
                        for d in range(3):
                            g[d][j] += gw[d] * v[j]
        return B, g


class LatticeS2(G.Lattice):
    """Quadratic B-spline quasi-interpolant of the centre values, exact derivative (option b, S2)."""

    def B_gradB(self, x):
        t = [(x[d] - self.lo[d]) / self.h - 0.5 for d in range(3)]
        k0 = [int(math.floor(t[d] + 0.5)) for d in range(3)]
        B = [0.0, 0.0, 0.0]
        g = [[0.0] * 3 for _ in range(3)]
        for i in (k0[0] - 1, k0[0], k0[0] + 1):
            ux = t[0] - i
            wx, dwx = b2(ux), b2p(ux) / self.h
            for j in (k0[1] - 1, k0[1], k0[1] + 1):
                uy = t[1] - j
                wy, dwy = b2(uy), b2p(uy) / self.h
                for k in (k0[2] - 1, k0[2], k0[2] + 1):
                    uz = t[2] - k
                    wz, dwz = b2(uz), b2p(uz) / self.h
                    v = self.node(i, j, k)
                    w = wx * wy * wz
                    gw = (dwx * wy * wz, wx * dwy * wz, wx * wy * dwz)
                    for c in range(3):
                        B[c] += w * v[c]
                        for d in range(3):
                            g[d][c] += gw[d] * v[c]
        return B, g


OPS = {"P1": G.Lattice, "DA": LatticeDA, "S2": LatticeS2}


def orbit(fx, LatCls):
    lat = LatCls(fx)
    x = list(fx["x0"])
    v = fx["vpar0"]
    X, V = [list(x)], [v]
    for _ in range(fx["nsteps"]):
        x, v, Vp, _ = G.replica_step(lat, fx, x, v)
        X.append(list(x))
        V.append(v)
    return X, V, lat


def solve_c_start(fx, LatCls, tol=1.0e-15, itmax=60):
    P = list(fx["x0"])
    x = list(P)
    for _ in range(itmax):
        G.set_start(fx, x)
        _, _, Vp, _ = G.replica_push(LatCls(fx), fx, x, fx["vpar0"])
        xn = G.sub(P, G.scl(0.5 * fx["dt"], Vp))
        d = G.nrm(G.sub(xn, x))
        x = xn
        if d <= tol * fx["h"]:
            break
    G.set_start(fx, x)
    return x


def group_c(op):
    LatCls = OPS[op]
    e0s, oms, hrs = [], [], []
    for lev in range(4):
        fx = G.build_fixture("c", lev, "NORM")
        P = list(fx["x0"])
        solve_c_start(fx, LatCls)
        X, V, lat = orbit(fx, LatCls)
        dt = fx["dt"]
        es = []
        for n in range(len(X) - 1):
            vz = (X[n + 1][2] - X[n][2]) / dt
            _, _, Vp, _ = G.replica_push(lat, fx, X[n], V[n])
            xs = G.add(X[n], G.scl(0.5 * dt, Vp))
            xe, ve = (xs, V[n + 1]) if G.in_domain(fx, xs) else (X[n], V[n])
            if n == 0:
                p_off = G.nrm(G.sub(xe, P)) / fx["h"]
            es.append(vz / G.oracle_vz_curv(fx, xe, ve) - 1.0)
        hr = fx["h"] / fx["R0"]
        e0s.append(es[0])
        oms.append(max(abs(e) for e in es))
        hrs.append(hr)
        cl = abs(G.c_lead_curv(fx))
        print("    c L%d h/R0=1/%-4d e0=%-11.4e (C1 bound %.3e: %s)  e0/(h/R0)^2=%.4f  orbit max=%-10.3e (C3 bound %.3e: %s)  |X*_0-P|/h=%.1e"
              % (lev, round(1 / hr), es[0], G.BOUND_FACTOR * cl * hr * hr, "ok" if abs(es[0]) <= G.BOUND_FACTOR * cl * hr * hr else "FAIL",
                 es[0] / hr / hr, oms[-1], G.BOUND_FACTOR * G.C_MAX_INCELL_FROZEN * hr * hr,
                 "ok" if oms[-1] <= G.BOUND_FACTOR * G.C_MAX_INCELL_FROZEN * hr * hr else "FAIL", p_off))
    ok = True
    for lev in range(4):
        cl = abs(G.c_lead_curv(G.build_fixture("c", lev, "NORM")))
        ok &= abs(e0s[lev]) <= G.BOUND_FACTOR * cl * hrs[lev] ** 2
        ok &= oms[lev] <= G.BOUND_FACTOR * G.C_MAX_INCELL_FROZEN * hrs[lev] ** 2
    ords = [G.order(abs(e0s[i]), abs(e0s[i + 1]), hrs[i] / hrs[i + 1]) for i in range(3)]
    ok &= all(o >= G.ORDER_MIN for o in ords)
    print("    c C2 orders: %s   => group c: %s" % (", ".join("%.3f" % o for o in ords), "PASS" if ok else "FAIL"))
    return ok


def group_d(op, grp):
    LatCls = OPS[grp and op]
    case = grp
    eT, de, wdt, ok = [], [], [], True
    for lev in range(4):
        fx = G.build_fixture(case, lev, "NORM")
        X, V, _ = orbit(fx, OPS[op])
        dt = fx["dt"]
        Tm, tc = G.period_from_orbit(dt, X)
        Tref = G.bounce_period_axis(fx) if case == "d1" else G.bounce_period_adiabatic(fx, fx["x0"][0])[0]
        eref, ds = G.epsilon_series(fx, X, V)
        nper = int(round(Tref / dt))
        e = Tm / Tref - 1.0
        dmax = max(abs(x) for x in ds)
        first = max(abs(x) for x in ds[:nper])
        last = max(abs(x) for x in ds[-nper:])
        w = fx["omega_b"] * dt
        bnd = G.BOUND_FACTOR * G.DT_COEFF_FROZEN * w * w + (0.0 if case == "d1" else G.D2_FLOOR_FROZEN)
        bde = G.BOUND_FACTOR * G.leapfrog_eps_sup(fx)
        lim = G.EPS_GROWTH_FACTOR * first + G.EPS_GROWTH_FLOOR
        items = [abs(e) <= bnd, dmax <= bde, last <= lim]
        extra = ""
        if case == "d1":
            w2, zm = fx["omega_b"] ** 2, fx["vpar0"] / fx["omega_b"]
            rv = max(abs(V[n + 1] - V[n] + dt * w2 * X[n][2]) / (fx["omega_b"] * zm) for n in range(len(X) - 1))
            ax = max(math.hypot(x[0], x[1]) for x in X) / fx["L"]
            items += [rv <= G.TOL_EXACT, ax <= G.TOL_EXACT]
            extra = " D1-map=%.2e(%s) D1-axis=%.1e" % (rv, "ok" if rv <= G.TOL_EXACT else "FAIL", ax)
        else:
            psi0 = fx["x0"][0] ** 2
            extra = " psi_drift=%.2e" % ((X[-1][0] ** 2 + X[-1][1] ** 2) * (1.0 + (X[-1][2] / fx["L"]) ** 2) / psi0 - 1.0)
        ok &= all(items)
        eT.append(abs(e))
        de.append(dmax)
        wdt.append(w)
        print("    %s L%d w dt=%-6g e_T=%-11.4e (bound %.3e: %s) d_eps=%-9.3e (bound %.3e: %s) last/first=%.3f(%s)%s"
              % (case, lev, w, e, bnd, "ok" if abs(e) <= bnd else "FAIL", dmax, bde, "ok" if dmax <= bde else "FAIL",
                 last / first, "ok" if last <= lim else "FAIL", extra))
    oT = [G.order(eT[i], eT[i + 1], wdt[i] / wdt[i + 1]) for i in range(3)]
    oE = [G.order(de[i], de[i + 1], wdt[i] / wdt[i + 1]) for i in range(3)]
    ok &= all(o >= G.ORDER_MIN for o in oT) and all(o >= G.ORDER_MIN for o in oE)
    print("    %s DT_order: %s  DE_order: %s   => group %s: %s" % (case, ", ".join("%.3f" % o for o in oT),
                                                                 ", ".join("%.3f" % o for o in oE), case, "PASS" if ok else "FAIL"))
    return ok


def cases_ab(op):
    """(a), (b): every metric <= 1e-12 (README 12.1-12.2); here the drift error of the replica only."""
    LatCls = OPS[op]
    worst = 0.0
    for case in ("b1", "b2"):
        fx = G.build_fixture(case, 0, "NORM")
        X, V, _ = orbit(fx, LatCls)
        dt = fx["dt"]
        for n in range(len(X) - 1):
            Vm = G.scl(1.0 / dt, G.sub(X[n + 1], X[n]))
            Vo = G.oracle_vgradB(fx, X[n])
            b = fx["b"]
            Vperp = G.sub(Vm, G.scl(G.dot(Vm, b), b))
            worst = max(worst, G.nrm(G.sub(Vperp, Vo)) / G.nrm(Vo))
    print("    b1/b2 slab: max e_perp = %.2e (criterion 1e-12: %s)" % (worst, "ok" if worst <= 1e-12 else "FAIL"))
    return worst <= 1e-12


print("REPLICA / MODEL CHECK -- not production evidence (PHASE2_DESIGN.md section 5, D7)")
print("replica imported read-only from %s" % os.path.relpath(ORACLE_DIR, HERE))
print("frozen constants: TOL_EXACT=%g ORDER_MIN=%g BOUND_FACTOR=%g C_MAX=%g DT_COEFF=%g D2_FLOOR=%g EPS_GROWTH=%g/%g"
      % (G.TOL_EXACT, G.ORDER_MIN, G.BOUND_FACTOR, G.C_MAX_INCELL_FROZEN, G.DT_COEFF_FROZEN, G.D2_FLOOR_FROZEN,
         G.EPS_GROWTH_FACTOR, G.EPS_GROWTH_FLOOR))
summary = {}
for op in ("P1", "DA", "S2"):
    print()
    print("operator %s" % op)
    r = {}
    r["b"] = cases_ab(op)
    r["c"] = group_c(op)
    r["d1"] = group_d(op, "d1")
    r["d2"] = group_d(op, "d2")
    summary[op] = r
print()
print("summary of the replica prediction under the frozen GCV-04 criteria (a1-a3 are uniform-field cases, exact for")
print("every operator, not replayed):")
for op, r in summary.items():
    print("  %s: b %s, c %s, d1 %s, d2 %s" % (op, *("PASS" if r[k] else "FAIL" for k in ("b", "c", "d1", "d2"))))
