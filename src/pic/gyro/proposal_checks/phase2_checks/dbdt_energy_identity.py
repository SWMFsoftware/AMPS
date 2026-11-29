#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK -- NOT PRODUCTION EVIDENCE.

Phase-2 design support for work item 2b (the -(m v_par/q) db/dt term of E*, decision D6),
src/pic/gyro/PHASE2_DESIGN.md section 7.  Point-wise algebraic identities at random states (seed 2026),
SI-form equations in consistent units (q, m, B, E, v arbitrary O(1) numbers).

Continuous first-order GC (Littlejohn 1983; Cary & Brizard 2009), with or without the db/dt term:
   B* = B + (m v/q) curl b,  B*_par = b.B*,  E* = E - (mu/q) grad|B| - s (m v/q) d_t b   (s = 1 with, 0 without)
   dX/dt = (v B* + E* x b)/B*_par,   m dv/dt = q B*.E*/B*_par,   eps = m v^2/2 + mu |B(X,t)|
   d_t|B| = b.d_tB,  d_t b = (I - bb) d_tB/|B|.
Identities checked (residual relative to the sum of the magnitudes of the terms):
   I-a  (s = 0)  d eps/dt = q E.dX/dt + mu d_t|B|                                  (closed by J_M = curl(-mu b) work)
   I-b  (s = 1)  d eps/dt = q E.dX/dt + mu d_t|B| - m v d_t b.dX/dt                (extra term, no field counterpart)
   I-c  (s = 1)  M_v.d_tB = m v dX/dt.d_t b,   M_v = (m v/|B|)(I - bb) dX/dt         (moving magnetization closes I-b)
Discrete route-A kernel (PHASE1_DESIGN.md section 2.3 with E* extended by e_s = -(m v^n/q) sdot, polarization OFF):
   I-d  q E.V_bar = m v_bar (v^{n+1} - v^n)/dt + mu V_bar.grad|B| + m v^n sdot.V_bar   for any E and any stored sdot
Route-A lag (uniformly rotating b, exact d_t b known): error of the stored sdot evaluated at t^{n-1/2} (route A) and
of the linear extrapolation 2 sdot^{n-1/2} - sdot^{n-3/2}, both used at the push time t^{n+1/2}.

Run:  /usr/bin/python3 -I dbdt_energy_identity.py > dbdt_energy_identity.out.txt
"""
import math
import random


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def geometry(B, G):
    absB = math.sqrt(dot(B, B))
    b = [c / absB for c in B]
    gA = [dot(b, G[i]) for i in range(3)]  # d_i|B| = b_j d_i B_j
    db = [[(G[i][j] - b[j] * gA[i]) / absB for j in range(3)] for i in range(3)]
    curl = [db[1][2] - db[2][1], db[2][0] - db[0][2], db[0][1] - db[1][0]]
    return absB, b, gA, curl


def continuous(B, G, dBdt, E, v, mu, q, m, s):
    absB, b, gA, curl = geometry(B, G)
    dtabsB = dot(b, dBdt)
    dtb = [(dBdt[k] - b[k] * dtabsB) / absB for k in range(3)]
    Bs = [B[k] + (m * v / q) * curl[k] for k in range(3)]
    Bsp = dot(b, Bs)
    Es = [E[k] - (mu / q) * gA[k] - s * (m * v / q) * dtb[k] for k in range(3)]
    Exb = cross(Es, b)
    Xdot = [(v * Bs[k] + Exb[k]) / Bsp for k in range(3)]
    vdot = q * dot(Bs, Es) / Bsp / m
    deps = m * v * vdot + mu * (dot(Xdot, gA) + dtabsB)
    return dict(absB=absB, b=b, gA=gA, dtabsB=dtabsB, dtb=dtb, Xdot=Xdot, vdot=vdot, deps=deps)


def rel(res, *terms):
    return abs(res) / max(sum(abs(t) for t in terms), 1e-300)


rng = random.Random(2026)
N = 20000
worst = {"I-a": 0.0, "I-b": 0.0, "I-c": 0.0, "I-d": 0.0}
imbalance = []
print("REPLICA / MODEL CHECK -- not production evidence (PHASE2_DESIGN.md section 7, D6)")
print()
print("Identities at %d random states (B, grad B, d_tB, E, v_par, mu, q = +-1, m, dt random; seed 2026):" % N)
for _ in range(N):
    B = [rng.uniform(-1, 1) for _ in range(3)]
    if dot(B, B) < 0.05:
        continue
    G = [[0.1 * rng.uniform(-1, 1) for _ in range(3)] for _ in range(3)]
    dBdt = [0.1 * rng.uniform(-1, 1) for _ in range(3)]
    E = [rng.uniform(-1, 1) for _ in range(3)]
    v = rng.uniform(-1, 1)
    mu = rng.uniform(0, 1)
    q = rng.choice((-1.0, 1.0))
    m = 10 ** rng.uniform(-2, 0)
    c0 = continuous(B, G, dBdt, E, v, mu, q, m, 0.0)
    r = c0["deps"] - (q * dot(E, c0["Xdot"]) + mu * c0["dtabsB"])
    if abs(c0["Xdot"][0]) > 1e6:
        continue
    worst["I-a"] = max(worst["I-a"], rel(r, c0["deps"], q * dot(E, c0["Xdot"]), mu * c0["dtabsB"]))
    c1 = continuous(B, G, dBdt, E, v, mu, q, m, 1.0)
    extra = m * v * dot(c1["dtb"], c1["Xdot"])
    r = c1["deps"] - (q * dot(E, c1["Xdot"]) + mu * c1["dtabsB"] - extra)
    worst["I-b"] = max(worst["I-b"], rel(r, c1["deps"], q * dot(E, c1["Xdot"]), mu * c1["dtabsB"], extra))
    b = c1["b"]
    Xd = c1["Xdot"]
    Xperp = [Xd[k] - b[k] * dot(b, Xd) for k in range(3)]
    Mv = [(m * v / c1["absB"]) * Xperp[k] for k in range(3)]
    r = dot(Mv, dBdt) - extra
    worst["I-c"] = max(worst["I-c"], rel(r, dot(Mv, dBdt), extra))
    imbalance.append(abs(extra) / max(abs(q * dot(E, c1["Xdot"])) + abs(mu * c1["dtabsB"]), 1e-300))
    # discrete route-A kernel, polarization OFF
    dt = 10 ** rng.uniform(-2, 1)
    sdot = [0.1 * rng.uniform(-1, 1) for _ in range(3)]  # any stored value (route A: lagged difference)
    absB, b, gA, curl = geometry(B, G)
    Bs = [B[k] + (m * v / q) * curl[k] for k in range(3)]
    Bsp = dot(b, Bs)
    es = [-(m * v / q) * sdot[k] for k in range(3)]
    Es = [E[k] - (mu / q) * gA[k] + es[k] for k in range(3)]
    vbar = v + 0.5 * dt * (q / m) * dot(Bs, Es) / Bsp
    Exb = cross(Es, b)
    Vbar = [vbar * Bs[k] / Bsp + Exb[k] / Bsp for k in range(3)]
    vnew = 2.0 * vbar - v
    lhs = q * dot(E, Vbar)
    t1 = m * vbar * (vnew - v) / dt
    t2 = mu * dot(Vbar, gA)
    t3 = m * v * dot(sdot, Vbar)
    worst["I-d"] = max(worst["I-d"], rel(lhs - (t1 + t2 + t3), lhs, t1, t2, t3))
imbalance.sort()
for k in ("I-a", "I-b", "I-c", "I-d"):
    print("  %s  max relative residual = %.2e" % (k, worst[k]))
print("  size of the unbalanced term |m v d_tb.dX/dt| / (|qE.dX/dt| + |mu d_t|B||): median %.2e, 90%% %.2e, max %.2e"
      % (imbalance[len(imbalance) // 2], imbalance[int(0.9 * len(imbalance))], imbalance[-1]))
print("  (random O(1) states: the term is O(epsilon) in the drift ordering, not small in this unordered sample)")
print()

print("Route-A lag for a uniformly rotating b(t) = (cos wt, sin wt, 0) (exact d_tb = w z x b):")
print("  stored at the deposit of step n-1 from B^n and B^{n-1}: sdot_A = (b^n - b^{n-1})/dt  ~ d_tb(t^{n-1/2});")
print("  used by the push of step n, whose time centre is t^{n+1/2} (theta = 1/2).")
print("  %-8s %-14s %-14s" % ("w dt", "route A", "2 sA^{n-1/2} - sA^{n-3/2}"))
prev = None
rows = []
for wdt in (0.4, 0.2, 0.1, 0.05, 0.025):
    w, dt, n = 1.0, wdt, 10
    bvec = lambda t: (math.cos(w * t), math.sin(w * t), 0.0)
    exact = lambda t: (-w * math.sin(w * t), w * math.cos(w * t), 0.0)
    def sA(nn):
        b1, b0 = bvec(nn * dt), bvec((nn - 1) * dt)
        return [(b1[k] - b0[k]) / dt for k in range(3)]
    target = exact((n + 0.5) * dt)
    e1 = math.sqrt(sum((sA(n)[k] - target[k]) ** 2 for k in range(3))) / w
    ex = [2 * sA(n)[k] - sA(n - 1)[k] for k in range(3)]
    e2 = math.sqrt(sum((ex[k] - target[k]) ** 2 for k in range(3))) / w
    rows.append((wdt, e1, e2))
    print("  %-8g %-14.4e %-14.4e" % (wdt, e1, e2))
for i in range(1, len(rows)):
    print("  order %g->%g: route A %.3f, extrapolated %.3f" % (rows[i - 1][0], rows[i][0], math.log2(rows[i - 1][1] / rows[i][1]),
                                                             math.log2(rows[i - 1][2] / rows[i][2])))
print()
print("Interpretation (model statements):")
print("  * I-a: without db/dt the coupled GC + Maxwell energy balance closes with the intrinsic magnetization -mu b alone;")
print("  * I-b: adding -(m v/q) d_tb to E* adds the particle-energy source -m v d_tb.dX/dt, which the field equations")
print("    of Phase 1 (J = q dX/dt + c curl(-mu b) + polarization) do not return to the field;")
print("  * I-c: the moving magnetization M_v = (m v/|B|)(I - bb) dX/dt (the B-variation of the m v b.dX/dt term of the")
print("    GC Lagrangian) returns exactly this energy;")
print("  * I-d: the route-A kernel identity holds exactly for any stored sdot, so the discrete defect of route A is the")
print("    mismatch between the particle side m v^n sdot.V_bar (lagged sdot) and the field side of M_v (current dB);")
print("  * the lag is first order in dt; a linear extrapolation of two stored values is second order.")
