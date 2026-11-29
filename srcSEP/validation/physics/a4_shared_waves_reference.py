"""Planning references for phase A4 of SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md.

Independent of every srcSEP source: written only from the equations of
A4_SHARED_WAVES_PLAN.md (sections 2-5). It computes

  G1  two particles sharing one bin on one branch: the exact joint master
      equation on the aligned lattice, and the stale-rate control K1 as an
      exactly solved augmented chain;
  G2  one particle with both branches: the exact event-tree distribution with
      the other branch's orbit rebuilt after every event, and the controls
      K3 (single-branch clock) and K4 (stale other-branch orbit);
  G3  two particles with both branches sharing both bins: the exact event tree
      and the controls K1 (stale shared-bin rates) and K2 (premature mark);
  F-gap  crossing the plus branch's 90-degree gap on the minus branch, with the
      A3 truncation of the minus target at its own gap edge;
  W1  weight convergence at fixed represented density: the mean-field
      (Kurtz) limit of the same discrete generator, the linear-noise
      covariance, and a small direct simulation of the N-particle chain.

Run from the repository root: python3 -B srcSEP/validation/physics/a4_shared_waves_reference.py
Requires numpy, scipy and mpmath. The printed values are planning
predictions; task A4.8 freezes the gates.
"""
import itertools
import math

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

mp.mp.dps = 30

# ---------------------------------------------------------------------------
# A2/A3 orbit source and cell (SI). Section 5 of the plan.
# ---------------------------------------------------------------------------
M_P = mp.mpf("1.67262192369e-27")
Q_P = mp.mpf("1.602176634e-19")
C_L = mp.mpf("299792458")
MU0 = mp.mpf("1.256637062e-6")
B0 = mp.mpf("5e-9")
V_A = mp.mpf("4e5")
VOL = mp.mpf("1e6")
V_P = mp.mpf("2e7")
MU = mp.mpf("0.4")
WEIGHT = mp.mpf("1e6")
GAM = 1 / mp.sqrt(1 - (V_A / C_L) ** 2)


def f(z):
    return (1 - z**2) / abs(z)


def fprime(z):
    return -mp.sign(z) * (1 + z**2) / z**2


class Particle:
    """Plasma-frame state (p_par, p_perp) and total energy E, exact (mpmath)."""

    def __init__(self, ppar, pperp):
        self.ppar, self.pperp = mp.mpf(ppar), mp.mpf(pperp)

    @property
    def energy(self):
        return mp.sqrt((M_P * C_L**2) ** 2 + (C_L * mp.hypot(self.ppar, self.pperp)) ** 2)

    @property
    def kinetic(self):
        return self.energy - M_P * C_L**2

    def orbit(self, sigma):
        """Wave-frame orbit of branch sigma (u = sigma v_A): E', p', zeta (section 2.1)."""
        u = sigma * V_A
        e_w = GAM * (self.energy - u * self.ppar)
        ppar_w = GAM * (self.ppar - u * self.energy / C_L**2)
        p_w = mp.hypot(ppar_w, self.pperp)
        return e_w, p_w, ppar_w / p_w

    def after(self, sigma, dzeta):
        """Elastic step dzeta along branch sigma's orbit (equation 2.2)."""
        u = sigma * V_A
        e_w, p_w, z = self.orbit(sigma)
        z2 = z + dzeta
        ppar_w = p_w * z2
        return Particle(GAM * (ppar_w + u * e_w / C_L**2), p_w * mp.sqrt(1 - z2**2))


def source_particle():
    gp = 1 / mp.sqrt(1 - (V_P / C_L) ** 2)
    p = gp * M_P * V_P
    return Particle(p * MU, p * mp.sqrt(1 - MU**2))


def branch_rates(part, sigma, w_bin, a0, h, weight):
    """A2 moment-matched rates of branch sigma at a state (symmetric steps).

    Returns (q_plus, q_minus, a_sigma) with q_plus for increasing zeta_sigma
    and a_sigma = w Gamma u p'/2 (signed): the bin changes by -a_sigma dzeta."""
    u = sigma * V_A
    e_w, p_w, z = part.orbit(sigma)
    jac = GAM**2 * p_w * (e_w + u * p_w * z) / C_L**2
    d_coef = w_bin * a0 * f(z) / jac
    b_coef = w_bin * a0 * fprime(z) / jac
    a_sig = weight * GAM * u * p_w / 2
    if w_bin <= 0:
        return mp.mpf(0), mp.mpf(0), a_sig
    return (2 * d_coef + b_coef * h) / (2 * h * h), (2 * d_coef - b_coef * h) / (2 * h * h), a_sig


# ---------------------------------------------------------------------------
# G1: two particles, one branch (along-B), one bin [k*, 8k*], aligned lattice.
# ---------------------------------------------------------------------------
def g1_setup():
    part = source_particle()
    e_w, p_w, _ = part.orbit(+1)
    kstar = GAM * Q_P * B0 / p_w
    a0 = mp.pi * MU0 * Q_P**2 / (VOL * 7 * kstar)
    a_one = WEIGHT * GAM * V_A * p_w / 2
    h = mp.mpf(1) / 32
    nodes = [mp.mpf(1) / 4 + j * h for j in range(17)]
    jac = [GAM**2 * p_w * (e_w + V_A * p_w * z) / C_L**2 for z in nodes]
    # Rate factors per unit W: q_pm = W * kappa_pm (stimulated law, interior nodes).
    kp = [0.0] * 17
    km = [0.0] * 17
    for j in range(1, 16):
        z = nodes[j]
        dd = a0 * f(z) / jac[j]
        bb = a0 * fprime(z) / jac[j]
        kp[j] = float((2 * dd + bb * h) / (2 * h * h))
        km[j] = float((2 * dd - bb * h) / (2 * h * h))
    return float(a_one * h), kp, km


def g1_generator(quantum, kp, km, stale=False):
    """Joint chain. Correct: state (j1, j2); W = quantum * m, m = 24 - j1 - j2.
    K1: state (j1, j2, s1, s2), s_i = m seen at particle i's last own event.
    The plus step drains (m -> m-1), the minus step fills (m -> m+1)."""
    states, index = [], {}

    def add(s):
        if s not in index:
            index[s] = len(states)
            states.append(s)
        return index[s]

    rows, cols, vals = [], [], []
    start = (8, 8, 8, 8) if stale else (8, 8)
    todo = [start]
    add(start)
    while todo:
        s = todo.pop()
        j = list(s[:2])
        m = 24 - j[0] - j[1]
        out = 0.0
        for i in range(2):
            if j[i] in (0, 16) or m <= 0:
                continue
            seen = s[2 + i] if stale else m
            if stale and seen <= 0:
                continue
            clock = quantum * seen * (kp[j[i]] + km[j[i]])         # total hazard of particle i
            frac_p = kp[j[i]] / (kp[j[i]] + km[j[i]])                # mark fractions: current W
            for step, frac in ((+1, frac_p), (-1, 1 - frac_p)):
                jn = list(j)
                jn[i] += step
                mn = 24 - jn[0] - jn[1]
                if stale:
                    sn = list(s[2:])
                    sn[i] = mn
                    t = (jn[0], jn[1], sn[0], sn[1])
                else:
                    t = (jn[0], jn[1])
                new = t not in index
                k = add(t)
                if new:
                    todo.append(t)
                rate = clock * frac
                rows.append(index[s])
                cols.append(k)
                vals.append(rate)
                out += rate
        rows.append(index[s])
        cols.append(index[s])
        vals.append(-out)
    n = len(states)
    return states, csr_matrix((vals, (rows, cols)), shape=(n, n))


def g1_observables(states, prob):
    dep = sum(p for s, p in zip(states, prob) if 24 - s[0] - s[1] == 0)
    up = sum(p for s, p in zip(states, prob) if s[0] == 16)
    low = sum(p for s, p in zip(states, prob) if s[0] == 0)
    mean_m = sum(p * (24 - s[0] - s[1]) for s, p in zip(states, prob))
    return dep, up, low, mean_m


def run_g1():
    quantum, kp, km = g1_setup()
    q0 = quantum * 8 * 2 * (kp[8] + km[8])
    print("G1: two particles share one bin; W = %.6e J x m, m(0) = 8; initial total rate %.6e 1/s"
          % (quantum, q0))
    st, gen = g1_generator(quantum, kp, km)
    sts, gens = g1_generator(quantum, kp, km, stale=True)
    print("  correct chain: %d states; K1 augmented chain: %d states" % (len(st), len(sts)))
    p0 = np.zeros(len(st)); p0[0] = 1.0
    p0s = np.zeros(len(sts)); p0s[0] = 1.0
    for t in (20.0 / q0, 80.0 / q0):
        pc = expm_multiply(gen.T * t, p0)
        ps = expm_multiply(gens.T * t, p0s)
        oc, os_ = g1_observables(st, pc), g1_observables(sts, ps)
        print("  t = %.3f s (%.0f/Q0): P(depleted) %.6f, P(1 at r) %.6f, P(1 at l) %.6f, E[m] %.6f"
              % (t, t * q0, *oc))
        print("      K1 stale rates:        P(depleted) %.6f, P(1 at r) %.6f, P(1 at l) %.6f, E[m] %.6f"
              % os_)
        se = [math.sqrt(max(x * (1 - x), 1e-300) / 65536) for x in oc[:3]]
        print("      |difference|/SE at 65,536 paths: %.1f, %.1f, %.1f"
              % tuple(abs(a - b) / s for a, b, s in zip(oc[:3], os_[:3], se)))
        # dense cross-check of the correct chain
        pd = expm(gen.toarray().T * t) @ p0
        print("      dense expm cross-check, max |difference| %.2e" % np.max(np.abs(pd - pc)))


def g1_three_particles():
    """G1 with three particles: every event re-rates the other two."""
    quantum, kp, km = g1_setup()
    m0 = 12                                     # W0 = 12 a h, so m = 36 - sum(j)
    start = (8, 8, 8)
    states, index, rows, cols, vals = [start], {start: 0}, [], [], []
    todo = [start]
    while todo:
        s = todo.pop()
        m = m0 + 24 - sum(s)
        out = 0.0
        for i in range(3):
            if s[i] in (0, 16) or m <= 0:
                continue
            for step, kk in ((+1, kp[s[i]]), (-1, km[s[i]])):
                t = list(s); t[i] += step; t = tuple(t)
                if t not in index:
                    index[t] = len(states); states.append(t); todo.append(t)
                rate = quantum * m * kk
                rows.append(index[s]); cols.append(index[t]); vals.append(rate); out += rate
        rows.append(index[s]); cols.append(index[s]); vals.append(-out)
    n = len(states)
    gen = csr_matrix((vals, (rows, cols)), shape=(n, n))
    p0 = np.zeros(n); p0[0] = 1.0
    q0 = quantum * m0 * 3 * (kp[8] + km[8])
    print("  N = 3, W0 = 12 a h: %d reachable states; initial total rate %.6e 1/s" % (n, q0))
    for t in (20.0 / q0, 80.0 / q0):
        pc = expm_multiply(gen.T * t, p0)
        dep = sum(p for st, p in zip(states, pc) if m0 + 24 - sum(st) == 0)
        mean_m = sum(p * (m0 + 24 - sum(st)) for st, p in zip(states, pc))
        up = sum(p for st, p in zip(states, pc) if st[0] == 16)
        print("    t = %.3f s: P(depleted) %.6f, P(1 at r) %.6f, E[m] %.6f" % (t, dep, up, mean_m))


# ---------------------------------------------------------------------------
# G2/G3: exact event trees with both branches (sections 3.5 and 5.2).
# ---------------------------------------------------------------------------
def tree_setup(h):
    part = source_particle()
    kst = {}
    for sig in (+1, -1):
        _, p_w, _ = part.orbit(sig)
        kst[sig] = GAM * Q_P * B0 / p_w
    k_lo, k_hi = min(kst.values()) / 2, 16 * max(kst.values())
    a0 = mp.pi * MU0 * Q_P**2 / (VOL * (k_hi - k_lo))
    w0 = {}
    for sig in (+1, -1):
        _, p_w, _ = part.orbit(sig)
        w0[sig] = 8 * abs(WEIGHT * GAM * sig * V_A * p_w / 2) * h      # 8 quanta per bin
    return part, a0, w0


def build_tree(n_particles, depth, h, control=None):
    """Event tree of the joint jump process. Node = (particles, W_+, W_-, info).

    control: None (correct), 'K1' stale clock rate of non-firing particles,
    'K2' premature mark, 'K3' single-branch clock, 'K4' stale other-branch orbit.
    Returns (nodes, generator, root probabilities)."""
    part0, a0, w0 = tree_setup(h)

    def rates(snap, wb, i):
        out = []
        for sig in (+1, -1):
            qp, qm, a_sig = branch_rates(snap[i][sig], sig, wb[sig], a0, h, WEIGHT)
            out.append((sig, +1, float(qp), a_sig))
            out.append((sig, -1, float(qm), a_sig))
        return out

    nodes, rows, cols, vals = [], [], [], []

    def make(parts, wb, snap, info, depth_, event=None):
        nodes.append(dict(parts=parts, wb=wb, snap=snap, info=info, depth=depth_, kids=[],
                          event=event))
        return len(nodes) - 1

    roots = []
    parts = [part0] * n_particles
    snap = [{+1: part0, -1: part0} for _ in range(n_particles)]
    if control == "K2":
        # pending marks drawn at the start from the initial rates
        per = [rates(snap, w0, i) for i in range(n_particles)]
        choices = [[(m, r[2] / sum(x[2] for x in per[i])) for m, r in enumerate(per[i]) if r[2] > 0]
                   for i in range(n_particles)]
        for combo in itertools.product(*choices):
            prob = math.prod(c[1] for c in combo)
            roots.append((make(parts, dict(w0), snap, dict(pending=[c[0] for c in combo]), 0), prob))
    else:
        # K1 stale clock: a particle keeps the total rate of its last own event; before its
        # first event that is its rate at t = 0 (not a re-rated value; review 2026-11-29).
        seen0 = [sum(r[2] for r in rates(snap, w0, i)) for i in range(n_particles)]
        info = dict(last=[+1] * n_particles, seen=seen0 if control == "K1" else [None] * n_particles)
        roots.append((make(parts, dict(w0), snap, info, 0), 1.0))
    queue = [r[0] for r in roots]
    while queue:
        k = queue.pop()
        nd = nodes[k]
        total_out = 0.0
        for i in range(n_particles):
            cur = rates(nd["snap"], nd["wb"], i)
            q_cur = sum(r[2] for r in cur)
            if q_cur == 0:
                continue
            clock = q_cur
            if control == "K3":
                clock = sum(r[2] for r in cur if r[0] == nd["info"]["last"][i])
            if control == "K1" and nd["info"]["seen"][i] is not None:
                clock = nd["info"]["seen"][i]
            events = []
            if control == "K2":
                m = nd["info"]["pending"][i]
                events = [(cur[m], clock)]            # the pending mark fires with the current clock
            else:
                events = [(r, clock * r[2] / q_cur) for r in cur if r[2] > 0]
            for (sig, step, _, a_sig), rate in events:
                total_out += rate
                if nd["depth"] == depth:
                    continue
                newp = list(nd["parts"])
                newp[i] = nd["parts"][i].after(sig, step * h)
                wb = dict(nd["wb"])
                # The transfer is always staged on the particle's CURRENT orbit, so every
                # control's ledger closes; K4 is wrong only in its rates (review 2026-11-29).
                a_cur = WEIGHT * GAM * sig * V_A * nd["parts"][i].orbit(sig)[1] / 2
                wb[sig] = wb[sig] - a_cur * step * h
                if control == "K4":
                    snap = [dict(x) for x in nd["snap"]]   # other particles keep their snapshots
                    snap[i][sig] = newp[i]                 # only the firing branch's orbit is refreshed
                else:
                    snap = [{+1: x, -1: x} for x in newp]
                if control == "K2":
                    nxt = rates(snap, wb, i)
                    tot = sum(x[2] for x in nxt)
                    for m2, r2 in enumerate(nxt):
                        if r2[2] == 0:
                            continue
                        pend = list(nd["info"]["pending"])
                        pend[i] = m2
                        c = make(newp, wb, snap, dict(pending=pend), nd["depth"] + 1, (i, sig, step))
                        rows.append(k); cols.append(c); vals.append(rate * r2[2] / tot)
                        nd["kids"].append(c)
                        queue.append(c)
                else:
                    info = dict(last=list(nd["info"]["last"]), seen=list(nd["info"]["seen"]))
                    info["last"][i] = sig
                    if control == "K1":
                        nxt = rates(snap, wb, i)
                        info["seen"][i] = sum(x[2] for x in nxt)
                    c = make(newp, wb, snap, info, nd["depth"] + 1, (i, sig, step))
                    rows.append(k); cols.append(c); vals.append(rate)
                    nd["kids"].append(c)
                    queue.append(c)
        rows.append(k); cols.append(k); vals.append(-total_out)
        nd["exit"] = total_out
    n = len(nodes)
    # overflow bucket: mass leaving depth-limited leaves
    bucket = n
    leaf_rows = [k for k, nd in enumerate(nodes) if nd["depth"] == depth]
    for k in leaf_rows:
        rows.append(k); cols.append(bucket); vals.append(nodes[k]["exit"])
    gen = csr_matrix((vals, (rows, cols)), shape=(n + 1, n + 1))
    p0 = np.zeros(n + 1)
    for r, prob in roots:
        p0[r] = prob
    return nodes, gen, p0


def tree_observables(nodes, prob, depth, n_particles):
    by_depth = [0.0] * (depth + 2)
    plus_events, k_change, w_change = 0.0, mp.mpf(0), mp.mpf(0)
    for nd, pr in zip(nodes, prob[:-1]):
        by_depth[nd["depth"]] += pr
    by_depth[depth + 1] = prob[-1]
    return by_depth


def ledger_residual(nodes, h):
    """Largest energy-identity residual over all tree nodes, in units of one event's
    represented transfer (section 2.5): sum_i w dK_i + 2 (dW_+ + dW_-)."""
    p0 = nodes[0]["parts"]
    scale = WEIGHT * V_A * GAM * p0[0].orbit(+1)[1] * h
    w0 = nodes[0]["wb"][+1] + nodes[0]["wb"][-1]
    worst = mp.mpf(0)
    for nd in nodes:
        dk = sum((a.kinetic - b.kinetic) for a, b in zip(nd["parts"], p0)) * WEIGHT
        worst = max(worst, abs(dk + 2 * ((nd["wb"][+1] + nd["wb"][-1]) - w0)) / scale)
    return worst


def state_law_distance(n1, p1, n2, p2):
    """Total-variation distance between two tree laws over physical joint states
    (depth and every particle's p_par), and the largest single-state difference
    in binomial standard errors at 65,536 paths."""
    def classes(nn, pp):
        out = {}
        for nd, pr in zip(nn, pp[:-1]):
            key = (nd["depth"], tuple(mp.nstr(x.ppar, 12) for x in nd["parts"]))
            out[key] = out.get(key, 0.0) + pr
        return out
    c1, c2 = classes(n1, p1), classes(n2, p2)
    keys = set(c1) | set(c2)
    tv = 0.5 * sum(abs(c1.get(x, 0.0) - c2.get(x, 0.0)) for x in keys)
    single = max(abs(c1.get(x, 0.0) - c2.get(x, 0.0)) /
                 math.sqrt(max(c1.get(x, 0.0) * (1 - c1.get(x, 0.0)), 1e-300) / 65536) for x in keys)
    return tv, single


def run_trees():
    h = mp.mpf(1) / 32
    print("\nG2: one particle, both branches, one bin per branch (8 quanta each), h = 1/32, depth 6")
    nodes, gen, p0 = build_tree(1, 6, h)
    lam0 = nodes[0]["exit"]
    t = 2.0 / lam0
    part = source_particle()
    print("  zeta_+ = %s, zeta_- = %s; root exit rate %.6e 1/s; t = 2/rate = %.4f s; %d nodes"
          % (mp.nstr(part.orbit(+1)[2], 10), mp.nstr(part.orbit(-1)[2], 10), lam0, t, len(nodes)))
    pc = expm_multiply(gen.T * t, p0)
    obs = tree_observables(nodes, pc, 6, 1)
    print("  P(k events by t), k = 0..6, >6: " + ", ".join("%.6f" % x for x in obs))
    # first-event branch fraction
    first_plus = sum(gen[0, c] for c in nodes[0]["kids"] if nodes[c]["event"][1] == +1) / lam0
    print("  first event on the + branch with probability %.6f" % first_plus)
    # energy ledger along every node: w dK + 2 (dW+ + dW-) must vanish
    scale = WEIGHT * V_A * GAM * part.orbit(+1)[1] * h          # one event's represented transfer [J]
    worst_e, worst_p = mp.mpf(0), mp.mpf(0)
    w_tot0 = nodes[0]["wb"][+1] + nodes[0]["wb"][-1]
    w_dif0 = nodes[0]["wb"][+1] - nodes[0]["wb"][-1]
    for nd in nodes:
        dk = (nd["parts"][0].kinetic - part.kinetic) * WEIGHT
        dp = (nd["parts"][0].ppar - part.ppar) * WEIGHT
        dws = (nd["wb"][+1] + nd["wb"][-1]) - w_tot0
        dwd = (nd["wb"][+1] - nd["wb"][-1]) - w_dif0
        worst_e = max(worst_e, abs(dk + 2 * dws) / scale)
        worst_p = max(worst_p, abs(dp + 2 * dwd / V_A) * V_A / scale)
    print("  over all nodes, in units of one event's transfer: energy identity residual %s,"
          " canonical-pseudomomentum residual %s" % (mp.nstr(worst_e, 3), mp.nstr(worst_p, 3)))
    for ctl in ("K3", "K4"):
        nk, gk, pk0 = build_tree(1, 6, h, ctl)
        pk = expm_multiply(gk.T * t, pk0)
        ok = tree_observables(nk, pk, 6, 1)
        dev = max(abs(a - b) / math.sqrt(max(a * (1 - a), 1e-300) / 65536) for a, b in zip(obs, ok))
        tv, single = state_law_distance(nodes, pc, nk, pk)
        print("  %s: P(k events) " % ctl + ", ".join("%.6f" % x for x in ok) +
              "; depth |diff|/SE %.1f; state-law TV %.4f; largest single-state |diff|/SE %.1f;"
              " ledger residual %s" % (dev, tv, single, mp.nstr(ledger_residual(nk, h), 3)))

    print("\nG3: two particles sharing both bins, depth 4")
    nodes, gen, p0 = build_tree(2, 4, h)
    lam0 = nodes[0]["exit"]
    t = 2.0 / lam0
    pc = expm_multiply(gen.T * t, p0)
    obs = tree_observables(nodes, pc, 4, 2)
    print("  root exit rate %.6e 1/s; t = %.4f s; %d nodes" % (lam0, t, len(nodes)))
    print("  P(k events by t), k = 0..4, >4: " + ", ".join("%.6f" % x for x in obs))
    # branch-specific observable: probability that both of the first two events are on the + branch
    for ctl in ("K1", "K2"):
        nk, gk, pk0 = build_tree(2, 4, h, ctl)
        pk = expm_multiply(gk.T * t, pk0)
        ok = tree_observables(nk, pk, 4, 2)
        dev = max(abs(a - b) / math.sqrt(max(a * (1 - a), 1e-300) / 65536) for a, b in zip(obs, ok))
        tv, single = state_law_distance(nodes, pc, nk, pk)
        print("  %s: P(k events) " % ctl + ", ".join("%.6f" % x for x in ok) +
              "; depth |diff|/SE %.1f; state-law TV %.4f; largest single-state |diff|/SE %.1f;"
              " ledger residual %s" % (dev, tv, single, mp.nstr(ledger_residual(nk, h), 3)))


# ---------------------------------------------------------------------------
# W1: weight convergence on the G1 lattice (sections 3.6 and 5.3).
# ---------------------------------------------------------------------------
def run_w1():
    quantum, kp, km = g1_setup()            # quantum = a_tot h for w_tot = 1e6
    kp, km = np.array(kp), np.array(km)
    omega0 = 4.0                            # W0 = 4 a_tot h = a_tot/8
    interior = np.arange(1, 16)
    rate0 = quantum * omega0 * (kp[8] + km[8])

    def drift(x):
        rho, om = x[:17], x[17]
        qp, qm = quantum * om * kp, quantum * om * km
        d = np.zeros(18)
        for j in interior:
            flow_p, flow_m = rho[j] * qp[j], rho[j] * qm[j]
            d[j] -= flow_p + flow_m
            d[j + 1] += flow_p
            d[j - 1] += flow_m
            d[17] += -flow_p + flow_m
        return d

    def jumps(x):
        rho, om = x[:17], x[17]
        out = []
        for j in interior:
            for step, kk in ((+1, kp[j]), (-1, km[j])):
                v = np.zeros(18)
                v[j] -= 1; v[j + step] += 1; v[17] = -step
                out.append((rho[j] * quantum * om * kk, v))
        return out

    def jac(x, eps=1e-7):
        a = np.zeros((18, 18))
        for k in range(18):
            dx = np.zeros(18); dx[k] = eps
            a[:, k] = (drift(x + dx) - drift(x - dx)) / (2 * eps)
        return a

    def rhs(t, y):
        x, sig = y[:18], y[18:].reshape(18, 18)
        a = jac(x)
        b = sum(r * np.outer(v, v) for r, v in jumps(x))
        return np.concatenate([drift(x), (a @ sig + sig @ a.T + b).ravel()])

    x0 = np.zeros(18); x0[8] = 1.0; x0[17] = omega0
    times = [5 / rate0, 20 / rate0, 80 / rate0]
    sol = solve_ivp(rhs, (0, times[-1]), np.concatenate([x0, np.zeros(324)]), t_eval=times,
                    rtol=1e-10, atol=1e-13, method="DOP853")
    print("\nW1: N particles share one bin, w = 1e6/N, W0 = a_tot/8 (omega = W/(a_tot h) = 4)")
    mf = []
    for k, t in enumerate(times):
        om, var = sol.y[17, k], sol.y[18 + 17 * 18 + 17, k]
        mf.append((om, var))
        print("  t = %.2f s: mean-field omega %.8f, LNA N Var(omega) %.6f, stopped fraction %.6f"
              % (t, om, var, sol.y[0, k] + sol.y[16, k]))
    rng = np.random.default_rng(20261129)
    for n_part in (8, 32, 128):
        reps = 300
        res = np.zeros((reps, 3))
        extinct = 0
        for r in range(reps):
            counts = np.zeros(17, dtype=np.int64); counts[8] = n_part
            quanta = int(omega0 * n_part)          # W in units of a_tot h / N
            t, nxt = 0.0, 0
            while nxt < 3:
                om = quanta / n_part
                tot_k = counts[interior] * (kp[interior] + km[interior])
                total = quantum * om * tot_k.sum()
                dt = rng.exponential(1 / total) if total > 0 else math.inf
                while nxt < 3 and t + dt > times[nxt]:
                    res[r, nxt] = om
                    nxt += 1
                if nxt == 3:
                    break
                t += dt
                cum = np.cumsum(tot_k)
                j = interior[int(np.searchsorted(cum, rng.random() * cum[-1], side="right"))]
                if rng.random() < kp[j] / (kp[j] + km[j]):
                    counts[j] -= 1; counts[j + 1] += 1; quanta -= 1
                else:
                    counts[j] -= 1; counts[j - 1] += 1; quanta += 1
            extinct += quanta == 0
        line = []
        for k in range(3):
            m, v = res[:, k].mean(), res[:, k].var(ddof=1)
            line.append("t%d: mean-MF %+.4f (SE %.4f), N Var/LNA %.3f" % (k + 1, m - mf[k][0], math.sqrt(v / reps),
                                                                        n_part * v / mf[k][1]))
        print("  N=%4d, %d replicas: " % (n_part, reps) + "; ".join(line) +
              "; depleted by t3: %d/%d" % (extinct, reps))


def run_fgap():
    """F-gap (plan section 5.3): cross the plus branch's 90-degree gap on the minus
    branch. k bin [min(k*)/2, 64 max(k*)]; the minus step toward its own gap is
    truncated at that gap's reflecting edge (A3 rule), giving an unequal stencil."""
    h = mp.mpf(1) / 32
    p0 = source_particle()
    x = p0.after(+1, -p0.orbit(+1)[2])                     # zeta_+ = 0
    k0 = {s_: GAM * Q_P * B0 / p0.orbit(s_)[1] for s_ in (+1, -1)}
    k_lo, k_hi = min(k0.values()) / 2, 64 * max(k0.values())
    a0 = mp.pi * MU0 * Q_P**2 / (VOL * (k_hi - k_lo))

    def gap(part, sig):
        return GAM * Q_P * B0 / part.orbit(sig)[1] / k_hi

    e_w, p_w, zm = x.orbit(-1)
    edge = gap(x, -1)
    print("\nF-gap: at zeta_+ = 0, zeta_- = %s (minus gap edge %s; plus gap %s)"
          % (mp.nstr(zm, 12), mp.nstr(edge, 12), mp.nstr(gap(x, +1), 10)))
    print("  full -h minus step would reach %s (inside the minus gap: %s)" % (mp.nstr(zm - h, 10), zm - h < edge))
    w_m = 8 * abs(WEIGHT * GAM * (-V_A) * p_w / 2) * h
    jac = GAM**2 * p_w * (e_w + (-V_A) * p_w * zm) / C_L**2
    dd, bb = w_m * a0 * f(zm) / jac, w_m * a0 * fprime(zm) / jac
    hm, hp = zm - edge, h
    qp = (2 * dd + bb * hm) / (hp * (hp + hm))
    qm = (2 * dd - bb * hp) / (hm * (hp + hm))
    print("  minus stencil h_- = %s, h_+ = %s; W_- = %s J, D = %s, b = %s, beta = %s"
          % (mp.nstr(hm, 12), mp.nstr(hp, 6), mp.nstr(w_m, 10), mp.nstr(dd, 10), mp.nstr(bb, 10), mp.nstr(bb / dd, 10)))
    print("  rates q_+ = %s 1/s, q_- = %s 1/s (symmetric formula q_- = %s)"
          % (mp.nstr(qp, 10), mp.nstr(qm, 10), mp.nstr((2 * dd - bb * h) / (2 * h * h), 10)))
    for name, dz in (("minus target (reflecting edge)", edge - zm), ("plus target", h)):
        y = x.after(-1, dz)
        zp = y.orbit(+1)[2]
        print("  %s: zeta_- = %s, rebuilt zeta_+ = %s, plus gap %s -> %s"
              % (name, mp.nstr(y.orbit(-1)[2], 12), mp.nstr(zp, 12), mp.nstr(gap(y, +1), 8),
                 ("right-handed" if zp > 0 else "left-handed") if abs(zp) > gap(y, +1) else "inactive"))


if __name__ == "__main__":
    run_fgap()
    run_g1()
    g1_three_particles()
    run_trees()
    run_w1()
