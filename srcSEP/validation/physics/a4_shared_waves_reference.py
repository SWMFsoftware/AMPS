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
      A3 truncation of the minus target at its own gap edge, and a forced
      trajectory through both helicities;
  F-edge  two plus-branch bins sharing an edge: transmission-stencil moments and
      a weak mark created by another particle's debit;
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


def g1_three_particle_generator(quantum, kp, km):
    """Return the labelled three-particle generator and its ordered states.

    The integer reservoir is m = 36 - (j1+j2+j3) and its energy is
    W = m quantum [J]. Transitions at physical rate W kappa from a
    nonabsorbing node move one particle by one pitch cell (plan section 5.1).
    """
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
    return states, gen


def g1_three_particles():
    """G1 with three particles: every event re-rates the other two."""
    quantum, kp, km = g1_setup()
    states, gen = g1_three_particle_generator(quantum, kp, km)
    n = len(states)
    m0 = 12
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


def run_w1_depletion(n_part=8, reps=20000, seed=20261129):
    """Planning estimate of the W1 depletion probability at t3 for small N, and the
    exact one-sample Poisson critical counts that sizing FWE22's depletion test
    needs (plan section 7, FWE22). Same discrete chain as run_w1."""
    from scipy.stats import poisson
    quantum, kp, km = g1_setup()
    kp, km = np.array(kp), np.array(km)
    interior = np.arange(1, 16)
    rate0 = quantum * 4.0 * (kp[8] + km[8])
    t_end = 80 / rate0
    rng = np.random.default_rng(seed)
    depleted = 0
    for _ in range(reps):
        counts = np.zeros(17, dtype=np.int64); counts[8] = n_part
        quanta, t = 4 * n_part, 0.0
        while quanta > 0:
            tot_k = counts[interior] * (kp[interior] + km[interior])
            s_k = tot_k.sum()
            if s_k == 0:
                break
            t += rng.exponential(1 / (quantum * (quanta / n_part) * s_k))
            if t > t_end:
                break
            cum = np.cumsum(tot_k)
            j = interior[int(np.searchsorted(cum, rng.random() * cum[-1], side="right"))]
            if rng.random() < kp[j] / (kp[j] + km[j]):
                counts[j] -= 1; counts[j + 1] += 1; quanta -= 1
            else:
                counts[j] -= 1; counts[j - 1] += 1; quanta += 1
        depleted += quanta == 0
    p_hat = depleted / reps
    print("\nW1 depletion by t3 = %.2f s, N = %d: %d of %d replicas, p = %.5f (SE %.5f)"
          % (t_end, n_part, depleted, reps, p_hat, math.sqrt(p_hat * (1 - p_hat) / reps)))
    for r_e in (1024, 4096):
        lam = r_e * p_hat
        lo = max(k for k in range(0, int(lam) + 1) if poisson.cdf(k, lam) <= 1e-9) if poisson.cdf(0, lam) <= 1e-9 else None
        hi = min(k for k in range(int(lam), int(lam * 10) + 50) if poisson.sf(k - 1, lam) <= 1e-9)
        print("  R_e = %d: expected %.1f depletions; rejected at 1e-9 per tail if <= %s or >= %d"
              % (r_e, lam, "none (zero is not rejected)" if lo is None else lo, hi))
    for r_e in (16384, 32768):
        size_depletion_test(p_hat, r_e, 262144)
    w1_depletion_bound()
    w1_preflight_resolution()
    w1_preflight_coverage()
    w1_preflight_coverage(total_alpha=5e-10)      # first attempt of the error budget (plan section 7)
    exact = w1_exact_master_equation(n_part)
    for r_e in (16384, 32768, 65536):
        size_one_sample_test(exact[-1][3], r_e)


def size_depletion_test(p_dep, r_e, r_ref, factors=(0.19, 2.25), tail=1e-9):
    """Exact conditional two-sample test (superseded design; plan section 11, R15).

    Given the pooled count K, k_e is hypergeometric under H0 (Fisher's exact
    test). The power at each factor averages over both binomial counts, so the
    reference-count variability is included. The first sizing used a binomial
    approximation and overstated the thresholds and the power."""
    from scipy.stats import binom, hypergeom
    m_tot = r_e + r_ref
    cache = {}

    def crit(k_tot):
        if k_tot not in cache:
            dist = hypergeom(m_tot, r_e, k_tot)
            ks = np.arange(0, min(k_tot, r_e) + 1)
            cdf, sf = dist.cdf(ks), dist.sf(ks - 1)
            lo = ks[cdf <= tail].max() if (cdf <= tail).any() else -1
            hi = ks[sf <= tail].min() if (sf <= tail).any() else k_tot + 1
            cache[k_tot] = (int(lo), int(hi))
        return cache[k_tot]

    k_ref_exp = round(p_dep * r_ref)
    lo, hi = crit(k_ref_exp + round(p_dep * r_e))
    powers = []
    for m in factors:
        pe = m * p_dep
        ke = np.arange(0, int(pe * r_e + 10 * math.sqrt(pe * r_e + 1)) + 10)
        sd = math.sqrt(p_dep * r_ref)
        kr = np.arange(max(0, int(p_dep * r_ref - 8 * sd)), int(p_dep * r_ref + 8 * sd) + 1)
        pke, pkr = binom.pmf(ke, r_e, pe), binom.pmf(kr, r_ref, p_dep)
        tot = 0.0
        for b, wb in zip(kr, pkr):
            for a, wa in zip(ke, pke):
                l_, h_ = crit(int(a + b))
                if a <= l_ or a >= h_:
                    tot += wa * wb
        powers.append(tot)
    # Thresholds given the expected reference count (the fourth review's framing):
    # an engine count k is rejected when the hypergeometric tail of k, with the
    # pooled count k + k_ref, is at most `tail`.
    fixed = [k for k in range(0, 4 * round(p_dep * r_e) + 50)
             if hypergeom(m_tot, r_e, k + k_ref_exp).cdf(k) <= tail
             or hypergeom(m_tot, r_e, k + k_ref_exp).sf(k - 1) <= tail]
    centre = p_dep * r_e
    f_lo = max([k for k in fixed if k < centre], default=-1)
    f_hi = min(k for k in fixed if k > centre)
    print("  two-sample exact test R_e = %d, R_ref = %d at p = %.5f: reference count %d, critical engine counts"
          " <= %d or >= %d at the expected pooled count, <= %d or >= %d given the reference count;"
          " unconditional power %s at factors %s"
          % (r_e, r_ref, p_dep, k_ref_exp, lo, hi, f_lo, f_hi, ", ".join("%.4f" % x for x in powers),
             ", ".join(str(m) for m in factors)))


def size_one_sample_test(p_exact, r_e, tail=1e-9, power=0.999):
    """Exact one-sample binomial test against an exactly computed depletion
    probability (plan section 7, FWE22, preferred design at N = 8)."""
    from scipy.stats import binom
    lo = max([k for k in range(0, r_e + 1) if binom.cdf(k, r_e, p_exact) <= tail], default=-1)
    hi = min(k for k in range(0, r_e + 1) if binom.sf(k - 1, r_e, p_exact) <= tail)

    def detect(m):
        pe = m * p_exact
        return (binom.cdf(lo, r_e, pe) if lo >= 0 else 0.0) + binom.sf(hi - 1, r_e, pe)

    down = max([m / 100 for m in range(1, 100) if detect(m / 100) >= power], default=None)
    up = min(m / 100 for m in range(101, 1000) if detect(m / 100) >= power)
    print("  one-sample exact test R_e = %d at p = %.6f (expected %.1f): reject counts <= %d or >= %d;"
          " power >= %.3f against <= %s p or >= %.2f p; P(0 | correct engine) = %.1e"
          % (r_e, p_exact, r_e * p_exact, lo, hi, power, down, up, binom.pmf(0, r_e, p_exact)))


def w1_exact_master_equation(n_part=8, records=None):
    """Exact finite-N law of W1 (plan sections 5.4 and 7): one shared bin, n_part
    particles on the 17-node lattice. A state is the occupation vector; the bin
    energy follows from it (W in quanta a_tot h/N: 4N - sum c_j (j - 8)), so the
    reachable set is finite. Returns exact P(depleted), mean and variance of omega
    at t1..t3, by sparse expm action. Optional records preserve all exact-law
    moments, including the survivor law required for remainder calibration."""
    quantum, kp, km = g1_setup()
    rate0 = quantum * 4.0 * (kp[8] + km[8])
    times = [5 / rate0, 20 / rate0, 80 / rate0]
    start = tuple(n_part if j == 8 else 0 for j in range(17)) + (4 * n_part,)
    index, states, rows, cols, vals = {start: 0}, [start], [], [], []
    todo = [start]
    while todo:
        st = todo.pop()
        k = index[st]
        c, q = st[:17], st[17]
        out = 0.0
        if q > 0:
            om = q / n_part
            for j in range(1, 16):
                if c[j] == 0:
                    continue
                for step, kk in ((+1, kp[j]), (-1, km[j])):
                    cn = list(c); cn[j] -= 1; cn[j + step] += 1
                    t = tuple(cn) + (q - step,)
                    if t not in index:
                        index[t] = len(states); states.append(t); todo.append(t)
                    rate = c[j] * quantum * om * kk
                    rows.append(k); cols.append(index[t]); vals.append(rate); out += rate
        rows.append(k); cols.append(k); vals.append(-out)
    n = len(states)
    gen = csr_matrix((vals, (rows, cols)), shape=(n, n)).T.tocsr()
    omega = np.array([st[17] / n_part for st in states])
    p0 = np.zeros(n); p0[0] = 1.0
    print("\nW1 exact master equation, N = %d: %d reachable occupation states" % (n_part, n))
    out = []
    prev_t, vec = 0.0, p0
    for t in times:
        vec = expm_multiply(gen * (t - prev_t), vec)
        prev_t = t
        mean = float(vec @ omega)
        var = float(vec @ omega**2) - mean**2
        mu4 = float(vec @ (omega - mean)**4)
        dep = float(vec[omega == 0].sum())
        surv = omega > 0
        ps = float(vec[surv].sum())
        mu_s = float(vec[surv] @ omega[surv]) / ps
        v_s = float(vec[surv] @ (omega[surv] - mu_s)**2) / ps
        out.append((t, mean, var, dep))
        if records is not None:
            records.append(dict(particles=n_part, states=n, time_s=t, mean=mean,
                                variance=var, fourth_central=mu4, depletion=dep,
                                survivor_mean=mu_s, survivor_variance=v_s,
                                total_probability=float(vec.sum())))
        print("  t = %.2f s: E[omega] = %.8f, N Var(omega) = %.6f, mu_4 = %.6f, P(depleted) = %.6e, total probability %.15f"
              % (t, mean, n_part * var, mu4, dep, vec.sum()))
        # Atom decomposition (fifth review): relative to the survivors' (mu_s, N v_s),
        # the atom shifts the mean by -p mu_s and N Var by N p [(1-p) mu_s^2 - v_s].
        print("    survivors: mu_s = %.8f, v_s = %.6f; atom shifts: mean %.6e, N Var %.6e"
              % (mu_s, v_s, -dep * mu_s, n_part * dep * ((1 - dep) * mu_s**2 - v_s)))
    return out


def w1_depletion_bound(sizes=(8, 32, 128)):
    """Rigorous, sample-free upper bound on the W1 depletion probability (plan
    section 7, FWE22; fifth review). Every W1 jump rate is c_j quantum omega k_j,
    with omega >= 0. If exp(theta) <= km_j/kp_j at every interior node, the
    generator applied to V = exp(theta S) (S = sum of displacements; depletion
    is S = 4N) is <= 0 for every omega, so V(X) is a supermartingale and, by
    optional stopping, P(depletion at any time) <= exp(-4 N theta*)."""
    quantum, kp, km = g1_setup()
    theta = min(mp.log(km[j] / kp[j]) for j in range(1, 16))
    print("\nW1 depletion bound: theta* = min_j ln(km_j/kp_j) = %s" % mp.nstr(theta, 8))
    bounds = {}
    for n in sizes:
        bounds[n] = mp.e ** (-4 * n * theta)
        print("  N = %3d: p_N(t) <= %s for every t; support allowances (omega_max = 12):"
              " mean %s, N Var %s" % (n, mp.nstr(bounds[n], 6), mp.nstr(12 * bounds[n], 6),
                                       mp.nstr(n * 144 * bounds[n], 6)))
    return bounds


def w1_preflight_resolution(r_ref=65536, factor=128, total_alpha=1e-9, n_bounds=12):
    """FWE22 target-size preflight sizing (plan section 7; sixth and seventh reviews).

    The scoring allowance is A = A_model + delta with delta = SE_ref, predeclared.
    The preflight must show a simultaneous upper confidence bound on every
    absolute discrepancy inside A: |D_hat| + z_s SE_pre <= A for the 12 bounds
    (N = 32, 128; three times; mean and N Var), Bonferroni at total_alpha
    two-sided. With |D_true| <= A_model the bound can fail only if the
    preflight's noise exceeds delta - z_s SE_pre. Planning resolution at t3 uses
    Sigma_ww = 58.448486 and the leading 1/N mean correction extrapolated from
    the exact N = 8 law, c ~ 8 (E_8[omega] - omega_MF), for sizing only."""
    from scipy.stats import norm
    z_s = norm.isf(total_alpha / n_bounds / 2)
    print("\nFWE22 preflight sizing under a normal approximation (seventh revision, superseded by"
          " w1_preflight_coverage): z_s = %.4f (%d simultaneous bounds, total %.0e)" % (z_s, n_bounds, total_alpha))
    for f_ in (64, 100, factor, 256):
        ratio = 1 / math.sqrt(f_)                         # SE_pre / SE_ref
        slack = 1 - z_s * ratio                           # (delta - z_s SE_pre) / SE_ref
        p_fail = n_bounds * 2 * norm.sf(slack / ratio) if slack > 0 else 1.0
        print("  R_pre = %3d R_ref: SE_pre = %.4f SE_ref; z_s SE_pre = %.3f SE_ref;"
              " P(a correct remainder model fails the preflight) <= %.1e" % (f_, ratio, z_s * ratio, p_fail))
    sigma_ww, omega_mf, mean8 = 58.448486, 6.96079373, 6.78928384
    c = 8 * (mean8 - omega_mf)
    print("  resolution at t3 (planning): c ~ %.4f" % c)
    for n, f_now in ((32, 256), (128, 512)):
        sd = math.sqrt(sigma_ww / n)
        se_ref, se_pre = sd / math.sqrt(r_ref), sd / math.sqrt(f_now * r_ref)
        print("  N = %3d: |c|/N = %.5f; 6 SE_ref (R = %d) = %.5f; 6 SE_pre at the current size"
              " (R = %d R_ref = %d) = %.5f" % (n, abs(c) / n, r_ref, 6 * se_ref, f_now, f_now * r_ref, 6 * se_pre))


def w1_preflight_coverage(r_ref=65536, total_alpha=1e-9, n_bounds=12, slack_se=4.0):
    """FWE22 preflight coverage without a normal approximation (plan section 7;
    eighth and ninth reviews). Empirical Bernstein (Maurer and Pontil 2009,
    Theorem 4) on omega's almost-sure support [0, 12].

    Tail allocation: each of the six checkpoints carries a mean event and a
    squared-deviation event; each of the 12 events gets total_alpha/12, split
    two-sided, so L = ln(2/delta) with delta = total_alpha/24, L = ln(48/alpha).
      mean:      w_m = sqrt(2 s^2 L/R) + 7*12 L/(3(R-1));
      variance:  target sigma^2, statistic s^2 = sum (omega_i - mean)^2/(R-1).
                 With m2(c) = sum (omega_i - c)^2/R, m2(mu) = m2(mean) +
                 (mean - mu)^2 and m2(mean) = (R-1) s^2/R. Empirical Bernstein on
                 Z_i = (omega_i - mu)^2 in [0, b(mu)], b(c) = max(c, 12 - c)^2:
                 w_v = sqrt(2 V_Z L/R) + 7 b L/(3(R-1)) + w_m^2 + s^2/R.
                 At the gate V_Z and b are the maxima over the endpoints of the
                 mean's confidence interval (both convex in c). For sizing only,
                 V_Z is approximated by mu_4 - sigma^4 with planning moments
                 (sigma^2 = Sigma_LNA/N, mu_4 = 3 sigma^4).
    For each checkpoint, the smallest R_pre = F R_ref for which
    w_j + slack_se SE_pre,j <= delta_j = SE_ref,j, against the normal estimate."""
    from scipy.stats import norm
    lna = {181.55: (4.28025267, 5.867880), 726.20: (5.18294270, 28.228221), 2904.80: (6.96079373, 58.448486)}
    big_l = math.log(4 * n_bounds / total_alpha)
    z_s = norm.isf(total_alpha / n_bounds / 2)
    print("\nFWE22 preflight coverage (distribution-free), L = ln(48/alpha) = %.3f; normal z_s = %.4f" % (big_l, z_s))

    def need(width_fn, se_ref_fn, se_unit_fn):
        for f_ in [2**k for k in range(4, 16)]:
            r = f_ * r_ref
            if width_fn(r) + slack_se * se_unit_fn(r) <= se_ref_fn():
                return f_
        return None

    for n in (32, 128):
        for t, (mu, sig) in lna.items():
            var = sig / n
            var_y = 2 * var**2
            b_y = max(mu, 12 - mu)**2
            se_ref_m = math.sqrt(var / r_ref)
            se_ref_v = math.sqrt(var_y / r_ref)
            w_m = lambda r: math.sqrt(2 * var * big_l / r) + 7 * 12 * big_l / (3 * (r - 1))
            w_v = lambda r: (math.sqrt(2 * var_y * big_l / r) + 7 * b_y * big_l / (3 * (r - 1))
                             + w_m(r)**2 + var / r)               # + mean substitution + 1/R normalisation
            f_m = need(w_m, lambda: se_ref_m, lambda r: math.sqrt(var / r))
            f_v = need(w_v, lambda: se_ref_v, lambda r: math.sqrt(var_y / r))
            f_m_norm = need(lambda r: z_s * math.sqrt(var / r), lambda: se_ref_m, lambda r: math.sqrt(var / r))
            f_v_norm = need(lambda r: z_s * math.sqrt(var_y / r), lambda: se_ref_v, lambda r: math.sqrt(var_y / r))
            print("  N = %3d, t = %7.2f s: mean needs F = %s (normal %s); N Var needs F = %s (normal %s)"
                  % (n, t, f_m, f_m_norm, f_v if f_v else "> 2^15", f_v_norm))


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
    # Why G2 cannot serve (plan section 5.3): with G2's cutoff 16 max(k*), where
    # k* = |q| B Gamma/p' is the resonance at |zeta| = 1, the minus gap is wider.
    g2_hi = 16 * max(k0.values())
    print("\nF-gap: with G2's cutoff 16 max(k*), the minus gap half-width at zeta_+ = 0 is %s"
          % mp.nstr(GAM * Q_P * B0 / x.orbit(-1)[1] / g2_hi, 6))
    print("F-gap: at zeta_+ = 0, zeta_- = %s (minus gap edge %s; plus gap %s)"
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


def run_fedge():
    """F-edge (plan section 5.5): two plus-branch k bins sharing an edge at
    zeta_+ = 1/4 of the source's plus orbit, one minus-branch bin. Checks the
    transmission-stencil moments (FWE17) and the weak mark that another
    particle's debit creates at the edge (FWE23)."""
    h = mp.mpf(1) / 32
    p0 = source_particle()
    k0 = {s_: GAM * Q_P * B0 / p0.orbit(s_)[1] for s_ in (+1, -1)}
    k_lo, k_e, k_hi = min(k0.values()) / 2, 4 * k0[+1], 64 * max(k0.values())
    a0_up = mp.pi * MU0 * Q_P**2 / (VOL * (k_e - k_lo))     # bin [k_lo, k_e]: zeta_+ in [1/4, 1]
    a0_low = mp.pi * MU0 * Q_P**2 / (VOL * (k_hi - k_e))    # bin [k_e, k_hi]: zeta_+ in [1/64, 1/4]
    b_state = p0.after(+1, mp.mpf(1) / 4 - p0.orbit(+1)[2])  # B exactly at the plus edge
    a_state = b_state.after(+1, -h)                          # A one step below, same plus orbit
    e_w, p_w, z = b_state.orbit(+1)
    a_p = WEIGHT * GAM * V_A * p_w / 2
    jac = GAM**2 * p_w * (e_w + V_A * p_w * z) / C_L**2
    w_up = 8 * a_p * h
    w_low = 2 * a_p * h
    beta = fprime(z) / f(z)
    d_up, d_low = w_up * a0_up * f(z) / jac, w_low * a0_low * f(z) / jac
    qp = d_up * (2 + beta * h) / (h * 2 * h)
    qm = d_low * (2 - beta * h) / (h * 2 * h)
    m1, m2 = qp * h - qm * h, qp * h**2 + qm * h**2
    print("\nF-edge: plus edge at zeta_+ = %s (k_e = 4 k*_+); minus orbit edge at zeta_- = %s"
          % (mp.nstr(z, 10), mp.nstr(GAM * Q_P * B0 / b_state.orbit(-1)[1] / k_e, 10)))
    print("  B at the edge, W_up = 8 quanta, W_low = 2 quanta: D_+ = %s, D_- = %s, beta = %s"
          % (mp.nstr(d_up, 10), mp.nstr(d_low, 10), mp.nstr(beta, 10)))
    print("  edge rates q_+ = %s, q_- = %s 1/s; M1 = %s (b_+ = %s), M2 = %s; plasma-frame sum q dp_par = %s"
          % (mp.nstr(qp, 10), mp.nstr(qm, 10), mp.nstr(m1, 10), mp.nstr(beta * d_up, 10), mp.nstr(m2, 10),
             mp.nstr(GAM * p_w * m1, 10)))
    rho = mp.mpf("1e-26")
    # Fourth-review correction: A must not land on B's pitch (it would hit the weak
    # mark itself, first). A starts two steps below the edge and lands on a
    # validation-only plus-branch stop one step below the edge, so its plus branch
    # is Absorbing and only its minus branch is re-prepared.
    a_state = b_state.after(+1, -2 * h)
    a_stop = b_state.after(+1, -h)
    print("  weak mark: W_low = a h + rho, rho = 1e-26 J; A at zeta_+ = %s drains a h onto its plus stop at %s,"
          " leaving rho" % (mp.nstr(a_state.orbit(+1)[2], 10), mp.nstr(a_stop.orbit(+1)[2], 10)))
    # Shared minus bins, in units of B's minus quantum a_-(B) h: 8 quanta above the
    # minus edge and 2 below (the fourth review's fixture completion: A's minus
    # pitch lies below the minus edge before its event and above it after).
    q_m = abs(WEIGHT * GAM * (-V_A) * b_state.orbit(-1)[1] / 2) * h
    w_m = {"upper": 8 * q_m, "lower": 2 * q_m}

    def minus_rates(st):
        """A3 moment-matched minus rates with the actual step lengths (A3 plan 4.3):
        q_+ = (2D + b h_-)/[h_+ (h_+ + h_-)], q_- = (2D - b h_+)/[h_- (h_+ + h_-)].
        A step toward the minus edge closer than h lands exactly on it."""
        e_m, p_m, z_m = st.orbit(-1)
        edge = GAM * Q_P * B0 / p_m / k_e
        side = "upper" if z_m > edge else "lower"
        jac_m = GAM**2 * p_m * (e_m - V_A * p_m * z_m) / C_L**2
        a0_m_ = a0_up if side == "upper" else a0_low
        d_m = w_m[side] * a0_m_ * f(z_m) / jac_m
        b_m = d_m * fprime(z_m) / f(z_m)
        h_up = min(h, edge - z_m) if side == "lower" else h
        h_dn = min(h, z_m - edge) if side == "upper" else h
        qp_m = (2 * d_m + b_m * h_dn) / (h_up * (h_up + h_dn))
        qm_m = (2 * d_m - b_m * h_up) / (h_dn * (h_up + h_dn))
        return z_m, edge, side, h_up / h, h_dn / h, qp_m, qm_m

    for label, st in (("A before its event", a_state), ("A after its event (plus branch stopped)", a_stop)):
        z_m, edge, side, hu, hd, qp_m, qm_m = minus_rates(st)
        print("  %s: zeta_- = %s, %s minus bin (minus edge %s), steps h_+ = %s h, h_- = %s h;"
              " minus rates %s and %s 1/s" % (label, mp.nstr(z_m, 10), side, mp.nstr(edge, 10), mp.nstr(hu, 6),
                                              mp.nstr(hd, 6), mp.nstr(qp_m, 6), mp.nstr(qm_m, 6)))
    d_low_after = rho * a0_low * f(z) / jac
    qm_after = d_low_after * (2 - beta * h) / (2 * h * h)
    # The four arrays share the k edges, so the minus branch also has two bins; B's
    # minus pitch lies above the minus edge, in the bin [k_lo, k_e] (8 quanta).
    zm_b = b_state.orbit(-1)[2]
    edge_m = GAM * Q_P * B0 / b_state.orbit(-1)[1] / k_e
    qm_b_minus = sum(minus_rates(b_state)[5:7])
    print("  B's minus pitch %s is %s the minus edge %s" % (mp.nstr(zm_b, 10), "above" if zm_b > edge_m else "below",
                                                          mp.nstr(edge_m, 10)))
    total = qp + qm_after + qm_b_minus
    print("  B after A's event: plus-side minus mark q_- = %s 1/s of total %s 1/s -> probability %s (grid step 2^-53 = %s)"
          % (mp.nstr(qm_after, 6), mp.nstr(total, 6), mp.nstr(qm_after / total, 6), mp.nstr(mp.mpf(2) ** -53, 6)))


def run_fedge_commit():
    """FWE21 committing variant of F-edge (plan section 5.5; sixth review).

    Same geometry as run_fedge, but the lower plus bin holds two quanta, so A's
    step onto its plus stop leaves one quantum and B's re-rating succeeds. The
    frozen forced sequence is
      E1  A, (+, +): A lands on its plus stop; the event commits;
      E2  A fires with a drawn mark: its plus marks are zero, so it is a minus
          event, either (-, +) or (-, -), and both outcomes are listed;
      E3  B, (+, -): B steps into the lower plus bin; A, whose plus branch is
          stopped, is not re-rated.
    Every rate uses the A3 stencil with the actual step lengths."""
    h = mp.mpf(1) / 32
    p0 = source_particle()
    k0 = {s_: GAM * Q_P * B0 / p0.orbit(s_)[1] for s_ in (+1, -1)}
    k_lo, k_e, k_hi = min(k0.values()) / 2, 4 * k0[+1], 64 * max(k0.values())
    a0 = {"upper": mp.pi * MU0 * Q_P**2 / (VOL * (k_e - k_lo)),
          "lower": mp.pi * MU0 * Q_P**2 / (VOL * (k_hi - k_e))}
    b0 = p0.after(+1, mp.mpf(1) / 4 - p0.orbit(+1)[2])
    a_p = WEIGHT * GAM * V_A * b0.orbit(+1)[1] / 2                      # plus quantum / h
    q_m = abs(WEIGHT * GAM * (-V_A) * b0.orbit(-1)[1] / 2) * h          # B's minus quantum
    bins = {+1: {"upper": 8 * a_p * h, "lower": 2 * a_p * h},
            -1: {"upper": 8 * q_m, "lower": 2 * q_m}}

    def coeffs(st, sigma, side, z):
        e_w, p_w, _ = st.orbit(sigma)
        jac = GAM**2 * p_w * (e_w + sigma * V_A * p_w * z) / C_L**2
        d = bins[sigma][side] * a0[side] * f(z) / jac
        return d, d * fprime(z) / f(z)

    def rates(st, sigma, stop=None):
        """(q_up, q_down, h_up, h_down) for branch sigma, or None if stopped."""
        _, p_w, z = st.orbit(sigma)
        edge = GAM * Q_P * B0 / p_w / k_e                               # canonical edge on this orbit
        if abs(z - edge) < mp.mpf(10) ** -25:                          # edge stencil (A3 rule 4.1)
            hu = h if stop is None or stop - z > h else stop - z
            hd = h
            dp, bp = coeffs(st, sigma, "upper", z)
            dm, bm = coeffs(st, sigma, "lower", z)
            return ((2 * dp + bp * hd) / (hu * (hu + hd)), (2 * dm - bm * hu) / (hd * (hu + hd)), hu, hd)
        side = "upper" if z > edge else "lower"
        hu = min(h, edge - z) if side == "lower" else h
        hd = min(h, z - edge) if side == "upper" else h
        if stop is not None and stop > z:
            hu = min(hu, stop - z)
        d, b = coeffs(st, sigma, side, z)
        return ((2 * d + b * hd) / (hu * (hu + hd)), (2 * d - b * hu) / (hd * (hu + hd)), hu, hd)

    def report(label, st, stopped_plus=False, stop=None):
        plus = None if stopped_plus else rates(st, +1, stop)
        minus = rates(st, -1)
        marks = ([plus[1], plus[0]] if plus else [mp.mpf(0), mp.mpf(0)]) + [minus[1], minus[0]]
        total = sum(marks)
        pos = [m for m in marks if m > 0]
        print("  %s: zeta_+ = %s%s, zeta_- = %s; marks (+,-), (+,+), (-,-), (-,+) = %s 1/s;"
              " Q = %s 1/s; smallest positive mark probability %s"
              % (label, mp.nstr(st.orbit(+1)[2], 10), " (plus branch stopped)" if stopped_plus else "",
                 mp.nstr(st.orbit(-1)[2], 10), ", ".join(mp.nstr(m, 6) for m in marks),
                 mp.nstr(total, 7), mp.nstr(min(pos) / total, 6)))
        return minus

    a_start = b0.after(+1, -2 * h)
    a_stop_z = b0.after(+1, -h).orbit(+1)[2]
    print("\nF-edge committing variant (FWE21): lower plus bin 2 quanta, A's stop at zeta_+ = %s"
          % mp.nstr(a_stop_z, 10))
    report("A before E1", a_start, stop=a_stop_z)
    b_minus = report("B before E1", b0)
    # FWE20 full-mark identity: intervals where the D6 order and a within-branch
    # swap select different directions (plan section 7, FWE20).
    b_plus = rates(b0, +1)
    q_b = [b_plus[1], b_plus[0], b_minus[1], b_minus[0]]          # D6 order (+,-), (+,+), (-,-), (-,+)
    tot = sum(q_b)
    c2 = (q_b[0] + q_b[1]) / tot
    print("  FWE20 full-mark intervals: plus pair [0, %s), minus pair [%s, %s)"
          % (mp.nstr(min(q_b[0], q_b[1]) / tot, 8), mp.nstr(c2, 8), mp.nstr(c2 + min(q_b[2], q_b[3]) / tot, 8)))
    # E1: A (+, +) onto its stop; the lower plus bin loses one quantum.
    a1 = b0.after(+1, -h)
    bins[+1]["lower"] -= a_p * h
    print("  E1: lower plus bin %s quanta after A's debit" % mp.nstr(bins[+1]["lower"] / (a_p * h), 6))
    minus_a1 = report("A after E1", a1, stopped_plus=True)
    report("B after E1 (re-rated)", b0)
    # E2: A's minus event, both outcomes. The minus step debits the upper minus bin.
    a_m = WEIGHT * GAM * (-V_A) * a1.orbit(-1)[1] / 2
    for mark, dz in (("(-, +)", minus_a1[2]), ("(-, -)", -minus_a1[3])):
        saved = dict(bins[-1])
        bins[-1]["upper"] -= a_m * dz
        a2 = a1.after(-1, dz)
        print("  E2 %s: dzeta_- = %s h; upper minus bin %s minus quanta; A's rebuilt plus pitch %s"
              % (mark, mp.nstr(dz / h, 6), mp.nstr(bins[-1]["upper"] / q_m, 8), mp.nstr(a2.orbit(+1)[2], 10)))
        report("A after E2 %s" % mark, a2, stopped_plus=True)
        report("B after E2 %s (re-rated: upper minus bin)" % mark, b0)
        # E3: B (+, -) into the lower plus bin; A is not re-rated.
        b3 = b0.after(+1, -h)
        lower_before = bins[+1]["lower"]
        bins[+1]["lower"] += a_p * h
        print("  E3 after E2 %s: lower plus bin %s -> %s quanta; A not in the plus dependency sets"
              % (mark, mp.nstr(lower_before / (a_p * h), 6), mp.nstr(bins[+1]["lower"] / (a_p * h), 6)))
        report("B after E3", b3)
        bins[+1]["lower"] = lower_before
        bins[-1] = saved


def run_fulp(scale=14):
    """F-ulp (plan section 5.6; eighth review): a genuine re-rating whose total
    rate is bitwise unchanged. The first F-ulp (a sub-ULP debit) is invalid: the
    A3 magnetic audit rejects a transfer that leaves the stored binary64 energy
    unchanged (sep_finite_wave_jump.cpp, AuditOneBinMagneticTransfer).

    k = q B gamma / p_w(plus, source) and k_res = k/zeta on each orbit. Edges
    {k, 1.96 k, 8 k}. Plus bin [1.96 k, 8 k] holds W_p = 2^-10 W0 (W0 = 8 a h of
    G1), shared by A (zeta_+ = 0.375) and C (zeta_+ = 0.5). C's minus bin
    [k, 1.96 k] holds 2^scale W_p; A's minus pitch lies in the empty minus bin,
    so A's minus branch is inactive. A has weight 2^-56 w, so its debit is
    2^-49 of W_p: visible in binary64. C's plus marks change by that fraction,
    but they are about 2^-14 of Q_C, so Q_C changes far below half an ULP."""
    h = mp.mpf(1) / 32
    p0 = source_particle()
    k = GAM * Q_P * B0 / p0.orbit(+1)[1]
    edges = [k, mp.mpf("1.96") * k, 8 * k]
    a_g1 = WEIGHT * GAM * V_A * p0.orbit(+1)[1] / 2
    w0 = 8 * a_g1 * h
    w_p = w0 / 2**10
    energy = {+1: [0, w_p], -1: [2**scale * w_p, 0]}

    def a0(i):
        return mp.pi * MU0 * Q_P**2 / (VOL * (edges[i + 1] - edges[i]))

    def rates(st, sigma):
        e_w, p_w, z = st.orbit(sigma)
        kr = GAM * Q_P * B0 / (p_w * z)
        i = 0 if kr < edges[1] else 1
        if energy[sigma][i] == 0:
            return None                                    # inactive: empty band
        z_hi = GAM * Q_P * B0 / (p_w * edges[i])           # zeta at the bin's lower k edge
        z_lo = GAM * Q_P * B0 / (p_w * edges[i + 1])
        z_hi, z_lo = min(z_hi, mp.mpf(3) / 4), max(z_lo, mp.mpf(1) / 4)   # lattice stops
        hu, hd = min(h, z_hi - z), min(h, z - z_lo)
        jac = GAM**2 * p_w * (e_w + sigma * V_A * p_w * z) / C_L**2
        d = energy[sigma][i] * a0(i) * f(z) / jac
        b = d * fprime(z) / f(z)
        return ((2 * d + b * hd) / (hu * (hu + hd)), (2 * d - b * hu) / (hd * (hu + hd)), kr / k, hu / h, hd / h)

    a_state = p0.after(+1, mp.mpf("0.375") - p0.orbit(+1)[2])
    c_state = p0.after(+1, mp.mpf("0.5") - p0.orbit(+1)[2])
    a_w = WEIGHT / mp.mpf(2) ** 56
    a_after = a_state.after(+1, h)
    debit = a_w * GAM * V_A * p0.orbit(+1)[1] / 2 * h
    print("\nF-ulp (scale %d): W0 = %s J, W_p = %s J; A's debit %s J = 2^%s of W_p (binary64 visible: %s)"
          % (scale, mp.nstr(w0, 10), mp.nstr(w_p, 10), mp.nstr(debit, 6), mp.nstr(mp.log(debit / w_p, 2), 6),
             float(w_p - debit) != float(w_p)))
    for lab, st in (("A before", a_state), ("A after its (+, +) step", a_after)):
        pr, mr = rates(st, +1), rates(st, -1)
        print("  %s: plus k/k = %s, minus %s" % (lab, mp.nstr(pr[2], 6),
              "inactive (k/k = %s, empty band)" % mp.nstr(GAM * Q_P * B0 / (st.orbit(-1)[1] * st.orbit(-1)[2]) / k, 6)
              if mr is None else "ACTIVE"))
    before_plus = rates(c_state, +1)
    minus = rates(c_state, -1)
    energy[+1][1] = w_p - debit
    after_plus = rates(c_state, +1)
    q0 = float(before_plus[0]) + float(before_plus[1]) + float(minus[0]) + float(minus[1])
    q1 = float(after_plus[0]) + float(after_plus[1]) + float(minus[0]) + float(minus[1])
    marks = [after_plus[1], after_plus[0], minus[1], minus[0]]
    total = sum(marks)
    import numpy as _np
    print("  C: plus k/k = %s (steps h_+ = %s h, h_- = %s h), minus k/k = %s (steps %s h, %s h)"
          % (mp.nstr(before_plus[2], 6), mp.nstr(before_plus[3], 4), mp.nstr(before_plus[4], 4),
             mp.nstr(minus[2], 6), mp.nstr(minus[3], 4), mp.nstr(minus[4], 4)))
    print("  C's plus marks change by %s 1/s; Q_C = %s 1/s, half an ULP = %s; binary64 Q_C before == after: %s;"
          " weakest mark probability %s"
          % (mp.nstr(before_plus[0] + before_plus[1] - after_plus[0] - after_plus[1], 6), mp.nstr(total, 10),
             mp.nstr(_np.spacing(q0) / 2, 4), q0 == q1, mp.nstr(min(marks) / total, 6)))


def run_root_interval():
    """Root-interval rule (plan section 2.5; tenth review). With e_B > 0 the true
    budget lies in [B - e_B, B + e_B], so the root distance does too, divided by
    abs(a). A certain ordering (R < -e_B) can still leave two stored binary64
    pitches. The FWE18 cases: an ambiguous case (Unresolved), and two companions
    inside one rounding cell that commit (eleventh review). In the first the
    stored pitch rounds down, before the exact root; in the mirrored one it rounds
    up, past the exact root, which A3's depletion contract allows. In both, the
    interval's worst-case energy discrepancy is the depletion-roundoff term."""
    import numpy as _np
    a = mp.mpf("6.652924801991912e-9")                 # abs(a) of the A2/A3 source orbit [J]
    z0, h = mp.mpf("0.5"), mp.mpf(1) / 32
    e_b = a * mp.mpf(2) ** -60
    print("\nRoot interval (FWE18): zeta = 0.5, step +h, abs(a) = %s J, e_B = %s J" % (mp.nstr(a, 16), mp.nstr(e_b, 6)))
    for label, extra in (("ambiguous", mp.mpf(2) ** -54), ("companion", mp.mpf(2) ** -56),
                         ("mirrored companion", -mp.mpf(2) ** -56)):
        b = a * (mp.mpf(1) / 64 + extra)
        r_res = b - a * h
        ends = [float(mp.nstr(z0 + (b + sgn * e_b) / a, 40)) for sgn in (-1, +1)]
        same = ends[0] == ends[1]
        line = ("  %s: B = abs(a) (1/64 %s 2^%d); R = %s J (< -e_B: %s); ends round to %r and %r -> %s"
                % (label, "+" if extra > 0 else "-", int(mp.log(abs(extra), 2)), mp.nstr(r_res, 6),
                   r_res < -e_b, ends[0], ends[1],
                   "commit" if same else "Unresolved (adjacent: %s)" % (_np.nextafter(ends[0], 1) == ends[1])))
        if same:
            stored = mp.mpf(ends[0])
            worst = max(abs(a * (stored - z0) - (b + sgn * e_b)) for sgn in (-1, +1))
            side = "past" if stored - z0 > b / a else "before"
            line += ("; stored pitch lies %s the exact root; depletion-roundoff term (worst case) %s J"
                     % (side, mp.nstr(worst, 6)))
        print(line)


def run_fgap_forced():
    """F-gap forced trajectory through both helicities: S0 (right-handed) -> S1
    (plus branch inactive) -> S2 (left-handed), two forced minus events."""
    h = mp.mpf(1) / 32
    p0 = source_particle()
    k0 = {s_: GAM * Q_P * B0 / p0.orbit(s_)[1] for s_ in (+1, -1)}
    k_hi = 64 * max(k0.values())

    def gap(part, sig):
        return GAM * Q_P * B0 / part.orbit(sig)[1] / k_hi

    x = p0.after(+1, -p0.orbit(+1)[2])
    s0 = x.after(-1, h)
    s1 = s0.after(-1, -h)
    e1 = gap(s1, -1)
    z1 = s1.orbit(-1)[2]
    s2 = s1.after(-1, max(-h, e1 - z1))
    print("\nF-gap forced crossing (two minus events):")
    for name, st in (("S0", s0), ("S1", s1), ("S2", s2)):
        zp, zm = st.orbit(+1)[2], st.orbit(-1)[2]
        act = ("right-handed" if zp > 0 else "left-handed") if abs(zp) > gap(st, +1) else "inactive"
        print("  %s: zeta_+ = %s (plus %s), zeta_- = %s" % (name, mp.nstr(zp, 12), act, mp.nstr(zm, 12)))
    print("  second step truncated at the minus gap edge: %s" % (e1 - z1 > -h))


if __name__ == "__main__":
    run_fgap()
    run_fgap_forced()
    run_fedge()
    run_fedge_commit()
    run_fulp()
    run_root_interval()
    run_w1_depletion()
    run_g1()
    g1_three_particles()
    run_trees()
    run_w1()
