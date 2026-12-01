"""Planning references for phase A5 of SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md.

Independent of every srcSEP source. It is written only from
FINITE_WAVE_ENERGY_COLLISION_DESIGN.md (sections 2, 4, 5, 6), the parent plan
(section 3.3 fixture) and the draft A5_CONTINUUM_CHRONOLOGY_PLAN.md
(sections 2-5 and 12). It does not import, include, call or parse any srcSEP code,
header, frozen table or test output. Every printed number is a planning
prediction; task A5.9 of the plan freezes the gates.

Sections (each prints a block headed "== <name> =="):

  S0  fixture constants: the A2 orbit source and its derived scales. Three
      published A2/A4 values are re-derived as a consistency check of this
      independent implementation (it reads none of their sources).
  S1  the one-branch phase-population finite-volume (FV) reference with a
      frozen wave bin: exact node scale (hit probability) on uniform and
      nonuniform meshes, and the fixed-W mean exit time with its observed
      order.
  S2  "W1-continuum": the A4 W1 shared-bin fixture (one branch, one bin,
      absorbing stops) in the mean-field limit. The moment-matched lattice
      mean field of the jump generator at h = 1/32 ... 1/256 and the FV
      reference at h = 1/32 ... 1/1024, both converging to the continuum.
  S3  "E1-continuum": the same with two shared bins and a populated k edge
      at pitch 5/8, using the A3 one-sided edge rates on the lattice and
      nodes on the edge in the FV.
  S4  boundary supply and outer splitting on the W1 lattice mean field:
      collision plus the fixed-reservoir relaxation of the wave bin, Lie and
      Strang splitting with the exact relaxation map and Strang with the
      first-order donor-cell map, against the unsplit system.
  S5  two branches in the common chart (C+, C-): exact phase measure, the
      2-D FV reference with a frozen spectrum (second-order Fermi energy
      diffusion) against an independent quadrature of the continuum
      generator, and (S5b) with both branch bins evolving: the mean-field
      target of two-branch weight convergence, with the exact energy and
      canonical-pseudomomentum identities of the semidiscrete system.
  S5W the rejected wall-touching variant of F2 (larger spread and horizon),
      which shows the first-order wall error of the two-dimensional R.
  S6  G4: the exact law of the declared Strang chronology for one particle
      with both branches under perpendicular expansion (event trees between
      cuts, exact material and compression maps at cuts), the stale-rate
      control K8, the exact binomial false-FAIL rates of the FWE27 class
      checks and the n = 0 class deviations of K10 and K14.

Sections added for the independent review of 2026-11-29 (plan section 12):

  S5I the two-dimensional R for FWE24: operator structure (I4),
      uniformization at frozen W, the negative excursions of explicit
      integrators, and the wall effect at T and 2T.
  S6P G4-2: the exact law and the splitting orders of the Strang chronology
      for two particles sharing both bins.
  S7  FWE26 power: a frozen-bin Monte Carlo of the F2 one-particle law at
      h = 1/256, replica sizing from a minimum detectable effect, the
      four-size reference-qualification algebra and the allowance A_h.
      S7 needs the S5b results, so it runs S5 first; A_h also needs S2.
  S8  FWE30 pilot: fixture P1 in the linear limit with common random
      numbers; resolution of the splitting order and the fixed-K law sizing.
  S9  planning magnitudes of the A5.12 mutants and controls, and the error
      of the zero-scattering mover step. Its K12 line needs S4.

Added for independent review 2 (plan section 12): in S5I, the chart-edge
mass and the domain effect at T and 2T; in S7, depletion reachability and
its normal-tail estimates at N = 8 and 16, the held-out-N identity
X_2' - X_2 = (1/45)(m_16 - P(16)), and the qualification repeat at
h = 1/128 with A_h(1/128) and its cost.

Added for independent review 3 (plan section 12):

  S6D G4-D: the exact law of the Strang chronology for one particle whose
      branch bins hold 1.5 quanta, so that draining targets are shortened to
      the depletion root and bins empty. It is the exact fixture of the A5.7
      simulator's depletion fallback; the cached-rate mutant (rates per unit
      bin energy on the full geometry) is its negative control.
  S7  the counterexample showing that a passing held-out-N remainder check
      bounds no remainder (a c4 term that cancels it exactly).

Added for independent review 5 (plan section 12):

  S5  the initial law as the Gaussian conditioned on the common support,
      with the discrete weight the conditioning removes.
  S5b the evolving-bin continuum value of Delta Var(E) at T and 2T, with its
      mesh errors: the third scored mean of FWE26.
  S6, S6P  the scored statistic of FWE27, the truncated moments E[Y] and
      E[Y^2] of Y = W 1(n <= d) with their standard errors; the conditional
      mean is kept as a diagnostic. The splitting distance now includes the
      overflow class. A depth-2 example shows the wrong-denominator error.
  S7  FWE26 sizing over every scored observable at both T and 2T, with each
      mean's own evolving-bin 2T change as its effect scale, integer replica
      counts and the achieved MDE/SE of every check.
  SX1 the two-cell migration fixture X1: bin histories under the donor
      step, signed face fluxes, the migrants' source and destination rates,
      the residual clock and the K16 error.

Changed for independent review 6 (plan section 12):

  SX1 the per-cell wave receipts in joules (the two branches are normalised
      by different bin energies, so they are converted before they are
      added), and separate residuals for an omitted and a reversed
      shared-face receipt.
  S6D the depletion limit of the draining rate with its drift term,
      d|a|(2/h +- beta), checked against the evaluator from positive energy
      on each branch and at exactly zero energy.
  S6, S6P, S6D  the sum of exact class tails is labelled a Bonferroni upper
      bound on the family-wise rate.

Changed for independent review 7 (plan section 12):

  the planning generator maps 64 bits to the open interval (0, 1) with an
      exactly representable value, (k + 1/2) 2^-52 from the top 52 bits. The
      earlier 53-bit mapping could return exactly 1.0 and a zero optical
      depth. Two endpoint cases and the offending key are checked on every
      run, after S0. S7 and S8, the sections that draw from it, were
      regenerated.
  SX1 the candidate third step of X1: bin histories, positions and the time
      at which each constructed clock expires. Resident RB fires at
      4.992527 s, inside that step, before M2 reaches the outer cap.
  S6D the depletion-limit comparisons are assertions (2e-6 relative at a
      draining distance 1e-6 h, exactly zero rates at W = 0).

Changed for independent review 8 (plan section 12):

  SX1 the remaining depths at the end of the candidate step are labelled as
      computed with the pre-collision rates. For each of the four possible
      marks of RB's first event the section prints B's changed bins, the
      re-rated rate of M and M2, their depths at 6 s if nothing else fires,
      and RB's re-armed rate. The first expiry time is unchanged.

Changed for independent review 9 (plan section 12):

  SX1 RB's four marks are listed in the engine's order, (+, -h), (+, +h),
      (-, -h), (-, +h), with their uniform intervals, and the uniform that
      selects the first mark is named. The candidate-step positions are
      labelled streaming predictions.
  SL1X new: L1-X's cap placement, the signed sweeps of every half step and
      the first-half-step pressure work per face, with two control sizes.
  S9  fixture X runs over F2's horizon, as plan 5.8 declares, instead of the
      G4 horizon. The printed a0 changes; the relative errors depend on
      a0 tau only and do not.

What the script does NOT compute (stated in the plan): the two-branch 1/N
bias coefficients and the finite-N variances with shared bins (S7 and S8
work in the linear limit), the A5.7 simulator's cost per event, the
formal A5.9 ledger and migration tables (SL1X computes the planning
trajectory with one forced collision; SX1 includes a two-event clock example),
and the WKB operand-roundoff bounds B_WKB (the
driver evaluates them at run time from each call's operands).

Run:  /usr/bin/python3 -B srcSEP/validation/physics/a5_continuum_chronology_reference.py [S0 S1 ...]
Requires numpy, scipy and mpmath. With no argument every section runs.
The BLAS/OpenMP thread count is pinned to 4 below and printed first; other
counts change the last digits of some S5 and S5I values.
The complete run takes about 18 minutes and 1.3 GB on the planning host.
"""
import os
# Pinned, not defaulted: the BLAS reduction order depends on the thread
# count, and an 8-thread run changes the last printed digits of some values
# (for example S5I's integrator negatives and wall shifts, and the 11th digit
# of S5 continuum values). The plan's values are those of 4 threads.
PLANNING_THREADS = "4"
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = PLANNING_THREADS

import math
import sys
import time

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

mp.mp.dps = 40

# Values that one section passes to a later one in the same invocation
# (for example the S2 lattice/R error ratio used by S7's allowance A_h).
RESULTS = {}

# --------------------------------------------------------------------------
# S0. Fixture constants (parent plan section 3.3, SI units throughout).
# Proton, plasma-frame speed 2e7 m/s at pitch cosine 0.4, B = 5 nT,
# v_A = 4e5 m/s, V = 1e6 m^3, fixture permeability 1.256637062e-6 H/m,
# statistical weight w = 1e6 represented protons.
# --------------------------------------------------------------------------
M_P = 1.67262192369e-27      # kg
Q_P = 1.602176634e-19        # C
C_L = 299792458.0            # m/s
MU0 = 1.256637062e-6         # H/m (fixture value, not CODATA)
B0 = 5e-9                    # T
VA0 = 4e5                    # m/s
VOL0 = 1e6                   # m^3
V_SRC = 2e7                  # m/s, plasma frame
MU_SRC = 0.4                 # plasma-frame pitch cosine of the source
W_REP = 1e6                  # represented protons per A2 macroparticle


def plasma_source():
    """Plasma-frame momenta (p_par, p_perp) [kg m/s] and total energy E [J]."""
    gam = 1.0 / math.sqrt(1.0 - (V_SRC / C_L) ** 2)
    p = gam * M_P * V_SRC
    return MU_SRC * p, math.sqrt(1.0 - MU_SRC ** 2) * p, gam * M_P * C_L ** 2


def wave_gamma(va):
    return 1.0 / math.sqrt(1.0 - (va / C_L) ** 2)


def orbit(p_par, p_perp, sigma, va=VA0):
    """Exact Lorentz map to the frame of branch sigma (design section 2).

    Returns (E', p', zeta, Gamma, u): wave-frame energy [J], momentum
    magnitude [kg m/s], pitch cosine, wave Lorentz factor and signed wave
    speed u = sigma v_A [m/s]."""
    u = sigma * va
    gam = wave_gamma(va)
    e = math.sqrt((M_P * C_L ** 2) ** 2 + (C_L ** 2) * (p_par ** 2 + p_perp ** 2))
    e_w = gam * (e - u * p_par)
    pp_w = gam * (p_par - u * e / C_L ** 2)
    p_w = math.hypot(pp_w, p_perp)
    return e_w, p_w, pp_w / p_w, gam, u


def k_star(p_w, gam, b=B0):
    """Resonance scale k* = |q| B Gamma / p' [1/m]; k_res = k*/|zeta|."""
    return abs(Q_P) * b * gam / p_w


class OneBranch:
    """Closed-form coefficients on one elastic orbit (A2 conventions).

    J(zeta) = Gamma E(zeta) p'/c^2 [kg^2 m/s], E(zeta) = Gamma (E' + u p' zeta),
    J d = A0 (1 - zeta^2)/|zeta| with A0 = pi mu0 q^2/(V Delta k) [kg/m],
    D = W d [1/s], beta = b_fixed/D = (ln(J d))' and a = w Gamma u p'/2 [J]."""

    def __init__(self, e_w, p_w, gam, u, dk, vol=VOL0, weight=W_REP):
        self.e_w, self.p_w, self.gam, self.u = e_w, p_w, gam, u
        self.a0 = math.pi * MU0 * Q_P ** 2 / (vol * dk)
        self.a = weight * gam * u * p_w / 2.0

    def jac(self, z):
        return self.gam * self.gam * (self.e_w + self.u * self.p_w * z) * self.p_w / C_L ** 2

    def d(self, z):
        return self.a0 * (1.0 - z * z) / (abs(z) * self.jac(z))

    @staticmethod
    def beta(z):
        return -2.0 * z / (1.0 - z * z) - 1.0 / z

    def resistance(self, z0, z1):
        """integral_{z0}^{z1} dzeta/(J d) for 0 < z0 < z1 < 1 [m/kg] (exact)."""
        return math.log((1.0 - z0 * z0) / (1.0 - z1 * z1)) / (2.0 * self.a0)

    def dual_measure(self, lo, hi):
        """integral_lo^hi J dzeta [kg^2 m/s]; J is affine, so exact."""
        return (hi - lo) * self.jac(0.5 * (lo + hi))


def a2_orbit():
    """The A2 along-B orbit, bin [k*, 8k*] (Delta k = 7 k*)."""
    p_par, p_perp, _ = plasma_source()
    e_w, p_w, zeta, gam, u = orbit(p_par, p_perp, +1)
    ks = k_star(p_w, gam)
    return OneBranch(e_w, p_w, gam, u, 7.0 * ks), zeta, ks


def section_s0():
    print("== S0 fixture constants ==")
    p_par, p_perp, e = plasma_source()
    print(f"plasma frame: p_par = {p_par:.10e} kg m/s, p_perp = {p_perp:.10e}, E = {e:.12e} J")
    for sigma in (+1, -1):
        e_w, p_w, zeta, gam, u = orbit(p_par, p_perp, sigma)
        print(f"branch {sigma:+d}: zeta = {zeta:.10f}, E' = {e_w:.12e} J, p' = {p_w:.10e} kg m/s, "
              f"k* = {k_star(p_w, gam):.10e} 1/m, |a|(w=1e6) = {abs(W_REP*gam*u*p_w/2):.12e} J")
    ob, _, _ = a2_orbit()
    h = 1.0 / 32
    w0 = 8 * ob.a * h
    q = 2 * w0 * ob.d(0.5) / h ** 2
    print(f"A2 orbit: A0 = {ob.a0:.10e} kg/m, a = {ob.a:.12e} J")
    print(f"check vs A4 plan: G1 initial total rate (N=2, W0=8ah) = {2*q:.7f} 1/s (A4: 0.1101626)")
    hold = 1.0 / (2 * (w0 / 2) * ob.d(0.5) / h ** 2)
    print(f"check vs A4 plan: W1 single-particle mean holding time = {hold:.4f} s, "
          f"t1,t2,t3 = {5*hold:.3f}, {20*hold:.3f}, {80*hold:.3f} s (A4: 181.550, 726.199, 2904.80)")
    exact = math.log(1.25) / math.log(15.0 / 7.0)
    print(f"A2 stopped hit probability ln(5/4)/ln(15/7) = {exact:.16f}")
    return hold


# --------------------------------------------------------------------------
# S1. One-branch FV reference with a frozen bin (linear limit).
# Vertex-centred: nodes carry the populations; each face joins two
# neighbouring nodes and lies inside one bin, with the exact resistance
# integral; each node owns the exact dual-cell measure. Plan section 3.1.
# --------------------------------------------------------------------------
def fv_hit_probability(ob, nodes):
    """Backward (scale) equation of the FV chain with absorbing ends.

    Flux balance at interior node i: sum_k kappa_ik (P_k - P_i) = 0, so the
    discrete scale increments are the exact resistances 1/kappa. The
    returned value is the hit probability of the right end from every node."""
    res = [ob.resistance(nodes[i], nodes[i + 1]) for i in range(len(nodes) - 1)]
    s = np.concatenate([[0.0], np.cumsum(res)])
    return s / s[-1]


def fv_exit_time(ob, nodes, w):
    """FV mean exit time with absorbing ends and a frozen bin energy w [J].

    Backward equation: sum_k W kappa_ik (T_k - T_i) = -m_i (m_i dual measure),
    i.e. the time spent per unit population divided by the outflow rate."""
    n = len(nodes)
    kap = [1.0 / ob.resistance(nodes[i], nodes[i + 1]) for i in range(n - 1)]
    mids = [0.5 * (nodes[i] + nodes[i + 1]) for i in range(n - 1)]
    m = np.zeros(n)
    for i in range(1, n - 1):
        m[i] = ob.dual_measure(mids[i - 1], mids[i])
    a = np.zeros((n - 2, n - 2))
    rhs = np.zeros(n - 2)
    for i in range(1, n - 1):
        r = i - 1
        a[r, r] = -w * (kap[i - 1] + kap[i])
        if i - 1 >= 1:
            a[r, r - 1] = w * kap[i - 1]
        if i + 1 <= n - 2:
            a[r, r + 1] = w * kap[i]
        rhs[r] = -m[i]
    t = np.linalg.solve(a, rhs)
    return np.concatenate([[0.0], t, [0.0]])


def exact_exit_time_fixed_w(ob, l, x, r, w):
    """T(x) = integral G(x,y) J(y)/W dy with the analytic scale (mpmath)."""
    a0 = mp.mpf(ob.a0)

    def s(z):
        return -mp.log(1 - mp.mpf(z) ** 2) / (2 * a0)

    sl, sr, sx = s(l), s(r), s(x)

    def jac(y):
        return (mp.mpf(ob.gam) ** 2 * (mp.mpf(ob.e_w) + mp.mpf(ob.u) * mp.mpf(ob.p_w) * y)
                * mp.mpf(ob.p_w) / mp.mpf(C_L) ** 2)

    def g(y):
        lo, hi = (y, x) if y < x else (x, y)
        return (s(lo) - sl) * (sr - s(hi)) / (sr - sl)

    integrand = lambda y: g(y) * jac(y) / mp.mpf(w)
    return mp.quad(integrand, [l, x, r])


def section_s1():
    print("== S1 one-branch FV reference, frozen bin ==")
    ob, _, _ = a2_orbit()
    l, x, r = 0.25, 0.5, 0.75
    exact_p = math.log(1.25) / math.log(15.0 / 7.0)
    for n in (4, 8, 16, 32, 64, 256):
        nodes = np.linspace(l, r, 2 * n + 1)  # node 0.5 is index n
        p = fv_hit_probability(ob, nodes)[n]
        print(f"uniform {2*n:4d} faces: P_r = {p:.16f}, |error| = {abs(p-exact_p):.2e}")
    rng = np.random.default_rng(20261129)
    for trial in range(3):
        inner_l = np.sort(rng.uniform(l, x, 7))
        inner_r = np.sort(rng.uniform(x, r, 9))
        nodes = np.concatenate([[l], inner_l, [x], inner_r, [r]])
        p = fv_hit_probability(ob, nodes)[len(inner_l) + 1]
        print(f"random nonuniform mesh {trial}: |P_r error| = {abs(p-exact_p):.2e}")
    w = ob.a * (r - x)  # the A2 initial bin energy, here held fixed
    t_exact = exact_exit_time_fixed_w(ob, l, x, r, w)
    print(f"fixed-W exit time (W = a/4 = {w:.10e} J): exact T = {mp.nstr(t_exact, 16)} s")
    errs = []
    for h_inv in (32, 64, 128, 256, 512):
        nodes = np.linspace(l, r, h_inv // 2 + 1)
        t = fv_exit_time(ob, nodes, w)[h_inv // 4]
        errs.append(float(t_exact) - t)
        print(f"  h = 1/{h_inv}: T_h = {t:.12f} s, error = {errs[-1]:.6e} s")
    orders = [math.log(abs(errs[i] / errs[i + 1]), 2) for i in range(len(errs) - 1)]
    print("  observed orders:", ", ".join(f"{o:.6f}" for o in orders))


# --------------------------------------------------------------------------
# S2/S3. Mean-field shared bins on one branch: lattice of the jump
# generator versus the FV reference, both towards the continuum.
# --------------------------------------------------------------------------
class OneBranchBins:
    """One orbit and its piecewise bins on [l, r] (positive pitch).

    edges_pitch: increasing pitch values of k edges strictly inside (l, r).
    bin_dk: Delta k [1/m] of the bin owning each pitch interval, ordered by
    increasing pitch (bin index = interval index)."""

    def __init__(self, base, edges_pitch, bin_dk):
        self.base = base
        self.edges = list(edges_pitch)
        self.a0 = [math.pi * MU0 * Q_P ** 2 / (VOL0 * dk) for dk in bin_dk]

    def bin_of_interval(self, z0, z1):
        """Index of the bin whose closed pitch interval contains [z0, z1]."""
        mid = 0.5 * (z0 + z1)
        return sum(1 for e in self.edges if e < mid)

    def d(self, z, b):
        return self.a0[b] * (1.0 - z * z) / (z * self.base.jac(z))


def lattice_rates(bins, nodes, h, control=None):
    """Moment-matched rates per unit bin energy for every interior node.

    Interior nodes use the A2 symmetric formula q+- = D/h^2 (1 +- h beta/2).
    A node on a populated k edge uses the A3 one-sided rule: the up rate
    takes the upper-side D_+ and b_+, the down rate the lower-side D_- and
    b_-: q_up = (2 D_+ + b_+ h)/(2 h^2), q_dn = (2 D_- - b_- h)/(2 h^2).
    Returns, per node, (kappa_up, bin_up, kappa_dn, bin_dn) so that a rate
    equals kappa times the current energy of the bin it debits or credits."""
    out = []
    for z in nodes:
        on_edge = any(abs(z - e) < 1e-15 for e in bins.edges)
        b_dn = bins.bin_of_interval(z - h, z)
        b_up = bins.bin_of_interval(z, z + h)
        beta = OneBranch.beta(z)
        # beta = (ln J d)' does not depend on A0, so the one-sided edge rule
        # differs from the interior formula only through the side's D.
        if not on_edge:
            assert b_up == b_dn
        k_up = bins.d(z, b_up) / h ** 2 * (1 + h * beta / 2)
        k_dn = bins.d(z, b_dn) / h ** 2 * (1 - h * beta / 2)
        if on_edge and control == "C1":
            # A3 control C1 (A3 plan section 3.4): D_- and D_+ replaced by
            # their mean at the edge. Bin energies enter through the rates,
            # so the mean is formed per unit of each side's energy at the
            # call: rates are evaluated with the current energies by the
            # caller, see build_lattice_mf.
            out.append(("C1", z, b_up, b_dn, beta))
            continue
        out.append((k_up, b_up, k_dn, b_dn))
    return out


def build_lattice_mf(bins, l, r, h, control=None):
    """Mean field of the shared-bin jump generator (A4 eq. 3.2 extended).

    Unknowns: rho_j (fraction of represented weight at interior node j),
    the stopped fractions at l and r, and the bin energies W_b [J]. A move
    of fraction rho by +h on the along-B branch transfers a_tot h rho of
    magnetic energy out of the debited bin (a_tot > 0)."""
    n = int(round((r - l) / h))
    nodes = l + h * np.arange(n + 1)
    rates = lattice_rates(bins, nodes[1:-1], h, control)
    a_tot = bins.base.a
    nb = len(bins.a0)

    def rhs(t, y):
        rho = y[:n + 1]
        w = y[n + 1:]
        dy = np.zeros_like(y)
        for j in range(1, n):
            if rates[j - 1][0] == "C1":
                _, z, b_up, b_dn, beta = rates[j - 1]
                dmean = 0.5 * (w[b_up] * bins.d(z, b_up) + w[b_dn] * bins.d(z, b_dn))
                up = dmean / h ** 2 * (1 + h * beta / 2) * rho[j]
                dn = dmean / h ** 2 * (1 - h * beta / 2) * rho[j]
            else:
                k_up, b_up, k_dn, b_dn = rates[j - 1]
                up = k_up * w[b_up] * rho[j]
                dn = k_dn * w[b_dn] * rho[j]
            dy[j] -= up + dn
            dy[j + 1] += up
            dy[j - 1] += dn
            dy[n + 1 + b_up] -= a_tot * h * up
            dy[n + 1 + b_dn] += a_tot * h * dn
        return dy   # absorbed mass accumulates at the stop nodes 0 and n

    return nodes, rhs, nb


def build_fv_mf(bins, l, r, h):
    """Mean field of the phase-population FV reference (design section 5).

    F = W_b kappa (rho_i/m_i - rho_j/m_j) on each face [l + i h, l + (i+1) h],
    which lies inside one bin b; kappa = 1/integral dzeta/(J d_b) exactly,
    m_i the exact dual measure of node i. Absorbing stops: rho/m = 0 at l, r
    for the active field; the absorbed fraction accumulates. dW_b/dt =
    -a_tot sum_faces in b (Delta zeta) F, the per-face energy identity."""
    n = int(round((r - l) / h))
    nodes = l + h * np.arange(n + 1)
    kap, fb = [], []
    for i in range(n):
        b = bins.bin_of_interval(nodes[i], nodes[i + 1])
        res = math.log((1 - nodes[i] ** 2) / (1 - nodes[i + 1] ** 2)) / (2 * bins.a0[b])
        kap.append(1.0 / res)
        fb.append(b)
    kap = np.array(kap)
    fb = np.array(fb)
    m = np.zeros(n + 1)
    for i in range(1, n):
        m[i] = bins.base.dual_measure(nodes[i] - h / 2, nodes[i] + h / 2)
    a_tot = bins.base.a
    nb = len(bins.a0)

    def rhs(t, y):
        rho = y[:n + 1]
        w = y[n + 1:]
        f = np.zeros(n + 1)
        f[1:n] = rho[1:n] / m[1:n]
        flux = w[fb] * kap * (f[:-1] - f[1:])
        dy = np.zeros_like(y)
        dy[:n] -= flux
        dy[1:n + 1] += flux
        for b in range(nb):
            dy[n + 1 + b] = -a_tot * h * np.sum(flux[fb == b])
        return dy

    return nodes, rhs, nb


def jac_sparsity(n, nb):
    s = sparse.lil_matrix((n + 1 + nb, n + 1 + nb))
    for j in range(n + 1):
        for k in (j - 1, j, j + 1):
            if 0 <= k <= n:
                s[j, k] = 1
        for b in range(nb):
            s[j, n + 1 + b] = 1
            s[n + 1 + b, j] = 1
    for b in range(nb):
        for c in range(nb):
            s[n + 1 + b, n + 1 + c] = 1
    return s


def mean_field_run(builder, bins, l, r, x0, h, w_init, times, rtol=1e-11, control=None):
    nodes, rhs, nb = (builder(bins, l, r, h, control) if control else builder(bins, l, r, h))
    n = len(nodes) - 1
    y0 = np.zeros(n + 1 + nb)
    y0[int(round((x0 - l) / h))] = 1.0
    y0[n + 1:] = w_init
    sol = solve_ivp(rhs, (0.0, times[-1]), y0, method="Radau", t_eval=times,
                    rtol=rtol, atol=1e-16,
                    jac_sparsity=jac_sparsity(n, nb))
    if not sol.success:
        raise RuntimeError(sol.message)
    out = []
    for k in range(len(times)):
        y = sol.y[:, k]
        rho = y[:n + 1]
        stopped = rho[0] + rho[n]
        mean_z = float(np.dot(rho, nodes))
        out.append((y[n + 1:].copy(), stopped, mean_z, rho.sum()))
    return out


def richardson(values, order=2.0):
    """Richardson estimates from a halving sequence; last is the best."""
    f = 2.0 ** order
    return [(f * values[i + 1] - values[i]) / (f - 1) for i in range(len(values) - 1)]


def report_sequence(label, hs, seq, cont):
    errs = [s - cont for s in seq]
    line = ", ".join(f"1/{int(round(1/h))}: {s:.10f} ({e:+.3e})" for h, s, e in zip(hs, seq, errs))
    print(f"  {label}: {line}")
    orders = [math.log(abs(errs[i] / errs[i + 1]), 2) if errs[i + 1] != 0 else float('nan')
              for i in range(len(errs) - 1)]
    print(f"    observed orders: " + ", ".join(f"{o:.5f}" for o in orders))
    return errs, orders


def section_s2(hold):
    print("== S2 W1-continuum: one bin, mean field, lattice versus FV ==")
    ob, _, ks = a2_orbit()
    bins = OneBranchBins(ob, [], [7.0 * ks])
    l, x0, r = 0.25, 0.5, 0.75
    w0 = ob.a / 8.0  # A4 W1: W0 = a_tot/8, omega = 4 at h = 1/32
    times = np.array([5 * hold, 20 * hold, 80 * hold])
    omega = lambda w: 32.0 * w / ob.a   # A4 units (a_tot h with h = 1/32)
    lat_h = [1 / 32, 1 / 64, 1 / 128, 1 / 256]
    fv_h = [1 / 32, 1 / 64, 1 / 128, 1 / 256, 1 / 512, 1 / 1024]
    t0 = time.time()
    lat = [mean_field_run(build_lattice_mf, bins, l, r, x0, h, [w0], times) for h in lat_h]
    fv = [mean_field_run(build_fv_mf, bins, l, r, x0, h, [w0], times) for h in fv_h]
    print(f"  (solves took {time.time()-t0:.1f} s)")
    print(f"  lattice h=1/32 reproduces A4 W1 mean field: omega = "
          + ", ".join(f"{omega(lat[0][k][0][0]):.8f}" for k in range(3))
          + "; stopped = " + ", ".join(f"{lat[0][k][1]:.6f}" for k in range(3))
          + "  (A4: 4.28025267, 5.18294270, 6.96079373; 0.006897, 0.242766, 0.872956)")
    for k, tk in enumerate(times):
        print(f" t{k+1} = {tk:.3f} s")
        fv_om = [omega(f[k][0][0]) for f in fv]
        ext = richardson(fv_om)
        cont = ext[-1]
        print(f"  FV continuum omega (Richardson, p=2): {cont:.10f}; last two extrapolants differ by {ext[-1]-ext[-2]:+.2e}")
        report_sequence("FV omega", fv_h, fv_om, cont)
        report_sequence("lattice omega", lat_h, [omega(f[k][0][0]) for f in lat], cont)
        fv_st = [f[k][1] for f in fv]
        ext_s = richardson(fv_st)
        print(f"  FV continuum stopped fraction: {ext_s[-1]:.10f}; extrapolants differ by {ext_s[-1]-ext_s[-2]:+.2e}")
        report_sequence("FV stopped", fv_h, fv_st, ext_s[-1])
        report_sequence("lattice stopped", lat_h, [f[k][1] for f in lat], ext_s[-1])
        mass = max(abs(f[k][3] - 1) for f in fv + lat)
        print(f"  largest total-mass defect over all runs: {mass:.1e}")
        r_om = (omega(lat[0][k][0][0]) - cont) / (fv_om[0] - cont)
        r_st = (lat[0][k][1] - ext_s[-1]) / (fv_st[0] - ext_s[-1])
        print(f"  lattice/FV error ratio at h = 1/32: omega {r_om:.3f}, stopped {r_st:.3f}")
        # Largest ratio, the basis of the two-branch lattice allowance A_h (plan 3.3, S7).
        RESULTS["lattice_ratio_max"] = max(RESULTS.get("lattice_ratio_max", 0.0), abs(r_om), abs(r_st))


def section_s3(hold):
    print("== S3 E1-continuum: two bins sharing an edge at pitch 5/8 ==")
    ob, _, ks = a2_orbit()
    # k edges {k*, 1.6 k*, 8 k*}: pitch above 5/8 resonates with [k*, 1.6 k*],
    # pitch below 5/8 with [1.6 k*, 8 k*]. Bin index by increasing pitch:
    # 0 -> [1.6 k*, 8 k*] (Delta k = 6.4 k*), 1 -> [k*, 1.6 k*] (0.6 k*).
    bins = OneBranchBins(ob, [0.625], [6.4 * ks, 0.6 * ks])
    l, x0, r = 0.25, 0.5, 0.75
    w_init = [ob.a / 8.0, ob.a / 16.0]
    times = np.array([20 * hold, 80 * hold])
    omega = lambda w: 32.0 * w / ob.a
    lat_h = [1 / 32, 1 / 64, 1 / 128, 1 / 256]
    fv_h = [1 / 32, 1 / 64, 1 / 128, 1 / 256, 1 / 512, 1 / 1024]
    lat = [mean_field_run(build_lattice_mf, bins, l, r, x0, h, w_init, times) for h in lat_h]
    fv = [mean_field_run(build_fv_mf, bins, l, r, x0, h, w_init, times) for h in fv_h]
    ctl = [mean_field_run(build_lattice_mf, bins, l, r, x0, h, w_init, times, control="C1") for h in lat_h]
    for k, tk in enumerate(times):
        print(f" t = {tk:.3f} s")
        for b, name in ((0, "lower-pitch bin"), (1, "upper-pitch bin")):
            fv_om = [omega(f[k][0][b]) for f in fv]
            ext = richardson(fv_om)
            print(f"  {name}: FV continuum omega {ext[-1]:.10f} (extrapolants differ {ext[-1]-ext[-2]:+.2e})")
            report_sequence("FV", fv_h, fv_om, ext[-1])
            report_sequence("lattice", lat_h, [omega(f[k][0][b]) for f in lat], ext[-1])
        fv_st = [f[k][1] for f in fv]
        ext_s = richardson(fv_st)
        print(f"  stopped: FV continuum {ext_s[-1]:.10f}")
        report_sequence("lattice stopped", lat_h, [f[k][1] for f in lat], ext_s[-1])
        ctl_b0 = [omega(f[k][0][0]) for f in ctl]
        ext0 = richardson([omega(f[k][0][0]) for f in fv])[-1]
        print(f"  control C1 (arithmetic-mean D at the edge), lower-pitch bin omega errors: "
              + ", ".join(f"{v-ext0:+.4e}" for v in ctl_b0))
        fin = abs(omega(lat[-1][k][0][0]) - ext0)
        print(f"  control C1 finest error / correct lattice finest error: {abs(ctl_b0[-1]-ext0)/fin:.3e}")


# --------------------------------------------------------------------------
# S4. Boundary supply and outer splitting on the W1 lattice mean field.
# Static uniform material cell: the incoming characteristic of the branch
# supplies the fixed initial reservoir density, the outgoing one removes
# the interior density. Per bin: dW/dt = lambda (W_res - W), lambda = v_A/L.
# Exact substep: W_res + (W - W_res) exp(-lambda dt). Production donor-cell
# substep (PrepareInterval): W + lambda dt (W_res - W), first order.
# --------------------------------------------------------------------------
def section_s4(hold):
    print("== S4 boundary supply and outer splitting (W1 lattice mean field) ==")
    ob, _, ks = a2_orbit()
    bins = OneBranchBins(ob, [], [7.0 * ks])
    l, x0, r, h = 0.25, 0.5, 0.75, 1 / 32
    nodes, rhs, nb = build_lattice_mf(bins, l, r, h)
    n = len(nodes) - 1
    w0 = ob.a / 8.0
    cell_len = 2e8                 # m, a mathematical test coordinate
    lam = VA0 / cell_len           # 1/s
    t_end = 20 * hold
    print(f"  L = {cell_len:.1e} m, lambda = v_A/L = {lam:.3e} 1/s, T = {t_end:.3f} s, "
          f"lambda T = {lam*t_end:.4f}; reservoir W_res = W0 = a/8")
    y0 = np.zeros(n + 2)
    y0[int(round((x0 - l) / h))] = 1.0
    y0[n + 1] = w0
    sp = jac_sparsity(n, 1)

    def full(t, y):
        dy = rhs(t, y)
        dy[n + 1] += lam * (w0 - y[n + 1])
        return dy

    # Start every scheme from the unsplit state at t1 = 5 holding times, so
    # that the interior bin (omega != 4) differs from the captured initial
    # reservoir. Starting at t = 0, where W = W_res, would make the first
    # boundary half-step an identity and hide the Lie/Strang difference in
    # the particle observables.
    t_start = 5 * hold
    y0 = solve_ivp(full, (0, t_start), y0, method="Radau", rtol=1e-12, atol=1e-18,
                   jac_sparsity=sp).y[:, -1]
    print(f"  split interval starts from the unsplit state at t1 = {t_start:.3f} s: "
          f"omega = {32.0*y0[n+1]/ob.a:.10f}, stopped = {y0[0]+y0[n]:.10f}")
    RESULTS["s1_omega_start"] = 32.0 * y0[n + 1] / ob.a
    ref = solve_ivp(full, (0, t_end), y0, method="Radau", rtol=1e-12, atol=1e-18,
                    jac_sparsity=sp).y[:, -1]

    def coll(y, dt):
        return solve_ivp(rhs, (0, dt), y, method="Radau", rtol=1e-12, atol=1e-18,
                         jac_sparsity=sp).y[:, -1]

    def bexact(y, dt):
        z = y.copy()
        z[n + 1] = w0 + (y[n + 1] - w0) * math.exp(-lam * dt)
        return z

    def bdonor(y, dt):
        z = y.copy()
        z[n + 1] = y[n + 1] + lam * dt * (w0 - y[n + 1])
        return z

    schemes = {
        "Lie C then B (exact B)": lambda y, dt: bexact(coll(y, dt), dt),
        "Strang B/2 C B/2 (exact B)": lambda y, dt: bexact(coll(bexact(y, dt / 2), dt), dt / 2),
        "Strang B/2 C B/2 (donor-cell B)": lambda y, dt: bdonor(coll(bdonor(y, dt / 2), dt), dt / 2),
        "Lie C then B (donor-cell B)": lambda y, dt: bdonor(coll(y, dt), dt),
    }
    omega = lambda w: 32.0 * w / ob.a
    print(f"  unsplit reference after T: omega = {omega(ref[n+1]):.12f}, stopped = {ref[0]+ref[n]:.12f}")
    for name, step in schemes.items():
        errs_w, errs_s = [], []
        for m in (8, 16, 32, 64, 128):
            y = y0.copy()
            dt = t_end / m
            for _ in range(m):
                y = step(y, dt)
            errs_w.append(omega(y[n + 1]) - omega(ref[n + 1]))
            errs_s.append((y[0] + y[n]) - (ref[0] + ref[n]))
        ow = [math.log(abs(errs_w[i] / errs_w[i + 1]), 2) for i in range(4)]
        os_ = [math.log(abs(errs_s[i] / errs_s[i + 1]), 2) for i in range(4)]
        print(f"  {name}:")
        print("    omega errors (M=8..128): " + ", ".join(f"{e:+.4e}" for e in errs_w)
              + "; orders " + ", ".join(f"{o:.4f}" for o in ow))
        print("    stopped errors:          " + ", ".join(f"{e:+.4e}" for e in errs_s)
              + "; orders " + ", ".join(f"{o:.4f}" for o in os_))
    print(f"  donor-cell CFL at M = 8: lambda dt = {lam*t_end/8:.4f} (must be <= 1)")


# --------------------------------------------------------------------------
# S5. Two branches in the common chart (C+, C-), C_sigma = E - u_sigma p_par.
# A branch-sigma event keeps C_sigma; the plus branch moves along C-, the
# minus branch along C+. d^3p = pi E/(v_A c^2) dC+ dC- (exact). Node
# energy E = (C+ + C-)/2 and p_par = (C- - C+)/(2 v_A) are affine, so the
# per-face energy and canonical-pseudomomentum identities are exact.
# --------------------------------------------------------------------------
def momenta_from_c(cp, cm, va=VA0):
    e = 0.5 * (cp + cm)
    p_par = (cm - cp) / (2 * va)
    pperp2 = (e / C_L) ** 2 - (M_P * C_L) ** 2 - p_par ** 2
    return e, p_par, pperp2


def measure_check():
    """Exact (C+,C-) measure versus direct d^3p = 2 pi p_perp dp_perp dp_par."""
    p_par0, p_perp0, e0 = plasma_source()
    cp0, cm0 = e0 - VA0 * p_par0, e0 + VA0 * p_par0
    dcp = 2 * VA0 * wave_gamma(VA0) * orbit(p_par0, p_perp0, -1)[1] * 0.01
    dcm = 2 * VA0 * wave_gamma(VA0) * orbit(p_par0, p_perp0, +1)[1] * 0.01
    chart = math.pi / (VA0 * C_L ** 2) * dcp * dcm * e0      # E affine: midpoint exact
    # Direct: integrate over p_par of 2 pi [E_hi(p) - E_lo(p)] E/c^2 dE... in mpmath.
    cpl, cph = mp.mpf(cp0) - dcp / 2, mp.mpf(cp0) + dcp / 2
    cml, cmh = mp.mpf(cm0) - dcm / 2, mp.mpf(cm0) + dcm / 2
    va = mp.mpf(VA0)

    def inner(pp):
        # For fixed p_par, C+ = E - va pp and C- = E + va pp: E in the
        # intersection of [cpl+va pp, cph+va pp] and [cml-va pp, cmh-va pp].
        lo = max(cpl + va * pp, cml - va * pp)
        hi = min(cph + va * pp, cmh - va * pp)
        if hi <= lo:
            return mp.mpf(0)
        return 2 * mp.pi * (hi ** 2 - lo ** 2) / (2 * mp.mpf(C_L) ** 2)

    ppl = (cml - cph) / (2 * va)
    pph = (cmh - cpl) / (2 * va)
    ppm = (mp.mpf(cm0) - mp.mpf(cp0)) / (2 * va)
    knots = sorted({ppl, (cml - cpl) / (2 * va), ppm, (cmh - cph) / (2 * va), pph})
    direct = mp.quad(inner, knots)
    print(f"  cell measure: chart {chart:.15e}, direct d^3p {mp.nstr(direct, 15)}, "
          f"relative difference {float(abs(direct - chart) / direct):.2e}")


class TwoBranchMesh:
    """Tensor mesh in (C+, C-) around the source with the 2-D FV operator.

    Each branch has one right-handed k bin [k_lo, k_hi] (positive pitch);
    supports are k*_sigma/k_hi <= zeta_sigma <= k*_sigma/k_lo on each orbit.
    A face carries flux only when both nodes lie in the support of its
    branch (one bin, so the face is inside that bin). Pitch steps delta [-]
    are measured at the source orbit of each branch; the half-width of the
    square domain is span [-] in the same pitch units."""

    def __init__(self, delta, span, k_lo, k_hi, sig0):
        p_par0, p_perp0, e0 = plasma_source()
        self.cp0, self.cm0 = e0 - VA0 * p_par0, e0 + VA0 * p_par0
        gam = wave_gamma(VA0)
        self.gam = gam
        pw_p = orbit(p_par0, p_perp0, +1)[1]
        pw_m = orbit(p_par0, p_perp0, -1)[1]
        self.dcm = 2 * VA0 * gam * pw_p * delta   # one plus-branch pitch step
        self.dcp = 2 * VA0 * gam * pw_m * delta   # one minus-branch pitch step
        nh = int(round(span / delta))
        idx = np.arange(-nh, nh + 1)
        self.n1 = len(idx)
        cp = self.cp0 + idx * self.dcp
        cm = self.cm0 + idx * self.dcm
        self.CP, self.CM = np.meshgrid(cp, cm, indexing="ij")   # [a, b]
        e, p_par, pperp2 = momenta_from_c(self.CP, self.CM)
        # Corners of the square chart can leave the accessible region
        # p_perp^2 > 0 (|zeta| > 1). Such nodes carry no face and no
        # population; the supports below (top pitch 0.85) exclude every node
        # whose dual cell could reach p_perp = 0.
        acc = pperp2 > 0
        pperp2 = np.where(acc, pperp2, 1.0)
        self.E, self.PPAR = e, p_par
        self.meas = math.pi / (VA0 * C_L ** 2) * self.dcp * self.dcm * e
        self.dk = k_hi - k_lo
        self.a0 = math.pi * MU0 * Q_P ** 2 / (VOL0 * self.dk)
        # Pitches and supports per branch at every node.
        self.zeta, self.pw, self.ok = {}, {}, {}
        for sigma in (+1, -1):
            u = sigma * VA0
            e_w = gam * (e - u * p_par)
            pp_w = gam * (p_par - u * e / C_L ** 2)
            p_w = np.sqrt(pp_w ** 2 + pperp2)
            z = pp_w / p_w
            ks = abs(Q_P) * B0 * gam / p_w
            self.zeta[sigma], self.pw[sigma] = z, p_w
            self.ok[sigma] = acc & (z >= ks / k_hi) & (z <= ks / k_lo)
        self.delta = delta
        self.build(sig0)

    def build(self, sig0):
        n1 = self.n1
        nn = n1 * n1
        ids = np.arange(nn).reshape(n1, n1)
        self.ops = {}
        for sigma in (+1, -1):
            rows, cols, vals = [], [], []
            z, ok = self.zeta[sigma], self.ok[sigma]
            if sigma == +1:      # plus moves along C- (axis 1), strip width dC+
                pairs = [((a, b), (a, b + 1)) for a in range(n1) for b in range(n1 - 1)]
                width = self.dcp
            else:                # minus moves along C+ (axis 0), strip width dC-
                pairs = [((a, b), (a + 1, b)) for a in range(n1 - 1) for b in range(n1)]
                width = self.dcm
            for (i, j) in pairs:
                if not (ok[i] and ok[j]):
                    continue
                zi, zj = z[i], z[j]
                res = abs(math.log((1 - zi * zi) / (1 - zj * zj))) / (2 * self.a0)
                g = width * 2 * math.pi / res       # conductance per unit W
                ii, jj = ids[i], ids[j]
                mi, mj = self.meas[i], self.meas[j]
                # dn_i/dt = -g W (n_i/m_i - n_j/m_j), dn_j/dt = +...
                rows += [ii, ii, jj, jj]
                cols += [ii, jj, ii, jj]
                vals += [-g / mi, g / mj, g / mi, -g / mj]
            self.ops[sigma] = sparse.csr_matrix((vals, (rows, cols)), shape=(nn, nn))
        # Initial population: Gaussian in pitch-step units around the source.
        # Node populations are the Gaussian density times the cell area in
        # (C+, C-); sd sig0 in source-orbit pitch units along each axis.
        a_idx = (self.CP - self.cp0) / self.dcp
        b_idx = (self.CM - self.cm0) / self.dcm
        g = np.exp(-0.5 * (a_idx ** 2 + b_idx ** 2) * (self.delta / sig0) ** 2)
        # The F2 initial law is the chart Gaussian CONDITIONED on the common
        # support of both branches (plan 5.4). The removed weight is summed
        # directly: 1 - kept/total would round to zero.
        inside = self.ok[+1] & self.ok[-1]
        self.removed_fraction = float(g[~inside].sum() / g.sum())
        g = np.where(inside, g, 0.0)
        self.n0 = (g / g.sum()).ravel()


def continuum_rates_t0(k_lo, k_hi, sig0, w_bins, npts=801, span=0.3):
    """Independent t = 0 rates d<E>/dt and d<(E-e0)^2>/dt for the initial Gaussian.

    Integration by parts of the continuum generator:
    d<phi>/dt = -sum_sigma integral rho_m D_CC d_C(rho/rho_m) d_C(phi) dC+ dC-,
    with D_CC = (2 v_A Gamma p'_sigma)^2 W_sigma d_sigma(zeta_sigma), rho the
    Gaussian population density per dC+ dC- and rho_m = pi E/(v_A c^2).
    Trapezoid quadrature on a fine grid is spectrally accurate here."""
    p_par0, p_perp0, e0 = plasma_source()
    cp0, cm0 = e0 - VA0 * p_par0, e0 + VA0 * p_par0
    gam = wave_gamma(VA0)
    pw_p = orbit(p_par0, p_perp0, +1)[1]
    pw_m = orbit(p_par0, p_perp0, -1)[1]
    s_p = 2 * VA0 * gam * pw_m * sig0     # Gaussian sd along C+ [J]
    s_m = 2 * VA0 * gam * pw_p * sig0     # along C- [J]
    xa = np.linspace(-span / sig0, span / sig0, npts)
    cp = cp0 + xa * s_p
    cm = cm0 + xa * s_m
    CP, CM = np.meshgrid(cp, cm, indexing="ij")
    e, p_par, pperp2 = momenta_from_c(CP, CM)
    rho = np.exp(-0.5 * ((CP - cp0) ** 2 / s_p ** 2 + (CM - cm0) ** 2 / s_m ** 2))
    rho /= rho.sum() * (cp[1] - cp[0]) * (cm[1] - cm[0])
    rho_m = math.pi * e / (VA0 * C_L ** 2)
    dk = k_hi - k_lo
    a0 = math.pi * MU0 * Q_P ** 2 / (VOL0 * dk)
    out_e, out_e2 = 0.0, 0.0
    for sigma, axis, s_c, c0 in ((+1, 1, s_m, cm0), (-1, 0, s_p, cp0)):
        u = sigma * VA0
        pp_w = gam * (p_par - u * e / C_L ** 2)
        p_w = np.sqrt(pp_w ** 2 + pperp2)
        z = pp_w / p_w
        ks = abs(Q_P) * B0 * gam / p_w
        ok = (z >= ks / k_hi) & (z <= ks / k_lo)
        jac = gam * e * p_w / C_L ** 2      # J = Gamma E p'/c^2, E plasma-frame
        d = a0 * (1 - z * z) / (np.abs(z) * jac)
        dcc = (2 * VA0 * gam * p_w) ** 2 * w_bins[sigma] * d * ok
        # d_C (rho/rho_m) analytically: rho/rho_m with rho Gaussian, rho_m affine in C.
        cvar = CM if axis == 1 else CP
        drho = -rho * (cvar - c0) / s_c ** 2
        drho_m = math.pi * 0.5 / (VA0 * C_L ** 2)
        dratio = drho / rho_m - rho * drho_m / rho_m ** 2
        weight = rho_m * dcc * dratio
        cell = (cp[1] - cp[0]) * (cm[1] - cm[0])
        out_e += -np.sum(weight * 0.5) * cell
        out_e2 += -np.sum(weight * (e - e0)) * cell      # d_C (E - e0)^2 = E - e0
    return out_e, out_e2


# Two-branch fixture F2 (plan section 5.4): initial sd S5_SIG0 in source-orbit
# pitch units on each chart axis, diffusion length S5_LD per branch over the
# horizon, square chart half-width S5_SPAN, three pitch steps. Chosen so that
# the mass reaching the gap wall or the chart edge stays below 1e-9 (printed).
S5_SIG0 = 0.02
S5_LD = 0.02
S5_SPAN = 0.24
S5_DELTAS = (0.006, 0.003, 0.0015)
S5B_WEIGHT = 4 * W_REP   # represented protons in the evolving-bin case


def section_s5(sig0=None, ld=None, span=None, deltas=None, label=None):
    """F2 with a frozen spectrum. Arguments override the F2 constants; the
    S5W call uses the rejected wall-touching variant of plan section 5.4."""
    sig0 = S5_SIG0 if sig0 is None else sig0
    ld = S5_LD if ld is None else ld
    span = S5_SPAN if span is None else span
    deltas = S5_DELTAS if deltas is None else deltas
    if label is None:
        print("== S5 two branches in the (C+, C-) chart ==")
        measure_check()
    else:
        print(f"== {label} ==")
    p_par0, p_perp0, e0 = plasma_source()
    ks = {s: k_star(orbit(p_par0, p_perp0, s)[1], wave_gamma(VA0)) for s in (+1, -1)}
    k_lo = max(ks.values()) / 0.85     # top pitch <= 0.85 on both source orbits
    k_hi = 20.0 * max(ks.values())     # gap edge near 0.05
    print(f"  bins: one right-handed bin per branch, k in [{k_lo:.6e}, {k_hi:.6e}] 1/m")
    # Frozen spectrum: each branch bin holds 8 of its own A2 quanta |a| h, h = 1/32.
    w_bins = {}
    for s in (+1, -1):
        e_w, p_w, z, gam, u = orbit(p_par0, p_perp0, s)
        w_bins[s] = 8 * abs(W_REP * gam * u * p_w / 2) / 32
    # Time scale: plus-branch D at the source orbit pitch.
    e_w, p_w, z, gam, u = orbit(p_par0, p_perp0, +1)
    ob = OneBranch(e_w, p_w, gam, u, k_hi - k_lo)
    d_src = w_bins[+1] * ob.d(z)
    t_end = ld ** 2 / (2 * d_src)
    print(f"  D_+ at the source = {d_src:.6e} 1/s; horizon T = ({ld})^2/(2 D) = {t_end:.4f} s; "
          f"initial sd {sig0} in pitch per branch")
    de, de2 = continuum_rates_t0(k_lo, k_hi, sig0, w_bins, span=max(span, 0.3))
    mean_e0 = None
    results = {}
    t0 = time.time()
    for delta in deltas:
        mesh = TwoBranchMesh(delta, span, k_lo, k_hi, sig0)
        e = mesh.E.ravel()
        ppar = mesh.PPAR.ravel()
        op = w_bins[+1] * mesh.ops[+1] + w_bins[-1] * mesh.ops[-1]
        n0 = mesh.n0
        # Moments about the source energy e0: E ~ 1.5e-10 J while the energy
        # spread is ~1e-16 J, so raw second moments would lose the variance
        # to the ~1e-14 mass roundoff of expm_multiply. Means are normalised
        # by the actual mass for the same reason.
        eps = e - e0
        dn0 = op @ n0
        mean_e = eps @ n0
        rate_e = eps @ dn0
        rate_e2 = (eps * eps) @ dn0
        nt = expm_multiply(op * t_end, n0)
        mass_t = nt.sum()
        m_e = (eps @ nt) / mass_t
        var_e = (eps * eps) @ nt / mass_t - m_e ** 2
        var_p = ((ppar - p_par0) ** 2) @ nt / mass_t - (((ppar - p_par0) @ nt) / mass_t) ** 2
        edge = np.zeros_like(mesh.CP, dtype=bool)
        edge[[0, -1], :] = True
        edge[:, [0, -1]] = True
        wall_mass = nt.reshape(mesh.n1, mesh.n1)[edge].sum()
        unsupported = nt.reshape(mesh.n1, mesh.n1)[~(mesh.ok[+1] & mesh.ok[-1])].sum()
        results[delta] = (rate_e, rate_e2 - 2 * mean_e * rate_e, m_e - mean_e, var_e - (eps * eps @ n0 - mean_e ** 2), var_p, mass_t)
        print(f"  delta = {delta}: nodes {mesh.n1}^2; d<E>/dt|0 = {rate_e:.10e} J/s; "
              f"dVar(E)/dt|0 = {rate_e2 - 2*mean_e*rate_e:.10e} J^2/s")
        print(f"      initial law: discrete Gaussian weight outside the common support (removed by the "
              f"conditioning) {mesh.removed_fraction:.5e} of the total")
        print(f"      Delta<E>(T) = {m_e-mean_e:.10e} J, Delta Var(E)(T) = {results[delta][3]:.10e} J^2, "
              f"Var(p_par)(T) = {var_p:.10e}, mass {nt.sum():.15f}, domain-edge mass {wall_mass:.1e}, "
              f"mass outside a support {unsupported:.1e}")
    print(f"  (2-D solves took {time.time()-t0:.1f} s)")
    # The initial Gaussian is symmetric about (C+0, C-0), so <E - e0> = 0 at
    # t = 0 and dVar(E)/dt|0 = d<(E - e0)^2>/dt|0 (returned centred).
    print(f"  independent continuum t=0: d<E>/dt = {de:.10e} J/s, dVar(E)/dt = {de2:.10e} J^2/s")
    deltas = sorted(results, reverse=True)
    for idx, name in ((0, "d<E>/dt|0"), (1, "dVar(E)/dt|0"), (2, "Delta<E>(T)"), (3, "Delta Var(E)(T)")):
        seq = [results[d][idx] for d in deltas]
        if idx == 0:
            cont = de
        elif idx == 1:
            cont = de2
        else:
            cont = richardson(seq)[-1]
        errs = [s - cont for s in seq]
        orders = [math.log(abs(errs[i] / errs[i + 1]), 2) for i in range(len(errs) - 1)]
        print(f"  {name}: reference {cont:.10e}; relative errors "
              + ", ".join(f"{e/cont:+.3e}" for e in errs) + "; orders " + ", ".join(f"{o:.4f}" for o in orders))
    # Second-order Fermi check: energy variance grows although each branch is rank one.
    one = {}
    for s in (+1, -1):
        mesh = TwoBranchMesh(deltas[1], span, k_lo, k_hi, sig0)
        eps = mesh.E.ravel() - e0
        op = w_bins[s] * mesh.ops[s]
        dn0 = op @ mesh.n0
        one[s] = (eps * eps) @ dn0 - 2 * (eps @ mesh.n0) * (eps @ dn0)
    print(f"  single-branch dVar(E)/dt|0 at delta = {deltas[1]}: plus {one[+1]:.6e}, minus {one[-1]:.6e} J^2/s")
    return k_lo, k_hi, w_bins, sig0, t_end


def section_s5b(k_lo, k_hi, w_bins, sig0, t_end):
    """Both branch bins evolving: the two-branch weight-convergence target."""
    print("== S5b two branches, both bins evolving (mean-field continuum) ==")
    p_par0, p_perp0, e_src = plasma_source()
    w_tot = S5B_WEIGHT
    res = {}
    for delta in S5_DELTAS:
        mesh = TwoBranchMesh(delta, S5_SPAN, k_lo, k_hi, sig0)
        e = mesh.E.ravel()
        ppar = mesh.PPAR.ravel()
        # Energy moments about the source energy, normalised by the mass, as
        # in S5: E ~ 1.5e-10 J while the spread is ~1e-16 J (review 5, point 3).
        eps = e - e_src

        def var_e(n):
            mass = n.sum()
            mean = (eps @ n) / mass
            return (eps * eps) @ n / mass - mean ** 2

        var0 = var_e(mesh.n0)
        a_p, a_m = mesh.ops[+1], mesh.ops[-1]
        nn = len(e)

        def rhs(t, y):
            n = y[:nn]
            wp, wm = y[nn], y[nn + 1]
            fp = wp * (a_p @ n)
            fm = wm * (a_m @ n)
            dwp = -0.5 * w_tot * (e @ fp)      # magnetic J: -Delta K/2
            dwm = -0.5 * w_tot * (e @ fm)
            return np.concatenate([fp + fm, [dwp, dwm]])

        y0 = np.concatenate([mesh.n0, [w_bins[+1], w_bins[-1]]])
        sol = solve_ivp(rhs, (0, 2 * t_end), y0, method="DOP853", rtol=1e-11, atol=1e-22,
                        t_eval=[t_end, 2 * t_end])
        if not sol.success:
            raise RuntimeError(sol.message)
        rows = []
        for k in range(2):
            y = sol.y[:, k]
            n = y[:nn]
            ke = w_tot * (e @ n - e @ mesh.n0)
            dw = (y[nn] - w_bins[+1]) + (y[nn + 1] - w_bins[-1])
            pm = w_tot * (ppar @ n - ppar @ mesh.n0)
            canon = pm + 2 * (y[nn] - w_bins[+1]) / VA0 - 2 * (y[nn + 1] - w_bins[-1]) / VA0
            rows.append((y[nn] / w_bins[+1], y[nn + 1] / w_bins[-1], ke + 2 * dw, canon, ke,
                         var_e(n) - var0))
        res[delta] = rows
        bad = ~(mesh.ok[+1] & mesh.ok[-1])
        outside = sol.y[:nn, 1].reshape(mesh.n1, mesh.n1)[bad].sum()
        print(f"  delta = {delta}: mass outside a support at 2T {outside:.1e}")
        print(f"  delta = {delta}: W+/W+0 = {rows[0][0]:.12f}, {rows[1][0]:.12f}; "
              f"W-/W-0 = {rows[0][1]:.12f}, {rows[1][1]:.12f} (t = T, 2T)")
        print(f"      energy identity residual {rows[1][2]:.2e} J of particle change {rows[1][4]:.3e} J; "
              f"canonical residual {rows[1][3]:.2e} kg m/s")
        print(f"      Var(E)(0) = {var0:.10e} J^2; Delta Var(E) = {rows[0][5]:.10e}, {rows[1][5]:.10e} J^2 (t = T, 2T)")
    # Sizing facts for the engine fixture of FWE26 (plan section 5.4). Events
    # per particle over a horizon t at pitch step h: sum_sigma 2 D_sigma t/h^2
    # at the source, both branch bins frozen at W0. Bin quanta per particle:
    # W0/(|a_i| h) with a_i = (w_tot/N) Gamma u p'/2.
    rates = {}
    for s in (+1, -1):
        e_w, p_w, z, gam, u = orbit(p_par0, p_perp0, s)
        rates[s] = (w_bins[s] * OneBranch(e_w, p_w, gam, u, k_hi - k_lo).d(z), abs(gam * u * p_w / 2))
    for h in (1 / 32, 1 / 128, 1 / 256):
        ev = sum(2 * rates[s][0] * 2 * t_end / h ** 2 for s in (+1, -1))
        print(f"  engine sizing: h = 1/{int(round(1/h))}: about {ev:.1f} events per particle by 2T")
    ev256 = sum(2 * rates[s][0] * 2 * t_end * 256 ** 2 for s in (+1, -1))
    for nsz in (16, 64, 256):
        quanta = min(w_bins[s] / (w_tot / nsz * rates[s][1] / 256) for s in (+1, -1))
        # Every event changes one of the two bins that all N particles read,
        # so it re-prepares N particles: N * events * N per replica.
        prep = nsz * ev256 * nsz
        print(f"  engine sizing: N = {nsz}, h = 1/256: each bin holds {quanta:.0f} transfer quanta of one particle; "
              f"about {prep:.2e} re-preparations per replica, {prep*1024*1e-6/3600:.2f} h for 1,024 replicas at 1 us each")
    ds = sorted(res, reverse=True)
    out = {"events_2T": {}, "cont": {}, "err": {}}
    for h in (1 / 32, 1 / 128, 1 / 256):
        out["events_2T"][h] = sum(2 * rates[s][0] * 2 * t_end / h ** 2 for s in (+1, -1))
    for k, tname in ((0, "T"), (1, "2T")):
        for idx, name in ((0, "W+/W+0"), (1, "W-/W-0")):
            seq = [res[d][k][idx] for d in ds]
            cont = richardson(seq)[-1]
            errs = [s - cont for s in seq]
            out["cont"][(name, tname)] = cont
            out["err"][(name, tname)] = dict(zip(ds, errs))
            print(f"  {name}({tname}): continuum {cont:.12f}; errors " + ", ".join(f"{x:+.3e}" for x in errs)
                  + f"; order {math.log(abs(errs[0]/errs[1]),2):.4f}")
        # Evolving-bin continuum target of the third scored mean (review 5).
        seq = [res[d][k][5] for d in ds]
        cont = richardson(seq)[-1]
        errs = [s - cont for s in seq]
        out["cont"][("DeltaVar(E)", tname)] = cont
        out["err"][("DeltaVar(E)", tname)] = dict(zip(ds, errs))
        print(f"  Delta Var(E)({tname}), both bins evolving: continuum {cont:.10e} J^2; errors "
              + ", ".join(f"{x:+.3e}" for x in errs) + f" J^2 (relative "
              + ", ".join(f"{x/cont:+.2e}" for x in errs) + f"); order {math.log(abs(errs[0]/errs[1]),2):.4f}")
    return out


# --------------------------------------------------------------------------
# Shared helpers of the review-1 sections S5I, S6P, S7, S8 and S9 (plan
# section 12, "Independent review 1"). They restate F2 (plan section 5.4) and
# the one-particle jump law (moment-matched A2 rates, A4 two-branch maps) in
# vectorized form. Like the rest of this script they read no srcSEP source.
# --------------------------------------------------------------------------
def f2_setup():
    """F2 constants of plan section 5.4, as section_s5 derives them.

    Returns the per-branch k* [1/m] at the source, the common bin edges
    k_lo, k_hi [1/m], the frozen bin energies W0 [J magnetic] (8 A2 quanta of
    one w = 1e6 particle at h = 1/32 per branch) and the horizon T [s]."""
    p_par0, p_perp0, _ = plasma_source()
    gam = wave_gamma(VA0)
    ks = {s: k_star(orbit(p_par0, p_perp0, s)[1], gam) for s in (+1, -1)}
    k_lo = max(ks.values()) / 0.85
    k_hi = 20.0 * max(ks.values())
    w_bins = {}
    for s in (+1, -1):
        e_w, p_w, z, g, u = orbit(p_par0, p_perp0, s)
        w_bins[s] = 8 * abs(W_REP * g * u * p_w / 2) / 32
    e_w, p_w, z, g, u = orbit(p_par0, p_perp0, +1)
    t_end = S5_LD ** 2 / (2 * w_bins[+1] * OneBranch(e_w, p_w, g, u, k_hi - k_lo).d(z))
    return dict(ks=ks, k_lo=k_lo, k_hi=k_hi, w_bins=w_bins, t_end=t_end)


def evolving_rhs(mesh, w_tot):
    """Right-hand side of the S5b system (both bins evolving), as in section_s5b.

    y = (n_nodes, W+, W-): populations are fractions of the represented
    weight w_tot; dW_sigma/dt = -(1/2) w_tot sum_i E_i F_sigma,i (magnetic J)."""
    e = mesh.E.ravel()
    a_p, a_m = mesh.ops[+1], mesh.ops[-1]
    nn = len(e)

    def rhs(t, y):
        n = y[:nn]
        fp = y[nn] * (a_p @ n)
        fm = y[nn + 1] * (a_m @ n)
        return np.concatenate([fp + fm, [-0.5 * w_tot * (e @ fp), -0.5 * w_tot * (e @ fm)]])
    return rhs


def keyed_uniform(seed, particle, event, slot):
    """Counter-based open-interval uniform U(0,1) from (seed, particle, event, slot).

    SplitMix64 finalizer of a linear combination of the four keys. The same
    key gives the same value in every run and for every outer step count K,
    which is the common-random-number device of the S8 pilot (plan 5.7). It is
    a planning generator only; it imitates the keyed-stream idea of parent plan
    section 2, not the production KeyedRandomStream algorithm."""
    with np.errstate(over="ignore"):
        z = (np.uint64(seed) + np.asarray(particle).astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
             + np.asarray(event).astype(np.uint64) * np.uint64(0xD1B54A32D192ED03)
             + np.uint64(slot) * np.uint64(0x8CB92BA72F3D8DD7))
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        z = z ^ (z >> np.uint64(31))
    return unit_open_from_bits(z)


def unit_open_from_bits(z):
    """Map 64 random bits to the OPEN interval (0, 1), exactly representable.

    (k + 1/2) 2^-52 with k the top 52 bits. k + 1/2 needs 53 significant bits,
    so it is exact in binary64, and the result lies in
    [2^-53, 1 - 2^-53]. The earlier mapping, (k + 1/2) 2^-53 with 53 bits, is
    not representable for k >= 2^52: the top value rounded to exactly 1.0 and
    gave a zero optical depth from -log(U) (independent review 7, point 5)."""
    return ((np.asarray(z, dtype=np.uint64) >> np.uint64(12)).astype(np.float64) + 0.5) * (1.0 / 4503599627370496.0)


def check_unit_open():
    """Deterministic endpoint checks of the planning generator."""
    lo = float(unit_open_from_bits(np.array([0], dtype=np.uint64))[0])
    hi = float(unit_open_from_bits(np.array([0xFFFFFFFFFFFFFFFF], dtype=np.uint64))[0])
    # The key the review found to give exactly 1.0 under the earlier mapping.
    key = float(keyed_uniform(0x712B8ED5F99B32E6, np.array([0]), np.array([1]), 1)[0])
    assert lo == 2.0 ** -53 and 0.0 < lo, lo
    assert hi == 1.0 - 2.0 ** -53 and hi < 1.0, hi
    assert 0.0 < key < 1.0 and math.isfinite(-math.log(key)) and -math.log(key) > 0.0, key
    print(f"planning generator: all-zero bits -> {lo:.17g} (= 2^-53), all-one bits -> {hi:.17g} (= 1 - 2^-53); "
          f"key (0x712b8ed5f99b32e6, 0, 1, 1) -> {key:.17g}, optical depth {-math.log(key):.6e} > 0")


def branch_arrays(p_par, p_perp, sigma, va, b, vol, w, k_lo, k_hi, h):
    """Vectorized G4.branch for featherweight particles (frozen bin energy w).

    Inputs are plasma-frame momenta [kg m/s] (arrays), the branch sign, the
    background (v_A [m/s], B [T], V [m^3]), the magnetic bin energy w [J],
    the bin edges [1/m] and the pitch step h. Returns the up and down rates
    [1/s] (moment-matched A2 form q = w d/h^2 (1 +- h beta/2)), the two
    target momenta pairs, the plasma-frame energy change of an up move
    dE = Gamma u p' h [J] (affine in pitch, so a down move is -dE) and a flag
    for states whose pitch or either target leaves the bin's support."""
    u = sigma * va
    gam = 1.0 / math.sqrt(1.0 - (va / C_L) ** 2)
    e = np.sqrt((M_P * C_L ** 2) ** 2 + C_L ** 2 * (p_par ** 2 + p_perp ** 2))
    e_w = gam * (e - u * p_par)
    pp_w = gam * (p_par - u * e / C_L ** 2)
    p_w = np.hypot(pp_w, p_perp)
    z = pp_w / p_w
    ks = abs(Q_P) * b * gam / p_w
    bad = ~((z - h > 0) & (z + h <= ks / k_lo) & (z - h >= ks / k_hi))
    jac = gam * gam * (e_w + u * p_w * z) * p_w / C_L ** 2
    a0 = math.pi * MU0 * Q_P ** 2 / (vol * (k_hi - k_lo))
    d = a0 * (1 - z * z) / (z * jac)
    beta = -2 * z / (1 - z * z) - 1 / z
    q_up = w * d / h ** 2 * (1 + h * beta / 2)
    q_dn = w * d / h ** 2 * (1 - h * beta / 2)
    targets = []
    for dz in (h, -h):
        zt = z + dz
        targets.append((gam * (p_w * zt + u * e_w / C_L ** 2), p_w * np.sqrt(1 - zt * zt)))
    return q_up, q_dn, targets, gam * u * p_w * h, bad


def initial_f2(m, seed, sig0=None):
    """m initial states from the F2 chart Gaussian (plan 5.4), keyed by index.

    The chart offsets dC+ and dC- [J] have standard deviation sig0 source-orbit
    pitch units of the branch moving along each axis (dC-/dzeta_+ = 2 v_A
    Gamma p'_+, plan 2.2). Momenta follow eq. 2.2, written as offsets from the
    source so that p_perp^2 keeps its relative precision.

    The declared law is the Gaussian conditioned on the common support of
    both branches. This planning sampler draws the unconditioned Gaussian and
    does not reject: the weight outside the support is about 6e-32 of the
    total (S5 prints the mesh value), far below one draw in 2^18. The A5.7
    simulator and the engine fixture reject and redraw such a point with the
    next keyed draw (plan 5.4)."""
    sig0 = S5_SIG0 if sig0 is None else sig0
    p_par0, p_perp0, e0 = plasma_source()
    gam = wave_gamma(VA0)
    pw_p = orbit(p_par0, p_perp0, +1)[1]
    pw_m = orbit(p_par0, p_perp0, -1)[1]
    idx = np.arange(m)
    g1 = np.sqrt(-2 * np.log(keyed_uniform(seed, idx, 0, 101))) * np.cos(2 * np.pi * keyed_uniform(seed, idx, 0, 102))
    g2 = np.sqrt(-2 * np.log(keyed_uniform(seed, idx, 0, 103))) * np.cos(2 * np.pi * keyed_uniform(seed, idx, 0, 104))
    dcp = 2 * VA0 * gam * pw_m * sig0 * g1
    dcm = 2 * VA0 * gam * pw_p * sig0 * g2
    de = 0.5 * (dcp + dcm)
    dpp = (dcm - dcp) / (2 * VA0)
    pperp2 = p_perp0 ** 2 + (2 * e0 * de + de * de) / C_L ** 2 - (2 * p_par0 * dpp + dpp * dpp)
    return p_par0 + dpp, np.sqrt(pperp2), de


# --------------------------------------------------------------------------
# S5I. Numerics of the two-dimensional R for FWE24 (review-1 findings 5 and
# 10). I4 is a property of the semidiscrete operator: nonnegative
# off-diagonals, zero column sums and dW/dt proportional to W imply forward
# invariance of n >= 0 and W >= 0 in exact arithmetic. An explicit adaptive
# integrator does not inherit it: its trajectory may dip below zero within
# its error. Uniformization at frozen W, exp(A t) = sum_k Pois(k; L t) P^k
# with P = I + A/L >= 0, is a sum of nonnegative terms and is nonnegative in
# floating point. The wall rows bound the first-order wall error of plan 2.2
# at T and 2T by moving every support boundary inward by one mesh step.
# --------------------------------------------------------------------------
def section_s5i():
    print("== S5I two-dimensional R for FWE24: I4 structure, uniformization, negatives, wall at 2T ==")
    f2 = f2_setup()
    w_bins, t_end = f2["w_bins"], f2["t_end"]
    for delta in S5_DELTAS:
        mesh = TwoBranchMesh(delta, S5_SPAN, f2["k_lo"], f2["k_hi"], S5_SIG0)
        parts = []
        for s in (+1, -1):
            op = mesh.ops[s].tocsc()
            diag = op.diagonal()
            off = (op - sparse.diags(diag)).tocsc()
            colsum = np.abs(np.asarray(op.sum(axis=0))).ravel().max()
            parts.append(f"{s:+d}: min off-diagonal {off.min():.1e}, max diagonal {diag.max():.1e}, "
                         f"max |column sum|/max |diagonal| {colsum / np.abs(diag).max():.1e}")
        print(f"  operator structure, delta = {delta}: " + "; ".join(parts))
    for delta in S5_DELTAS[:2]:
        mesh = TwoBranchMesh(delta, S5_SPAN, f2["k_lo"], f2["k_hi"], S5_SIG0)
        a = (w_bins[+1] * mesh.ops[+1] + w_bins[-1] * mesh.ops[-1]).tocsr()
        lam = float(np.max(-a.diagonal()))
        p_mat = sparse.identity(a.shape[0], format="csr") + a / lam
        lt = lam * t_end
        kmax = int(lt + 12 * math.sqrt(lt) + 30)
        v = mesh.n0.copy()
        acc = np.zeros_like(v)
        logp = -lt
        for k in range(kmax + 1):
            acc += math.exp(logp) * v
            v = p_mat @ v
            logp += math.log(lt) - math.log(k + 1)
        ref = expm_multiply(a * t_end, mesh.n0)
        print(f"  uniformization at frozen W, delta = {delta}: Lambda T = {lt:.2f}, {kmax + 1} terms, "
              f"min entry of P {p_mat.min():.1e}, min population at T {acc.min():.1e}, "
              f"mass defect {abs(acc.sum() - 1):.1e}, max |difference from expm_multiply| {np.abs(acc - ref).max():.1e}")
    for delta in S5_DELTAS[:2]:
        mesh = TwoBranchMesh(delta, S5_SPAN, f2["k_lo"], f2["k_hi"], S5_SIG0)
        nn = mesh.n1 ** 2
        rhs = evolving_rhs(mesh, S5B_WEIGHT)
        y0 = np.concatenate([mesh.n0, [w_bins[+1], w_bins[-1]]])
        y0z = y0.copy()
        y0z[nn + 1] = 0.0
        for method in ("DOP853", "RK45"):
            for label, yy in (("both bins", y0), ("W- = 0 J", y0z)):
                sol = solve_ivp(rhs, (0, 2 * t_end), yy, method=method, rtol=1e-11, atol=1e-22)
                print(f"  {method} (rtol 1e-11, atol 1e-22), delta = {delta}, {label}: {sol.t.size} accepted steps, "
                      f"min population over steps {sol.y[:nn].min():.2e}, final W- {sol.y[nn + 1, -1]:.6e} J")
    for delta in S5_DELTAS[:2]:
        runs = []
        for shift in (0, 1):
            mesh = TwoBranchMesh(delta, S5_SPAN, f2["k_lo"], f2["k_hi"], S5_SIG0)
            if shift:
                for s in (+1, -1):
                    z = mesh.zeta[s]
                    mesh.ok[s] = (mesh.ok[s] & (z >= f2["ks"][s] / f2["k_hi"] + delta)
                                  & (z <= f2["ks"][s] / f2["k_lo"] - delta))
                mesh.build(S5_SIG0)
            nn = mesh.n1 ** 2
            y0 = np.concatenate([mesh.n0, [w_bins[+1], w_bins[-1]]])
            sol = solve_ivp(evolving_rhs(mesh, S5B_WEIGHT), (0, 2 * t_end), y0, method="DOP853",
                            rtol=1e-11, atol=1e-22, t_eval=[t_end, 2 * t_end])
            bad = (~(mesh.ok[+1] & mesh.ok[-1])).ravel()
            runs.append((sol.y, bad, nn))
        (y, bad, nn), (ys, _, _) = runs
        n1 = int(round(math.sqrt(nn)))
        edge = np.zeros((n1, n1), dtype=bool)
        edge[[0, -1], :] = True
        edge[:, [0, -1]] = True
        for k, name in ((0, "T"), (1, "2T")):
            print(f"  wall, delta = {delta}, {name}: mass outside a support {y[:nn, k][bad].sum():.2e}; chart-edge mass "
                  f"{y[:nn, k][edge.ravel()].sum():.2e}; supports moved "
                  f"inward by one delta change W+/W+0 by {(ys[nn, k] - y[nn, k]) / w_bins[+1]:+.2e} and "
                  f"W-/W-0 by {(ys[nn + 1, k] - y[nn + 1, k]) / w_bins[-1]:+.2e}")
    # Domain sensitivity (review 2, point 3): the chart half-width S5_SPAN
    # enlarged to 0.30 at delta = 0.006, with both bins evolving to 2T.
    dom = {}
    for span in (S5_SPAN, 0.30):
        mesh = TwoBranchMesh(S5_DELTAS[0], span, f2["k_lo"], f2["k_hi"], S5_SIG0)
        nn = mesh.n1 ** 2
        y0 = np.concatenate([mesh.n0, [w_bins[+1], w_bins[-1]]])
        sol = solve_ivp(evolving_rhs(mesh, S5B_WEIGHT), (0, 2 * t_end), y0, method="DOP853",
                        rtol=1e-11, atol=1e-22, t_eval=[t_end, 2 * t_end])
        dom[span] = (sol.y[nn] / w_bins[+1], sol.y[nn + 1] / w_bins[-1])
    for k, name in ((0, "T"), (1, "2T")):
        print(f"  domain, delta = {S5_DELTAS[0]}, {name}: half-width {S5_SPAN} -> 0.30 changes W+/W+0 by "
              f"{dom[0.30][0][k] - dom[S5_SPAN][0][k]:+.2e} and W-/W-0 by {dom[0.30][1][k] - dom[S5_SPAN][1][k]:+.2e}")


# --------------------------------------------------------------------------
# S6. G4: exact law of the split chronology for one particle with both
# branches (plan section 5.6). Perpendicular expansion U = H (0, y, z),
# B along x: p_par fixed, p_perp ~ exp(-H t), B ~ exp(-2 H t),
# V ~ exp(2 H t), v_A ~ exp(-H t), bin magnetic energy ~ exp(-H t) (WKB
# compression with theta = 2 H dt, no k shift because b.grad(U).b = 0).
# Strang chronology per outer step: M(dt/2), C(dt) on the background frozen
# at the step midpoint, M(dt/2). Between cuts the event tree is exact; the
# depth limit n sends paths with more than n events to an overflow class.
# --------------------------------------------------------------------------
class G4:
    def __init__(self, h=1.0 / 32, quanta=8, horizon=None, rate_h=None, depth=6):
        p_par0, p_perp0, _ = plasma_source()
        gam = wave_gamma(VA0)
        ks = [k_star(orbit(p_par0, p_perp0, s)[1], gam) for s in (+1, -1)]
        # A4 G2 bins: one k bin per branch, [min(k*)/2, 16 max(k*)].
        self.k_lo, self.k_hi = min(ks) / 2, 16 * max(ks)
        self.h, self.depth = h, depth
        self.x0 = (p_par0, p_perp0)
        self.H = 0.0   # the initial rate is evaluated on the t = 0 background
        self.w0 = {}
        for s in (+1, -1):
            e_w, p_w, z, g, u = orbit(p_par0, p_perp0, s)
            self.w0[s] = quanta * abs(W_REP * g * u * p_w / 2) * h
        lam0 = sum(sum(self.rates((p_par0, p_perp0, self.w0[+1], self.w0[-1]), 0.0)[s]) for s in (+1, -1))
        self.lam0 = lam0
        self.horizon = horizon if horizon is not None else 2.0 / lam0
        self.H = rate_h if rate_h is not None else 0.2 / self.horizon

    def background(self, t):
        """(B [T], V [m^3], v_A [m/s]) of the perpendicular expansion at t."""
        return (B0 * math.exp(-2 * self.H * t), VOL0 * math.exp(2 * self.H * t),
                VA0 * math.exp(-self.H * t))

    def branch(self, state, t, s):
        """Orbit, rates and the two staged targets of branch s at state."""
        p_par, p_perp, wp, wm = state
        b, vol, va = self.background(t)
        e_w, p_w, z, g, u = orbit(p_par, p_perp, s, va)
        ks = abs(Q_P) * b * g / p_w
        if not (z > 0 and self.k_lo <= ks / z <= self.k_hi):
            raise RuntimeError("G4 state left its bin")
        w = wp if s > 0 else wm
        a = W_REP * g * u * p_w / 2
        for dz in (self.h, -self.h):
            zt = z + dz
            if not (self.k_lo <= ks / zt <= self.k_hi):
                raise RuntimeError("G4 target needs an edge truncation")
            if w - a * dz <= 0:
                raise RuntimeError("G4 target needs a depletion truncation")
        jac = g * g * (e_w + u * p_w * z) * p_w / C_L ** 2
        a0 = math.pi * MU0 * Q_P ** 2 / (vol * (self.k_hi - self.k_lo))
        d = a0 * (1 - z * z) / (z * jac)
        beta = -2 * z / (1 - z * z) - 1 / z
        q_up = w * d / self.h ** 2 * (1 + self.h * beta / 2)
        q_dn = w * d / self.h ** 2 * (1 - self.h * beta / 2)
        targets = []
        for dz in (self.h, -self.h):
            zt = z + dz
            pp = g * (p_w * zt + u * e_w / C_L ** 2)
            pq = p_w * math.sqrt(1 - zt * zt)
            nw = (wp - a * dz, wm) if s > 0 else (wp, wm - a * dz)
            targets.append((pp, pq) + nw)
        return (q_up, q_dn), targets

    def rates(self, state, t):
        return {s: self.branch(state, t, s)[0] for s in (+1, -1)}

    def material(self, state, tau):
        p_par, p_perp, wp, wm = state
        f = math.exp(-self.H * tau)
        return (p_par, p_perp * f, wp * f, wm * f)

    def class_key(self, x, c, pc):
        """Class of a final state: (event count, plus-event count)."""
        return (c, pc)

    def run(self, k_steps, control=None, scheme="strang"):
        """Exact law after k_steps outer steps over the horizon.

        scheme 'strang' is the declared chronology M(dt/2) C(dt) M(dt/2) with
        the collision background at the step midpoint; 'lie' is C(dt) on the
        step-start background followed by M(dt) (control K14); 'start' is
        Strang with the collision background frozen at the step start
        (control K10). Returns {(count, plus_count): probability} plus the
        overflow mass, and the expectations of W+, W- [J] and E [J] over the
        non-overflow states (unnormalised). control='K8' keeps every
        particle's rates from before a cut until its first event after it
        (targets on the current orbit)."""
        pre = {"strang": 0.5, "lie": 0.0, "start": 0.5}[scheme]
        coll = {"strang": 0.5, "lie": 0.0, "start": 0.0}[scheme]
        dt = self.horizon / k_steps
        # atoms: list of (state, count, plus_count, prob, stale_rates or None)
        atoms = [(self.x0 + (self.w0[+1], self.w0[-1]), 0, 0, 1.0, None)]
        overflow = 0.0
        t = 0.0
        for step in range(k_steps):
            atoms = [(self.material(x, pre * dt), c, pc, p, sr) for (x, c, pc, p, sr) in atoms]
            tmid = t + coll * dt
            # Build the forest of event trees for this substep.
            nodes = []      # (state, count, plus_count)
            rows, cols, vals = [], [], []
            init = []
            stack = []
            for (x, c, pc, p, sr) in atoms:
                idx = len(nodes)
                nodes.append((x, c, pc))
                init.append((idx, p))
                stack.append((idx, sr))
            sink = None
            out_rate = {}
            while stack:
                idx, stale = stack.pop()
                x, c, pc = nodes[idx]
                total = 0.0
                children = []
                for s in (+1, -1):
                    (qu, qd), targets = self.branch(x, tmid, s)
                    if stale is not None:
                        qu, qd = stale[s]
                    for q, tgt in zip((qu, qd), targets):
                        total += q
                        children.append((q, tgt, s))
                if c >= self.depth:
                    if sink is None:
                        sink = len(nodes)
                        nodes.append((None, -1, -1))
                    rows.append(sink); cols.append(idx); vals.append(total)
                else:
                    for q, tgt, s in children:
                        if q == 0:
                            continue      # a depleted bin's branch has no event (G4-D only)
                        j = len(nodes)
                        nodes.append((tgt, c + 1, pc + (1 if s > 0 else 0)))
                        rows.append(j); cols.append(idx); vals.append(q)
                        stack.append((j, None))
                rows.append(idx); cols.append(idx); vals.append(-total)
            nn = len(nodes)
            gen = sparse.csr_matrix((vals, (rows, cols)), shape=(nn, nn))
            v0 = np.zeros(nn)
            for idx, p in init:
                v0[idx] += p
            v1 = expm_multiply(gen * dt, v0)
            new_atoms = []
            for idx, (x, c, pc) in enumerate(nodes):
                if x is None:
                    overflow += v1[idx]
                    continue
                if v1[idx] == 0.0:
                    continue
                # Under K8 the rates of the next substep stay as prepared now.
                stale = None
                if control == "K8":
                    stale = {s: self.branch(x, tmid, s)[0] for s in (+1, -1)}
                new_atoms.append((x, c, pc, v1[idx], stale))
            atoms = new_atoms
            atoms = [(self.material(x, (1 - pre) * dt), c, pc, p, sr) for (x, c, pc, p, sr) in atoms]
            t += dt
        law = {}
        # ew: sums over the resolved (non-overflow) paths of p W+, p W-, p E,
        # then p W+^2 and p W-^2. They are the moments of Y = W 1(n <= depth),
        # to which an overflow path contributes zero (review 5, point 2).
        ew = [0.0, 0.0, 0.0, 0.0, 0.0]
        for (x, c, pc, p, sr) in atoms:
            key = self.class_key(x, c, pc)
            law[key] = law.get(key, 0.0) + p
            ew[0] += p * x[2]
            ew[1] += p * x[3]
            e = math.sqrt((M_P * C_L ** 2) ** 2 + C_L ** 2 * (x[0] ** 2 + x[1] ** 2))
            ew[2] += p * e
            ew[3] += p * x[2] ** 2
            ew[4] += p * x[3] ** 2
        return law, overflow, ew


def truncated_moment_line(m1p, m2p, m1m, m2m, w0, depth, paths):
    """FWE27's scored statistic: Y = W 1(n <= depth), an overflow path counting as 0.

    m1, m2 are the tree sums of p W and p W^2 over the resolved paths, that is
    E[Y] and E[Y^2] exactly [J magnetic, J^2]. Printed in units of the
    compression-only value W0 e^(-0.2), with the per-path standard deviation and
    the standard error of the mean over `paths` replicas (the full replica
    count is the estimator's denominator)."""
    out = []
    for name, m1, m2, w in (("W+", m1p, m2p, w0[+1]), ("W-", m1m, m2m, w0[-1])):
        norm = w * math.exp(-0.2)
        sd = math.sqrt(max(m2 - m1 * m1, 0.0)) / norm
        out.append(f"E[{name} 1(n<={depth})]/({name}0 e^-0.2) = {m1 / norm:.9f}, per-path sd {sd:.6f}, "
                   f"SE {sd / math.sqrt(paths):.3e}")
    return "truncated (scored): " + "; ".join(out)


def section_s6():
    print("== S6 G4: exact law of the Strang chronology, one particle, two branches ==")
    g4 = G4()
    print(f"  bins [{g4.k_lo:.6e}, {g4.k_hi:.6e}] 1/m, 8 quanta per branch, h = 1/32, depth {g4.depth}")
    print(f"  Lambda0 = {g4.lam0:.7e} 1/s, horizon T = 2/Lambda0 = {g4.horizon:.4f} s, H = 0.2/T = {g4.H:.6e} 1/s")
    paths = 65536
    base = {}
    t0 = time.time()
    for k in (1, 2, 4):
        law, over, ew = g4.run(k)
        base[k] = (law, over, ew)
        counts = [sum(p for (c, pc), p in law.items() if c == n) for n in range(g4.depth + 1)]
        print(f"  K = {k}: P(n events) n=0..{g4.depth}: " + ", ".join(f"{x:.6f}" for x in counts)
              + f", overflow {over:.6f}; total {sum(counts)+over:.12f}")
        e_none = math.sqrt((M_P * C_L ** 2) ** 2 + C_L ** 2 * (g4.x0[0] ** 2 + (g4.x0[1] * math.exp(-g4.H * g4.horizon)) ** 2))
        mass = 1 - over
        print(f"      conditional E[W+ | n<=6]/W+0 = {ew[0]/mass/(g4.w0[+1]*math.exp(-0.2)):.9f}, E[W- | n<=6]/W-0 = {ew[1]/mass/(g4.w0[-1]*math.exp(-0.2)):.9f} "
              f"(relative to compression alone; a diagnostic); E[E] - E_material = {ew[2]/mass - e_none:.6e} J (non-overflow mean)")
        print("      " + truncated_moment_line(ew[0], ew[3], ew[1], ew[4], g4.w0, 6, paths))
    print(f"  (G4 trees took {time.time()-t0:.1f} s)")
    for k in (2, 4):
        law, over, ew = base[k]
        lawc, overc, _ = g4.run(k, control="K8")
        keys = set(law) | set(lawc)
        tv = 0.5 * sum(abs(law.get(q, 0) - lawc.get(q, 0)) for q in keys) + 0.5 * abs(over - overc)
        worst = 0.0
        for q in keys:
            p = law.get(q, 0.0)
            if p * paths >= 25:
                se = math.sqrt(p * (1 - p) / paths)
                worst = max(worst, abs(lawc.get(q, 0.0) - p) / se)
        print(f"  K8 (stale rates across a cut), K = {k}: TV distance {tv:.5f}, largest class deviation {worst:.2f} SE at {paths} paths")
    # Exact false-FAIL rates of the FWE27 class checks (review-1 finding 14):
    # for X ~ Binomial(paths, p), P(|X - paths p| > 6 sqrt(paths p (1-p))),
    # per class with expected count >= 25; the remaining classes and the
    # overflow are pooled into one class. The classes share replicas, so the
    # sum of their tails is a Bonferroni upper bound on the family-wise rate.
    from scipy.stats import binom
    for k in (2, 4):
        law, over, ew = base[k]
        checks, pooled = [], over
        for q, p in law.items():
            if p * paths >= 25:
                checks.append(p)
            else:
                pooled += p
        if pooled * paths >= 25:
            checks.append(pooled)
        rates = []
        for p in checks:
            mu, sd = paths * p, math.sqrt(paths * p * (1 - p))
            lo, hi = mu - 6 * sd, mu + 6 * sd
            rates.append((binom.cdf(math.ceil(lo) - 1, paths, p) + binom.sf(math.floor(hi), paths, p), p * paths))
        worst = max(rates)
        print(f"  FWE27 K = {k}: {len(checks)} class checks (pooled class {pooled:.6f}); exact six-SE false-FAIL rate: "
              f"largest {worst[0]:.2e} (expected count {worst[1]:.0f}), smallest expected count "
              f"{min(r[1] for r in rates):.0f}, Bonferroni upper bound on the family-wise rate {sum(r[0] for r in rates):.2e} "
              f"(normal tails {2 * 0.5 * math.erfc(6 / math.sqrt(2)):.2e} per check)")
    # Wrong-denominator example (review 5, point 2): a depth-2 tree has a large
    # overflow, so dividing the engine sum by the retained count instead of the
    # replica count gives the conditional mean, far from the truncated one.
    g2 = G4(depth=2)
    for k in (2,):
        law, over, ew = g2.run(k)
        norm = g2.w0[+1] * math.exp(-0.2)
        trunc, cond = ew[0] / norm, ew[0] / (1 - over) / norm
        se = math.sqrt(max(ew[3] - ew[0] ** 2, 0.0)) / norm / math.sqrt(paths)
        print(f"  denominator example, G4 depth 2, K = {k}: overflow {over:.6f}; truncated E[W+ 1(n<=2)]/(W+0 e^-0.2) = {trunc:.9f} "
              f"(SE {se:.3e} at {paths} paths); retained-count denominator gives {cond:.9f}, off by {(cond - trunc) / se:.0f} SE")
    p25 = 25.0 / paths
    sd25 = math.sqrt(paths * p25 * (1 - p25))
    rate25 = binom.cdf(math.ceil(25 - 6 * sd25) - 1, paths, p25) + binom.sf(math.floor(25 + 6 * sd25), paths, p25)
    print(f"  a class at the threshold, expected count 25: exact six-SE false-FAIL rate {rate25:.2e}")
    # Effect of the chronology itself: K = 1 versus K = 4 law difference.
    for k in (2, 4):
        law1 = base[1][0]
        lawk = base[k][0]
        keys = set(law1) | set(lawk)
        tv = 0.5 * sum(abs(law1.get(q, 0) - lawk.get(q, 0)) for q in keys) + 0.5 * abs(base[1][1] - base[k][1])
        print(f"  splitting effect on the law, K = 1 versus K = {k}: TV distance {tv:.6f} (overflow class included)")
    # Deterministic splitting order of the whole chronology on depth-4 trees:
    # successive differences of exact functionals of the split law. Order 2
    # for the declared Strang chronology, order 1 for Lie (K14) and for the
    # step-start collision background (K10).
    g4d = G4(depth=4)
    t0 = time.time()
    by_scheme = {}
    for scheme in ("strang", "lie", "start"):
        vals = []
        for k in (1, 2, 4, 8, 16):
            law, over, ew = g4d.run(k, scheme=scheme)
            p0 = law.get((0, 0), 0.0)
            vals.append((p0, ew[0] / g4d.w0[+1], ew[2] - (1 - over) * 0.0, over))
        for idx, name in ((0, "P(no event)"), (1, "E[W+ 1(n<=4)]/W+0")):
            seq = [v[idx] for v in vals]
            diffs = [seq[i] - seq[i + 1] for i in range(len(seq) - 1)]
            orders = [math.log(abs(diffs[i] / diffs[i + 1]), 2) for i in range(len(diffs) - 1)]
            print(f"  {scheme:6s} {name}: K=1..16 " + ", ".join(f"{s:.10f}" for s in seq)
                  + "; successive-difference orders " + ", ".join(f"{o:.4f}" for o in orders))
        by_scheme[scheme] = vals
    # FWE27 item 5: the n = 0 class of each control against the Strang law at
    # 65,536 paths, |dp|/sqrt(p (1 - p)/paths) with p the Strang value.
    for kk, idx in ((2, 1), (4, 2)):
        ps = by_scheme["strang"][idx][0]
        se = math.sqrt(ps * (1 - ps) / paths)
        pk10, pk14 = by_scheme["start"][idx][0], by_scheme["lie"][idx][0]
        print(f"  n = 0 class at K = {kk}: Strang {ps:.7f}; K10 {pk10:.7f} ({abs(pk10 - ps) / se:.1f} SE); "
              f"K14 {pk14:.7f} ({abs(pk14 - ps) / se:.1f} SE)")
    print(f"  (depth-4 splitting trees took {time.time()-t0:.1f} s)")


# --------------------------------------------------------------------------
# S6P. G4-2: the exact law of the declared Strang chronology for TWO
# particles sharing both bins (review-1 finding 11, the exact small-N
# alternative). Same background P and bins as G4; particle 1 is the A2
# source, particle 2 has the same speed at plasma-frame pitch 0.5. Each is a
# full w = 1e6 A2 particle, so every event of one changes the bin energy and
# therefore the rates of the other; the tree re-rates both after every event
# and at every cut. The horizon is 2/Lambda_pair (two events expected in
# total) with H = 0.2/horizon, as in G4. Depth 4 for the laws, depth 3 for
# the splitting orders (state count, see plan 5.6).
# --------------------------------------------------------------------------
class G4Pair(G4):
    def __init__(self, depth=4, second_pitch=0.5):
        super().__init__(depth=depth)
        gam = 1.0 / math.sqrt(1.0 - (V_SRC / C_L) ** 2)
        p = gam * M_P * V_SRC
        self.pair0 = ((self.x0[0], self.x0[1]), (second_pitch * p, math.sqrt(1 - second_pitch ** 2) * p))
        self.H = 0.0
        lam = 0.0
        for xj in self.pair0:
            st = (xj[0], xj[1], self.w0[+1], self.w0[-1])
            lam += sum(sum(self.branch(st, 0.0, s)[0]) for s in (+1, -1))
        self.lam_pair = lam
        self.horizon = 2.0 / lam
        self.H = 0.2 / self.horizon

    def material_pair(self, state, tau):
        parts, wp, wm = state
        f = math.exp(-self.H * tau)
        return (tuple((pp, pq * f) for pp, pq in parts), wp * f, wm * f)

    def children(self, state, t):
        """All (rate, child state, is_plus) of the two particles' four marks."""
        parts, wp, wm = state
        out = []
        for j in range(2):
            st = (parts[j][0], parts[j][1], wp, wm)
            for s in (+1, -1):
                (qu, qd), targets = self.branch(st, t, s)
                for q, tgt in zip((qu, qd), targets):
                    new = list(parts)
                    new[j] = (tgt[0], tgt[1])
                    out.append((q, (tuple(new), tgt[2], tgt[3]), s > 0))
        return out

    def run_pair(self, k_steps, control=None, scheme="strang"):
        """Exact law of the pair after k_steps; same conventions as G4.run.

        control 'K8' keeps the rates of both particles from before a cut
        until the first event after it (an event re-rates every reader)."""
        pre = {"strang": 0.5, "lie": 0.0, "start": 0.5}[scheme]
        coll = {"strang": 0.5, "lie": 0.0, "start": 0.0}[scheme]
        dt = self.horizon / k_steps
        atoms = [((self.pair0, self.w0[+1], self.w0[-1]), 0, 0, 1.0, None)]
        overflow = 0.0
        t = 0.0
        for _ in range(k_steps):
            atoms = [(self.material_pair(x, pre * dt), c, pc, p, sr) for (x, c, pc, p, sr) in atoms]
            tmid = t + coll * dt
            nodes, rows, cols, vals, init, stack = [], [], [], [], [], []
            for (x, c, pc, p, sr) in atoms:
                nodes.append((x, c, pc))
                init.append((len(nodes) - 1, p))
                stack.append((len(nodes) - 1, sr))
            sink = None
            while stack:
                idx, stale = stack.pop()
                x, c, pc = nodes[idx]
                kids = self.children(x, tmid)
                if stale is not None:
                    kids = [(q_old, tgt, plus) for q_old, (_, tgt, plus) in zip(stale, kids)]
                total = sum(q for q, _, _ in kids)
                if c >= self.depth:
                    if sink is None:
                        sink = len(nodes)
                        nodes.append((None, -1, -1))
                    rows.append(sink); cols.append(idx); vals.append(total)
                else:
                    for q, tgt, plus in kids:
                        nodes.append((tgt, c + 1, pc + (1 if plus else 0)))
                        rows.append(len(nodes) - 1); cols.append(idx); vals.append(q)
                        stack.append((len(nodes) - 1, None))
                rows.append(idx); cols.append(idx); vals.append(-total)
            nn = len(nodes)
            gen = sparse.csr_matrix((vals, (rows, cols)), shape=(nn, nn))
            v0 = np.zeros(nn)
            for idx, p in init:
                v0[idx] += p
            v1 = expm_multiply(gen * dt, v0)
            new_atoms = []
            for idx, (x, c, pc) in enumerate(nodes):
                if x is None:
                    overflow += v1[idx]
                    continue
                if v1[idx] == 0.0:
                    continue
                stale = [q for q, _, _ in self.children(x, tmid)] if control == "K8" else None
                new_atoms.append((x, c, pc, v1[idx], stale))
            atoms = [(self.material_pair(x, (1 - pre) * dt), c, pc, p, sr) for (x, c, pc, p, sr) in new_atoms]
            t += dt
        law, ew = {}, [0.0, 0.0, 0.0, 0.0]     # p W+, p W-, p W+^2, p W-^2 over resolved paths
        for (x, c, pc, p, sr) in atoms:
            law[(c, pc)] = law.get((c, pc), 0.0) + p
            ew[0] += p * x[1]
            ew[1] += p * x[2]
            ew[2] += p * x[1] ** 2
            ew[3] += p * x[2] ** 2
        return law, overflow, ew


def section_s6p():
    from scipy.stats import binom
    print("== S6P G4-2: exact law of the Strang chronology, two particles sharing both bins ==")
    t0 = time.time()
    g = G4Pair(depth=4)
    paths = 65536
    print(f"  bins [{g.k_lo:.6e}, {g.k_hi:.6e}] 1/m, 8 quanta per branch, h = 1/32; second particle at pitch 0.5; "
          f"Lambda_pair = {g.lam_pair:.7e} 1/s, horizon {g.horizon:.4f} s, H = {g.H:.6e} 1/s")
    base = {}
    for k in (1, 2, 4):
        law, over, ew = g.run_pair(k)
        base[k] = (law, over, ew)
        counts = [sum(p for (c, pc), p in law.items() if c == n) for n in range(g.depth + 1)]
        mass = 1 - over
        print(f"  K = {k}: P(n events) n=0..4: " + ", ".join(f"{x:.6f}" for x in counts)
              + f", overflow {over:.6f}; total {sum(counts) + over:.12f}; conditional E[W+ | n<=4]/(W+0 e^-0.2) "
              f"{ew[0] / mass / (g.w0[+1] * math.exp(-0.2)):.9f}, E[W- | n<=4]/(W-0 e^-0.2) {ew[1] / mass / (g.w0[-1] * math.exp(-0.2)):.9f} (diagnostic)")
        print("      " + truncated_moment_line(ew[0], ew[2], ew[1], ew[3], g.w0, 4, paths))
    for k in (2, 4):
        law, over, _ = base[k]
        for label, kw in (("K8", dict(control="K8")), ("K10", dict(scheme="start")), ("K14", dict(scheme="lie"))):
            lawc, overc, _ = g.run_pair(k, **kw)
            keys = set(law) | set(lawc)
            worst = 0.0
            for q in keys:
                p = law.get(q, 0.0)
                if p * paths >= 25:
                    worst = max(worst, abs(lawc.get(q, 0.0) - p) / math.sqrt(p * (1 - p) / paths))
            print(f"  {label} at K = {k}: largest class deviation {worst:.2f} SE at {paths} paths")
        checks, pooled = [], over
        for q, p in law.items():
            if p * paths >= 25:
                checks.append(p)
            else:
                pooled += p
        if pooled * paths >= 25:
            checks.append(pooled)
        fam = 0.0
        for p in checks:
            mu, sd = paths * p, math.sqrt(paths * p * (1 - p))
            fam += binom.cdf(math.ceil(mu - 6 * sd) - 1, paths, p) + binom.sf(math.floor(mu + 6 * sd), paths, p)
        print(f"  K = {k}: {len(checks)} class checks; Bonferroni upper bound on the family-wise six-SE false-FAIL rate {fam:.2e}")
    print(f"  (G4-2 laws took {time.time() - t0:.1f} s)")
    t0 = time.time()
    g3 = G4Pair(depth=3)
    for scheme in ("strang", "lie", "start"):
        vals = []
        for k in (1, 2, 4, 8, 16):
            law, over, ew = g3.run_pair(k, scheme=scheme)
            vals.append((law.get((0, 0), 0.0), ew[0] / g3.w0[+1]))
        for idx, name in ((0, "P(no event)"), (1, "E[W+ 1(n<=3)]/W+0")):
            seq = [v[idx] for v in vals]
            diffs = [seq[i] - seq[i + 1] for i in range(len(seq) - 1)]
            orders = [math.log(abs(diffs[i] / diffs[i + 1]), 2) for i in range(len(diffs) - 1)]
            print(f"  {scheme:6s} {name}: K=1..16 " + ", ".join(f"{s:.10f}" for s in seq)
                  + "; successive-difference orders " + ", ".join(f"{o:.4f}" for o in orders))
    print(f"  (depth-3 pair splitting trees took {time.time() - t0:.1f} s)")


# --------------------------------------------------------------------------
# S6D. G4-D: an exact small depletion fixture for the A5.7 simulator
# (review 3, point 4; plan sections 5.6 and A5.7). G4's particle, bins and
# background, but each branch bin holds only 1.5 of its own A2 quanta |a| h,
# so the second net draining move of a branch would overdraw its bin. The
# design rule (FINITE_WAVE_ENERGY_COLLISION_DESIGN.md section 4) then places
# the draining target at the depletion root, a distance W/|a| < h, and the
# rates are moment-matched to the actual distances h_-, h_+:
#   q_+ = (2D + b h_-)/(h_+ (h_- + h_+)),  q_- = (2D - b h_+)/(h_- (h_- + h_+)),
# with D = W d and b = W d beta (both linear in W). Because the draining
# distance is itself W/|a|, the draining rate does not vanish as W -> 0+.
# With the opposite distance fixed at h it tends to
#   d |a| (2/h + beta) for an upward drain   (h_+ = W/|a|, h_- = h),
#   d |a| (2/h - beta) for a downward drain  (h_- = W/|a|, h_+ = h),
# so the rates are not linear in W in this regime (review 6, point 2: an
# earlier version of this comment dropped the drift term beta). After the
# move the bin holds exactly 0 J and that branch has no further event.
# The cached-rate mutant keeps rates per unit bin energy prepared on the full
# geometry h_- = h_+ = h (the O(log N) path of A5.7 without its fallback) but
# still places the target at the root.
# --------------------------------------------------------------------------
class G4D(G4):
    def __init__(self, quanta=1.5, depth=6, cached=False):
        self.cached = cached
        self.root_limited = 0          # rate preparations on a root-limited geometry
        super().__init__(quanta=quanta, depth=depth)

    def class_key(self, x, c, pc):
        """(event count, plus-event count, plus bin empty, minus bin empty)."""
        return (c, pc, x[2] == 0.0, x[3] == 0.0)

    def branch(self, state, t, s):
        p_par, p_perp, wp, wm = state
        b, vol, va = self.background(t)
        e_w, p_w, z, g, u = orbit(p_par, p_perp, s, va)
        ks = abs(Q_P) * b * g / p_w
        if not (z > 0 and self.k_lo <= ks / z <= self.k_hi):
            raise RuntimeError("G4-D state left its bin")
        w = wp if s > 0 else wm
        if w == 0.0:
            return (0.0, 0.0), [state, state]      # depleted: no event on this branch
        a = W_REP * g * u * p_w / 2
        dist, empty = {}, {}
        for dz in (self.h, -self.h):
            if not (self.k_lo <= ks / (z + dz) <= self.k_hi):
                raise RuntimeError("G4-D target needs an edge truncation")
            left = w - a * dz
            dist[dz] = w / abs(a) if left < 0 else self.h
            empty[dz] = left <= 0
        jac = g * g * (e_w + u * p_w * z) * p_w / C_L ** 2
        a0 = math.pi * MU0 * Q_P ** 2 / (vol * (self.k_hi - self.k_lo))
        d = a0 * (1 - z * z) / (z * jac)
        beta = -2 * z / (1 - z * z) - 1 / z
        big_d, drift = w * d, w * d * beta
        hp, hm = dist[self.h], dist[-self.h]
        if hp < self.h or hm < self.h:
            self.root_limited += 1
        rp, rm = (self.h, self.h) if self.cached else (hp, hm)
        q_up = (2 * big_d + drift * rm) / (rp * (rp + rm))
        q_dn = (2 * big_d - drift * rp) / (rm * (rp + rm))
        if not (q_up >= 0 and q_dn >= 0):
            raise RuntimeError("G4-D rates need a positivity halving")
        targets = []
        for dz, sign in ((self.h, 1.0), (-self.h, -1.0)):
            zt = z + sign * dist[dz]
            pp = g * (p_w * zt + u * e_w / C_L ** 2)
            pq = p_w * math.sqrt(1 - zt * zt)
            nb = 0.0 if empty[dz] else w - a * sign * dist[dz]
            targets.append((pp, pq) + ((nb, wm) if s > 0 else (wp, nb)))
        return (q_up, q_dn), targets


def section_s6d():
    print("== S6D G4-D: exact law with depletion-limited targets (simulator fallback fixture) ==")
    from scipy.stats import binom
    paths = 65536
    g = G4D()
    print(f"  G4 particle, bins and background; 1.5 quanta per branch bin, h = 1/32, depth {g.depth}; "
          f"Lambda0 = {g.lam0:.7e} 1/s, horizon 2/Lambda0 = {g.horizon:.4f} s, H = 0.2/horizon = {g.H:.6e} 1/s")
    for k in (2, 4):
        g.root_limited = 0
        law, over, ew = g.run(k)
        prepared = g.root_limited
        gm = G4D(cached=True)
        lawm, overm, _ = gm.run(k)
        p_dep = {s: sum(p for key, p in law.items() if key[2 if s > 0 else 3]) for s in (+1, -1)}
        p_dep_m = {s: sum(p for key, p in lawm.items() if key[2 if s > 0 else 3]) for s in (+1, -1)}
        total = sum(law.values()) + over
        # The tree resolves only paths with at most `depth` events; the
        # emptied-bin sums are therefore joint with n <= depth, and the
        # unconditional probability lies between that and that plus overflow.
        print(f"  K = {k}: total probability {total:.12f}, overflow {over:.6f}; "
              f"P(plus bin emptied, n <= {g.depth}) {p_dep[+1]:.6f} (unconditional in [{p_dep[+1]:.6f}, {p_dep[+1] + over:.6f}]), "
              f"P(minus bin emptied, n <= {g.depth}) {p_dep[-1]:.6f} (in [{p_dep[-1]:.6f}, {p_dep[-1] + over:.6f}]); "
              f"root-limited rate preparations {prepared}")
        # Six-SE class checks (FWE27 convention): classes with expected count
        # >= 25 at 65,536 paths; the others and the overflow pooled.
        checks, pooled, pooled_m = [], over, overm
        for key, p in law.items():
            if p * paths >= 25:
                checks.append((key, p))
            else:
                pooled += p
                pooled_m += lawm.get(key, 0.0)
        for key, p in lawm.items():
            if key not in law:
                pooled_m += p
        if pooled * paths >= 25:
            checks.append(("pooled", pooled))
        rates, worst = [], (0.0, None)
        for key, p in checks:
            mu, sd = paths * p, math.sqrt(paths * p * (1 - p))
            rates.append(binom.cdf(math.ceil(mu - 6 * sd) - 1, paths, p) + binom.sf(math.floor(mu + 6 * sd), paths, p))
            pm = pooled_m if key == "pooled" else lawm.get(key, 0.0)
            dev = abs(pm - p) / math.sqrt(p * (1 - p) / paths)
            if dev > worst[0]:
                worst = (dev, key)
        keys = set(law) | set(lawm)
        tv = 0.5 * sum(abs(law.get(q, 0) - lawm.get(q, 0)) for q in keys) + 0.5 * abs(over - overm)
        print(f"      {len(checks)} class checks; exact six-SE false-FAIL rate: largest {max(rates):.2e}, "
              f"Bonferroni upper bound on the family-wise rate {sum(rates):.2e}")
        print(f"      cached-rate mutant: P(plus bin emptied, n <= {g.depth}) {p_dep_m[+1]:.6f}, P(minus, n <= {g.depth}) {p_dep_m[-1]:.6f}; "
              f"TV distance {tv:.5f}; largest class deviation {worst[0]:.1f} SE at {paths} paths (class {worst[1]})")

    # Deterministic limit check (review 6, point 2): approach depletion from
    # positive energy on each branch at the source state, then W = 0 exactly.
    p_par0, p_perp0, _ = plasma_source()
    b0, vol0, va0 = g.background(0.0)
    for sgn, name in ((+1, "plus"), (-1, "minus")):
        e_w, p_w, z, gam, u = orbit(p_par0, p_perp0, sgn, va0)
        a_slope = W_REP * gam * u * p_w / 2
        jac = gam * gam * (e_w + u * p_w * z) * p_w / C_L ** 2
        d = math.pi * MU0 * Q_P ** 2 / (vol0 * (g.k_hi - g.k_lo)) * (1 - z * z) / (z * jac)
        beta = -2 * z / (1 - z * z) - 1 / z
        up = a_slope > 0                      # an upward move drains when a > 0
        limit = d * abs(a_slope) * (2 / g.h + (beta if up else -beta))
        naive = 2 * d * abs(a_slope) / g.h
        w_small = 1e-6 * g.h * abs(a_slope)   # draining distance 1e-6 h
        wp, wm = (w_small, g.w0[-1]) if sgn > 0 else (g.w0[+1], w_small)
        q_up, q_dn = g.branch((p_par0, p_perp0, wp, wm), 0.0, sgn)[0]
        q = q_up if up else q_dn
        wz = (0.0, g.w0[-1]) if sgn > 0 else (g.w0[+1], 0.0)
        q_zero = g.branch((p_par0, p_perp0) + wz, 0.0, sgn)[0]
        # Assertions, not only prints (review 7). At a draining distance
        # delta = eps h the full formula equals the limit times h/(h + delta),
        # so the declared finite-distance tolerance is 2 eps = 2e-6 relative.
        if not abs(q / limit - 1) <= 2e-6:
            raise RuntimeError(f"S6D: {name} draining rate misses its limit: {q / limit - 1:+.3e}")
        if not (q_zero[0] == 0.0 and q_zero[1] == 0.0):
            raise RuntimeError(f"S6D: {name} branch has a nonzero rate at W = 0: {q_zero}")
        print(f"  depletion limit, {name} branch ({'upward' if up else 'downward'} drain): beta = {beta:.5f}; "
              f"limit d|a|(2/h {'+' if up else '-'} beta) = {limit:.7e} 1/s, {limit / naive - 1:+.2%} against 2 d|a|/h; "
              f"evaluator at a draining distance 1e-6 h: {q:.7e} 1/s (relative difference {q / limit - 1:+.1e}); "
              f"rates at W = 0 exactly: {q_zero[0]}, {q_zero[1]}; asserted: |relative difference| <= 2e-6, zero rates")


# --------------------------------------------------------------------------
# SX1. The two-cell migration fixture X1 (review 5, point 1; plan 5.9).
# Two equal fixture-S cells A = [0, L) and B = [L, 2L) in one tube: U = 0,
# fixed B, v_A and volume, G4's one bin per branch. B starts with 1.25 times
# A's bin energies. The reservoirs are the initial end cells (revision 1).
# The production donor-cell half step moves the fraction f = v_A (Dt/2)/L of
# a bin across each face: plus-branch bins travel towards +s, minus-branch
# bins towards -s. So after the first half step B's plus bin is
# 1.25 W + f (W - 1.25 W): the destination does NOT stay at 1.25 W.
# Particles stream by v_par Dt/2 per half step with unchanged momenta. No
# event fires in the scored run: clocks are constructed with anchor depth
# tau0 and their deadlines lie beyond the run.
# --------------------------------------------------------------------------
X1_F = 0.01          # donor fraction per half step [-]
X1_DT = 2.0          # outer step [s]
X1_TAU0 = 1.0        # constructed anchor optical depth [-]
X1_STEPS = 2


def section_sx1():
    print("== SX1 X1: two-cell migration fixture (bins, rates, clock and face fluxes) ==")
    g = G4(rate_h=0.0)                      # static background: B0, V0, v_A0
    length = VA0 * (X1_DT / 2) / X1_F
    gam = 1.0 / math.sqrt(1.0 - (V_SRC / C_L) ** 2)
    ptot = gam * M_P * V_SRC
    w = {+1: g.w0[+1], -1: g.w0[-1]}        # cell A initial bins [J magnetic]
    print(f"  L = v_A (Dt/2)/f = {length:.6e} m per cell, V = {VOL0:.1e} m^3 each, Dt = {X1_DT} s, f = {X1_F}; "
          f"cell A bins W+ = {w[+1]:.9e} J, W- = {w[-1]:.9e} J (8 quanta); cell B bins 1.25 times these")
    # Bin histories in units of cell A's initial bin of the same branch.
    a = {+1: 1.0, -1: 1.0}
    b = {+1: 1.25, -1: 1.25}
    res_lo, res_hi = dict(a), dict(b)
    hist = [("t = 0", dict(a), dict(b))]
    flux = []
    # One step beyond the published run: the candidate third step, which the
    # outer cap rejects (review 7, point 1).
    for step in range(1, X1_STEPS + 2):
        for half in ("first", "second"):
            # Signed face fluxes along +s in units of W: lower cap, shared face, upper cap.
            fp = (X1_F * res_lo[+1], X1_F * a[+1], X1_F * b[+1])
            fm = (-X1_F * a[-1], -X1_F * b[-1], -X1_F * res_hi[-1])
            a = {+1: a[+1] + fp[0] - fp[1], -1: a[-1] + fm[0] - fm[1]}
            b = {+1: b[+1] + fp[1] - fp[2], -1: b[-1] + fm[1] - fm[2]}
            hist.append((f"step {step}, after the {half} half step", dict(a), dict(b)))
            flux.append((step, half, fp, fm))
    for k, (label, ca, cb) in enumerate(hist):
        extra = " (candidate step, rolled back)" if k > 2 * X1_STEPS else ""
        print(f"  {label}{extra}: A (W+, W-)/W = ({ca[+1]:.9f}, {ca[-1]:.9f}); B = ({cb[+1]:.9f}, {cb[-1]:.9f})")
    step, half, fp, fm = flux[0]
    print(f"  face fluxes of the first half step, units of W (plus; minus), along +s: lower cap {fp[0]:+.6f}; {fm[0]:+.6f}, "
          f"shared face {fp[1]:+.6f}; {fm[1]:+.6f}, upper cap {fp[2]:+.6f}; {fm[2]:+.6f}")
    # Per-cell wave receipts in JOULES (review 6, point 1). The plus and minus
    # fluxes above are normalised by different bin energies, so they must be
    # converted before they are added; the total-wave factor 2 is applied once.
    jp = [x * w[+1] for x in fp]            # plus-branch fluxes [J magnetic]
    jm = [x * w[-1] for x in fm]            # minus-branch fluxes [J magnetic]
    rec_a = 2 * ((jp[1] - jp[0]) + (jm[1] - jm[0]))
    rec_b = 2 * ((jp[2] - jp[1]) + (jm[2] - jm[1]))
    caps = 2 * ((jp[2] - jp[0]) + (jm[2] - jm[0]))
    print(f"      per-cell wave receipt 2 (F_right - F_left) in J: A {rec_a:+.7e} (= -0.005 W-0), "
          f"B {rec_b:+.7e} (= +0.005 W+0); sum {rec_a + rec_b:+.7e} J = net exterior-cap receipt {caps:+.7e} J "
          f"(the shared face cancels; the caps do not)")
    print(f"      shared-face flux: plus {jp[1]:+.7e} J, minus {jm[1]:+.7e} J; a receipt OMITTED in one cell changes "
          f"that cell's residual by 2|F| = {2*abs(jp[1]):.7e} J (plus), {2*abs(jm[1]):.7e} J (minus); a REVERSED "
          f"receipt by 4|F| = {4*abs(jp[1]):.7e} J, {4*abs(jm[1]):.7e} J; the two-cell sum changes by the same amount")

    def total_rate(pitch, bins):
        state = (pitch * ptot, math.sqrt(1 - pitch * pitch) * ptot, bins[+1] * w[+1], bins[-1] * w[-1])
        r = g.rates(state, 0.0)
        return sum(r[+1]) + sum(r[-1]), sum(r[+1]), sum(r[-1])

    # Particles: key, pitch, start s/L.
    parts = (("M  (key 1)", 0.4, 0.7), ("M2 (key 4)", 0.4, 0.9), ("RA (key 2)", 0.2, 0.2), ("RB (key 3)", 0.2, 1.2))
    for name, pitch, s0 in parts:
        ds = V_SRC * pitch * (X1_DT / 2) / length
        pos = [s0 + ds * i for i in range(2 * (X1_STEPS + 1) + 1)]
        # Exact through t = 4 s (event-free); the last two positions lie in the
        # candidate third step and are streaming predictions (review 9, point 1).
        print(f"  {name}: pitch {pitch}, v_par = {V_SRC * pitch:.3e} m/s, {ds:.3f} L per half step; s/L at the half-step ends: "
              + ", ".join(f"{x:.2f}" for x in pos[:2 * X1_STEPS + 1])
              + "; candidate step, streaming prediction: " + ", ".join(f"{x:.2f}" for x in pos[2 * X1_STEPS + 1:]))
    q_one = total_rate(0.4, {+1: 1.0, -1: 1.0})
    print(f"  migrant at W: total rate {q_one[0]:.7e} 1/s (plus branch {q_one[1]:.7e}, minus branch {q_one[2]:.7e})")
    # M: prepared in A at the first Rebase of step 1 (bins after the first half
    # step), crosses during the second half step, re-rated in B at the final
    # Rebase of step 1 (cut t^1 = Dt) on B's bins after the second half step.
    q_src = total_rate(0.4, hist[1][1])[0]
    q_dst = total_rate(0.4, hist[2][2])[0]
    tau = X1_TAU0 - q_src * X1_DT
    print(f"  M: Q_source (A after the first half step) = {q_src:.9e} 1/s; Q_dest (B at t^1) = {q_dst:.9e} 1/s; "
          f"Q_dest/Q_source = {q_dst / q_src:.6f}")
    print(f"      residual at the cut: tau = tau0 - Q_source Dt = {tau:.9f}; new deadline t^1 + tau/Q_dest = "
          f"{X1_DT + tau / q_dst:.6f} s (run ends at {X1_STEPS * X1_DT:.1f} s); a stale source rate gives "
          f"{X1_DT + tau / q_src:.6f} s")
    print(f"      K16 (no re-rating): total rate off by (Q_source - Q_dest)/Q_dest = {(q_src - q_dst) / q_dst:+.4%}; "
          f"against the nominal 1.25 ratio the error would be {1 / 1.25 - 1:+.2%}")
    # M2: initialized in A on the t = 0 bins, crosses during the first half step
    # of step 1, re-rated in B at the first Rebase (cut t^0 = 0, zero elapsed).
    q_src2 = total_rate(0.4, hist[0][1])[0]
    q_dst2 = total_rate(0.4, hist[1][2])[0]
    print(f"  M2: Q_source (A at t = 0) = {q_src2:.9e} 1/s; Q_dest (B after the first half step) = {q_dst2:.9e} 1/s; "
          f"residual tau0 = {X1_TAU0} kept (zero elapsed); deadline tau0/Q_dest = {X1_TAU0 / q_dst2:.6f} s; "
          f"a stale source rate gives {X1_TAU0 / q_src2:.6f} s; K16 error {(q_src2 - q_dst2) / q_dst2:+.4%}")
    for name, pitch, cell in (("RA", 0.2, 1), ("RB", 0.2, 2)):
        q = total_rate(pitch, hist[1][cell])[0]
        print(f"  resident {name} (pitch {pitch}) is inside its bins; total rate after the first half step {q:.6e} 1/s")
    # When does each constructed clock (depth tau0 at t = 0) expire? In the
    # collision substep of step n a particle's rate is evaluated on its cell's
    # bins after the first half step of that step (hist index 2n - 1). The
    # cell is A (index 1) or B (index 2) for that substep. Each rate is held
    # for the whole substep, so the result is exact only up to the first
    # event: the first expiry time is a verified result, while the remaining
    # depths at the end of the candidate step use the PRE-COLLISION rates
    # (labelled so; review 8, point 1).
    plans = (("M", 0.4, (1, 2, 2)), ("M2", 0.4, (2, 2, 2)), ("RA", 0.2, (1, 1, 1)), ("RB", 0.2, (2, 2, 2)))
    clock = {}
    t_end = (X1_STEPS + 1) * X1_DT
    for name, pitch, cells in plans:
        depth, fired, rates_n = X1_TAU0, None, []
        for n, cell in enumerate(cells, start=1):
            q = total_rate(pitch, hist[2 * n - 1][cell])[0]
            rates_n.append(q)
            if fired is None and depth <= q * X1_DT:
                fired = (n - 1) * X1_DT + depth / q
            depth -= q * X1_DT
        clock[name] = (fired, depth, rates_n)
        note = (f"fires at {fired:.6f} s, inside the candidate third step [{X1_STEPS * X1_DT:.0f}, {t_end:.0f}) s"
                if fired is not None and fired >= X1_STEPS * X1_DT else
                ("fires at %.6f s, INSIDE the published run" % fired if fired is not None else
                 f"does not fire before {t_end:.0f} s at the pre-collision rates (remaining depth {depth:.6f})"))
        print(f"  clock of {name}: substep rates " + ", ".join(f"{q:.9f}" for q in rates_n) + f" 1/s; {note}")
    # After RB's first event (review 8, point 1). The event moves one quantum
    # of RB's branch between RB and that branch's bin of cell B: a branch-s
    # event with wave-frame pitch step dz changes W_s by -a dz (G4.branch),
    # [J magnetic]. The engine then re-rates every reader of B's bins, here M
    # and M2 (rates are linear in the bin energies), and re-arms RB from a new
    # keyed optical depth on its new orbit. RA reads cell A, which the event
    # does not change. The keyed marks and draws are not modelled here: this
    # prints, for each of the four possible first marks, the re-rated rates
    # and the depths at t_end if nothing else fires. A5.9 freezes the actual
    # sequence by applying each keyed mark in turn (plan 5.9).
    t_rb = clock["RB"][0]
    q_m = clock["M"][2][-1]                       # M and M2 read B's bins in the third substep
    wb = hist[2 * (X1_STEPS + 1) - 1][2]          # B after the first half step of the third step
    rb_state = (0.2 * ptot, math.sqrt(1 - 0.2 * 0.2) * ptot, wb[+1] * w[+1], wb[-1] * w[-1])
    q_rb = sum(sum(v) for v in g.rates(rb_state, 0.0).values())
    left = {nm: clock[nm][1] + q_m * (t_end - t_rb) for nm in ("M", "M2")}    # depths left at RB's event
    print(f"  after RB's first event at {t_rb:.6f} s the depths above no longer hold for M and M2: the event changes a bin of "
          f"B, so the engine re-rates them (pre-collision rate {q_m:.8f} 1/s) and re-arms RB (rate {q_rb:.8f} 1/s) from a new "
          f"keyed depth. Depths left at the event: M {left['M']:.6f}, M2 {left['M2']:.6f}")
    # The marks are listed in the ENGINE's order (review 9, point 1): A4
    # decision D6 fixes (branch, direction) = (+, -h), (+, +h), (-, -h), (-, +h)
    # (sep_finite_wave_a4_engine.h:20), and DrawMark selects the mark whose
    # half-open interval [c_(i-1), c_i) of cumulative rate fractions holds the
    # uniform (engine cpp:189). G4.branch returns (q_up, q_dn) and the targets
    # in the order (+h, -h), so -h is taken first here. Listing +h first would
    # assign the intervals to the wrong marks: a uniform of 0.20 selects
    # (+, -h) in the engine. Which uniform: Initialize arms every clock at
    # event index 0 and consumes the FIRST uniform of the stream
    # (seed, key, A4 OperatorId, 0); SetFixtureClock replaces the clock but not
    # the saved stream state, so RB's first mark uses the SECOND uniform of
    # (seed, 3, OperatorId, 0), and its next optical depth the first uniform at
    # event index 1. This planning script does not evaluate the production
    # stream, so no actual mark is printed; A5.9 freezes it.
    q_after = []
    cum = 0.0
    for s in (+1, -1):
        (qu, qd), targets = g.branch(rb_state, 0.0, s)
        for label, q, tgt in (("-h", qd, targets[1]), ("+h", qu, targets[0])):
            q_new = total_rate(0.4, {+1: tgt[2] / w[+1], -1: tgt[3] / w[-1]})[0]
            q_rb_new = sum(sum(v) for v in g.rates(tgt, 0.0).values())
            q_after.append(q_new)
            lo, cum = cum, cum + q / q_rb
            print(f"    RB mark ({'+' if s > 0 else '-'}, {label}), engine order, uniform interval [{lo:.4f}, {cum:.4f}) "
                  f"(probability {q / q_rb:.4f}): "
                  f"B (W+, W-)/W = ({tgt[2] / w[+1]:.6f}, {tgt[3] / w[-1]:.6f}); M and M2 re-rated to {q_new:.8f} 1/s "
                  f"({q_new / q_m - 1:+.3%}); depths at {t_end:.0f} s if nothing else fires: "
                  f"M {left['M'] - q_new * (t_end - t_rb):.6f}, M2 {left['M2'] - q_new * (t_end - t_rb):.6f}; "
                  f"RB re-armed at {q_rb_new:.6f} 1/s, probability of a second RB event before {t_end:.0f} s "
                  f"{1 - math.exp(-q_rb_new * (t_end - t_rb)):.3f} for a unit exponential depth")
    print(f"    RB's first mark is selected by the second uniform of the stream (seed, key 3, A4 OperatorId, event index 0); "
          f"the first was consumed when Initialize armed the clock that SetFixtureClock replaced")
    print(f"    over the four marks M's and M2's re-rated rate lies in [{min(q_after):.8f}, {max(q_after):.8f}] 1/s; "
          f"RA's depth is unchanged (cell A); a second RB event would re-rate M and M2 again")
    print(f"  candidate third step: by the streaming prediction at pitch 0.4, M2 reaches s/L = 2.10 > 2 in its second half "
          f"step (outer cap), after the collision substep [{X1_STEPS * X1_DT:.0f}, {t_end:.0f}) s; it holds unless M2 "
          f"fires in that substep, which the keyed sequence frozen by A5.9 decides")
    # A bounded sensitivity example for the *effective* campaign seed 64.
    # Each pair is (RB's mark uniform at index j, its waiting-time uniform
    # at j+1), represented exactly in binary64. These are test inputs from
    # the ordered key protocol for (64, 3, 0x4657454134, j), independent of
    # the geometry. A5.9 regenerates uniforms when deriving its own oracle.
    draws = (("0x1.e6a23a6469220p-3", "0x1.d725add0359dep-1"),
             ("0x1.a6a76a2f4982cp-2", "0x1.e66c7bd9d1408p-3"))
    time_rb, state = t_rb, rb_state
    remaining = dict(left)
    for index, (mark_bits, wait_bits) in enumerate(draws):
        # In this example both draws select the plus branch: first -h, then
        # +h. Check against the cumulative four-mark rate before using either
        # target. RB's next waiting time is -ln(U)/Q_RB on the updated state.
        up_down, targets = g.branch(state, 0.0, +1)
        total = sum(sum(pair) for pair in g.rates(state, 0.0).values())
        u = float.fromhex(mark_bits)
        cut = up_down[1] / total
        low, high = (0.0, cut) if index == 0 else (cut, sum(up_down) / total)
        assert low <= u < high
        state = targets[1 - index]
        rate_rb = sum(sum(pair) for pair in g.rates(state, 0.0).values())
        next_time = time_rb - math.log(float.fromhex(wait_bits)) / rate_rb
        assert time_rb < t_end and (next_time < t_end) == (index == 0)
        rate_m = total_rate(0.4, {+1: state[2] / w[+1], -1: state[3] / w[-1]})[0]
        print(f"  seed 64 event {index}: RB at {time_rb:.9f} s, M and M2 rate {rate_m:.10f} 1/s")
        for name in remaining:
            remaining[name] -= (min(next_time, t_end) - time_rb) * rate_m
            assert remaining[name] > 0  # neither waiting reader fires before the next cut
        time_rb = next_time
    relative = abs(clock["M"][1] - remaining["M"]) / remaining["M"]
    print(f"  seed 64 at 6 s: M depth {remaining['M']:.9f}, stale depth {clock['M'][1]:.9f}, "
          f"relative error {relative:.4%}")


# --------------------------------------------------------------------------
# SL1X. L1-X placement, signed sweeps and per-face pressure work (plan 5.8,
# FWE29 item 5; review 8 point 3 and review 9 point 2).
# Fixture X: U = a(t) (x, -y, 0), a(t) = a0/(1 + a0 t), ln(1 + a0 T) = 0.2
# over the G4 horizon T, K = 4 outer steps. The material map is
# x(t) = F(t) X with F = diag(1 + a0 t, 1/(1 + a0 t), 1) and no translation,
# so a material point keeps U_x = a0 X, and a cap at reference coordinate X
# with area A0/(1 + a0 t) sweeps A0 X Delta eps along +x over [t1, t2], with
# Delta eps = ln((1 + a0 t2)/(1 + a0 t1)) [m^3]. Outward from the cell that is
# -A0 X_lo Delta eps (lower cap) and +A0 X_hi Delta eps (upper cap); the
# side walls sweep -V Delta eps, so the three sum to zero (div U = 0). The
# production U*P_w pressure-work flux of a face is its outward sweep times the
# donor magnetic energy density (reservoir on an incoming characteristic,
# interior otherwise; the cell's interior on the side walls)
# (sep_polarized_wkb_transport.cpp:171-180, 484-488). In the first half step
# the interior equals the revision-1 reservoir, so all faces use one density
# per array and the three terms sum to zero: a check of the total alone
# cannot see a lost face offset by another. Later half steps need the
# interior bins after the k shift and the forced events, which A5.9 freezes.
# --------------------------------------------------------------------------
L1X_L0 = 2e8          # reference cell length along B [m]
L1X_XLO = 2e8         # reference lower-cap coordinate from the flow origin [m] (user-confirmed 2026-11-30)
L1X_K = 4             # outer steps


def section_sl1x():
    print("== SL1X L1-X: cap placement, signed sweeps and per-face pressure work ==")
    # L1-X runs over F2's horizon T (plan 5.8). The sweeps depend on a0 tau =
    # (e^0.2 - 1)/(2K) only, so they and the pressure work do not depend on T;
    # T fixes a0, the half-step times and the cap speeds.
    f2 = f2_setup()
    t_end = f2["t_end"]
    a0 = (math.exp(0.2) - 1) / t_end
    a_cap = VOL0 / L1X_L0                     # reference cap area A0 [m^2]
    x_lo, x_hi = L1X_XLO, L1X_XLO + L1X_L0
    print(f"  T = {t_end:.4f} s, a0 = {a0:.6e} 1/s, A0 = V/L0 = {a_cap:.6e} m^2, caps at reference x = {x_lo:.3e} and "
          f"{x_hi:.3e} m, cap speeds a0 X = {a0 * x_lo:.5e} and {a0 * x_hi:.5e} m/s")
    print(f"  outward first moments xx: lower {-x_lo * a_cap:.6e}, upper {x_hi * a_cap:.6e} m^3 (sum {x_hi * a_cap - x_lo * a_cap:.6e} "
          f"= V); side walls yy = zz = V = {VOL0:.6e} m^3")
    tau = t_end / L1X_K / 2
    first = None
    for i in range(2 * L1X_K):
        t1, t2 = i * tau, (i + 1) * tau
        de = math.log((1 + a0 * t2) / (1 + a0 * t1))
        lo, hi, lat = -a_cap * x_lo * de, a_cap * x_hi * de, -VOL0 * de
        first = first or (lo, hi, lat)
        print(f"  half step {i + 1} [{t1:.5f}, {t2:.5f}] s: Delta eps = {de:.9e}; outward sweeps lower {lo:+.6e}, "
              f"upper {hi:+.6e}, side walls {lat:+.6e} m^3 (sum {lo + hi + lat:+.1e})")
    # First half step: one magnetic density per array on every face. L1-X
    # puts each branch's F2 bin energy W0 in that branch's resonant
    # helicity array, a quarter per k bin (plan 5.8); the other arrays are 0.
    rho = {s: f2["w_bins"][s] / VOL0 for s in (+1, -1)}   # [J/m^3] summed over the four k bins
    lo, hi, lat = first
    for s in (+1, -1):
        print(f"  first half step, branch {s:+d} array (density {rho[s]:.6e} J/m^3): pressure work lower {rho[s] * lo:+.6e}, "
              f"upper {rho[s] * hi:+.6e}, side walls {rho[s] * lat:+.6e} J")
    tot = rho[+1] + rho[-1]
    print(f"  first half step, both arrays: lower {tot * lo:+.6e} J, upper {tot * hi:+.6e} J, side walls {tot * lat:+.6e} J; "
          f"sum {tot * (lo + hi + lat):+.1e} J")
    print(f"  controls, first half step: the lower cap's term reversed changes that face by {-2 * tot * lo:+.6e} J; the upper "
          f"cap's term omitted from the stage's sum changes the cap sum by {-tot * hi:+.6e} J; the total stays "
          f"{tot * (lo + hi + lat):+.1e} J only if another face compensates")
    l1x_forced_history(f2, a0, tau)


def l1x_forced_history(f2, a0, tau):
    """Planning trajectory for FWE29's one forced (+,+h) mark. All energies are magnetic J."""
    edges = np.geomspace(f2["k_lo"], f2["k_hi"], 5)
    widths = np.diff(edges)
    branches = (+1, -1)
    reservoir = {s: np.full(4, f2["w_bins"][s] / 4) for s in branches}
    bins = {s: reservoir[s].copy() for s in branches}
    p_par, p_perp, _ = plasma_source()
    h = 1 / 256
    for half in range(2 * L1X_K):
        t = half * tau
        stretch = (1 + a0 * (t + tau)) / (1 + a0 * t)
        strain = math.log(stretch)
        # WKB's donor fraction is integral(A v_A dt)/V = v_A0 tau/L0.
        # The old cell supplies outgoing waves and the side-wall pressure.
        # The inflow cap receives its branch's fixed reservoir density.
        fraction = VA0 * tau / L1X_L0
        for s in branches:
            old = bins[s]
            lower, upper = (reservoir[s], old) if s == +1 else (old, reservoir[s])
            pressure = (-strain * sum(lower), 2 * strain * sum(upper), -strain * sum(old))
            advected = (1 - fraction) * old + fraction * reservoir[s]
            # k_final = k_initial/stretch. Each final interval receives the
            # overlap of its preimage with each old constant-density interval.
            density = advected / widths
            mapped = []
            for low, high in zip(edges[:-1], edges[1:]):
                overlaps = np.minimum(high * stretch, edges[1:]) - np.maximum(low * stretch, edges[:-1])
                mapped.append(np.dot(np.maximum(overlaps, 0), density))
            bins[s] = np.array(mapped)
            # Only the lowest old bin meets the escape interval for this K.
            assert 1 < stretch < edges[1] / edges[0]
            escaped = density[0] * edges[0] * math.expm1(strain)
            total = sum(advected)
            assert min(mapped) > 0 and abs(sum(mapped) + escaped - total) <= 16 * np.spacing(total)
            print(f"  L1-X half {half+1}, branch {s:+d}: lower/upper/lateral pressure work [J] "
                  f"{pressure[0]:+.9e} {pressure[1]:+.9e} {pressure[2]:+.9e}; escaped {escaped:.9e} J")

        # The numerical trajectory uses the two midpoint updates of section
        # 4.2. The exact adiabatic map is scored separately in FWE29 item 2.
        p_par, p_perp = explicit_midpoint_rates(p_par, p_perp, x_strain_rates(a0 / (1 + a0 * (t + tau / 2))), tau)
        if half == 0:
            # Collision at t_clock=0, with background at t_background=tau.
            # In the + wave frame E' and p' are invariant and zeta -> zeta+h.
            # The bin pays w DeltaE/2 = w Gamma v_A p' h/2.
            scale = 1 + a0 * tau
            energy, p_wave, zeta, gamma, speed = orbit(p_par, p_perp, +1, VA0 * scale)
            kstar = k_star(p_wave, gamma, B0 * scale)
            bin_index = np.searchsorted(edges, kstar / zeta) - 1
            assert 0 <= bin_index < 4
            assert edges[bin_index] < kstar / (zeta + h) < kstar / zeta < edges[bin_index + 1]
            debit = W_REP * gamma * speed * p_wave * h / 2
            assert 0 < debit < bins[+1][bin_index]
            bins[+1][bin_index] -= debit
            p_par = gamma * (p_wave * (zeta + h) + speed * energy / C_L**2)
            p_perp = p_wave * math.sqrt(1 - (zeta + h)**2)
            print(f"  L1-X forced particle 1, (+,+h), zero-based bin {bin_index}: debit {debit:.9e} J")


# --------------------------------------------------------------------------
# S7. FWE26 power (review-1 findings 1 and 6). The frozen-bin Monte Carlo
# runs the one-particle two-branch jump law of F2 at h = 1/256 with both bins
# held at W0 (featherweight particles, the linear limit of the N-particle
# cell). For N particles of weight w_tot/N the bin change is
# W_sigma - W_sigma0 = -(w_tot/(2N)) sum_i DeltaE_sigma,i (magnetic J), so the
# per-replica standard deviation of W_sigma/W_sigma0 is
# w_tot sd(DeltaE_sigma)/(2 W_sigma0 sqrt(N)). Shared-bin correlations change
# this at O(1/N); the A5.7 pilot measures the finite-N values (plan D9).
# --------------------------------------------------------------------------
S7_PARTICLES = 1 << 18
S7_SEED = 20261129
S7_POWER_Z = 2.326347874     # one-sided normal quantile of detection probability 0.99
S7_SIM_RATIO = 16            # simulator replicas per engine replica (plan D10)
S7_US_PER_PREP = 1e-6        # s per engine re-preparation (A4's planning assumption)
S7_US_PER_SIM_EVENT = 1e-6   # s per simulator event (assumption, measured by the pilot)


def frozen_f2_mc(m, seed, h=1.0 / 256):
    """Featherweight F2 paths with both bins frozen at W0, to 2T.

    One clock per particle with the total rate Q of its four marks (two
    branches, two directions); the mark is chosen by a second keyed uniform
    in proportion to its rate. Records, per particle, the plasma-frame energy
    changes through each branch [J] at T and 2T and the event count."""
    f2 = f2_setup()
    w_bins, t_end, k_lo, k_hi = f2["w_bins"], f2["t_end"], f2["k_lo"], f2["k_hi"]
    pp, pq, e_off0 = initial_f2(m, seed)
    t = np.zeros(m)
    ev = np.zeros(m, dtype=np.int64)
    de = {+1: np.zeros(m), -1: np.zeros(m)}
    de_t = {+1: np.zeros(m), -1: np.zeros(m)}
    seen_t = np.zeros(m, dtype=bool)
    active = np.ones(m, dtype=bool)
    nbad = 0
    while active.any():
        a = np.nonzero(active)[0]
        rates, targets, steps = [], [], []
        for s in (+1, -1):
            qu, qd, tg, step, bad = branch_arrays(pp[a], pq[a], s, VA0, B0, VOL0, w_bins[s], k_lo, k_hi, h)
            nbad += int(bad.sum())
            rates += [qu, qd]
            targets += tg
            steps += [step, -step]
        qs = np.vstack(rates)
        qtot = qs.sum(axis=0)
        tn = t[a] - np.log(keyed_uniform(seed, a, ev[a] + 1, 1)) / qtot
        cross = a[(~seen_t[a]) & (tn > t_end)]
        for s in (+1, -1):
            de_t[s][cross] = de[s][cross]
        seen_t[cross] = True
        fire = tn < 2 * t_end
        fa = a[fire]
        cols = np.nonzero(fire)[0]
        u = keyed_uniform(seed, fa, ev[fa] + 1, 2) * qtot[fire]
        ch = np.minimum((u[None, :] > np.cumsum(qs[:, fire], axis=0)).sum(axis=0), 3)
        step = np.choose(ch, [steps[k][cols] for k in range(4)])
        plus = ch < 2
        de[+1][fa[plus]] += step[plus]
        de[-1][fa[~plus]] += step[~plus]
        pp[fa] = np.choose(ch, [targets[k][0][cols] for k in range(4)])
        pq[fa] = np.choose(ch, [targets[k][1][cols] for k in range(4)])
        ev[fa] += 1
        t[fa] = tn[fire]
        active[a[~fire]] = False
    return dict(de={"T": de_t, "2T": de}, events=ev, e_off0=e_off0, nbad=nbad, f2=f2)


def richardson_weights(sizes):
    """Exact weights of the Richardson extrapolant in 1/N that removes the
    1/N, ..., 1/N^(k-1) terms for k sizes; and its residual coefficient of
    the first uneliminated power 1/N^k (both as fractions)."""
    from fractions import Fraction as Fr
    k = len(sizes)
    # Solve sum_j w_j N_j^-p = delta_p0 for p = 0..k-1 exactly (Gauss-Jordan on fractions).
    rows = [[Fr(1, n ** p) for n in sizes] + [Fr(1 if p == 0 else 0)] for p in range(k)]
    for col in range(k):
        piv = next(i for i in range(col, k) if rows[i][col] != 0)
        rows[col], rows[piv] = rows[piv], rows[col]
        rows[col] = [x / rows[col][col] for x in rows[col]]
        for i in range(k):
            if i != col and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[col])]
    weights = [rows[i][k] for i in range(k)]
    resid = sum(w * Fr(1, n ** k) for w, n in zip(weights, sizes))
    return weights, resid


def section_s7(s5b, lattice_ratio=None):
    from fractions import Fraction as Fr
    print("== S7 FWE26 power: frozen-bin Monte Carlo at h = 1/256, replica sizing, reference qualification ==")
    t0 = time.time()
    r = frozen_f2_mc(S7_PARTICLES, S7_SEED)
    f2 = r["f2"]
    w0, t_end = f2["w_bins"], f2["t_end"]
    w_tot = S5B_WEIGHT
    m = S7_PARTICLES
    ev = r["events"]
    print(f"  {m} featherweight paths in {time.time() - t0:.1f} s (seed {S7_SEED}); targets outside a support: {r['nbad']}")
    print(f"  events per particle by 2T: Monte Carlo {ev.mean():.2f} (max {ev.max()}); "
          f"source-rate estimate of S5b {s5b['events_2T'][1 / 256]:.1f}")
    e0 = {}
    for tn in ("T", "2T"):
        for s in (+1, -1):
            x = r["de"][tn][s]
            print(f"  {tn}: branch {s:+d} per-particle DeltaE: mean {x.mean():+.4e} J (SE {x.std() / math.sqrt(m):.1e}), "
                  f"Var {x.var():.4e} J^2")
        tot = r["de"][tn][+1] + r["de"][tn][-1]
        print(f"  {tn}: Delta<E> per particle {tot.mean():+.3e} J, sd {tot.std():.3e} J, per-particle SNR {abs(tot.mean()) / tot.std():.4f}")
    # Mean-field signals of R (S5b, both bins evolving) and replica-level statistics.
    sig = {(name, tn): s5b["cont"][(name, tn)] - 1.0 for name in ("W+/W+0", "W-/W-0") for tn in ("T", "2T")}
    print("  mean-field signals |W/W0 - 1| (R, S5b): " + ", ".join(f"{k[0]}({k[1]}) {abs(v):.6f}" for k, v in sig.items()))
    stats = {}
    for n_rep in (16, 64, 256, 1024):
        reps = m // n_rep
        for tn in ("T", "2T"):
            for s, name in ((+1, "W+/W+0"), (-1, "W-/W-0")):
                x = 1.0 - w_tot / (2 * n_rep) * r["de"][tn][s][:reps * n_rep].reshape(reps, n_rep).sum(axis=1) / w0[s]
                c = x - x.mean()
                kurt = float(np.mean(c ** 4) / np.mean(c ** 2) ** 2)
                stats[(n_rep, name, tn)] = (x.mean(), x.std(ddof=1), kurt)
            # Delta Var(E): sample variance of the replica's particle energies at t minus at 0.
            e_start = r["e_off0"][:reps * n_rep].reshape(reps, n_rep)
            e_t = e_start + (r["de"][tn][+1] + r["de"][tn][-1])[:reps * n_rep].reshape(reps, n_rep)
            dv = e_t.var(axis=1, ddof=1) - e_start.var(axis=1, ddof=1)
            stats[(n_rep, "DeltaVar(E)", tn)] = (dv.mean(), dv.std(ddof=1), float("nan"))
    for n_rep in (16, 64, 256, 1024):
        line = []
        for name in ("W+/W+0", "W-/W-0", "DeltaVar(E)"):
            for tn in ("T", "2T"):
                mean, sd, kurt = stats[(n_rep, name, tn)]
                extra = f", kurtosis {kurt:.2f}" if name != "DeltaVar(E)" else ""
                line.append(f"{name}({tn}) mean {mean:.6g} sd {sd:.4g}{extra}")
        print(f"  N = {n_rep} ({m // n_rep} replicas): " + "; ".join(line))
    for tn in ("T", "2T"):
        sd1 = w_tot * r["de"][tn][+1].std() / (2 * w0[+1])
        print(f"  per-replica sd of W+/W+0 at {tn} from the one-particle variance: {sd1:.4f}/sqrt(N)")
    # Reviewer's figures: six combined SE (equal replicas R = 1024) relative to the signal.
    for tn in ("T", "2T"):
        vals = []
        for n_rep in (64, 256):
            sd = stats[(n_rep, "W+/W+0", tn)][1]
            vals.append(f"N = {n_rep}: {6 * math.sqrt(2) * sd / math.sqrt(1024) / abs(sig[('W+/W+0', tn)]):.3f}")
        print(f"  six combined SE / signal of W+/W+0 at {tn}, R = 1,024 per ensemble: " + ", ".join(vals))
    kurt64 = stats[(64, "W+/W+0", "T")][2]
    print(f"  N Var(W+): relative SE per ensemble sqrt((kurtosis-1)/R); six combined SE at R = 1,024: "
          f"{6 * math.sqrt(2 * (kurt64 - 1) / 1024):.3f}")
    for n_rep in (64, 256):
        sd = stats[(n_rep, "W+/W+0", "T")][1]
        reps = 2 * (6 * sd / (0.1 * abs(sig[("W+/W+0", "T")]))) ** 2
        cost = reps * n_rep ** 2 * ev.mean() * S7_US_PER_PREP / 3600
        print(f"  reviewer sizing (six combined SE = 10% of the T signal, equal ensembles): N = {n_rep}: "
              f"{reps:.2e} replicas, {cost:.1f} h engine")
    # Proposed sizing: detection probability 0.99 at the six-SE threshold for an
    # effect equal to the minimum detectable effect (MDE), simulator ensembles
    # S7_SIM_RATIO times larger than the engine's.
    kfac = math.sqrt(1 + 1 / S7_SIM_RATIO)
    zt = 6 + S7_POWER_Z
    print(f"  proposed sizing: R_sim = {S7_SIM_RATIO} R_eng; an MDE is detected with probability 0.99 when "
          f"MDE >= (6 + {S7_POWER_Z:.3f}) SE_comb, SE_comb = sd sqrt(1/R_eng + 1/R_sim)")
    # MDE per scored mean (plan D10): the stated fraction of that observable's
    # own EVOLVING-bin mean-field change at 2T (R, S5b), as an absolute effect
    # required at both T and 2T. N Var(W+) takes the same fraction, relative, at
    # both times. The count at each size is the ceiling of the largest
    # requirement over every scored observable and time (review 5, point 3).
    sig[("DeltaVar(E)", "T")] = s5b["cont"][("DeltaVar(E)", "T")]
    sig[("DeltaVar(E)", "2T")] = s5b["cont"][("DeltaVar(E)", "2T")]
    print(f"  evolving-bin continuum Delta Var(E) (R, S5b): T {sig[('DeltaVar(E)', 'T')]:.4e} J^2, "
          f"2T {sig[('DeltaVar(E)', '2T')]:.4e} J^2; frozen-bin Monte Carlo means at N = 64: "
          f"{stats[(64, 'DeltaVar(E)', 'T')][0]:.4e}, {stats[(64, 'DeltaVar(E)', '2T')][0]:.4e} J^2")
    means = ("W+/W+0", "W-/W-0", "DeltaVar(E)")
    chosen = {}
    for frac in (0.10, 0.20, 0.25):
        rows = []
        total = 0.0
        for n_rep in (64, 256):
            needs = {}
            for name in means:
                mde = frac * abs(sig[(name, "2T")])
                for tn in ("T", "2T"):
                    needs[(name, tn)] = (zt * kfac * stats[(n_rep, name, tn)][1] / mde) ** 2
            for tn in ("T", "2T"):
                kurt = stats[(n_rep, "W+/W+0", tn)][2]
                needs[("N Var(W+)", tn)] = (kurt - 1) * kfac ** 2 * (zt / frac) ** 2
            bind = max(needs, key=needs.get)
            need = math.ceil(needs[bind])
            cost = need * n_rep ** 2 * ev.mean() * S7_US_PER_PREP / 3600
            total += cost
            chosen[(frac, n_rep)] = (need, needs)
            rows.append(f"N = {n_rep}: R_eng {need} ({need:.2e}; binding {bind[0]} at {bind[1]}), {cost:.1f} h")
        print(f"    MDE {frac:.0%} of each mean's own 2T mean-field change, required at T and 2T, and {frac:.0%} relative "
              f"for N Var(W+): " + "; ".join(rows) + f"; engine total {total:.1f} h")
    # Achieved power at the 20% sizes: MDE/SE_comb per scored check (>= 6 + 2.326 = 8.326 by construction).
    for n_rep in (64, 256):
        need, needs = chosen[(0.20, n_rep)]
        cells = [f"{k[0]}({k[1]}) {zt * math.sqrt(need / v):.2f}" for k, v in needs.items()]
        print(f"    20% sizes, N = {n_rep}, R_eng = {need}: MDE/SE_comb " + ", ".join(cells))
    # Reference qualification algebra (plan 3.3): m_N = X + c1/N + c2/N^2 + c3/N^3 + ...
    sizes = (16, 64, 256, 1024)
    w_lo, res_lo = richardson_weights(sizes[:3])
    w_hi, res_hi = richardson_weights(sizes[1:])
    r1 = [Fr(-1, 3), Fr(4, 3)]
    r1_c2 = r1[0] * Fr(1, 64 ** 2) + r1[1] * Fr(1, 256 ** 2)
    r1_c3 = r1[0] * Fr(1, 64 ** 3) + r1[1] * Fr(1, 256 ** 3)
    print(f"  X2(16, 64, 256) weights {', '.join(str(w) for w in w_lo)}; residual {float(res_lo):.4e} c3 = c3/{1 / float(res_lo):.0f}")
    print(f"  first-order extrapolant (4 m_256 - m_64)/3 minus X2(16,64,256): "
          f"{float(r1_c2):+.4e} c2 {float(r1_c3 - res_lo):+.4e} c3 (it tests c2, not c3)")
    print(f"  X2(64, 256, 1024) weights {', '.join(str(w) for w in w_hi)}; residual {float(res_hi):.4e} c3 = c3/{1 / float(res_hi):.0f}")
    d_w = {16: w_lo[0], 64: w_lo[1] - w_hi[0], 256: w_lo[2] - w_hi[1], 1024: -w_hi[2]}
    print(f"  remainder check X2(16,64,256) - X2(64,256,1024) = {float(res_lo - res_hi):.4e} c3, "
          f"{float((res_lo - res_hi) / res_hi):.1f} times X2(64,256,1024)'s own c3 error")
    # Review 3, point 3: a passing remainder check does not bound X_2's error.
    # A c4 term chosen to cancel the check's c3 part leaves the check exactly
    # zero for any c3, while X_2 keeps an error proportional to c3. The c4 term
    # is smaller than the c3 term at N = 16, so it meets the series assumption.
    r4_lo = sum(w * Fr(1, n ** 4) for w, n in zip(w_lo, sizes[:3]))
    r4_hi = sum(w * Fr(1, n ** 4) for w, n in zip(w_hi, sizes[1:]))
    c4_null = -(res_lo - res_hi) / (r4_lo - r4_hi)
    print(f"  no remainder bound from the check: c4 = {float(c4_null):.4f} c3 makes X2(16,64,256) - X2(64,256,1024) "
          f"exactly 0 for every c3 (|c4 term/c3 term| at N = 16: {float(abs(c4_null) / 16):.4f}), while "
          f"X2(64,256,1024) keeps the error {float(res_hi + c4_null * r4_hi):.4e} c3 "
          f"(c4 alone: check {float(r4_lo - r4_hi):.4e} c4, {float((r4_lo - r4_hi) / r4_hi):.0f} times X2's c4 error)")
    se_x2 = math.sqrt(sum(float(w) ** 2 / n for w, n in zip(w_hi, sizes[1:])))
    se_x2lo = math.sqrt(sum(float(w) ** 2 / n for w, n in zip(w_lo, sizes[:3])))
    se_d = math.sqrt(sum(float(w) ** 2 / n for n, w in d_w.items()))
    print(f"  SE factors with R_q replicas per size (units sd_1/sqrt(R_q), sd_1 = one-particle sd): "
          f"X2(64,256,1024) {se_x2:.4f}, X2(16,64,256) {se_x2lo:.4f}, their difference {se_d:.4f}")
    sd1 = w_tot * r["de"]["2T"][+1].std() / (2 * w0[+1])
    sig2 = abs(sig[("W+/W+0", "2T")])
    for rq in (1e4, 1e5):
        cost = sum(rq * n * ev.mean() * S7_US_PER_SIM_EVENT for n in sizes) / 3600
        print(f"  R_q = {rq:.0e} per size: six SE of X2(64,256,1024) = {6 * se_x2 * sd1 / math.sqrt(rq):.2e} "
              f"({6 * se_x2 * sd1 / math.sqrt(rq) / sig2:.2%} of the 2T W+ signal); six SE of the remainder check "
              f"{6 * se_d * sd1 / math.sqrt(rq):.2e} (a consistency check, not a bound); simulator {cost:.1f} h at "
              f"{S7_US_PER_SIM_EVENT * 1e6:.0f} us per event")
    # Reachability (review 2, point 4): a bin holds 16 N quanta of one
    # particle, so 16 net draining moves of every particle empty it. Draining
    # moves raise the plus pitch (u > 0) and lower the minus pitch (u < 0);
    # the orbit and its support are unchanged by moves of its own branch.
    p_par0, p_perp0, _ = plasma_source()
    for s, sign in ((+1, +1), (-1, -1)):
        z0 = orbit(p_par0, p_perp0, s)[2]
        lo, hi = f2["ks"][s] / f2["k_hi"], f2["ks"][s] / f2["k_lo"]
        z16 = z0 + sign * 16 / 256
        print(f"  depletion reachability, branch {s:+d}: 16 draining moves take the pitch from {z0:.4f} to {z16:.4f}, "
              f"inside the support [{lo:.4f}, {hi:.4f}]: {lo < z16 < hi}")
    # Held-out N (review 2, point 3): X_2' - X_2 is proportional to m_16 minus
    # its prediction by the quadratic in 1/N through N = 64, 256, 1024.
    xs = [Fr(1, n) for n in sizes[1:]]
    x16 = Fr(1, 16)
    lag = []
    for j, xj in enumerate(xs):
        num, den = Fr(1), Fr(1)
        for k2, xk in enumerate(xs):
            if k2 != j:
                num *= x16 - xk
                den *= xj - xk
        lag.append(num / den)
    held = {16: Fr(1), 64: -lag[0], 256: -lag[1], 1024: -lag[2]}
    ratios = {n: d_w[n] / held[n] for n in sizes}
    print(f"  held-out N: X_2' - X_2 = {ratios[16]} x (m_16 - P(16)), P the quadratic in 1/N through N = 64, 256, 1024 "
          f"(ratio the same for every size: {len(set(ratios.values())) == 1})")
    se_x2_2t = 6 * se_x2 * sd1 / math.sqrt(1e5)
    for n_rep in (8, 16):
        sd = sd1 / math.sqrt(n_rep)
        print(f"  depletion at N = {n_rep}, 2T: a bin holds {16 * n_rep} quanta of one particle; emptying it is "
              f"{1 / sd:.1f} sd of W+/W+0; normal tail {0.5 * math.erfc(1 / sd / math.sqrt(2)):.1e} per replica")
    err = s5b["err"]
    for name in ("W+/W+0", "W-/W-0"):
        for tn in ("T", "2T"):
            e_h = abs(err[(name, tn)][0.006]) * ((1 / 256) / 0.006) ** 2
            factor = f"; A_h = {lattice_ratio:.3f} x that = {lattice_ratio * e_h:.2e}" if lattice_ratio else \
                "; A_h needs the S2 lattice/R ratio (run S2 in the same call)"
            print(f"  R error at delta = h = 1/256 for {name}({tn}): {e_h:.2e}{factor}")
    # The same allowance for the third scored mean, in J^2 and relative to its
    # own continuum value (review 5, point 3).
    for tn in ("T", "2T"):
        e_h = abs(err[("DeltaVar(E)", tn)][0.006]) * ((1 / 256) / 0.006) ** 2
        cont = s5b["cont"][("DeltaVar(E)", tn)]
        factor = f"; A_h = {lattice_ratio:.3f} x that = {lattice_ratio * e_h:.2e} J^2 ({lattice_ratio * e_h / cont:.2e} relative)" \
            if lattice_ratio else "; A_h needs the S2 lattice/R ratio (run S2 in the same call)"
        print(f"  R error at delta = h = 1/256 for DeltaVar(E)({tn}): {e_h:.2e} J^2{factor}")
    # Second pitch step for the qualification (review 2, point 3).
    e_128 = abs(err[("W+/W+0", "2T")][0.006]) * ((1 / 128) / 0.006) ** 2
    e_256 = abs(err[("W+/W+0", "2T")][0.006]) * ((1 / 256) / 0.006) ** 2
    if lattice_ratio:
        print(f"  h = 1/128: A_h(W+/W+0, 2T) = {lattice_ratio * e_128:.2e}; six SE of X_2 at R_q = 1e5 exceed "
              f"A_h(1/256) by {se_x2_2t / (lattice_ratio * e_256):.0f} and A_h(1/128) by {se_x2_2t / (lattice_ratio * e_128):.0f}")
    ev_ratio = s5b["events_2T"][1 / 128] / s5b["events_2T"][1 / 256]
    cost = sum(1e5 * n * ev.mean() * S7_US_PER_SIM_EVENT for n in sizes) / 3600 * ev_ratio
    print(f"  qualification at h = 1/128: events per particle {ev_ratio:.3f} of h = 1/256 (S5b estimate); "
          f"simulator {cost:.1f} h at R_q = 1e5 per size")


# --------------------------------------------------------------------------
# S8. FWE30 pilot in the linear limit (review-1 finding 11). Fixture P1
# (plan 5.7): F2's spectrum and initial Gaussian under background P with
# H T = 0.2, h = 1/256, the Strang chronology with K outer steps. The
# particles are featherweight: the bins change only by the exact compression
# factor exp(-H tau) of each material half step, so the paths are
# independent and the replica-level statistics follow from one-particle
# ones. Common random numbers: the clock depth of event j of particle i and
# its mark uniform are keyed by (i, j), the same for every K. Coupling
# through shared bins at N = 64 can only add path divergence, so the paired
# variances printed here are optimistic. Clock rule: one residual depth per
# particle, consumed at its total rate; at a cut it carries over and is
# re-rated (the A2 rule of plan 2.4).
# --------------------------------------------------------------------------
S8_PARTICLES = 1 << 20
S8_SEED = 20261130
S8_N = 64


def p1_run(m, seed, k_steps, scheme="strang", h=1.0 / 256):
    """Featherweight P1 paths under a declared chronology.

    scheme 'strang': M(Dt/2), C(Dt) on the background at t^(n+1/2), M(Dt/2).
    'start' (control K10): the same half steps, but the collision rates use
    B, V and v_A at t^n with the momenta and bins already at t^(n+1/2), the
    hybrid that plan 4.6 now declares. 'lie' (control K14): C(Dt) on the
    step-start background, then M(Dt). Returns per particle the magnetic
    energy delivered to each bin per unit weight [J], compressed by every
    later half step, and the final plasma-frame energy [J]."""
    f2 = f2_setup()
    w_bins, t_end, k_lo, k_hi = f2["w_bins"], f2["t_end"], f2["k_lo"], f2["k_hi"]
    rate_h = 0.2 / t_end
    pre = {"strang": 0.5, "lie": 0.0, "start": 0.5}[scheme]
    coll = {"strang": 0.5, "lie": 0.0, "start": 0.0}[scheme]
    pp, pq, _ = initial_f2(m, seed)
    idx = np.arange(m)
    ev = np.zeros(m, dtype=np.int64)
    tau = -np.log(keyed_uniform(seed, idx, ev, 1))
    c = {+1: np.zeros(m), -1: np.zeros(m)}
    w_now = dict(w_bins)
    dt = t_end / k_steps
    t0 = 0.0
    nbad = 0
    for _ in range(k_steps):
        f = math.exp(-rate_h * pre * dt)
        pq *= f
        for s in (+1, -1):
            w_now[s] *= f
            c[s] *= f
        tm = t0 + coll * dt
        b, vol, va = B0 * math.exp(-2 * rate_h * tm), VOL0 * math.exp(2 * rate_h * tm), VA0 * math.exp(-rate_h * tm)
        t = np.full(m, t0)
        t_stop = t0 + dt
        active = np.ones(m, dtype=bool)
        while active.any():
            a = np.nonzero(active)[0]
            qs, tg, st = [], [], []
            for s in (+1, -1):
                qu, qd, targets, step, bad = branch_arrays(pp[a], pq[a], s, va, b, vol, w_now[s], k_lo, k_hi, h)
                nbad += int(bad.sum())
                qs += [qu, qd]
                tg += targets
                st += [-0.5 * step, 0.5 * step]      # magnetic J per unit weight: -DeltaE/2
            qs = np.vstack(qs)
            q = qs.sum(axis=0)
            tn = t[a] + tau[a] / q
            fire = tn <= t_stop
            idle = a[~fire]
            tau[idle] -= q[~fire] * (t_stop - t[idle])
            active[idle] = False
            fa = a[fire]
            if fa.size:
                cols = np.nonzero(fire)[0]
                u = keyed_uniform(seed, fa, ev[fa], 2) * q[fire]
                ch = np.minimum((u[None, :] > np.cumsum(qs[:, fire], axis=0)).sum(axis=0), 3)
                pp[fa] = np.choose(ch, [tg[k][0][cols] for k in range(4)])
                pq[fa] = np.choose(ch, [tg[k][1][cols] for k in range(4)])
                tr = np.choose(ch, [st[k][cols] for k in range(4)])
                plus = ch < 2
                c[+1][fa[plus]] += tr[plus]
                c[-1][fa[~plus]] += tr[~plus]
                ev[fa] += 1
                t[fa] = tn[fire]
                tau[fa] = -np.log(keyed_uniform(seed, fa, ev[fa], 1))
        f = math.exp(-rate_h * (1 - pre) * dt)
        pq *= f
        for s in (+1, -1):
            w_now[s] *= f
            c[s] *= f
        t0 += dt
    e = np.sqrt((M_P * C_L ** 2) ** 2 + C_L ** 2 * (pp ** 2 + pq ** 2))
    return dict(c=c, e=e, ev=ev, nbad=nbad, w_bins=w_bins)


def section_s8():
    print("== S8 FWE30 pilot: P1 in the linear limit with common random numbers ==")
    t0 = time.time()
    m = S8_PARTICLES
    w_tot = S5B_WEIGHT
    runs = {k: p1_run(m, S8_SEED, k) for k in (2, 4, 8, 16)}
    runs["K10"] = p1_run(m, S8_SEED, 2, "start")
    runs["K14"] = p1_run(m, S8_SEED, 2, "lie")
    w0 = runs[2]["w_bins"]
    print(f"  {m} paths per scheme in {time.time() - t0:.1f} s (seed {S8_SEED}); events per particle by T "
          + ", ".join(f"K={k} {runs[k]['ev'].mean():.2f}" for k in (2, 4, 8, 16))
          + "; targets outside a support " + ", ".join(f"{runs[k]['nbad']}" for k in runs))
    # Per-particle observable x such that a replica of N particles of weight
    # w_tot/N has mean(x over the replica) as its observable: x = w_tot c/W0
    # for the bins, and the plasma-frame energy change [J] for the particles.
    obs = {}
    for key, run in runs.items():
        obs[key] = {"W+/W+0": w_tot * run["c"][+1] / w0[+1], "W-/W-0": w_tot * run["c"][-1] / w0[-1],
                    "<E>": run["e"]}
    worst_cost = 0.0
    for name in ("W+/W+0", "W-/W-0", "<E>"):
        unit = "J" if name == "<E>" else ""
        print(f"  {name}:")
        diffs = {}
        for k in (2, 4, 8):
            d = obs[k][name] - obs[2 * k][name]
            sd_k = obs[k][name].std()
            diffs[k] = (d.mean(), d.std())
            print(f"    D_{k} = X_{k} - X_{2 * k}: {d.mean():+.3e} {unit} (SE {d.std() / math.sqrt(m):.1e}); paired sd per path "
                  f"{d.std():.3e}, unpaired sd per path {sd_k:.3e}, CRN variance ratio {d.var() / (2 * sd_k ** 2):.2e}")
        # Paths needed so that the order estimate p = log2(D_k/D_2k) has SE <= 1/6,
        # which excludes order 1 at six SE when the order is 2. D_2 itself is
        # barely resolved, so the model takes the optimistic (large) value
        # |D_2| + 3 SE, D_2k = D_k/4 (order 2), and the measured paired sd: the
        # printed counts and costs are lower estimates.
        d2 = abs(diffs[2][0]) + 3 * diffs[2][1] / math.sqrt(m)
        model = {2: d2, 4: d2 / 4, 8: d2 / 16}
        print(f"    optimistic order-2 model: D_2 = {d2:.2e} {unit}, D_4 = {d2 / 4:.2e}, D_8 = {d2 / 16:.2e}")
        for k in (2, 4):
            rel = math.hypot(diffs[k][1] / model[k], diffs[2 * k][1] / model[2 * k])
            paths = (rel * 6 / math.log(2)) ** 2
            # Engine cost: a replica of S8_N particles re-prepares S8_N particles per event, for K, 2K and 4K.
            cost = paths / S8_N * S8_N ** 2 * runs[2]["ev"].mean() * 3 * S7_US_PER_PREP / 3600
            worst_cost = max(worst_cost, cost)
            print(f"    order from (D_{k}, D_{2 * k}) at SE(p) <= 1/6: {paths:.2e} paths = {paths / S8_N:.2e} replicas "
                  f"of N = {S8_N}, engine {cost:.0f} h")
        for ctl in ("K10", "K14"):
            d = obs[ctl][name] - obs[2][name]
            sd_rep = obs[2][name].std() / math.sqrt(S8_N)
            kfac = math.sqrt(1 + 1 / S7_SIM_RATIO)
            need = (10 * kfac * sd_rep / abs(d.mean())) ** 2
            cost = need * S8_N ** 2 * runs[2]["ev"].mean() * S7_US_PER_PREP / 3600
            print(f"    {ctl} - Strang at K = 2: {d.mean():+.3e} {unit} (SE {d.std() / math.sqrt(m):.1e}); per-replica sd at "
                  f"N = {S8_N} {sd_rep:.3e}; engine replicas for a 10 combined-SE effect {need:.2e} ({cost:.1f} h)")
    print(f"  largest engine cost of an order criterion above (lower estimate): {worst_cost:.0f} h")
    print(f"  an effect of ten combined SE passes a six-SE check with probability "
          f"{0.5 * math.erfc(4 / math.sqrt(2)) - 0.5 * math.erfc(16 / math.sqrt(2)):.2e} (normal tails)")


# --------------------------------------------------------------------------
# S9. Planning magnitudes of the A5.12 mutants and controls (review-1
# finding 7) and of the zero-scattering mover's step error (finding 8).
# Each line gives the size of the defect in the quantity its declared
# detector compares, so that the margin over that detector's tolerance is
# explicit. Fixture times follow G4 (plan 5.6) with K = 4 unless stated.
# --------------------------------------------------------------------------
def explicit_midpoint_p(p_par, p_perp, rate_h, tau, calls=1):
    """Declared zero-scattering material step for background P (plan 4.2).

    Each call of duration dt is two explicit-midpoint half steps of the
    coupled (ln p, mu) characteristic, each of duration dt/2, with
    d ln p/dt = -H (1 - mu^2) and dmu/dt = H mu (1 - mu^2) (plan 2.6). Written
    from the plan's description of the step, not from the production code."""
    p = math.hypot(p_par, p_perp)
    mu = p_par / p
    lnp = math.log(p)
    f = lambda m_: (-rate_h * (1 - m_ * m_), rate_h * m_ * (1 - m_ * m_))
    dt = tau / calls
    for _ in range(2 * calls):
        d = dt / 2
        g = f(mu)
        mu_mid = mu + 0.5 * d * g[1]
        g = f(mu_mid)
        lnp += d * g[0]
        mu += d * g[1]
    p = math.exp(lnp)
    return p * mu, p * math.sqrt(1 - mu * mu)


def explicit_midpoint_rates(p_par, p_perp, rates, tau, calls=1):
    """The declared step of explicit_midpoint_p for a general frozen background.

    rates(mu) returns (d ln p/dt, dmu/dt) [1/s] of the frozen background of
    the call. Two explicit-midpoint half steps of duration dt/2 per call."""
    p = math.hypot(p_par, p_perp)
    mu = p_par / p
    lnp = math.log(p)
    dt = tau / calls
    for _ in range(2 * calls):
        d = dt / 2
        g = rates(mu)
        mu_mid = mu + 0.5 * d * g[1]
        g = rates(mu_mid)
        lnp += d * g[0]
        mu += d * g[1]
    p = math.exp(lnp)
    return p * mu, p * math.sqrt(1 - mu * mu)


def x_strain_rates(a_rate, mode="full"):
    """Production focused-transport rates (plan 2.6) for fixture X: div U = 0,
    bb:grad U = a [1/s], uniform B along the line. 'full' is the
    FullGyrotropic form; 'reduced' is ReducedFieldAligned1D with the
    compatibility parallel gradient left at 0, the adapter-default mutant."""
    if mode == "full":
        return lambda m_: (-0.5 * (3 * m_ * m_ - 1) * a_rate, -1.5 * a_rate * m_ * (1 - m_ * m_))
    return lambda m_: (0.0, 0.0)


def section_s9():
    print("== S9 planning magnitudes of the A5.12 mutants and controls ==")
    ob, _, ks = a2_orbit()
    l, x, r = 0.25, 0.5, 0.75
    exact_p = math.log(1.25) / math.log(15.0 / 7.0)
    jd = lambda z: ob.a0 * (1 - z * z) / z        # J d [kg/m], plan 2.1
    for faces in (8, 512):
        nodes = np.linspace(l, r, faces + 1)
        out = []
        for name, kap in (("midpoint", lambda a, b: jd(0.5 * (a + b)) / (b - a)),
                          ("arithmetic-mean", lambda a, b: 0.5 * (jd(a) + jd(b)) / (b - a))):
            res = [1.0 / kap(nodes[i], nodes[i + 1]) for i in range(faces)]
            s = np.concatenate([[0.0], np.cumsum(res)])
            out.append(f"{name} {abs((s / s[-1])[faces // 2] - exact_p):.2e}")
        print(f"  FWE24 item 1 (hit probability, bound 1e-13), {faces} faces: " + ", ".join(out))
    # FWE24 item 3 (I5): the module's measure replaced by the dual-cell length.
    bins = OneBranchBins(ob, [0.625], [6.4 * ks, 0.6 * ks])
    h = 1 / 32
    nodes = l + h * np.arange(int(round((r - l) / h)) + 1)
    lo = np.concatenate([[nodes[0]], 0.5 * (nodes[:-1] + nodes[1:])])
    hi = np.concatenate([0.5 * (nodes[:-1] + nodes[1:]), [nodes[-1]]])
    m_true = np.array([ob.dual_measure(a, b) for a, b in zip(lo, hi)])
    m_mut = hi - lo
    w_b = [ob.a / 8.0, ob.a / 16.0]
    kap = np.array([w_b[bins.bin_of_interval(nodes[i], nodes[i + 1])] * 2 * bins.a0[bins.bin_of_interval(nodes[i], nodes[i + 1])]
                    / abs(math.log((1 - nodes[i] ** 2) / (1 - nodes[i + 1] ** 2))) for i in range(len(nodes) - 1)])
    for label, mm in (("correct", m_true), ("measure h", m_mut)):
        f = kap * (m_true[:-1] / mm[:-1] - m_true[1:] / mm[1:])
        dn = np.concatenate([[0.0], f]) - np.concatenate([f, [0.0]])
        scale = np.max(kap * m_true[:-1] / mm[:-1])
        print(f"  FWE24 item 3 (I5, bound 16 eps = {16 * np.finfo(float).eps:.1e}), {label} module measure: "
              f"max |dn/dt| / outflow scale {np.max(np.abs(dn)) / scale:.2e}")
    p_par0, p_perp0, e0 = plasma_source()
    print(f"  FWE24 item 5 (chart measure, bound 1e-12): measure without the factor E differs from d^3p by a factor "
          f"1/E = {1 / e0:.3e} 1/J, relative difference {abs(1 / e0 - 1):.3e}")
    # Chronology magnitudes on G4, K = 4 (and K = 2 where stated).
    g4 = G4()
    rate_h = g4.H
    for k in (2, 4):
        dt = g4.horizon / k
        tau = dt / 2
        print(f"  K = {k}, Dt = {dt:.4f} s: compression mutant exp(-theta) per half step changes every bin by "
              f"{1 - math.exp(-rate_h * tau):.3e} relative (FWE27 item 4, FWE29 L1-P factor check); "
              f"K11 stale budgets differ from the stage output by the same {1 - math.exp(-rate_h * tau):.3e}")
    dt = g4.horizon / 4
    tau = dt / 2
    print(f"  K10 value check, K = 4: v_A, B and V at t^n differ from t^(n+1/2) by {math.exp(rate_h * tau) - 1:.3e}, "
          f"{math.exp(2 * rate_h * tau) - 1:.3e} and {1 - math.exp(-2 * rate_h * tau):.3e} relative")
    print(f"  K13 on L1-PI (fixture P through PrepareInterval), K = 4: lateral U P_w work per half step "
          f"= (exp(2 H tau) - 1) sum W = {math.exp(2 * rate_h * tau) - 1:.3e} of the stored magnetic energy")
    print(f"  A5.4 adapter with the velocity-gradient sign inverted, K = 4: p_perp error per half step "
          f"{math.exp(2 * rate_h * tau) - 1:.3e} relative (FWE29 item 2)")
    print(f"  Rebase without re-anchoring, K = 4: the kept depth exceeds the re-anchored residual by "
          f"Q Dt = {g4.lam0 * dt:.3f} (units of one Exp(1) depth) for a particle with no event in a substep")
    # Rates at the cut for the material-only path (K8, K15).
    x0 = g4.x0 + (g4.w0[+1], g4.w0[-1])
    x_half = g4.material(x0, tau)
    x_three = g4.material(x0, 3 * tau)
    t_half, t_three = tau, 3 * tau
    q_half = sum(sum(g4.branch(x_half, t_half, s)[0]) for s in (+1, -1))
    q_three = sum(sum(g4.branch(x_three, t_three, s)[0]) for s in (+1, -1))
    print(f"  K8 rate identity, K = 4: total rate prepared at t^(1/2) {q_half:.6e} 1/s, re-rated at t^(3/2) {q_three:.6e} 1/s; "
          f"relative difference {abs(q_three / q_half - 1):.3e} (bound 128 eps = {128 * np.finfo(float).eps:.1e})")
    b, vol, va = g4.background(t_half)
    stale = 0.0
    for s in (+1, -1):
        qu, qd, _, _, _ = branch_arrays(np.array([x_half[0]]), np.array([x_half[1]]), s, VA0, b, vol,
                                        x_half[2] if s > 0 else x_half[3], g4.k_lo, g4.k_hi, g4.h)
        stale += float(qu[0] + qd[0])
    print(f"  K15 (orbit kept with v_A(0)) at the first cut, K = 4: total rate {stale:.6e} 1/s against {q_half:.6e} 1/s; "
          f"relative difference {abs(stale / q_half - 1):.3e}")
    # Zero-scattering mover step: explicit-midpoint error against the closed form (FWE29 item 2).
    p_ex = (p_par0, p_perp0 * math.exp(-rate_h * tau))
    errs = []
    for kk in (4, 8, 16, 32):
        tau_k = g4.horizon / kk / 2
        p_num = explicit_midpoint_p(p_par0, p_perp0, rate_h, tau_k)
        p_ref = (p_par0, p_perp0 * math.exp(-rate_h * tau_k))
        errs.append((kk, abs(p_num[0] / p_ref[0] - 1), abs(p_num[1] / p_ref[1] - 1)))
    print("  zero-scattering step, one call per half step tau = Dt/2 on G4's background: relative errors (p_par, p_perp) "
          + "; ".join(f"K = {kk}: {a:.2e}, {b2:.2e}" for kk, a, b2 in errs)
          + "; orders of the p_perp error " + ", ".join(f"{math.log(errs[i][2] / errs[i + 1][2], 2):.3f}" for i in range(3)))
    p_num = explicit_midpoint_p(p_par0, p_perp0, rate_h, tau)
    print(f"  (same, K = 4: p_par {p_num[0]:.10e} vs {p_ex[0]:.10e}, p_perp {p_num[1]:.10e} vs {p_ex[1]:.10e} kg m/s)")
    # Adapter left in the struct's default ReducedFieldAligned1D mode on P
    # (review 2, point 5): d ln p/dt = -div U/3 = -2H/3 for every pitch and no
    # pitch drift, so p_par changes although the exact map keeps it fixed.
    print(f"  adapter in the default ReducedFieldAligned1D mode on P, K = 4: p_par changes by "
          f"{1 - math.exp(-2 * rate_h * tau / 3):.3e} relative per half step, exact map 0 (FWE29 item 2)")
    # Fixture X, the decelerating incompressible extension (review 2, point 5):
    # U = a(t) (x, -y, 0), a(t) = a0/(1 + a0 t), so DU/Dt = (0, 2 a^2 y, 0) and
    # b . DU/Dt = 0 on the whole axis. Over F2's horizon T (plan 5.8, L1-X),
    # ln(1 + a0 T) = 0.2. Exact maps: p_par ~ 1/(1 + a0 t),
    # p_perp ~ (1 + a0 t)^(1/2). The adapter freezes bb:grad U at the midpoint
    # of each call. Every relative error below depends on a0 tau only, which
    # is (e^0.2 - 1)/(2K) for any T. Until review 9 this block used the G4
    # horizon, which printed a different a0 but the same errors.
    t_x = f2_setup()["t_end"]
    a0 = (math.exp(0.2) - 1) / t_x
    tau_x = t_x / 4 / 2
    print(f"  fixture X: a0 = {a0:.6e} 1/s (ln(1 + a0 T) = 0.2 over F2's T = {t_x:.4f} s)")
    errs = []
    for kk in (4, 8, 16, 32):
        tau_k = t_x / kk / 2
        t_mid = 0.5 * tau_k
        a_mid = a0 / (1 + a0 * t_mid)
        p_num = explicit_midpoint_rates(p_par0, p_perp0, x_strain_rates(a_mid), tau_k)
        g = 1 + a0 * tau_k
        p_ref = (p_par0 / g, p_perp0 * math.sqrt(g))
        errs.append((kk, abs(p_num[0] / p_ref[0] - 1), abs(p_num[1] / p_ref[1] - 1), p_num, p_ref))
    print("  zero-scattering step on X (first half step from t = 0, strain frozen at the call midpoint): relative errors "
          "(p_par, p_perp) " + "; ".join(f"K = {kk}: {a:.2e}, {b2:.2e}" for kk, a, b2, _, _ in errs)
          + "; orders of the p_par error " + ", ".join(f"{math.log(errs[i][1] / errs[i + 1][1], 2):.3f}" for i in range(3)))
    p_mut = explicit_midpoint_rates(p_par0, p_perp0, x_strain_rates(-a0 / (1 + a0 * tau_x / 2)), tau_x)
    p_red = explicit_midpoint_rates(p_par0, p_perp0, x_strain_rates(0.0, "reduced"), tau_x)
    ref = errs[0][4]
    print(f"  X, K = 4: strain sign inverted misses p_par by {abs(p_mut[0] / ref[0] - 1):.3e}; default reduced mode "
          f"misses it by {abs(p_red[0] / ref[0] - 1):.3e} (FWE29 item 2)")
    # WKB call order on L1-PI (review 2, point 1): PrepareInterval advects and
    # then compresses; compressing first changes a bin by (1 - e^(-H tau)) times
    # the incoming cap supply, about lambda tau W_res with lambda = v_A/L.
    lam_pi = VA0 / 2e8
    print(f"  L1-PI, K = 4: spectral work before transport changes a bin by (1 - e^(-H tau)) lambda tau W0 = "
          f"{(1 - math.exp(-rate_h * tau)) * lam_pi * tau:.3e} W0; calling both entry points compresses twice, "
          f"{1 - math.exp(-rate_h * tau):.3e} relative (FWE29 item 13)")
    # K12 on fixture S1 (plan 5.5): reservoir recaptured from the evolved interior.
    lam = VA0 / 2e8
    omega_t1 = RESULTS.get("s1_omega_start")
    if omega_t1 is not None:
        rel = omega_t1 / 4.0 - 1
        tau8 = 726.199 / 8 / 2
        print(f"  K12 on S1: recaptured reservoir differs from W0 by {rel:+.4e} relative; the incoming supply of one "
              f"half step at M = 8 changes by lambda tau x that = {lam * tau8 * rel:+.3e} of W0")
    else:
        print("  K12 on S1: needs the S4 start state (run S4 in the same call)")


def main(argv):
    wanted = set(a.upper() for a in argv) or {"S0", "S1", "S2", "S3", "S4", "S5", "S5I", "S5W", "S6", "S6P",
                                              "S6D", "SX1", "SL1X", "S7", "S8", "S9"}
    start = time.time()
    print("threads: " + ", ".join(f"{v}={os.environ[v]}" for v in
                                  ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
          + f"; numpy {np.__version__}, scipy {__import__('scipy').__version__}, mpmath {mp.__version__}")
    hold = section_s0()
    check_unit_open()
    if "S1" in wanted:
        section_s1()
    if "S2" in wanted:
        section_s2(hold)
    if "S3" in wanted:
        section_s3(hold)
    if "S4" in wanted:
        section_s4(hold)
    s5b = None
    if "S5" in wanted or "S7" in wanted:
        params = section_s5()
        s5b = section_s5b(*params)
    if "S5I" in wanted:
        section_s5i()
    if "S5W" in wanted:
        # Rejected wall-touching variant (plan section 5.4): sd 0.03,
        # diffusion length 0.04, half-width 0.30. With the moments computed
        # about the source energy, it shows the order lost when a measurable
        # mass reaches the gap wall, where R places the wall at a node.
        section_s5(0.03, 0.04, 0.30, (0.0075, 0.00375, 0.001875),
                   "S5W rejected wall-touching variant of F2")
    if "S6" in wanted:
        section_s6()
    if "S6P" in wanted:
        section_s6p()
    if "S6D" in wanted:
        section_s6d()
    if "SX1" in wanted:
        section_sx1()
    if "SL1X" in wanted:
        section_sl1x()
    if "S7" in wanted:
        section_s7(s5b, RESULTS.get("lattice_ratio_max"))
    if "S8" in wanted:
        section_s8()
    if "S9" in wanted:
        section_s9()
    print(f"== done in {time.time()-start:.1f} s ==")


if __name__ == "__main__":
    main(sys.argv[1:])
