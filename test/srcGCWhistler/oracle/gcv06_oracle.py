#!/usr/bin/python3 -I
"""
GCV-06 (provisional label) -- independent oracles for the parallel-propagating (k || B0)
transverse (whistler) mode of the AMPS/ECSIM implicit PIC with guiding-centre (GC) electrons
and full-orbit (FO, Lapenta2017) cold ions.  Specification: ../README.md.

Nothing here is taken from an AMPS run.  Inputs: the declared case parameters and the code
base's declared constants (hard-coded below with their source locations; the checker compares
them with the values the executable reports and declares an ERROR on mismatch).

Oracle A (exact discrete, primary)
    The one-step linear propagator T_A of a single Fourier mode exp(i k z) of the production
    space-time discretization, built in the order of the production algorithm:
      * corner E, centre B; transverse 1-D reduction of the ECSIM operators
            centre->corner curl (RHS, face-averaged 2x2):   (curl B)_x = -D B_y, (curl B)_y = D B_x
            corner->centre curl (UpdateB, face-averaged):     (curl E)_x = -D E_y, (curl E)_y = D E_x
            LHS curl-curl = -Laplacian + grad-div:            symbol -D^2 = (2/h)^2 sin^2(kh/2)
        with D = (exp(ikh/2) - exp(-ikh/2))/h = 2i sin(kh/2)/h  (verified in get_stencil.cpp,
        pic_field_solver_ecsim.cpp InitDiscritizationStencil/UpdateB, README section 3);
      * theta-scheme solve for E^{n+theta}, B^{n+1} = B^n - dt C E^{n+theta},
        E^{n+1} = (E^{n+theta} - (1-theta) E^n)/theta;
      * quiet-start sub-lattice: particles of species s at z = (j + xi_c) h, c = 0..N_z-1;
        CIC gather  E(z_p) = g_c E_j,  g_c = (1 - xi_c) + xi_c exp(ikh);  CIC scatter with conj(g_c);
      * FO species (Lapenta2017): vbar = alpha (v^n + beta g E^{n+theta}), alpha = (I - beta [x B0])^-1,
        beta = q dt/(2m), v^{n+1} = 2 vbar - v^n, J = (q n/N_z) sum_c conj(g_c) vbar_c;
      * GC species (PHASE1_DESIGN.md section 2, mu = 0, v_par = 0, uniform b = z):
        Vbar = A E^{n+theta}(X) - P E^n(X),  A_perp = X_b/|B| + P,  X_b E = E x b,
        P = m/(q |B|^2 theta dt) (I - bb) (polarization, switchable),
        J = q n S (A_perp E^{n+theta} - P E^n),  S = (1/N_z) sum_c |g_c|^2.
    Eigenvalues lambda -> discrete frequency omega_A = -arg(lambda)/dt (fields ~ exp(i(kz - omega t)))
    and growth |lambda|.
    Self-check: for theta = 1/2 the scheme is exactly the implicit midpoint (Crank-Nicolson) map of
    the semi-discrete system M0 dX/dt = A X, so T_A must equal (M0 - dt/2 A)^-1 (M0 + dt/2 A)
    (independent construction) to round-off, and omega_A = (2/dt) atan(omega_sd dt/2).

Oracle B (continuous physics)
    Same model with D -> ik, g -> 1 (no spatial discretization) and continuous time:
      * GC cold dielectric with electron polarization (eps_perp = 1 + w_pe^2/W_e^2), cold FO ions;
      * the same without polarization (contains the spurious w_pe^2/W_e branch);
      * cold Stix plasma (FO electrons and ions): matrix eigenproblem and, independently,
        the roots of the R/L dispersion polynomials.

Units (generic SI form, code units of each build):
      dE/dt = c_E curl B - kappa J,     dB/dt = -curl E,     dv/dt = (q/m)(E + v x B)
   NORM : c_E = 1, kappa = 4 pi (Gaussian, c = 1), q, m = picunits::si2no_q/si2no_m.
   SI   : c_E = c_m^2, kappa = 4 pi 1e-7 c_m^2 (= 1/eps0_eff), c_m = 1/sqrt(eps0_code mu0_code).
   Energy:  W = |E|^2/(2 kappa) + c_E |B - B0|^2/(2 kappa) + sum_FO m n |v|^2/2 + sum_GC m n |E_perp|^2/(2 B0^2)
            (exact quadratic invariant of T_A at theta = 1/2; checked by self-test V5).

Command line
   gcv06_oracle.py make-case --case <id> --out <dir>        params, initial condition, oracle.json
   gcv06_oracle.py list-cases [--set <name>]                 the declared case table (README section 6)
   gcv06_oracle.py validate --out <file.json>                self-tests V1-V7 (README section 5.3)
   gcv06_oracle.py predict --out <file.json> [--set <name>]  a-priori predictions for all cases
   every command takes --definition v2|v3|v3b (default v2 = sections 1-12; v3 = README section 14 as amended
   by 14.12, primary and gated; v3b = secondary, BlockJacobiMass, reported only)
Exit codes: 0 success, 2 error.
"""
import argparse
import json
import math
import os
import sys
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 40

# ------------------------------------------------------------------------------------------------
# Declared code constants (not CODATA unless stated); source locations recorded
# ------------------------------------------------------------------------------------------------
AMU_KG = 1.66053906660E-27          # src/general/constants.AtomicData.h:11 (_AMU_)
E_CHARGE_C = 1.602176565E-19        # src/general/constants.h:31 (ElectronCharge)
M_ELECTRON_AMU = 0.000548579909     # src/general/constants.AtomicData.h:12 (_ELECTRON__MASS_)
M_HPLUS_AMU = 1.0                   # input/species.input (H_PLUS mass=1.0*_AMU_)
Q_ELECTRON_E = -1.0                 # input/species.input (ELECTRON charge=-1)
Q_HPLUS_E = 1.0                     # input/species.input (H_PLUS charge=1.0)
EPS0_CODE = 8.85418782e-12          # src/pic/pic_field_solver_ecsim.cpp:191 (epsilon0)
MU0_CODE = 1.25663706e-6            # src/pic/pic_field_solver_ecsim.cpp:192 (mu0)
THETA_CODE = 0.5                    # src/pic/pic_field_solver_ecsim.cpp:190 (ECSIM::theta default)
PI = math.pi                        # the code's Pi (M_PI)

# ------------------------------------------------------------------------------------------------
# Declared test design (README section 6).  Changing any of these changes the test.
# ------------------------------------------------------------------------------------------------
NZ = 32                 # cells along z (BlockCells z = 16, 2 real blocks)
NXY = 8                 # cells along x and y (BlockCells x,y = 4, 2 real blocks)
MODE_NUMBER = 1         # k = 2 pi MODE_NUMBER / L_z  ->  kh = pi/16
PPC_XY = 1              # particles per cell per species along x and y
PPC_Z = 2               # particles per cell per species along z (sub-lattice planes per cell)
OFFSET_E = (0.35, 0.45, 0.25)   # quiet-start lattice offsets (fraction of the sub-cell) electrons
OFFSET_I = (0.60, 0.70, 0.80)   # ions
AMP_EIG = 2.0e-5        # production eigenmode amplitude |dB|/B0
AMP_LIN = (1.0e-3, 5.0e-4)      # amplitude-halving (linearity) runs
SOLVER_TOL = 1.0e-13    # GMRES relative tolerance (PIC::CPLR::FLUID::EFieldTol)
SOLVER_MAX_ITER = 200
NSTEP_MIN, NSTEP_MAX = 200, 1000
NSTEP_EONLY = 400
NORM_OMEGA_CE = 1.0     # NORM: |Omega_e| = 1 code unit
SI_B0_T = 1.0e-8        # SI: |B0| = 10 nT
RATIOS = (10.0, 100.0)  # omega_pe/|Omega_e|
KDES = (0.1, 0.3)       # k d_e
WCDTS = (1.0, 10.0, 100.0)              # |Omega_e| dt, acceptance scan (magnetized steps, lead 2026-11-27)
WCDTS_SUPP = (0.01, 0.1)                 # |Omega_e| dt, supplementary resolved-gyration set (information only)

# acceptance thresholds (README section 8; frozen before the first AMPS run)
THR = {
    "F1_freq_rel": 1.0e-4,          # |omega_meas/omega_A - 1|
    "F2_growth_per_period": 1.0e-6, # |gamma| * 2 pi/|omega_A dt| (gamma = d ln|a|/dn)
    "F3_purity": 1.0e-6,            # max_n |X_n - lambda_A^n X_0|_W / |X_0|_W
    "F4_energy": 1.0e-7,            # max_n |W_n - W_0|/W_0
    "F5_transverse": 1.0e-6,        # x-y non-uniformity relative to the mode amplitude
    "B1_continuum_rel": 2.0e-2,     # |omega_meas/omega_B - 1| where omega_A dt <= 0.2, kh <= pi/8
    "B1_wdt_max": 0.2,
    "B1_kh_max": PI / 8.0,
    "S1_max_freq_over_wce": 2.0,    # pol ON: every |omega_sd| <= 2 |Omega_e| (oracle A and measured)
    "S2_eonly_dev": 1.0e-6,         # E-only run: max_n |X_n - T_A^n X_0|_W / max_n |T_A^n X_0|_W
    "S3_spurious_freq_rel": 0.05,   # pol OFF control: spurious |omega_sd| within 5% of w_pe^2 S/|W_e|
    "S3_spurious_amp_min": 1.0e-2,  # pol OFF control: spurious-mode energy fraction of the E-only state
    "L1_ratio_max": 0.30,           # amplitude halving: P(eps/2)/P(eps) <= 0.30 (quadratic: 0.25) ...
    "L1_floor": 1.0e-9,             # ... unless P(eps) <= L1_floor (nonlinearity below the floor)
    "bound_margin": 10.0,           # every a-priori error bound must be <= threshold/10 (else ERROR)
}

# ------------------------------------------------------------------------------------------------
# GCV-06 v3 definition (README section 14, declared 2026-11-28 before any v3 run).
# The v2 definition above is unchanged and stays the default of every command (--definition v2).
# The thresholds THR are the same object in both definitions: v3 changes no threshold.
# ------------------------------------------------------------------------------------------------
DEFINITIONS = ("v2", "v3", "v3b")   # v3b: secondary, reported, not gated (README 14.12)
V3_LIKE = ("v3", "v3b")
V3 = {
    # fixture (README 14.4): production eigenmode amplitude, smaller where |Omega_e| dt >= 10
    "amp_eig": AMP_EIG,                 # 2e-5 for |Omega_e| dt < 10 (unchanged)
    "amp_eig_stiff": 5.0e-6,            # for |Omega_e| dt >= amp_stiff_min_wcdt
    "amp_stiff_min_wcdt": 10.0,
    # tolerance rule (README 14.3): tau = max(tau0, c_IR * gamma_{m+1} * (1 + kappa_k))
    "tau0": SOLVER_TOL,                 # 1e-13, the frozen v2 value (section 5): tau is never below it
    "nnz_per_row": 81,                  # _PIC_STENCIL_NUMBER_ (27 corner neighbours x 3 components)
    "c_IR": 2.0,                        # attainable residual of fixed-precision refinement / evaluation bound
    "curlcurl_abs_colsum_h2": 6.0,      # h^2 x max abs column sum of the 3-D LHS curl-curl over x,y columns
    # production solver configuration (README 14.2 as amended by 14.12; Phase-1b API,
    # PHASE1B_SOLVER_DESIGN.md section 2).  v3 (primary, gated): no preconditioner (amendment 14.12, from
    # the pre-run GMRES model of 14.8); v3b (secondary, reported only): BlockJacobiMass as frozen in 14.2.
    "preconditioner": "None",
    "residual_policy": "Error",
    "max_iter_per_call": 1000,         # GMRES iterations (Krylov vectors) per call, README 14.8
    "max_restarts": 3,                 # iterative-refinement restarts: <= 4000 iterations per step
}
# v3b = v3 with the section-14.2 preconditioner; nothing else differs (README 14.12)
V3B = dict(V3, preconditioner="BlockJacobiMass")


def solver_config(defn):
    """declared production solver configuration of a v3-like definition"""
    check_definition(defn)
    if defn not in V3_LIKE:
        raise ValueError("no v3 solver configuration for definition " + defn)
    return V3B if defn == "v3b" else V3


# O(eps^2) coefficient of the F3 metric at the declared N, F3_nl = C2 eps^2 (README 14.5).  Reproduced by
# oracle/gcv06_v3_nonlinear.py from the v2 campaign test_output/gc_pic/GCV-06/20261128T045234Z (plus its
# diagnostic run *_it1000_n150); keys: <electron>_pol<on|off>_r<ratio>_k<kde>_w<wcdt>.  E-only runs use the
# eigenmode class of the same parameters.  Values rounded up in the 3rd digit.
NONLINEAR_C2_V3 = {
    "fo_polon_r100_k0.1_w10": 88.3, "fo_polon_r10_k0.3_w1": 9.83, "gc_poloff_r10_k0.3_w1": 9.06,
    "gc_polon_r100_k0.1_w0.01": 10.2, "gc_polon_r100_k0.1_w0.1": 10.2, "gc_polon_r100_k0.1_w1": 10.2,
    "gc_polon_r100_k0.1_w10": 75.0, "gc_polon_r100_k0.1_w100": 3150.0, "gc_polon_r100_k0.3_w0.01": 28.9,
    "gc_polon_r100_k0.3_w0.1": 29.1, "gc_polon_r100_k0.3_w1": 36.5, "gc_polon_r100_k0.3_w10": 201.0,
    "gc_polon_r100_k0.3_w100": 3400.0, "gc_polon_r10_k0.1_w0.01": 1.03, "gc_polon_r10_k0.1_w0.1": 1.03,
    "gc_polon_r10_k0.1_w1": 1.08, "gc_polon_r10_k0.1_w10": 75.0, "gc_polon_r10_k0.1_w100": 3150.0,
    "gc_polon_r10_k0.3_w0.01": 2.95, "gc_polon_r10_k0.3_w0.1": 3.10, "gc_polon_r10_k0.3_w1": 5.77,
    "gc_polon_r10_k0.3_w10": 201.0, "gc_polon_r10_k0.3_w100": 3400.0,
}
U_ROUND = 2.0 ** -53


def check_definition(defn):
    if defn not in DEFINITIONS:
        raise ValueError("unknown definition %r (known: %s)" % (defn, ", ".join(DEFINITIONS)))


def amp_eig(defn, wcdt):
    """production eigenmode amplitude of a case: v2 2e-5 everywhere; v3 5e-6 where |Omega_e| dt >= 10"""
    check_definition(defn)
    if defn in V3_LIKE and wcdt >= V3["amp_stiff_min_wcdt"]:
        return V3["amp_eig_stiff"]
    return AMP_EIG


def is_production_amp(defn, cs):
    return cs["amp"] == amp_eig(defn, cs["wcdt"])


def nonlinear_class(cs):
    return "%s_pol%s_r%s_k%s_w%s" % (cs["electron"].lower(), "on" if cs["electron"] == "FO" else cs["pol"],
                                     fmt(cs["ratio"]), fmt(cs["kde"]), fmt(cs["wcdt"]))


# ------------------------------------------------------------------------------------------------
# Units
# ------------------------------------------------------------------------------------------------
def norm_factors():
    """Independent implementation of picunits::build() (src/pic/units/pic_units_normalization.h)
    for PIC::Units::InitializeAMUChargeNormalization (src/pic/units/units.cpp:103):
    mSI = AMU, lSI = 1e-7 e^2/AMU, uSI = 1e6 m/s;  L0 = 100 lSI [cm], U0 = 100 uSI [cm/s],
    M0 = 1000 mSI [g], B0_G = sqrt(M0/L0^3) U0, T0 = L0/U0, No2SiB = B0_G/1e4, No2SiT = T0,
    No2SiM = 1e-3 M0, Si2NoQ = No2SiB No2SiT/No2SiM, Si2NoM = 1/No2SiM.  (Same as GCV-03a.)"""
    D = Decimal
    mSI = D(repr(AMU_KG))
    e = D(repr(E_CHARGE_C))
    lSI = D("1e-7") * e * e / mSI
    uSI = D("1e6")
    L0, U0, M0 = 100 * lSI, 100 * uSI, 1000 * mSI
    B0G = (M0 / (L0 * L0 * L0)).sqrt() * U0
    No2SiB, No2SiT, No2SiM = B0G / D("1e4"), L0 / U0, D("1e-3") * M0
    return {"Si2NoQ": float(No2SiB * No2SiT / No2SiM), "Si2NoM": float(1 / No2SiM),
            "No2SiT_s": float(No2SiT), "No2SiL_m": float(lSI), "uSI_mps": float(uSI)}


def unit_system(unit):
    """Code-unit constants of a build: q, m of electron and ion, c_E, kappa, c."""
    me_si, mi_si = M_ELECTRON_AMU * AMU_KG, M_HPLUS_AMU * AMU_KG
    qe_si, qi_si = Q_ELECTRON_E * E_CHARGE_C, Q_HPLUS_E * E_CHARGE_C
    if unit == "norm":
        f = norm_factors()
        return {"unit": unit, "qe": qe_si * f["Si2NoQ"], "me": me_si * f["Si2NoM"],
                "qi": qi_si * f["Si2NoQ"], "mi": mi_si * f["Si2NoM"],
                "c": 1.0, "c_E": 1.0, "kappa": 4.0 * PI, "factors": f}
    if unit == "si":
        c_m = 1.0 / math.sqrt(EPS0_CODE * MU0_CODE)
        return {"unit": unit, "qe": qe_si, "me": me_si, "qi": qi_si, "mi": mi_si,
                "c": c_m, "c_E": c_m * c_m, "kappa": 4.0 * PI * 1.0e-7 * c_m * c_m}
    raise ValueError("unknown unit " + unit)


# ------------------------------------------------------------------------------------------------
# Model of one Fourier mode
# ------------------------------------------------------------------------------------------------
J2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)   # v x z (also E x z = X_b for b = z)
I2 = np.eye(2, dtype=complex)


def g_factor(xi, kh):
    return (1.0 - xi) + xi * np.exp(1j * kh)


class Model:
    """Linear transverse k||B0 model.  species: list of dicts
       {name, q, m, n, kind 'FO'|'GC', xi: [z sub-lattice fractions], pol: bool (GC)}.
       discrete_space=False -> D = ik, g = 1 (continuum)."""

    def __init__(self, us, B0, k, h, dt, species, theta=THETA_CODE, discrete_space=True):
        self.us, self.B0, self.k, self.h, self.dt, self.theta = us, B0, k, h, dt, theta
        self.c_E, self.kappa = us["c_E"], us["kappa"]
        self.discrete_space = discrete_space
        if discrete_space:
            self.D = (np.exp(0.5j * k * h) - np.exp(-0.5j * k * h)) / h
        else:
            self.D = 1j * k
        self.C = np.array([[0.0, -self.D], [self.D, 0.0]], dtype=complex)
        self.species = []
        for s in species:
            s = dict(s)
            if discrete_space:
                s["g"] = np.array([g_factor(x, k * h) for x in s["xi"]])
            else:
                s["g"] = np.ones(len(s["xi"]), dtype=complex)
            s["S"] = float(np.mean(np.abs(s["g"]) ** 2))
            self.species.append(s)
        # state layout
        self.slices = {"E": slice(0, 2), "B": slice(2, 4)}
        off = 4
        for s in self.species:
            if s["kind"] == "FO":
                s["vslices"] = []
                for _ in s["xi"]:
                    s["vslices"].append(slice(off, off + 2))
                    off += 2
        self.dim = off

    # semi-discrete (continuous time) system  M0 dX/dt = A X
    def semi_discrete(self):
        d = self.dim
        M0, A = np.eye(d, dtype=complex), np.zeros((d, d), dtype=complex)
        E, B = self.slices["E"], self.slices["B"]
        eps_pol = 1.0
        A[E, B] += self.c_E * self.C
        A[B, E] += -self.C
        for s in self.species:
            q, m, n = s["q"], s["m"], s["n"]
            if s["kind"] == "GC":
                A[E, E] += -self.kappa * q * n * s["S"] * J2 / self.B0
                if s["pol"]:
                    eps_pol += self.kappa * n * m * s["S"] / self.B0 ** 2
            else:
                nz = len(s["xi"])
                for c, vs in enumerate(s["vslices"]):
                    A[E, vs] += -self.kappa * q * n / nz * np.conj(s["g"][c]) * I2
                    A[vs, E] += (q / m) * s["g"][c] * I2
                    A[vs, vs] += (q * self.B0 / m) * J2
        M0[E, E] *= eps_pol
        return M0, A

    # energy weight (Hermitian form) of the complex amplitude
    def energy_weights(self):
        w = np.zeros(self.dim)
        eps_pol = 1.0
        for s in self.species:
            if s["kind"] == "GC" and s["pol"]:
                eps_pol += self.kappa * s["n"] * s["m"] * s["S"] / self.B0 ** 2
        w[self.slices["E"]] = eps_pol / (2.0 * self.kappa)
        w[self.slices["B"]] = self.c_E / (2.0 * self.kappa)
        for s in self.species:
            if s["kind"] == "FO":
                for vs in s["vslices"]:
                    w[vs] = 0.5 * s["m"] * s["n"] / len(s["xi"])
        return w

    # code-structured one-step propagator (production algorithm order)
    def code_propagator(self, return_parts=False):
        d, th, dt = self.dim, self.theta, self.dt
        E, B = self.slices["E"], self.slices["B"]
        # E^{n+theta} = L^{-1} (R X^n)
        L = I2 + (th * dt) ** 2 * self.c_E * (self.C @ self.C)
        R = np.zeros((2, d), dtype=complex)
        R[:, E] += I2
        R[:, B] += th * dt * self.c_E * self.C
        alphas = {}
        for s in self.species:
            q, m, n = s["q"], s["m"], s["n"]
            if s["kind"] == "GC":
                P = (m / (q * self.B0 ** 2 * th * dt)) * I2 if s["pol"] else 0.0 * I2
                Aperp = J2 / self.B0 + P
                L += self.kappa * th * dt * q * n * s["S"] * Aperp
                R[:, E] += self.kappa * th * dt * q * n * s["S"] * P
            else:
                beta = q * dt / (2.0 * m)
                alpha = np.linalg.inv(I2 - beta * self.B0 * J2)
                alphas[s["name"]] = (alpha, beta)
                nz = len(s["xi"])
                L += self.kappa * th * dt * (q * n * beta / nz) * np.sum(np.abs(s["g"]) ** 2) * alpha
                for c, vs in enumerate(s["vslices"]):
                    R[:, vs] += -self.kappa * th * dt * (q * n / nz) * np.conj(s["g"][c]) * alpha
        Eth = np.linalg.solve(L, R)                    # 2 x d
        T = np.zeros((d, d), dtype=complex)
        T[E, :] = (Eth - (1.0 - th) * np.eye(d, dtype=complex)[E, :]) / th
        T[B, :] = np.eye(d, dtype=complex)[B, :] - dt * (self.C @ Eth)
        for s in self.species:
            if s["kind"] == "FO":
                alpha, beta = alphas[s["name"]]
                for c, vs in enumerate(s["vslices"]):
                    vbar = alpha @ (np.eye(d, dtype=complex)[vs, :] + beta * s["g"][c] * Eth)
                    T[vs, :] = 2.0 * vbar - np.eye(d, dtype=complex)[vs, :]
        if return_parts:
            return T, L, R, Eth
        return T

    def cn_propagator(self):
        M0, A = self.semi_discrete()
        return np.linalg.solve(M0 - 0.5 * self.dt * A, M0 + 0.5 * self.dt * A)

    def continuous_frequencies(self):
        """omega of the semi-discrete (or continuum) system, X ~ exp(-i omega t).  The eigenproblem
        is solved for the energy-scaled operator G^1/2 M0^-1 A G^-1/2 (G = diag(energy weights)),
        which is skew-Hermitian, so the frequencies are well conditioned in every unit system."""
        M0, A = self.semi_discrete()
        sq = np.sqrt(self.energy_weights())
        As = (sq[:, None] * np.linalg.solve(M0, A)) / sq[None, :]
        mu, vec = np.linalg.eig(As)
        return 1j * mu, vec / sq[:, None]

    def scaled_eig(self, T):
        """eigen-decomposition of the one-step propagator through the energy-scaled matrix
        G^1/2 T G^-1/2, which is unitary when T conserves the discrete energy (V5); returns the
        eigenvalues and the eigenvectors in the original (code-unit) variables."""
        sq = np.sqrt(self.energy_weights())
        lam, vec = np.linalg.eig((sq[:, None] * T) / sq[None, :])
        return lam, vec / sq[:, None]


def rotation_sense(vec):
    """sign of Im(conj(Ex) Ey): with omega > 0 a positive value means rotation about +z in the
    electron-gyration sense (R) for B0 || +z (README section 3.4)."""
    return float(np.imag(np.conj(vec[0]) * vec[1]))


def classify(omegas, vecs):
    out = []
    for j in range(len(omegas)):
        w = complex(omegas[j])
        rs = rotation_sense(vecs[:, j])
        pol = "R" if w.real * rs > 0 else ("L" if w.real * rs < 0 else "?")
        out.append({"omega": w, "pol": pol, "forward": w.real > 0})
    return out


# ------------------------------------------------------------------------------------------------
# Stix cold plasma, independent polynomial roots (R and L branches)
# ------------------------------------------------------------------------------------------------
def stix_roots(us, B0, k, species, branch):
    """Positive real roots omega of  c^2 k^2/omega^2 = 1 - sum_s w_ps^2/(omega (omega + s_b W_s)),
    s_b = +1 (R) / -1 (L), W_s = q_s B0/m_s (signed).  Polynomial form:
       (omega^2 - c^2k^2) prod_s (omega + s_b W_s) - omega sum_s w_ps^2 prod_{r!=s} (omega + s_b W_r) = 0."""
    sb = 1.0 if branch == "R" else -1.0
    c2k2 = us["c_E"] * k * k        # c^2 k^2 (c_E = c^2)
    poly = np.poly1d([1.0, 0.0, -c2k2])
    terms = []
    for s in species:
        W = s["q"] * B0 / s["m"]
        wp2 = us["kappa"] * s["n"] * s["q"] ** 2 / s["m"]
        terms.append((np.poly1d([1.0, sb * W]), wp2))
    prod_all = np.poly1d([1.0])
    for p, _ in terms:
        prod_all = prod_all * p
    lhs = poly * prod_all
    rhs = np.poly1d([0.0])
    for i, (_, wp2) in enumerate(terms):
        pr = np.poly1d([1.0])
        for j, (p, _) in enumerate(terms):
            if j != i:
                pr = pr * p
        rhs = rhs + wp2 * np.poly1d([1.0, 0.0]) * pr
    r = (lhs - rhs).roots
    return sorted([x.real for x in r if abs(x.imag) <= 1e-9 * abs(x) and x.real > 0])


# ------------------------------------------------------------------------------------------------
# Cases
# ------------------------------------------------------------------------------------------------
def fmt(x):
    return ("%g" % x).replace("+", "")


def case_id(unit, ratio, kde, wcdt, pol="on", init="eig", amp=AMP_EIG, electron="GC"):
    return "%s_%s_r%s_k%s_w%s_pol%s_%s_a%s" % (unit, electron.lower(), fmt(ratio), fmt(kde), fmt(wcdt),
                                                pol, init, fmt(amp))


def parse_case_id(cid):
    p = cid.split("_")
    if len(p) != 8:
        raise ValueError("bad case id " + cid)
    return {"unit": p[0], "electron": p[1].upper(), "ratio": float(p[2][1:]), "kde": float(p[3][1:]),
            "wcdt": float(p[4][1:]), "pol": p[5][3:], "init": p[6], "amp": float(p[7][1:])}


def case_table(which="all", defn="v2"):
    """Declared case sets (README section 6; v3: production amplitude per README 14.4, otherwise identical)."""
    check_definition(defn)
    A = lambda w: amp_eig(defn, w)  # noqa: E731
    sets = {}
    for unit in ("norm", "si"):
        main = [case_id(unit, r, k, w, amp=A(w)) for r in RATIOS for k in KDES for w in WCDTS]
        supp = [case_id(unit, r, k, w, amp=A(w)) for r in RATIOS for k in KDES for w in WCDTS_SUPP]
        poloff = [case_id(unit, 10.0, 0.3, 1.0, pol="off", amp=A(1.0))]
        eonly = [case_id(unit, 10.0, 0.3, 1.0, init="eonly", amp=A(1.0)),
                 case_id(unit, 10.0, 0.3, 1.0, pol="off", init="eonly", amp=A(1.0))]
        lin = [case_id(unit, 100.0, 0.3, w, amp=a) for w in (1.0, 100.0) for a in AMP_LIN]
        fo = [case_id(unit, 10.0, 0.3, 1.0, electron="FO", amp=A(1.0)),
              case_id(unit, 100.0, 0.1, 10.0, electron="FO", amp=A(10.0))]
        sets[unit + "_main"], sets[unit + "_poloff"], sets[unit + "_eonly"] = main, poloff, eonly
        sets[unit + "_lin"], sets[unit + "_fo"], sets[unit + "_supp"] = lin, fo, supp
    sets["fo_control"] = sets["norm_fo"] + sets["si_fo"]
    # np = 4 repeats (README 6.4; the run script's v2 default list, with the v3 amplitudes in v3)
    sets["np4"] = [case_id(u, 100.0, 0.3, 1.0, amp=A(1.0)) for u in ("norm",)] + \
        [case_id(u, 10.0, 0.1, 100.0, amp=A(100.0)) for u in ("norm",)] + \
        [case_id(u, 100.0, 0.3, 1.0, amp=A(1.0)) for u in ("si",)] + \
        [case_id(u, 10.0, 0.1, 100.0, amp=A(100.0)) for u in ("si",)]
    sets["gc"] = [c for u in ("norm", "si") for t in ("main", "poloff", "eonly", "lin") for c in sets[u + "_" + t]]
    sets["supp"] = sets["norm_supp"] + sets["si_supp"]
    sets["all"] = sets["gc"] + sets["fo_control"] + sets["supp"]
    # README 14.12: v3b subset = NORM production-amplitude acceptance cases (main, pol OFF eig, E-only), np 1
    sets["v3b_subset"] = sets["norm_main"] + sets["norm_poloff"] + sets["norm_eonly"]
    if defn == "v3b":
        sets["all"] = list(sets["v3b_subset"])
        sets["np4"] = []
    if which not in sets:
        raise ValueError("unknown case set " + which + "; known: " + ", ".join(sorted(sets)))
    return sets[which]


def physical_parameters(us, ratio, kde, wcdt):
    """Code-unit B0, n, k, h, dt for the dimensionless targets."""
    qe, me = us["qe"], us["me"]
    if us["unit"] == "norm":
        B0 = NORM_OMEGA_CE * me / abs(qe)
    else:
        B0 = SI_B0_T
    wce = abs(qe) * B0 / me
    wpe = ratio * wce
    n = wpe ** 2 * me / (us["kappa"] * qe ** 2)
    de = us["c"] / wpe
    k = kde / de
    Lz = 2.0 * PI * MODE_NUMBER / k
    h = Lz / NZ
    dt = wcdt / wce
    return {"B0": B0, "n": n, "k": k, "h": h, "dt": dt, "Lz": Lz, "wce": wce, "wpe": wpe, "de": de}


def build_model(us, pp, electron, pol, discrete_space=True, dt=None, h=None, k=None, ions=True):
    h = pp["h"] if h is None else h
    k = pp["k"] if k is None else k
    dt = pp["dt"] if dt is None else dt
    if discrete_space:
        xi_e = [(c + OFFSET_E[2]) / PPC_Z for c in range(PPC_Z)]
        xi_i = [(c + OFFSET_I[2]) / PPC_Z for c in range(PPC_Z)]
    else:
        # continuum: one cold fluid per species (duplicated sub-lattices would add decoupled
        # pure-gyration modes v_0 - v_1 at |Omega_s| that carry no current)
        xi_e, xi_i = [0.0], [0.0]
    sp = [{"name": "electron", "q": us["qe"], "m": us["me"], "n": pp["n"], "kind": electron, "xi": xi_e,
           "pol": pol == "on"}]
    if ions:
        sp.append({"name": "ion", "q": us["qi"], "m": us["mi"], "n": pp["n"], "kind": "FO", "xi": xi_i,
                   "pol": False})
    return Model(us, pp["B0"], k, h, dt, sp, discrete_space=discrete_space)


def eig_discrete(T, dt, model=None):
    lam, vec = model.scaled_eig(T) if model is not None else np.linalg.eig(T)
    om = -np.angle(lam) / dt
    om_sd = (2.0 / dt) * np.tan(0.5 * om * dt)
    return lam, vec, om, om_sd


def pick_mode(cands, target, pol="R"):
    """forward (omega > 0) mode of polarization pol closest to target (relative)."""
    best, bestd = None, None
    for j, c in enumerate(cands):
        if c["pol"] != pol or not c["forward"]:
            continue
        d = abs(c["omega"].real / target - 1.0)
        if best is None or d < bestd:
            best, bestd = j, d
    return best, bestd


def continuum_whistler(us, pp, electron_model, pol):
    """Oracle B: forward R-mode whistler root of the continuum model (and the full spectrum)."""
    mB = build_model(us, pp, electron_model, pol, discrete_space=False)
    om, vec = mB.continuous_frequencies()
    cl = classify(om, vec)
    # first guess: GC-with-polarization closed form (ions immobile)
    kde = pp["k"] * pp["de"]
    guess = pp["wce"] * 0.5 * (math.sqrt(1.0 + 4.0 * kde ** 2) - 1.0)
    if electron_model == "GC" and pol == "off":
        guess = pp["wce"] * kde ** 2
    j, _ = pick_mode(cl, guess)
    return om[j].real, om, cl


def species_response3(model, s):
    """kappa theta dt q n R_s: the 3x3 linear response of species s in the field matrix (code units, b = z,
    mu = 0, v_par = 0), i.e. the mass-matrix coefficient per unit CIC weight product.
       GC (PHASE1_DESIGN.md 2.3): A = (B*/B*_par) a^T + X_b/B*_par + P, a = (dt/2)(q/m) b
          -> perp: J2/B0 + P (I - bb) (P only with polarization), zz: (dt/2) q/m;
       FO (Lapenta2017): beta alpha, alpha = (I - beta [x B0])^-1 -> perp: beta alpha_perp, zz: beta."""
    th, dt, B0, kap = model.theta, model.dt, model.B0, model.kappa
    q, m, n = s["q"], s["m"], s["n"]
    R3 = np.zeros((3, 3), dtype=complex)
    if s["kind"] == "GC":
        Pc = m / (q * B0 ** 2 * th * dt) if s["pol"] else 0.0
        R3[:2, :2] = J2 / B0 + Pc * I2
        R3[2, 2] = 0.5 * dt * q / m
    else:
        beta = q * dt / (2.0 * m)
        R3[:2, :2] = beta * np.linalg.inv(I2 - beta * B0 * J2)
        R3[2, 2] = beta
    return kap * th * dt * q * n * R3


def lattice_offsets(s):
    """(f_x, f_y, [xi_c]) of the quiet-start lattice of species s (README 3.1)"""
    f = OFFSET_E if s["name"] == "electron" else OFFSET_I
    return f[0], f[1], list(s["xi"])


def full_grid_symbol(model):
    """3-D Fourier symbol of the ECSIM field matrix on the declared NXY x NXY x NZ periodic grid for the
    quiet-start lattice at t = 0 (README 14.3), all grid wave vectors, and the BlockJacobiMass block.
       curl-curl (InitDiscritizationStencil: d2edx2 = delta_x^2 (x) [1/4,1/2,1/4]_y (x) [1/4,1/2,1/4]_z,
       d2edxdy = sin(k_x h) sin(k_y h) cos^2(k_z h/2)/h^2, ...):  |kt|^2 I - kt kt^T,
       kt_x = (2/h) sin(k_x h/2) cos(k_y h/2) cos(k_z h/2) (cyclic);
       mass term of species s: m_s(k) R_s, m_s(k) = |g(f_x,k_x h)|^2 |g(f_y,k_y h)|^2 mean_c |g(xi_c,k_z h)|^2;
       BlockJacobiMass (PHASE1B_SOLVER_DESIGN.md 2.3): P = I + sum_s m_self,s R_s, the self block
       m_self = prod_d ((1-f_d)^2 + f_d^2) (mean over the z sub-planes).
    Returns (blocks[nk,3,3], P[3,3], kvec[nk,3] in units of 1/h)."""
    h, dt, th, cE = model.h, model.dt, model.theta, model.c_E
    sp = [(species_response3(model, s), lattice_offsets(s)) for s in model.species]
    P = np.eye(3, dtype=complex)
    for R3, (fx, fy, xi) in sp:
        P = P + ((1 - fx) ** 2 + fx ** 2) * ((1 - fy) ** 2 + fy ** 2) * float(np.mean([(1 - x) ** 2 + x ** 2 for x in xi])) * R3
    ax = 2.0 * PI * np.arange(NXY) / NXY
    az = 2.0 * PI * np.arange(NZ) / NZ
    blocks, kv = [], []
    for a in ax:
        for b in ax:
            for c in az:
                kt = (2.0 / h) * np.array([math.sin(a / 2) * math.cos(b / 2) * math.cos(c / 2),
                                           math.sin(b / 2) * math.cos(a / 2) * math.cos(c / 2),
                                           math.sin(c / 2) * math.cos(a / 2) * math.cos(b / 2)])
                A = np.eye(3, dtype=complex) + th * th * dt * dt * cE * (float(kt @ kt) * np.eye(3) - np.outer(kt, kt))
                for R3, (fx, fy, xi) in sp:
                    ms = abs(g_factor(fx, a)) ** 2 * abs(g_factor(fy, b)) ** 2 * float(np.mean([abs(g_factor(x, c)) ** 2 for x in xi]))
                    A = A + ms * R3
                blocks.append(A)
                kv.append((a, b, c))
    return np.array(blocks), P, np.array(kv)


def solver_conditioning(model, L, defn="v3"):
    """README 14.3: conditioning of the k-mode solve and the v3 tolerance rule.
       kappa(L_k)  = sigma_max/sigma_min of the 2x2 k-mode operator (information; = 1 by circular symmetry);
       c_abs       = 1 + 6 theta^2 dt^2 c_E/h^2 + sum_s |R_s|_perp  >=  || |A|_{:,perp} ||_2 (abs row/column sums
                     of the field matrix over the x,y unknowns: curl-curl 6/h^2, mass terms m_s(0) = 1);
       kappa_k     = c_abs / sigma_min(L_k)  >=  || |A| |x| || / ||b||  for every k-mode solution x;
       tau_v3      = max(tau0, c_IR gamma_{m+1} (1 + kappa_k)),  gamma_n = n u/(1 - n u), m = 81."""
    sv = np.linalg.svd(L, compute_uv=False)
    th, dt, h, cE = model.theta, model.dt, model.h, model.c_E
    mperp = sum(float(np.max(np.sum(np.abs(species_response3(model, s)[:2, :2]), axis=0))) for s in model.species)
    cc = V3["curlcurl_abs_colsum_h2"] * th * th * dt * dt * cE / h ** 2
    c_abs = 1.0 + cc + mperp
    kappa_k = c_abs / float(sv[-1])
    n1 = V3["nnz_per_row"] + 1
    gamma = n1 * U_ROUND / (1.0 - n1 * U_ROUND)
    floor = gamma * (1.0 + kappa_k)
    tau = max(V3["tau0"], V3["c_IR"] * floor)
    # full-grid information (not used by any criterion): spectra of A and of A P^-1
    blocks, P, _ = full_grid_symbol(model)
    Pi = np.linalg.inv(P)
    sA = np.linalg.svd(blocks, compute_uv=False)
    AP = np.einsum("kij,jl->kil", blocks, Pi)
    sAP = np.linalg.svd(AP, compute_uv=False)
    eAP = np.linalg.eigvals(AP).ravel()
    return {"kappa_Lk": float(sv[0] / sv[-1]), "sigma_min_Lk": float(sv[-1]), "norm_Lk": float(sv[0]),
            "c_abs": c_abs, "c_abs_curlcurl": cc, "c_abs_mass_perp": mperp, "kappa_k": kappa_k,
            "gamma_m1": gamma, "floor_estimate": floor, "tau": tau, "tau_rule": "max(tau0, c_IR*gamma_{m+1}*(1+kappa_k))",
            "full_grid": {"sigma_max_A": float(sA.max()), "sigma_min_A": float(sA.min()),
                          "kappa2_A": float(sA.max() / sA.min()), "kappa2_AP": float(sAP.max() / sAP.min()),
                          "eig_AP_abs_min": float(np.min(np.abs(eAP))), "eig_AP_abs_max": float(np.max(np.abs(eAP))),
                          "eig_AP_re_min": float(np.min(eAP.real)), "eig_AP_max_abs_arg": float(np.max(np.abs(np.angle(eAP)))),
                          "c_abs_ge_sigma_max_perp_columns": bool(c_abs >= float(np.max(np.linalg.svd(blocks[:, :, :2], compute_uv=False))) * (1 - 1e-12))},
            "configuration": {k_: solver_config(defn)[k_] for k_ in ("preconditioner", "residual_policy", "max_iter_per_call", "max_restarts")}}


def oracle_case(cid, defn="v2"):
    """Everything the checker needs for one case (all code units).  defn = 'v2' (sections 1-12, default) or
    'v3' (README section 14: tolerance rule, solver configuration, amplitude, bounds with the O(eps^2) term)."""
    check_definition(defn)
    cs = parse_case_id(cid)
    us = unit_system(cs["unit"])
    pp = physical_parameters(us, cs["ratio"], cs["kde"], cs["wcdt"])
    model = build_model(us, pp, cs["electron"], cs["pol"])
    T, L, R, Eth = model.code_propagator(return_parts=True)
    Tcn = model.cn_propagator()
    cn_diff = float(np.max(np.abs(T - Tcn)) / np.max(np.abs(T)))
    lam, vec, om, om_sd = eig_discrete(T, pp["dt"], model)
    cl = classify(om, vec)
    # oracle B and the whistler identification
    wB, omB, clB = continuum_whistler(us, pp, cs["electron"], cs["pol"])
    jA, _ = pick_mode(cl, wB)
    if jA is None:
        raise RuntimeError("no forward R mode in oracle A")
    lamA, wA, vA = lam[jA], om[jA], vec[:, jA]
    # uniqueness: separation from the next forward-R mode
    sep = min([abs(om[j] / wA - 1.0) for j in range(len(om)) if j != jA and cl[j]["pol"] == "R"
               and cl[j]["forward"]] or [float("inf")])
    # Stix (cold FO electrons + ions), matched R root; GC no-pol and with-pol continuum roots
    sp_list = [{"q": us["qe"], "m": us["me"], "n": pp["n"]}, {"q": us["qi"], "m": us["mi"], "n": pp["n"]}]
    stixR = stix_roots(us, pp["B0"], pp["k"], sp_list, "R")
    w_stix = min(stixR, key=lambda x: abs(x / wB - 1.0)) if stixR else float("nan")
    w_gc_pol, _, _ = continuum_whistler(us, pp, "GC", "on")
    w_gc_nopol, _, _ = continuum_whistler(us, pp, "GC", "off")
    # spectrum diagnostics (spurious branch)
    S_e = model.species[0]["S"]
    w_spurious_sd = pp["wpe"] ** 2 * S_e / pp["wce"]
    max_wsd_over_wce = float(np.max(np.abs(om_sd)) / pp["wce"])
    # normalise the eigenvector: B_x = amp*B0 (real, positive)
    E_, B_ = model.slices["E"], model.slices["B"]
    v = vA / vA[2] * (cs["amp"] * pp["B0"])
    if cs["init"] == "eonly":
        X0 = np.zeros(model.dim, dtype=complex)
        X0[0] = cs["amp"] * pp["B0"] * abs(wA) / pp["k"]
    else:
        X0 = v
    # a-priori error budget (README section 7)
    wts = model.energy_weights()
    def wnorm(x):
        return math.sqrt(float(np.sum(wts * np.abs(x) ** 2)))
    dE = (Eth @ X0) - X0[E_]                                  # Delta E = E^{n+theta} - E^n
    sv = np.linalg.svd(L, compute_uv=False)
    kappaL = float(sv[0] / sv[-1])
    th, dt = model.theta, pp["dt"]
    # injection map of an error delta in E^{n+theta}
    Jd = np.zeros((model.dim, 2), dtype=complex)
    Jd[E_, :] = I2 / th
    Jd[B_, :] = -dt * model.C
    for s in model.species:
        if s["kind"] == "FO":
            beta = s["q"] * dt / (2.0 * s["m"])
            alpha = np.linalg.inv(I2 - beta * pp["B0"] * J2)
            for c, vs in enumerate(s["vslices"]):
                Jd[vs, :] = 2.0 * beta * s["g"][c] * alpha
    Jd_norm = float(np.linalg.norm(np.sqrt(wts)[:, None] * Jd, 2))
    # GMRES relative tolerance: v2 the frozen SOLVER_TOL; v3 the conditioning rule of README 14.3
    solver = solver_conditioning(model, L, defn) if defn in V3_LIKE else None
    tau = solver["tau"] if defn in V3_LIKE else SOLVER_TOL
    e1 = tau * kappaL * float(np.linalg.norm(dE)) * Jd_norm / wnorm(X0)
    if cs["init"] == "eonly":
        nsteps = NSTEP_EONLY
    else:
        nsteps = int(min(max(math.ceil(20.0 * PI / abs(wA * dt)), NSTEP_MIN), NSTEP_MAX))
    u = 2.0 ** -53
    roundoff_B = math.sqrt(nsteps) * u / cs["amp"]            # storage of B0 + dB (statistical)
    bounds = {
        "e1_solver_per_step": e1, "kappa_L": kappaL,
        "F1_freq_rel": e1 / abs(wA * dt) + roundoff_B / (nsteps * abs(wA * dt)),
        "F2_growth_per_period": (nsteps * e1 + roundoff_B) / max(nsteps * abs(wA * dt) / (2 * PI), 1e-300)
        if nsteps * abs(wA * dt) >= 2 * PI else (e1 + roundoff_B / nsteps) * 2 * PI / abs(wA * dt),
        "F3_purity": nsteps * e1 + roundoff_B,
        "F4_energy": 2.0 * (nsteps * e1 + roundoff_B) + 10.0 * cs["amp"] ** 2,
        "roundoff_B_statistical": roundoff_B, "nonlinear_energy_estimate": 10.0 * cs["amp"] ** 2,
    }
    nonlinear = None
    if defn in V3_LIKE:
        # README 14.5: the O(eps^2) nonlinear term omitted in section 7, F3_nl = C2 eps^2 at the declared N;
        # its effect on the least-squares frequency of F1 is <= 3 F3_nl/(N |omega_A dt|) (slope of a
        # phase error bounded by F3_nl over n = 0..N).  F4 keeps the section-7 term 10 eps^2.
        ncls = nonlinear_class(cs)
        if ncls not in NONLINEAR_C2_V3:
            raise RuntimeError("no declared O(eps^2) coefficient for class " + ncls)
        C2 = NONLINEAR_C2_V3[ncls]
        f3nl = C2 * cs["amp"] ** 2
        f1nl = 3.0 * f3nl / (nsteps * abs(wA * dt))
        bounds["v2_formula"] = {k_: bounds[k_] for k_ in ("F1_freq_rel", "F2_growth_per_period", "F3_purity", "F4_energy")}
        bounds["F3_purity"] = bounds["F3_purity"] + f3nl
        bounds["F1_freq_rel"] = bounds["F1_freq_rel"] + f1nl
        bounds["F2_growth_per_period"] = bounds["F2_growth_per_period"] + f3nl / max(nsteps * abs(wA * dt) / (2 * PI), 1.0)
        bounds["nonlinear_F3"] = f3nl
        bounds["nonlinear_F1"] = f1nl
        bounds["support_margin"] = {k_: (THR[k_] / THR["bound_margin"]) / bounds[k_] for k_ in ("F1_freq_rel", "F3_purity", "F4_energy")}
        bounds["supported"] = bool(all(bounds[k_] <= THR[k_] / THR["bound_margin"] for k_ in ("F1_freq_rel", "F3_purity", "F4_energy")))
        # worst-case x-y non-uniform injection per step (information, README 14.7): tau ||b|| / sigma_min(A),
        # sigma_min(A) >= 1, ||b|| <= ||L_k|| |dE|, relative to |E|
        bounds["nonuniform_injection_worst_case_per_step"] = tau * solver["norm_Lk"] * float(np.linalg.norm(dE)) / float(np.linalg.norm(X0[E_]))
        nonlinear = {"class": ncls, "C2": C2, "F3_nl": f3nl, "F1_nl": f1nl}
    # energy invariance of T (self-test V5 at this case)
    rng = np.random.RandomState(12345)
    xr = rng.randn(model.dim) + 1j * rng.randn(model.dim)
    w_inv = abs(wnorm(T @ xr) ** 2 / wnorm(xr) ** 2 - 1.0)
    # modal decomposition of X0 (energy fractions)
    coef = np.linalg.solve(vec, X0)
    efrac = [float(np.sum(wts * np.abs(coef[j] * vec[:, j]) ** 2) / wnorm(X0) ** 2) for j in range(model.dim)]
    spur = [j for j in range(model.dim) if abs(abs(om_sd[j]) / w_spurious_sd - 1.0) <= THR["S3_spurious_freq_rel"]]
    out = {
        "case": cid, "spec": cs, "unit_system": {k_: v_ for k_, v_ in us.items() if k_ != "factors"},
        "norm_factors": us.get("factors"),
        "params": {"B0": pp["B0"], "n": pp["n"], "k": pp["k"], "h": pp["h"], "dt": pp["dt"], "Lz": pp["Lz"],
                   "wce": pp["wce"], "wpe": pp["wpe"], "de": pp["de"], "kh": pp["k"] * pp["h"],
                   "theta": model.theta, "n_steps": nsteps, "S_e": S_e, "S_i": model.species[1]["S"],
                   "cdt_over_h": us["c"] * pp["dt"] / pp["h"], "wpe_dt": pp["wpe"] * pp["dt"]},
        "oracleA": {"lambda": [lamA.real, lamA.imag], "abs_lambda_minus_1": float(abs(lamA) - 1.0),
                    "omega": float(wA), "omega_over_wce": float(wA / pp["wce"]), "omega_dt": float(wA * dt),
                    "omega_sd": float(om_sd[jA]), "separation_next_R": float(sep),
                    "T_code_vs_T_CN_rel": cn_diff, "energy_invariance_rel": w_inv,
                    "max_abs_lambda_minus_1": float(np.max(np.abs(np.abs(lam) - 1.0))),
                    "max_omega_sd_over_wce": max_wsd_over_wce,
                    "spectrum": [{"lambda": [float(lam[j].real), float(lam[j].imag)], "omega": float(om[j]),
                                  "omega_sd": float(om_sd[j]), "pol": cl[j]["pol"],
                                  "X0_energy_fraction": efrac[j]} for j in range(model.dim)],
                    "spurious_indices": spur,
                    "T_real": T.real.tolist(), "T_imag": T.imag.tolist(),
                    "weights": wts.tolist(), "dim": model.dim},
        "oracleB": {"omega": float(wB), "omega_over_wce": float(wB / pp["wce"]),
                    "omega_gc_pol": float(w_gc_pol), "omega_gc_nopol": float(w_gc_nopol),
                    "omega_stix_R": float(w_stix), "omega_inertialess": float(pp["wce"] * (pp["k"] * pp["de"]) ** 2),
                    "A_vs_B_rel": float(wA / wB - 1.0),
                    "B1_applies": bool(abs(wA * dt) <= THR["B1_wdt_max"] and pp["k"] * pp["h"] <= THR["B1_kh_max"] + 1e-15),
                    "continuum_spectrum_over_wce": sorted([float(abs(x.real) / pp["wce"]) for x in omB])},
        "spurious": {"omega_sd_expected": w_spurious_sd, "over_wce": w_spurious_sd / pp["wce"]},
        "ic": {"E": [[X0[0].real, X0[0].imag], [X0[1].real, X0[1].imag]],
               "B": [[X0[2].real, X0[2].imag], [X0[3].real, X0[3].imag]]},
        "bounds": bounds, "thresholds": THR,
        "layout": {"FO_species": [s["name"] for s in model.species if s["kind"] == "FO"],
                   "xi": {s["name"]: s["xi"] for s in model.species}},
    }
    # FO velocity amplitudes in particle-position phase: u_c = v_c exp(-i k xi_c h)
    ic_v = {}
    for s in model.species:
        if s["kind"] == "FO":
            ic_v[s["name"]] = []
            for c, vs in enumerate(s["vslices"]):
                u_ = X0[vs] * np.exp(-1j * pp["k"] * s["xi"][c] * pp["h"])
                ic_v[s["name"]].append([[u_[0].real, u_[0].imag], [u_[1].real, u_[1].imag]])
    out["ic"]["v"] = ic_v
    out["X0"] = [[x.real, x.imag] for x in X0]
    if defn in V3_LIKE:
        # v2 outputs stay byte-identical: these keys exist only in v3/v3b (the checker defaults to v2 without them)
        sc = solver_config(defn)
        out["definition"] = defn
        out["gated"] = defn == "v3"
        out["production_amplitude"] = bool(is_production_amp(defn, cs))
        out["solver_declared"] = {"tol": tau, "max_iter_per_call": sc["max_iter_per_call"],
                                  "max_restarts": sc["max_restarts"], "preconditioner": sc["preconditioner"],
                                  "residual_policy": sc["residual_policy"]}
        out["solver_v3"] = solver
        out["nonlinear_v3"] = nonlinear
    return out


def write_case(cid, outdir, defn="v2"):
    o = oracle_case(cid, defn)
    os.makedirs(outdir, exist_ok=True)
    p, cs = o["params"], o["spec"]
    L = [-0.5 * NXY * p["h"], 0.5 * NXY * p["h"]]
    with open(os.path.join(outdir, "gcv06.params"), "w") as f:
        f.write("# GCV-06 declared run-time inputs, generated by oracle/gcv06_oracle.py make-case (README section 6)\n")
        f.write("# case %s ; code units of the %s build\n" % (cid, cs["unit"].upper()))
        f.write("case_id %s\n" % cid)
        f.write("unit_mode %s\n" % cs["unit"].upper())
        f.write("electron_model %s\n" % cs["electron"])
        f.write("polarization %s\n" % cs["pol"])
        f.write("init %s\n" % cs["init"])
        f.write("n_steps %d\n" % p["n_steps"])
        f.write("dt %.17e\n" % p["dt"])
        f.write("xmin %.17e %.17e %.17e\n" % (L[0], L[0], -0.5 * p["Lz"]))
        f.write("xmax %.17e %.17e %.17e\n" % (L[1], L[1], 0.5 * p["Lz"]))
        f.write("cells %d %d %d\n" % (NXY, NXY, NZ))
        f.write("ppc %d %d %d\n" % (PPC_XY, PPC_XY, PPC_Z))
        f.write("lattice_offset_electron %.17e %.17e %.17e\n" % OFFSET_E)
        f.write("lattice_offset_ion %.17e %.17e %.17e\n" % OFFSET_I)
        f.write("number_density %.17e\n" % p["n"])
        f.write("B0 0 0 %.17e\n" % p["B0"])
        f.write("wave_number %.17e\n" % p["k"])
        if defn in V3_LIKE:
            sd = o["solver_declared"]
            f.write("# %s solver configuration (README sections 14.2-14.3, 14.12)\n" % defn)
            f.write("definition v3\n")
            f.write("# definition_variant %s (the driver sees v3; the variant is the preconditioner)\n" % defn)
            f.write("solver_tol %.17e\n" % sd["tol"])
            f.write("solver_max_iter %d\n" % sd["max_iter_per_call"])
            f.write("solver_max_restarts %d\n" % sd["max_restarts"])
            f.write("solver_preconditioner %s\n" % sd["preconditioner"])
            f.write("solver_residual_policy %s\n" % sd["residual_policy"])
        else:
            f.write("solver_tol %.17e\n" % SOLVER_TOL)
            f.write("solver_max_iter %d\n" % SOLVER_MAX_ITER)
        ic = o["ic"]
        f.write("# initial condition: field = Re(amp * exp(i k (z - zmin))), amp = re + i im\n")
        f.write("ic_E %.17e %.17e %.17e %.17e\n" % tuple(ic["E"][0] + ic["E"][1]))
        f.write("ic_B %.17e %.17e %.17e %.17e\n" % tuple(ic["B"][0] + ic["B"][1]))
        for name in ("electron", "ion"):
            for c in range(PPC_Z):
                if name in ic["v"]:
                    vv = ic["v"][name][c]
                    f.write("ic_v_%s_%d %.17e %.17e %.17e %.17e\n" % (name, c, vv[0][0], vv[0][1], vv[1][0], vv[1][1]))
                else:
                    f.write("ic_v_%s_%d 0 0 0 0\n" % (name, c))
    with open(os.path.join(outdir, "oracle.json"), "w") as f:
        json.dump(o, f, indent=1)
    return o


# ------------------------------------------------------------------------------------------------
# Self-validation (README section 5.3)
# ------------------------------------------------------------------------------------------------
def validate(defn="v2"):
    check_definition(defn)
    res = {"tests": {}, "status": "PASS", "definition": defn}

    def record(name, ok, **kw):
        res["tests"][name] = dict(kw, ok=bool(ok))
        if not ok:
            res["status"] = "ERROR"

    # V2: proposal section 4.3 continuum numbers (immobile ions, omega_pe/Omega_e = 100, NORM units)
    us = unit_system("norm")
    exp_tab = {0.3: ([0.090, 1.0e4], [0.083, 1.083], [0.083, 103.946, 104.863]),
               1.0: ([1.000, 1.0e4], [0.618, 1.618], [0.500, 141.172, 141.672]),
               3.0: ([8.992, 1.0e4], [2.541, 3.541], [0.900, 316.178, 316.278])}
    v2 = {}
    ok2 = True
    for kde, (e_nopol, e_pol, e_fo) in exp_tab.items():
        pp = physical_parameters(us, 100.0, kde, 0.1)
        got = {}
        for lab, el, pol in (("nopol", "GC", "off"), ("pol", "GC", "on"), ("fo", "FO", "off")):
            m = build_model(us, pp, el, pol, discrete_space=False, ions=False)
            om, _ = m.continuous_frequencies()
            got[lab] = sorted(set([round(abs(x.real) / pp["wce"], 3) for x in om if abs(x.real) > 1e-9 * pp["wce"]]))
        v2[str(kde)] = got
        def close(a, b, rel):
            return len(a) >= len(b) and all(any(abs(x / y - 1) <= rel for x in a) for y in b)
        ok2 &= close(got["pol"], e_pol, 2e-3) and close(got["fo"], e_fo, 2e-3) and \
            close(got["nopol"], [e_nopol[0]], 2e-3) and max(got["nopol"]) / 1.0e4 - 1 < 1.2e-3
    record("V2_proposal_4.3_continuum", ok2, values=v2)

    # V4: FO continuum matrix model (electrons + ions) vs Stix R/L polynomial roots
    worst = 0.0
    for unit in ("norm", "si"):
        us_ = unit_system(unit)
        for r in RATIOS:
            for kde in KDES:
                pp = physical_parameters(us_, r, kde, 0.1)
                m = build_model(us_, pp, "FO", "off", discrete_space=False)
                om, vec = m.continuous_frequencies()
                cl = classify(om, vec)
                sp = [{"q": us_["qe"], "m": us_["me"], "n": pp["n"]}, {"q": us_["qi"], "m": us_["mi"], "n": pp["n"]}]
                for br in ("R", "L"):
                    roots = stix_roots(us_, pp["B0"], pp["k"], sp, br)
                    mat = sorted([abs(c["omega"].real) for c in cl if c["pol"] == br and c["forward"]])
                    if len(roots) != len(mat):
                        worst = float("inf")
                        continue
                    for a, b in zip(roots, mat):
                        worst = max(worst, abs(a / b - 1.0))
    record("V4_FO_matrix_vs_Stix_polynomial", worst <= 1e-9, max_rel=worst)

    # V1, V5, V6 over the whole case table; V3 convergence
    w1 = w5 = w6 = 0.0
    nlam = 0.0
    for cid in case_table("all", defn):
        cs = parse_case_id(cid)
        us_ = unit_system(cs["unit"])
        pp = physical_parameters(us_, cs["ratio"], cs["kde"], cs["wcdt"])
        m = build_model(us_, pp, cs["electron"], cs["pol"])
        T = m.code_propagator()
        w1 = max(w1, float(np.max(np.abs(T - m.cn_propagator())) / np.max(np.abs(T))))
        lam = m.scaled_eig(T)[0]
        nlam = max(nlam, float(np.max(np.abs(np.abs(lam) - 1.0))))
        wts = m.energy_weights()
        rng = np.random.RandomState(7)
        for _ in range(3):
            x = rng.randn(m.dim) + 1j * rng.randn(m.dim)
            w5 = max(w5, abs(np.sum(wts * np.abs(T @ x) ** 2) / np.sum(wts * np.abs(x) ** 2) - 1.0))
        # V6: omega_A = (2/dt) atan(omega_sd dt/2) for the whistler
        o = oracle_case(cid, defn)
        wsd = o["oracleA"]["omega_sd"]
        w6 = max(w6, abs((2.0 / pp["dt"]) * math.atan(0.5 * wsd * pp["dt"]) / o["oracleA"]["omega"] - 1.0))
    record("V1_T_code_equals_T_CN", w1 <= 1e-11, max_rel=w1)
    record("V1b_all_abs_lambda_equal_1", nlam <= 1e-11, max_abs=nlam)
    record("V5_discrete_energy_invariant", w5 <= 1e-11, max_rel=w5)
    record("V6_omega_A_from_semidiscrete", w6 <= 1e-11, max_rel=w6)

    # V3: oracle A -> oracle B as h, dt -> 0 (second order in each)
    v3 = {}
    ok3 = True
    for unit in ("norm", "si"):
        us_ = unit_system(unit)
        for el, pol in (("GC", "on"), ("GC", "off"), ("FO", "off")):
            pp = physical_parameters(us_, 100.0, 0.3, 0.1)
            wB, _, _ = continuum_whistler(us_, pp, el, pol)
            errs_h, errs_t = [], []
            for r in (1, 2, 4, 8):
                # space: h/r at tiny dt (time error negligible); time: dt/r on a fine grid
                m = build_model(us_, pp, el, pol, h=pp["h"] / r, dt=pp["dt"] * 1e-3)
                lam, vec, om, _ = eig_discrete(m.code_propagator(), m.dt, m)
                j, _ = pick_mode(classify(om, vec), wB)
                errs_h.append(abs(om[j] / wB - 1.0))
                m = build_model(us_, pp, el, pol, h=pp["h"] / 256, dt=pp["dt"] * 4.0 / r)
                lam, vec, om, _ = eig_discrete(m.code_propagator(), m.dt, m)
                j, _ = pick_mode(classify(om, vec), wB)
                errs_t.append(abs(om[j] / wB - 1.0))
            oh = [math.log2(errs_h[i] / errs_h[i + 1]) for i in range(3)]
            ot = [math.log2(errs_t[i] / errs_t[i + 1]) for i in range(3)]
            v3["%s_%s_pol%s" % (unit, el, pol)] = {"err_h": errs_h, "order_h": oh, "err_dt": errs_t, "order_dt": ot}
            ok3 &= all(abs(x - 2.0) < 0.1 for x in oh) and all(abs(x - 2.0) < 0.1 for x in ot)
    record("V3_convergence_A_to_B_order2", ok3, values=v3)

    # V7: NORM and SI give the same dimensionless omega_A/Omega_e (same dimensionless inputs)
    w7 = 0.0
    for r in RATIOS:
        for kde in KDES:
            for w in WCDTS + WCDTS_SUPP:
                a = oracle_case(case_id("norm", r, kde, w))["oracleA"]["omega_over_wce"]
                b = oracle_case(case_id("si", r, kde, w))["oracleA"]["omega_over_wce"]
                w7 = max(w7, abs(a / b - 1.0))
    record("V7_norm_si_dimensionless_equal", w7 <= 1e-9, max_rel=w7)

    # V8: GC response vs FO alpha (PHASE1_DESIGN.md K1 identity, theta = 1/2, uniform B, mu=0, v_par=0):
    # (q dt/2m) alpha - A = -(I-bb)/(|B| beta (1+beta^2)) + [b]x/(|B|(1+beta^2)), beta = q dt |B|/(2m)
    w8 = 0.0
    for q in (-1.3, 0.7):
        for m_ in (2.0, 5e-4):
            for B in (0.3, 7.0):
                for dt in (1e-3, 0.1, 10.0, 1e3):
                    beta = q * dt * B / (2 * m_)
                    alpha = np.linalg.inv(I2 - (q * dt / (2 * m_)) * B * J2)
                    A = J2 / B + (m_ / (q * B * B * 0.5 * dt)) * I2
                    lhs = (q * dt / (2 * m_)) * alpha - A
                    # [b]x v = b x v = z x v = (-v_y, v_x) -> matrix -J2
                    rhs = -I2 / (B * beta * (1 + beta ** 2)) + (-J2) / (B * (1 + beta ** 2))
                    w8 = max(w8, float(np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(A)), 1e-300)))
    record("V8_GC_vs_FO_alpha_identity", w8 <= 1e-12, max_rel=w8)
    if defn in V3_LIKE:
        validate_v3(record, defn)
    return res


def validate_v3(record, defn="v3"):
    """v3 self-tests (README 14.3): V9 the full-grid symbol reproduces oracle A's k-mode operator L_k;
    V10 c_abs bounds the perp-column norm of the field matrix on the whole grid; V11 kappa(L_k) = 1 and a
    declared O(eps^2) coefficient exists for every production-amplitude case; V12 the solver configuration
    is the declared one; V13 the C2 table is the rounded-up output of oracle/gcv06_v3_nonlinear.py."""
    w9, ok10, w11, missing = 0.0, True, 0.0, []
    for cid in case_table("all", defn):
        cs = parse_case_id(cid)
        us_ = unit_system(cs["unit"])
        pp = physical_parameters(us_, cs["ratio"], cs["kde"], cs["wcdt"])
        m = build_model(us_, pp, cs["electron"], cs["pol"])
        _, L, _, _ = m.code_propagator(return_parts=True)
        blocks, P, kv = full_grid_symbol(m)
        j = [i for i in range(len(kv)) if kv[i][0] == 0 and kv[i][1] == 0 and abs(kv[i][2] - pp["k"] * pp["h"]) < 1e-12]
        if len(j) != 1:
            w9 = float("inf")
            continue
        w9 = max(w9, float(np.max(np.abs(blocks[j[0]][:2, :2] - L)) / np.max(np.abs(L))))
        sol = solver_conditioning(m, L, defn)
        ok10 &= sol["full_grid"]["c_abs_ge_sigma_max_perp_columns"]
        w11 = max(w11, abs(sol["kappa_Lk"] - 1.0))
        if is_production_amp(defn, cs) and nonlinear_class(cs) not in NONLINEAR_C2_V3:
            missing.append(cid)
    record("V9_full_grid_symbol_equals_L_k", w9 <= 1e-12, max_rel=w9)
    record("V10_c_abs_bounds_perp_column_norm", ok10)
    record("V11_kappa_Lk_equals_1_and_C2_declared", w11 <= 1e-12 and not missing, max_abs=w11, missing=missing)
    # V13: the declared O(eps^2) table equals the output of oracle/gcv06_v3_nonlinear.py (rounded up, <= +2 %)
    fn13 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gcv06_v3_nonlinear.out.json")
    bad13 = []
    try:
        der = json.load(open(fn13))["classes"]
        for k_, v_ in NONLINEAR_C2_V3.items():
            d_ = der.get(k_, {}).get("C2")
            if d_ is None or not (d_ <= v_ <= 1.02 * d_):
                bad13.append([k_, v_, d_])
    except Exception as e:
        bad13.append(["cannot read " + fn13, repr(e)])
    record("V13_C2_table_equals_derivation", not bad13, mismatches=bad13)
    sc = solver_config(defn)
    record("V12_solver_configuration_declared",
           sc["preconditioner"] == ("BlockJacobiMass" if defn == "v3b" else "None") and sc["residual_policy"] == "Error" and
           sc["max_iter_per_call"] == 1000 and sc["max_restarts"] == 3 and sc["tau0"] == SOLVER_TOL and
           all(V3B[k_] == V3[k_] for k_ in V3 if k_ != "preconditioner"),
           configuration={k_: sc[k_] for k_ in ("preconditioner", "residual_policy", "max_iter_per_call", "max_restarts")})


def predict(which, defn="v2"):
    rows = []
    for cid in case_table(which, defn):
        o = oracle_case(cid, defn)
        rows.append({"case": cid, "n_steps": o["params"]["n_steps"], "omega_A_over_wce": o["oracleA"]["omega_over_wce"],
                     "omega_A_dt": o["oracleA"]["omega_dt"], "omega_B_over_wce": o["oracleB"]["omega_over_wce"],
                     "A_vs_B_rel": o["oracleB"]["A_vs_B_rel"], "B1_applies": o["oracleB"]["B1_applies"],
                     "stix_over_wce": o["oracleB"]["omega_stix_R"] / o["params"]["wce"],
                     "gc_pol_over_wce": o["oracleB"]["omega_gc_pol"] / o["params"]["wce"],
                     "gc_nopol_over_wce": o["oracleB"]["omega_gc_nopol"] / o["params"]["wce"],
                     "max_omega_sd_over_wce": o["oracleA"]["max_omega_sd_over_wce"],
                     "spurious_over_wce": o["spurious"]["over_wce"],
                     "abs_lambda_minus_1": o["oracleA"]["abs_lambda_minus_1"],
                     "T_code_vs_T_CN": o["oracleA"]["T_code_vs_T_CN_rel"],
                     "cdt_over_h": o["params"]["cdt_over_h"], "kh": o["params"]["kh"],
                     "bounds": o["bounds"], "separation_next_R": o["oracleA"]["separation_next_R"]})
        if defn in V3_LIKE:
            rows[-1].update({"definition": defn, "gated": o["gated"], "production_amplitude": o["production_amplitude"],
                             "amp": o["spec"]["amp"], "solver_declared": o["solver_declared"],
                             "solver_v3": o["solver_v3"], "nonlinear_v3": o["nonlinear_v3"]})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make-case", "list-cases", "validate", "predict"])
    ap.add_argument("--case")
    ap.add_argument("--set", default="all")
    ap.add_argument("--out")
    ap.add_argument("--definition", default="v2", choices=list(DEFINITIONS))
    a = ap.parse_args()
    try:
        if a.cmd == "make-case":
            write_case(a.case, a.out, a.definition)
        elif a.cmd == "list-cases":
            print("\n".join(case_table(a.set, a.definition)))
        elif a.cmd == "validate":
            r = validate(a.definition)
            json.dump(r, open(a.out, "w"), indent=1)
            print("GCV-06 oracle self-validation:", r["status"])
            for k_, v_ in r["tests"].items():
                print("  %-36s %s" % (k_, "ok" if v_["ok"] else "FAILED"))
            return 0 if r["status"] == "PASS" else 2
        elif a.cmd == "predict":
            json.dump(predict(a.set, a.definition), open(a.out, "w"), indent=1)
    except Exception as e:  # infrastructure error
        print("gcv06_oracle.py ERROR:", repr(e), file=sys.stderr)
        raise
    return 0


if __name__ == "__main__":
    sys.exit(main())
