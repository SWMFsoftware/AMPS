#!/usr/bin/python3 -I
"""
GCV-05 / GCV-03 (provisional labels) -- independent oracle for the uniform (k = 0) cold magnetized
plasma of guiding-centre (GC) electrons and full-orbit protons advanced by the production ECSIM step
(theta = 1/2 field solve + Phase-1 GC response/push + Lapenta2017 ions).
Specification: ../README.md (sections 3, 4, 6).

Nothing in this script is taken from an AMPS run or from AMPS source code.  It uses only
  * the declared run-time inputs (gcv05_params_<mode>_<case>.txt, also read by the driver);
  * the declared physical constants / species data of the code base, hard-coded below with their
    source locations (the checker compares them with the values the executable reports in its
    manifest; a mismatch is an ERROR, never a FAIL);
  * its own implementation of the documented SI -> NORM formulas (pic_units_normalization.h build(),
    si2no_q, si2no_m) for the default normalization PIC::Units::InitializeAMUChargeNormalization, and
    of the SI -> Gaussian factors of the ECSIM SI mode.

PHYSICAL MODEL (code units; NORM = Gaussian with c = 1, kappa = 4 pi; SI: kappa = 1/eps0_eff).
Uniform fields, every marker of a species carries the same state:
    field:       dE/dt = -kappa J
    current:     J = q_i n v_i + q_e n [ v_par b + E x b/|B| + (m_e/(q_e |B|^2)) (I - b b) dE/dt ]
                 (the last term, the electron polarization current, is present iff 'polarization on')
    GC electron: m_e dv_par/dt = q_e b.E                (mu is inert: grad|B| = 0, curl b = 0)
    ion:         m_i dv_i/dt   = q_i (E + v_i x B0)
In descriptor form  L dX/dt = F X,  X = (E[3], v_par, v_i[3]),
    L = diag( I + [pol] kappa n m_e/|B|^2 (I - b b),  1,  I ).
DISCRETE MAP: implicit midpoint (theta = 1/2):  L (X^{n+1} - X^n) = (dt/2) F (X^n + X^{n+1}).
EXACT QUADRATIC INVARIANT of the map (energy density):
    W = E.L_E E/(2 kappa) + n m_e v_par^2/2 + n m_i |v_i|^2/2
      = |E|^2/(2 kappa) + [pol] n m_e |E_perp|^2/(2|B|^2) + n m_e v_par^2/2 + n m_i |v_i|^2/2.

PRIMARY ORACLE: the map in 50-digit decimal arithmetic.
SELF-CHECKS (any failure -> exit code 2, i.e. the checker reports ERROR):
  V1 float64 re-implementation of the ECSIM / Phase-1 algebraic form (PHASE1_DESIGN.md sections 2.3,
     2.5, 2.6 in the uniform-field limit + Lapenta2017 alpha) agrees with V0 to <= 1e-12;
  V2 the decimal energy invariant is conserved to <= 1e-40 and the field-equation identity
     E^{n+1} - E^n = -kappa dt J_push holds to <= 1e-40 (relative);
  V3 the continuous spectrum of L^{-1}F equals the cold-plasma k = 0 roots P = 0, R_GC = 0, L_GC = 0
     (Stix R, L with the GC electron expansion, independent derivation) to <= 1e-9, and the discrete
     eigenvalues mu of the map satisfy |mu| = 1 and arg mu = 2 atan(omega dt/2) to <= 1e-9;
  V4 midpoint solutions with dt/2^k converge to exp(L^{-1}F t) X0 with observed order 2 +- 0.05.

Usage:  gcv05_oracle.py <params.txt> <out.json>
Exit codes: 0 success, 2 self-check failure / infrastructure error.
"""
import json
import math
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
D = Decimal

# ------------------------------------------------------------------------------------------------
# Declared constants of the code base (NOT CODATA unless stated), with source locations.
# ------------------------------------------------------------------------------------------------
PI = D("3.14159265358979323846264338327950288419716939937510")
AMU_KG = D("1.66053906660E-27")        # src/general/constants.AtomicData.h:11   _AMU_
E_CHARGE_C = D("1.602176565E-19")      # src/general/constants.h:31              ElectronCharge
M_ELECTRON_AMU = D("0.000548579909")   # src/general/constants.AtomicData.h:12   _ELECTRON__MASS_
M_HPLUS_AMU = D("1.0")                 # input/species.input  #component=H_PLUS  mass=1.0*_AMU_
Q_ELECTRON_E = D("-1")                 # input/species.input  #component=ELECTRON charge=-1
Q_HPLUS_E = D("1")                     # input/species.input  #component=H_PLUS  charge=1
EPS0_CODE = D("8.85418782e-12")        # src/pic/pic_field_solver_ecsim.cpp:191  epsilon0
MU0_CODE = D("1.25663706e-6")          # src/pic/pic_field_solver_ecsim.cpp:192  mu0
# ECSIM SI mode (pic_field_solver_ecsim.cpp:195-215): LightSpeed = 1e2/sqrt(epsilon0*mu0) [cm/s],
# E_conv = 1e6/LightSpeed, B_conv = 1e4, charge_conv = 0.1*LightSpeed, mass_conv = 1e3,
# length_conv = 1e2 -- the Gaussian<->SI factors of the standard system with mu0 = 4 pi 1e-7 H/m.
MU0_REF = 4 * PI * D("1e-7")

U_ROUND = 2.0 ** -53                   # float64 unit round-off
THETA = D("0.5")                       # ECSIM::theta (pic_field_solver_ecsim.cpp:190); checked by the checker


def read_params(fname):
    """'key value [value ...]' lines; '#' starts a comment.  Values are kept as strings."""
    p = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                t = line.split()
                if t[0] in p:
                    raise ValueError("duplicate parameter " + t[0])
                p[t[0]] = t[1:]
    return p


def norm_factors():
    """Own implementation of picunits::build({lSI,uSI,mSI}) for the scales of
    PIC::Units::InitializeAMUChargeNormalization: mSI = AMU, lSI = 1e-7 e^2/AMU, uSI = 1e6 m/s.
        L0 = 100 lSI [cm], U0 = 100 uSI [cm/s], M0 = 1000 mSI [g], rho0 = M0/L0^3,
        B0_G = sqrt(rho0) U0 [G], T0 = L0/U0 [s];  No2SiB = B0_G/1e4 [T], No2SiT = T0,
        No2SiM = 1e-3 M0 [kg];  Si2NoQ = No2SiB No2SiT/No2SiM,  Si2NoM = 1/No2SiM."""
    mSI = AMU_KG
    lSI = D("1e-7") * E_CHARGE_C * E_CHARGE_C / mSI
    uSI = D("1e6")
    L0 = 100 * lSI
    U0 = 100 * uSI
    M0 = 1000 * mSI
    B0G = (M0 / (L0 * L0 * L0)).sqrt() * U0
    T0 = L0 / U0
    No2SiB = B0G / D("1e4")
    No2SiM = D("1e-3") * M0
    return {"Si2NoQ": No2SiB * T0 / No2SiM, "Si2NoM": 1 / No2SiM, "lSI_m": lSI, "uSI_mps": uSI,
            "mSI_kg": mSI, "No2SiT_s": T0, "No2SiB_T": No2SiB}


# ------------------------------------------------------------------------------------------------
# small decimal linear algebra
# ------------------------------------------------------------------------------------------------
def zeros(n, m):
    return [[D(0)] * m for _ in range(n)]


def eye(n):
    a = zeros(n, n)
    for i in range(n):
        a[i][i] = D(1)
    return a


def matmul(a, b):
    n, k, m = len(a), len(b), len(b[0])
    return [[sum((a[i][l] * b[l][j] for l in range(k)), D(0)) for j in range(m)] for i in range(n)]


def matvec(a, x):
    return [sum((a[i][j] * x[j] for j in range(len(x))), D(0)) for i in range(len(a))]


def solve(a, b):
    """A X = B by Gaussian elimination with partial pivoting (B is n x m)."""
    n, m = len(a), len(b[0])
    w = [list(a[i]) + list(b[i]) for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(w[r][c]))
        if w[piv][c] == 0:
            raise ZeroDivisionError("singular matrix in the oracle")
        w[c], w[piv] = w[piv], w[c]
        for r in range(n):
            if r != c and w[r][c] != 0:
                f = w[r][c] / w[c][c]
                for k in range(c, n + m):
                    w[r][k] -= f * w[c][k]
    return [[w[i][n + j] / w[i][i] for j in range(m)] for i in range(n)]


def norm_inf(a):
    return max(sum(abs(v) for v in row) for row in a)


def matpow(a, e):
    r = eye(len(a))
    base = a
    while e > 0:
        if e & 1:
            r = matmul(r, base)
        e >>= 1
        if e:
            base = matmul(base, base)
    return r


def expm(a):
    """exp(A) by scaling and squaring with a 60-term Taylor series (50-digit arithmetic)."""
    s = 0
    na = norm_inf(a)
    while na > D("0.25"):
        na /= 2
        s += 1
    sc = D(2) ** s
    b = [[v / sc for v in row] for row in a]
    n = len(a)
    r = eye(n)
    term = eye(n)
    for k in range(1, 61):
        term = [[v / k for v in row] for row in matmul(term, b)]
        r = [[r[i][j] + term[i][j] for j in range(n)] for i in range(n)]
    for _ in range(s):
        r = matmul(r, r)
    return r


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), D(0))


def vnorm(a):
    return dot(a, a).sqrt()


# ------------------------------------------------------------------------------------------------
# model
# ------------------------------------------------------------------------------------------------
def build_model(p):
    mode = p["unit_mode"][0].upper()
    pol = p["polarization"][0].lower()
    if pol not in ("on", "off"):
        raise ValueError("polarization must be on or off")
    n = D(p["number_density"][0])
    B0 = [D(v) for v in p["B0"]]
    dt = D(p["dt"][0])
    L = D(p["xmax"][0]) - D(p["xmin"][0])
    ncell = int(p["cells_per_dim"][0])
    h = L / ncell
    nl = int(p["particles_per_cell_dim"][0])
    me_kg = M_ELECTRON_AMU * AMU_KG
    mi_kg = M_HPLUS_AMU * AMU_KG
    qe_C = Q_ELECTRON_E * E_CHARGE_C
    qi_C = Q_HPLUS_E * E_CHARGE_C
    extra = {}
    if mode == "NORM":
        f = norm_factors()
        q = [qe_C * f["Si2NoQ"], qi_C * f["Si2NoQ"]]
        m = [me_kg * f["Si2NoM"], mi_kg * f["Si2NoM"]]
        kappa = 4 * PI
        c_unit = D(1)                      # ECSIM::LightSpeed = 1 in NORM mode
        J_to_gauss = D(1)                  # CornerJ is in the normalized current unit
        E_to_gauss = D(1)                  # E_conv = 1
        extra = {k: str(v) for k, v in f.items()}
    elif mode == "SI":
        q = [qe_C, qi_C]
        m = [me_kg, mi_kg]
        c_m = 1 / (EPS0_CODE * MU0_CODE).sqrt()      # [m/s]
        c_cm = 100 * c_m                              # ECSIM::LightSpeed [cm/s]
        eps0_eff = 1 / (MU0_REF * c_m * c_m)          # see README section 3.3
        kappa = 1 / eps0_eff
        c_unit = c_m
        # J_G [statA/cm^2] = q[C]*charge_conv * v*length_conv / (V*length_conv^3) = 1e-5 c_cm J_SI
        J_to_gauss = D("0.1") * c_cm * D(100) / D("1e6")
        E_to_gauss = D("1e6") / c_cm                  # E_conv
        extra = {"c_m_per_s": str(c_m), "LightSpeed_cm_per_s": str(c_cm), "eps0_effective": str(eps0_eff),
                 "mu0_reference": str(MU0_REF), "E_conv": str(E_to_gauss),
                 "charge_conv": str(D("0.1") * c_cm)}
    else:
        raise ValueError("unit_mode must be NORM or SI")
    absB = vnorm(B0)
    b = [v / absB for v in B0]
    return {"mode": mode, "pol": pol == "on", "q": q, "m": m, "n": n, "B0": B0, "absB": absB, "b": b,
            "dt": dt, "theta": THETA, "kappa": kappa, "c_unit": c_unit, "J_to_gauss": J_to_gauss,
            "E_to_gauss": E_to_gauss, "h": h, "L": L, "ncell": ncell, "nl": nl,
            "weight": n * h ** 3 / nl ** 3, "extra": extra}


def descriptor(md):
    """L, F (7x7) of L dX/dt = F X, X = (E[3], v_par, v_i[3])."""
    qe, qi = md["q"]
    me, mi = md["m"]
    n, b, B, kap = md["n"], md["b"], md["absB"], md["kappa"]
    L = eye(7)
    F = zeros(7, 7)
    if md["pol"]:
        cpol = kap * n * me / (B * B)
        for i in range(3):
            for j in range(3):
                L[i][j] += cpol * ((1 if i == j else 0) - b[i] * b[j])
    xb = [[D(0), b[2], -b[1]], [-b[2], D(0), b[0]], [b[1], -b[0], D(0)]]   # xb E = E x b
    Bv = md["B0"]
    bx = [[D(0), -Bv[2], Bv[1]], [Bv[2], D(0), -Bv[0]], [-Bv[1], Bv[0], D(0)]]  # bx v = B x v
    for i in range(3):
        F[i][3] = -kap * qe * n * b[i]
        for j in range(3):
            F[i][j] = -kap * qe * n * xb[i][j] / B
        F[i][4 + i] = -kap * qi * n
        F[3][i] = qe / me * b[i]
        F[4 + i][i] = qi / mi
        for j in range(3):
            F[4 + i][4 + j] = -qi / mi * bx[i][j]         # v x B = -B x v
    return L, F


def energy_matrix(md, L):
    """G with W = X^T G X / 2."""
    G = zeros(7, 7)
    for i in range(3):
        for j in range(3):
            G[i][j] = L[i][j] / md["kappa"]
    G[3][3] = md["n"] * md["m"][0]
    for i in range(3):
        G[4 + i][4 + i] = md["n"] * md["m"][1]
    return G


def quad(G, x):
    return sum((x[i] * G[i][j] * x[j] for i in range(7) for j in range(7)), D(0)) / 2


def midpoint_propagator(L, F, dt):
    h = dt / 2
    A = [[L[i][j] - h * F[i][j] for j in range(7)] for i in range(7)]
    B = [[L[i][j] + h * F[i][j] for j in range(7)] for i in range(7)]
    return solve(A, B)


def transition(md, xn, xn1):
    """Quantities of the transition n -> n+1 implied by the map (decimal):
    E^{n+theta} (= (E^n+E^{n+1})/2 for theta = 1/2), v_par_bar, the GC response velocity V_bar
    (PHASE1_DESIGN 2.2 uniform limit), the transport velocity V' = V_bar + (v_par^{n+1}-v_par_bar) b
    (2.5), the ion mean velocity, and the push currents q n V (code units)."""
    qe, qi = md["q"]
    me = md["m"][0]
    n, b, B, dt = md["n"], md["b"], md["absB"], md["dt"]
    En, En1 = xn[0:3], xn1[0:3]
    Eth = [(a + c) / 2 for a, c in zip(En, En1)]
    vpb = (xn[3] + xn1[3]) / 2
    exb = cross(Eth, b)
    pol = [D(0)] * 3
    if md["pol"]:
        dE = [c - a for a, c in zip(En, En1)]
        dEb = dot(dE, b)
        cp = me / (qe * B * B * dt)        # (m/(q|B|^2 theta dt)) (E^{n+theta}-E^n) = (m/(q|B|^2 dt))(E^{n+1}-E^n)
        pol = [cp * (dE[i] - dEb * b[i]) for i in range(3)]
    Vbar = [vpb * b[i] + exb[i] / B + pol[i] for i in range(3)]
    Vp = [Vbar[i] + (xn1[3] - vpb) * b[i] for i in range(3)]
    vib = [(a + c) / 2 for a, c in zip(xn[4:7], xn1[4:7])]
    Je = [qe * n * v for v in Vbar]
    Ji = [qi * n * v for v in vib]
    return {"E_theta": Eth, "vpar_bar": vpb, "Vbar_e": Vbar, "Vprime_e": Vp, "vbar_i": vib,
            "J_e": Je, "J_i": Ji, "J_push": [a + c for a, c in zip(Je, Ji)]}


# ------------------------------------------------------------------------------------------------
# float64 re-implementation of the ECSIM / Phase-1 algebraic form (V1) and defect scenarios
# ------------------------------------------------------------------------------------------------
def ecsim_form(md, x0, N, opt=None):
    """One ECSIM step per iteration in float64, in the form of PHASE1_DESIGN.md (uniform fields):
       GC:   a = (dt/2)(q/m) b,  p_hat = v_par^n,  P = (m/(q|B|^2 theta dt))(I-bb) [pol],
             V_hat = p_hat b - P E^n,   A = b a^T + X_b/|B| + P   (X_b E = E x b)
       ion:  beta = q dt/(2m), alpha = (I + beta [B]x)^{-1}
       K = q_e n A + q_i n beta alpha,   Jhat = q_e n V_hat + q_i n alpha v_i^n
       (I + kappa theta dt K) dE = -kappa theta dt (Jhat + K E^n),  E^{n+theta} = E^n + dE
       v_par_bar = p_hat + a.E^theta,  V_bar = V_hat + A E^theta,  v_par^{n+1} = 2 v_par_bar - v_par^n,
       V' = V_bar + (v_par^{n+1} - v_par_bar) b,  v_i^{n+1} = 2 alpha (v_i^n + beta E^theta) - v_i^n,
       E^{n+1} = (E^theta - (1-theta) E^n)/theta.
    'opt' introduces defects (README section 13): separate deposit ('dep') and push ('push')
    coefficients for the parallel factor a, the E x b term and the polarization tensor P."""
    import numpy as np
    o = {"a_dep": 1.0, "a_push": 1.0, "exb_dep": 1.0, "exb_push": 1.0, "pol_dep": 1.0, "pol_push": 1.0,
         "transpose_dep": False}
    if opt:
        o.update(opt)
    qe, qi = float(md["q"][0]), float(md["q"][1])
    me, mi = float(md["m"][0]), float(md["m"][1])
    n, kap, dt, th = float(md["n"]), float(md["kappa"]), float(md["dt"]), float(md["theta"])
    b = np.array([float(v) for v in md["b"]])
    B = float(md["absB"])
    Bv = np.array([float(v) for v in md["B0"]])
    I3 = np.eye(3)
    bb = np.outer(b, b)
    Xb = np.array([[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]])
    Bx = np.array([[0.0, -Bv[2], Bv[1]], [Bv[2], 0.0, -Bv[0]], [-Bv[1], Bv[0], 0.0]])
    a0 = 0.5 * dt * qe / me * b
    P0 = (me / (qe * B * B * th * dt)) * (I3 - bb) if md["pol"] else np.zeros((3, 3))
    beta = qi * dt / (2.0 * mi)
    alpha = np.linalg.inv(I3 + beta * Bx)

    def resp(which):
        a = o["a_" + which] * a0
        P = o["pol_" + which] * P0
        A = np.outer(b, a) + o["exb_" + which] * Xb / B + P
        return a, P, A
    a_d, P_d, A_d = resp("dep")
    a_p, P_p, A_p = resp("push")
    A_dm = A_d.T if o["transpose_dep"] else A_d
    K = qe * n * A_dm + qi * n * beta * alpha
    Au = I3 + kap * th * dt * K
    x = np.array([float(v) for v in x0])
    E, vp, vi = x[0:3].copy(), x[3], x[4:7].copy()
    out = {"E": [E.copy()], "vpar": [vp], "vi": [vi.copy()], "Vprime": [None], "J_push": [], "J_solve": [],
           "J_e_push": [], "Jhat": [], "rnorm": [], "E_theta": [None]}
    for _ in range(N):
        Vhat_d = vp * b - P_d @ E
        Jhat = qe * n * Vhat_d + qi * n * alpha @ vi
        rhs = -kap * th * dt * (Jhat + K @ E)
        dE = np.linalg.solve(Au, rhs)
        Eth = E + dE
        vpb = vp + a_p @ Eth
        Vbar = vp * b - P_p @ E + A_p @ Eth
        vp1 = 2.0 * vpb - vp
        Vpr = Vbar + (vp1 - vpb) * b
        vib = alpha @ (vi + beta * Eth)
        vi1 = 2.0 * vib - vi
        E1 = (Eth - (1.0 - th) * E) / th
        out["J_solve"].append(Jhat + K @ Eth)
        out["J_e_push"].append(qe * n * Vbar)
        out["J_push"].append(qe * n * Vbar + qi * n * vib)
        out["Jhat"].append(Jhat)
        out["rnorm"].append(float(np.linalg.norm(rhs)))
        E, vp, vi = E1, vp1, vi1
        out["E"].append(E.copy())
        out["vpar"].append(vp)
        out["vi"].append(vi.copy())
        out["Vprime"].append(Vpr)
        out["E_theta"].append(Eth)
    out["K"] = K
    out["Au"] = Au
    out["alpha"] = alpha
    out["a"] = a0
    out["P"] = P0
    return out


def metrics_vs(ref, model, md, G):
    """Relative errors of a float64 trajectory 'model' against the decimal reference 'ref' (same
    normalization as the checker's A1-A5, uniform mode only) and its GCV-03 mismatch."""
    import numpy as np
    Er = np.array([[float(v) for v in x[0:3]] for x in ref["traj"]])
    vpr = np.array([float(x[3]) for x in ref["traj"]])
    vir = np.array([[float(v) for v in x[4:7]] for x in ref["traj"]])
    Vpr = np.array([[float(v) for v in t["Vprime_e"]] for t in ref["trans"]])
    Em, vpm, vim = np.array(model["E"]), np.array(model["vpar"]), np.array(model["vi"])
    Vpm = np.array(model["Vprime"][1:])
    Gf = np.array([[float(v) for v in row] for row in G])
    Xm = np.concatenate([Em, vpm[:, None], vim], axis=1)
    Wm = 0.5 * np.einsum("ni,ij,nj->n", Xm, Gf, Xm)
    Je_scale = max(float(vnorm(t["J_e"])) for t in ref["trans"])
    js, jp = np.array(model["J_solve"]), np.array(model["J_push"])
    with np.errstate(all="ignore"):
        r = {
            "A1_E": float(np.max(np.linalg.norm(Em - Er, axis=1)) / np.max(np.linalg.norm(Er, axis=1))),
            "A2_vpar": float(np.max(np.abs(vpm - vpr)) / np.max(np.abs(vpr))),
            "A3_v_ion": float(np.max(np.linalg.norm(vim - vir, axis=1)) / np.max(np.linalg.norm(vir, axis=1))),
            "A4_energy": float(np.max(np.abs(Wm - Wm[0])) / Wm[0]),
            "A5_Vprime": float(np.max(np.linalg.norm(Vpm - Vpr, axis=1)) / np.max(np.linalg.norm(Vpr, axis=1))),
            "G1_gcv03_first_step": float(np.linalg.norm(js[0] - jp[0]) / float(vnorm(ref["trans"][0]["J_e"]))),
            "G2_gcv03_all_steps": float(np.max(np.linalg.norm(js - jp, axis=1)) / Je_scale),
        }
    return {k: (v if math.isfinite(v) else "nan") for k, v in r.items()}


# ------------------------------------------------------------------------------------------------
# V3: cold-plasma k = 0 spectrum
# ------------------------------------------------------------------------------------------------
def dispersion_check(md, L, F, Pmap):
    """Roots of the k = 0 cold-plasma dispersion relation det(eps) = P R L = 0 with GC electrons:
         P    = 1 - (w_pe^2 + w_pi^2)/w^2,
         R_GC = 1 - w_pe^2/(w W_e) + s_e - w_pi^2/(w (w + W_i)),
         L_GC = 1 + w_pe^2/(w W_e) + s_e - w_pi^2/(w (w - W_i)),
       W_s = q_s|B|/m_s signed (c = 1 in NORM, SI form in SI), s_e = w_pe^2/W_e^2 if polarization else 0.
       R_GC, L_GC are the Stix R, L with the electron term expanded for |w| << |W_e|:
         w_pe^2/(w(w + W_e)) = w_pe^2/(w W_e) - w_pe^2/W_e^2 + O(w/W_e^3)   (E x B, polarization)."""
    import numpy as np
    qe, qi = float(md["q"][0]), float(md["q"][1])
    me, mi = float(md["m"][0]), float(md["m"][1])
    n, kap, B, dt = float(md["n"]), float(md["kappa"]), float(md["absB"]), float(md["dt"])
    wpe2, wpi2 = kap * n * qe * qe / me, kap * n * qi * qi / mi
    We, Wi = qe * B / me, qi * B / mi
    se = wpe2 / We ** 2 if md["pol"] else 0.0
    roots = [math.sqrt(wpe2 + wpi2), -math.sqrt(wpe2 + wpi2)]
    c2, c0 = 1.0 + se, -((wpe2 / We) * Wi + wpi2)
    roots += list(np.roots([c2, c2 * Wi - wpe2 / We, c0]))    # R_GC
    roots += list(np.roots([c2, -c2 * Wi + wpe2 / We, c0]))   # L_GC
    roots = sorted(abs(complex(r)) for r in roots)
    # zero eigenvalue of the parallel subsystem (current-free relative drift); the zero root of
    # R_GC and L_GC appears because q_e n_e + q_i n_i = 0 (E x B drift of both species)
    roots_all = sorted(roots + [0.0])
    Lf = np.array([[float(v) for v in r] for r in L])
    Ff = np.array([[float(v) for v in r] for r in F])
    lam = np.linalg.eigvals(np.linalg.solve(Lf, Ff))
    wmax = max(roots_all)
    w_mat = sorted(abs(l.imag) for l in lam)
    re_max = max(abs(l.real) for l in lam) / wmax
    diff_cont = max(abs(a - c) for a, c in zip(w_mat, roots_all)) / wmax
    mu = np.linalg.eigvals(np.array([[float(v) for v in r] for r in Pmap]))
    mod_err = max(abs(abs(z) - 1.0) for z in mu)
    ph_mat = sorted(abs(math.atan2(z.imag, z.real)) for z in mu)
    ph_th = sorted(2.0 * math.atan(w * dt / 2.0) for w in roots_all)
    diff_disc = max(abs(a - c) for a, c in zip(ph_mat, ph_th)) / max(ph_th)
    ok = diff_cont <= 1e-9 and re_max <= 1e-9 and mod_err <= 1e-9 and diff_disc <= 1e-9
    return {"omega_roots_abs": roots_all, "omega_matrix_abs": w_mat,
            "max_rel_diff_continuous": diff_cont, "max_rel_real_part": re_max,
            "discrete_phase_theory": ph_th, "discrete_phase_matrix": ph_mat,
            "max_abs_modulus_minus_1": mod_err, "max_rel_diff_discrete_phase": diff_disc,
            "omega_pe2": wpe2, "omega_pi2": wpi2, "Omega_e": We, "Omega_i": Wi, "s_e": se,
            "omega_perp_closed_form": abs(Wi) + wpe2 / (abs(We) * (1.0 + se)),
            "passed": bool(ok)}


# ------------------------------------------------------------------------------------------------
# V4: convergence of the map to the continuous solution
# ------------------------------------------------------------------------------------------------
def convergence_check(md, L, F, G, x0, N, wmax):
    """t_c = m dt with m = min(N, max(1, floor(50/(wmax dt)))); X_k = P(dt/2^k)^(m 2^k) X0 for four
    successive k starting at the smallest k with an estimated accumulated phase error
    wmax t_c (wmax dt/2^k)^2/12 <= 1e-3; error e_k = ||X_k - exp(t_c L^{-1}F) X0||_W / ||X0||_W."""
    dt = md["dt"]
    wdt = wmax * float(dt)
    m = min(N, max(1, int(50.0 / wdt)))
    tc = m * dt
    k0 = 0
    while wmax * float(tc) * (wdt / 2 ** k0) ** 2 / 12.0 > 1e-3:
        k0 += 1
    Linv_F = solve(L, F)
    Xex = matvec(expm([[v * tc for v in row] for row in Linv_F]), x0)
    W0 = quad(G, x0)
    errs = []
    for k in range(k0, k0 + 4):
        Pk = midpoint_propagator(L, F, dt / D(2 ** k))
        Xk = matvec(matpow(Pk, m * 2 ** k), x0)
        d = [a - c for a, c in zip(Xk, Xex)]
        errs.append(float((quad(G, d) / W0).sqrt()))
    orders = [math.log2(errs[i] / errs[i + 1]) for i in range(3)]
    ok = all(abs(o - 2.0) <= 0.05 for o in orders)
    return {"t_c_over_dt": m, "k_first": k0, "rel_errors_W_norm": errs, "observed_orders": orders,
            "passed": bool(ok)}


# ------------------------------------------------------------------------------------------------
# a-priori bounds from the solver tolerance (README section 6)
# ------------------------------------------------------------------------------------------------
def bounds(md, G, traj, trans, f64, tau):
    import numpy as np
    qe, me, mi = float(md["q"][0]), float(md["m"][0]), float(md["m"][1])
    n, kap, dt, th = float(md["n"]), float(md["kappa"]), float(md["dt"]), float(md["theta"])
    b = np.array([float(v) for v in md["b"]])
    B = float(md["absB"])
    Au, alpha, Pm = f64["Au"], f64["alpha"], f64["P"]
    beta = float(md["q"][1]) * dt / (2.0 * mi)
    # T maps an error d of E^{n+theta} to the state error of X^{n+1}
    T = np.zeros((7, 3))
    T[0:3, :] = np.eye(3) / th
    T[3, :] = 2.0 * f64["a"]
    T[4:7, :] = 2.0 * beta * alpha
    Gf = np.array([[float(v) for v in row] for row in G])
    C = np.linalg.cholesky(0.5 * Gf).T          # ||x||_W = |C x| = sqrt(W(x))
    Ainv = np.linalg.inv(Au)
    nrm_sharp = float(np.linalg.norm(C @ T @ Ainv, 2))
    nrm_crude = float(np.linalg.norm(C @ T, 2))  # uses only ||A^{-1}|| <= 1 (sym(A) >= I)
    X = np.array([[float(v) for v in x] for x in traj])
    Eth = np.array([[float(v) for v in t["E_theta"]] for t in trans])
    S = float(sum(np.linalg.norm(Au @ (Eth[k] - X[k, 0:3])) for k in range(len(trans))))
    tau_eff = tau + 10.0 * U_ROUND
    Wn = 0.5 * np.einsum("ni,ij,nj->n", X, Gf, X)
    W0 = float(Wn[0])
    cond = float(np.linalg.cond(Au))
    e_ro = len(trans) * 10.0 * U_ROUND * cond * math.sqrt(float(np.max(Wn)))   # round-off estimate
    e_w = tau_eff * nrm_sharp * S + e_ro
    maxE = float(np.max(np.linalg.norm(X[:, 0:3], axis=1)))
    maxvp = float(np.max(np.abs(X[:, 3])))
    maxvi = float(np.max(np.linalg.norm(X[:, 4:7], axis=1)))
    Vp = np.array([[float(v) for v in t["Vprime_e"]] for t in trans])
    maxVp = float(np.max(np.linalg.norm(Vp, axis=1)))
    dE = math.sqrt(2.0 * kap) * e_w
    dvp = math.sqrt(2.0 / (n * me)) * e_w
    dvi = math.sqrt(2.0 / (n * mi)) * e_w
    nP = float(np.linalg.norm(Pm, 2))
    dVp = dvp + dE / B + nP * dE
    ncorner = md["ncell"] ** 3
    e_w_crude = tau_eff * nrm_crude * S * math.sqrt(ncorner)
    # GCV-03 round-off scale: |Jhat| + |K E^theta| relative to the electron push current
    Jhat = np.array(f64["Jhat"])
    KE = np.array([f64["K"] @ Eth[k] for k in range(len(trans))])
    Je = np.array([[float(v) for v in t["J_e"]] for t in trans])
    Je_scale = float(np.max(np.linalg.norm(Je, axis=1)))
    g_ro = 100.0 * U_ROUND * float(np.max(np.linalg.norm(Jhat, axis=1) + np.linalg.norm(KE, axis=1))) / Je_scale
    return {
        "tau": tau, "tau_eff": tau_eff, "sum_uniform_rhs_norm": S, "norm_C_T_Ainv": nrm_sharp,
        "norm_C_T": nrm_crude, "cond_Au": cond, "norm_Au": float(np.linalg.norm(Au, 2)),
        "roundoff_energy_norm_estimate": e_ro, "e_w_uniform": e_w,
        "A1_E": dE / maxE, "A2_vpar": dvp / maxvp, "A3_v_ion": dvi / maxvi,
        "A4_energy": (2.0 * math.sqrt(W0) * e_w + e_w * e_w) / W0, "A5_Vprime": dVp / maxVp,
        "G_gcv03_roundoff": g_ro,
        "info_crude_pointwise_A1_E": math.sqrt(2.0 * kap) * e_w_crude / maxE,
        "info_crude_pointwise_A2_vpar": math.sqrt(2.0 / (n * me)) * e_w_crude / maxvp,
        "info_crude_pointwise_A3_v_ion": math.sqrt(2.0 / (n * mi)) * e_w_crude / maxvi,
        "N_corners": ncorner,
    }


# ------------------------------------------------------------------------------------------------
# v2 test definition (README section 18): a-priori conditioning estimate and solver tolerance tau_v2
# ------------------------------------------------------------------------------------------------
TAU_V2_C = 10.0                # safety factor C >= 10 (README section 18.1)
TAU_V2_FLOOR = 1.0e-14         # lower limit of tau_v2
EPS_MACHINE = 2.0 ** -52       # float64 machine epsilon


def conditioning_estimate(md):
    """Upper bound of the condition number of the ECSIM system matrix
         A = I + (theta c dt)^2 curl_h curl_h + kappa theta dt M     (dimensionless; Gaussian unknown)
    for the quiet-start state of this case (README section 18.1):
      * sym(A) >= I (curl-curl >= 0, every per-marker response block has a symmetric part >= 0)
        => sigma_min(A) >= 1, so cond(A) <= ||A||;
      * ||(theta c dt)^2 curl_h curl_h|| <= theta^2 (c dt)^2 * 12/h^2: each component of the discrete curl
        symbol is a first difference over one cell (optionally averaged), |k_d| <= 2/h, |k|^2 <= 12/h^2;
      * ||kappa theta dt M|| <= sum_s ||kappa theta dt K_s||_2: M = sum_s G_s (x) K_s with the CIC Gram
        matrices G_s >= 0 entrywise, symmetric and translation invariant, whose largest eigenvalue is the
        k = 0 row sum (normalized to 1 in K_s = q_s n_s A_s), and ||G (x) K|| = ||G|| ||K||.
    Returns the terms and kappa_est = 1 + curl-curl term + mass-matrix term."""
    import numpy as np
    f = ecsim_form(md, [D(0)] * 7, 0)
    qe, qi = float(md["q"][0]), float(md["q"][1])
    n, kap, dt, th = float(md["n"]), float(md["kappa"]), float(md["dt"]), float(md["theta"])
    me, mi = float(md["m"][0]), float(md["m"][1])
    b = np.array([float(v) for v in md["b"]])
    B = float(md["absB"])
    I3 = np.eye(3)
    Xb = np.array([[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]])
    P = (me / (qe * B * B * th * dt)) * (I3 - np.outer(b, b)) if md["pol"] else np.zeros((3, 3))
    Ae = np.outer(b, f["a"]) + Xb / B + P
    beta = qi * dt / (2.0 * mi)
    Ke = kap * th * dt * qe * n * Ae
    Ki = kap * th * dt * qi * n * beta * f["alpha"]
    cdt_h = float(md["c_unit"] * md["dt"] / md["h"])
    t_curl = th * th * 12.0 * cdt_h * cdt_h
    t_e, t_i = float(np.linalg.norm(Ke, 2)), float(np.linalg.norm(Ki, 2))
    return {"curl_curl_term": t_curl, "mass_term_electron": t_e, "mass_term_ion": t_i,
            "kappa_est": 1.0 + t_curl + t_e + t_i, "cond_uniform_mode_exact": float(np.linalg.cond(f["Au"]))}


def round_up_2sig(x):
    e = math.floor(math.log10(x))
    m = math.ceil(x / 10.0 ** e * 10.0 - 1e-9) / 10.0
    return float("%.1fe%d" % (m, e))


def tau_v2(p):
    """tau_v2 = max(1e-14, C kappa_est eps) with kappa_est the larger of the two polarization settings of
    this (unit mode, case), rounded up to two significant digits (the value declared in gcv05v2_params_*)."""
    out = {"C": TAU_V2_C, "eps_machine": EPS_MACHINE, "floor": TAU_V2_FLOOR}
    kmax = 0.0
    for pol in ("on", "off"):
        q = dict(p)
        q["polarization"] = [pol]
        ce = conditioning_estimate(build_model(q))
        out["conditioning_pol_" + pol] = ce
        kmax = max(kmax, ce["kappa_est"])
    out["kappa_est_max"] = kmax
    out["tau_v2_exact"] = max(TAU_V2_FLOOR, TAU_V2_C * kmax * EPS_MACHINE)
    out["tau_v2_declared_value"] = round_up_2sig(out["tau_v2_exact"])
    return out


# ------------------------------------------------------------------------------------------------
# v3 test definition (README section 21): residual-floor conditioning kappa_res and solver tolerance tau_v3.
# Additive; nothing above this block is changed, and the v1/v2 outputs do not depend on it.
# ------------------------------------------------------------------------------------------------
TAU_V3_C = 50.0                # >= (m + 2)/2 = 41.5 for m = 81 row entries (README section 21.2), rounded up
TAU_V3_FLOOR = 1.0e-14         # lower limit of tau_v3 (the v1 tolerance; never binding for the declared cases)
ROW_ENTRIES_MAX = 81           # nonzero entries per matrix row: _PIC_STENCIL_NUMBER_ = 81 = 27 corners x 3 components
#                                (MaxStencilLength of cLinearSystemCornerNode, pic_field_solver_ecsim.cpp:120)


def _st_add(st, a, i, j, k):
    st[(i, j, k)] = st.get((i, j, k), 0.0) + a


def _st_shifted(st, di, dj, dk, c=1.0):
    return {(i + di, j + dj, k + dk): c * a for (i, j, k), a in st.items()}


def _st_sum(*sts):
    out = {}
    for st in sts:
        for key, a in st.items():
            out[key] = out.get(key, 0.0) + a
    return out


def _st_swap(st, ax0, ax1):
    out = {}
    for key, a in st.items():
        p = list(key)
        p[ax0], p[ax1] = p[ax1], p[ax0]
        out[tuple(p)] = out.get(tuple(p), 0.0) + a
    return out


def ecsim_curlcurl_stencil():
    """Own re-implementation of the second-order ECSIM stencils of the matrix rows in grid units (h = 1),
    following the construction in src/pic/pic_field_solver_ecsim.cpp l. 7960-8073 (xEdge, d2edx2, d2edxdy, ...)
    and their assembly in src/pic/ecsim/get_stencil.cpp l. 1011-1080 (corrCoeff = 0, its default,
    pic_field_solver_ecsim.cpp:107):
        row iVar, column jVar:  delta_ij delta_0  -  delta_ij sum_d Lap_d * cs  +  GradDiv[iVar][jVar] * cs,
    cs = (theta c dt/h)^2 (coeffSqr = coeff*coeff).  Returns C[i][j] = {offset: a} of -Lap + GradDiv (without the
    identity and without cs), i.e. the curl-curl part (theta c dt)^2 curl curl = cs * C."""
    xEdge0, xEdge4, xEdge8 = {}, {}, {}
    for j in (-1, 0):
        for k in (-1, 0):
            _st_add(xEdge0, 0.25, 0, j, k)          # EdgeStencilPointTable[0] = {0,0,-1,0,-1,0}
    for i in (-1, 0):
        for k in (-1, 0):
            _st_add(xEdge4, 0.25, i, 0, k)          # [4] = {-1,0,0,0,-1,0}
    for i in (-1, 0):
        for j in (-1, 0):
            _st_add(xEdge8, 0.25, i, j, 0)          # [8] = {-1,0,-1,0,0,0}
    face0 = _st_sum(_st_shifted(xEdge0, 1, 0, 0), _st_shifted(xEdge0, 0, 0, 0, -2.0), _st_shifted(xEdge0, -1, 0, 0))
    d2x = _st_sum(*[_st_shifted(face0, 0, i, j, 0.25) for i in (0, 1) for j in (0, 1)])
    d2y = _st_swap(d2x, 0, 1)
    d2z = _st_swap(d2x, 0, 2)
    dy0 = _st_sum(xEdge4, _st_shifted(xEdge4, 0, -1, 0, -1.0))
    dz0 = _st_sum(xEdge8, _st_shifted(xEdge8, 0, 0, -1, -1.0))
    dxy, dxz, dyz = {}, {}, {}
    for l in (0, 1):
        for m in (0, 1):
            dxy = _st_sum(dxy, _st_shifted(dy0, 1, l, m, 0.25), _st_shifted(dy0, 0, l, m, -0.25))
            dxz = _st_sum(dxz, _st_shifted(dz0, 1, l, m, 0.25), _st_shifted(dz0, 0, l, m, -0.25))
            dyz = _st_sum(dyz, _st_shifted(dz0, l, 1, m, 0.25), _st_shifted(dz0, l, 0, m, -0.25))
    lap = [d2x, d2y, d2z]
    gd = [[d2x, dxy, dxz], [dxy, d2y, dyz], [dxz, dyz, d2z]]
    C = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            parts = [gd[i][j]]
            if i == j:
                parts += [_st_shifted(s, 0, 0, 0, -1.0) for s in lap]
            C[i][j] = {key: a for key, a in _st_sum(*parts).items() if abs(a) > 1e-15}   # Simplify() drops |a| < 1e-15
    return C


def gram_1d(f, nl):
    """1D CIC Gram weights (g0, g1) of a regular sub-lattice x_i = (i + f)/nl (cell units, i = 0..nl-1), normalized
    so that g0 + 2 g1 = 1 (row sum of the corner Gram matrix = 1; README section 18.1)."""
    xs = [(i + f) / nl for i in range(nl)]
    g0 = sum((1.0 - x) ** 2 + x * x for x in xs) / nl
    g1 = sum(x * (1.0 - x) for x in xs) / nl
    return g0, g1


def residual_conditioning(md, p):
    """README section 21.2.  For the quiet-start system of this case:
      * C_abs = sum_offsets |C| (entrywise) of the curl-curl stencil, times cs;  K~_s = kappa theta dt K_s;
      * kappa_abs = || I + cs C_abs + sum_s |K~_s| ||_2  >= ||S_abs||_2, S_abs = sum_d |A_cd| (entrywise), the
        bound of ||(|A| |x|)|| / ||x|| for uniform x (the Gram weights G_s(d) >= 0 sum to 1, so the bound does not
        depend on the marker positions);
      * ||A_u^-1||_2 = 1/sigma_min(I + sum_s K~_s): b and x of the fixture are uniform (section 3.2);
      * kappa_res = 1 + kappa_abs ||A_u^-1||_2  ->  attainable relative true residual ~ c eps kappa_res.
    Information (not used by any decision): the exact singular values over the 8^3 lattice modes of A and of the
    right-preconditioned A P^-1 (P = I + sum_s g0_s K~_s, BlockJacobiMass) at the initial lattice offsets and at the
    two extreme rigid shifts of the 2-per-dimension lattice (g0 = 0.75 and 0.625 per dimension), and the
    re-implemented stencil checks (C(0) = 0, C(k) Hermitian >= 0, row abs-sum vs the hand bound 10 per row)."""
    import numpy as np
    f = ecsim_form(md, [D(0)] * 7, 0)
    qe, qi = float(md["q"][0]), float(md["q"][1])
    n, kap, dt, th = float(md["n"]), float(md["kappa"]), float(md["dt"]), float(md["theta"])
    me, mi = float(md["m"][0]), float(md["m"][1])
    b = np.array([float(v) for v in md["b"]])
    B = float(md["absB"])
    I3 = np.eye(3)
    Xb = np.array([[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]])
    P = (me / (qe * B * B * th * dt)) * (I3 - np.outer(b, b)) if md["pol"] else np.zeros((3, 3))
    Ae = np.outer(b, f["a"]) + Xb / B + P
    beta = qi * dt / (2.0 * mi)
    Kt = [kap * th * dt * qe * n * Ae, kap * th * dt * qi * n * beta * f["alpha"]]     # electrons, ions
    cdt_h = float(md["c_unit"] * md["dt"] / md["h"])
    cs = th * th * cdt_h * cdt_h
    C = ecsim_curlcurl_stencil()
    Cabs = np.array([[sum(abs(a) for a in C[i][j].values()) for j in range(3)] for i in range(3)])
    row_abs = [float(sum(Cabs[i])) for i in range(3)]
    S = I3 + cs * Cabs + sum(np.abs(k) for k in Kt)
    kappa_abs = float(np.linalg.norm(S, 2))
    Au = I3 + Kt[0] + Kt[1]
    chk_Au = float(np.max(np.abs(Au - f["Au"])) / np.max(np.abs(f["Au"])))
    sv_u = np.linalg.svd(Au, compute_uv=False)
    inv_Au = 1.0 / float(sv_u[-1])
    kappa_res = 1.0 + kappa_abs * inv_Au

    # information: exact block-circulant spectra (8^3 modes) of A and A P^-1
    ncell = md["ncell"]
    nl = md["nl"]
    offs = {"electron": [float(v) for v in p["lattice_offset_electron"]], "ion": [float(v) for v in p["lattice_offset_ion"]]}
    ks = [2.0 * math.pi * m / ncell for m in range(ncell)]
    cos_k = np.cos(ks)

    def Csym(kx, ky, kz):
        M = np.zeros((3, 3), dtype=complex)
        for i in range(3):
            for j in range(3):
                for (di, dj, dk), a in C[i][j].items():
                    M[i, j] += a * complex(math.cos(kx * di + ky * dj + kz * dk), math.sin(kx * di + ky * dj + kz * dk))
        return M
    Ck = {}
    herm, psd, c0 = 0.0, 0.0, 0.0
    for ix, kx in enumerate(ks):
        for iy, ky in enumerate(ks):
            for iz, kz in enumerate(ks):
                M = Csym(kx, ky, kz)
                Ck[(ix, iy, iz)] = M
                herm = max(herm, float(np.max(np.abs(M - M.conj().T))))
                psd = min(psd, float(np.min(np.linalg.eigvalsh(0.5 * (M + M.conj().T)))))
    c0 = float(np.max(np.abs(Ck[(0, 0, 0)])))

    def spectra(fe, fi):
        g = []
        for fs in (fe, fi):
            g.append([gram_1d(fd, nl) for fd in fs])
        g0 = [g[s][0][0] * g[s][1][0] * g[s][2][0] for s in range(2)]
        Pm = I3 + g0[0] * Kt[0] + g0[1] * Kt[1]
        Pinv = np.linalg.inv(Pm)
        smax_A = smax_AP = 0.0
        smin_A = smin_AP = float("inf")
        for (ix, iy, iz), Cm in Ck.items():
            G = [np.prod([g[s][d][0] + 2.0 * g[s][d][1] * cos_k[(ix, iy, iz)[d]] for d in range(3)]) for s in range(2)]
            A = I3 + cs * Cm + G[0] * Kt[0] + G[1] * Kt[1]
            sA = np.linalg.svd(A, compute_uv=False)
            sAP = np.linalg.svd(A @ Pinv, compute_uv=False)
            smax_A, smin_A = max(smax_A, float(sA[0])), min(smin_A, float(sA[-1]))
            smax_AP, smin_AP = max(smax_AP, float(sAP[0])), min(smin_AP, float(sAP[-1]))
        su = np.linalg.svd(Au @ Pinv, compute_uv=False)
        return {"g0_self_block": g0, "cond_P": float(np.linalg.cond(Pm)), "cond_A": smax_A / smin_A,
                "sigma_min_A": smin_A, "norm_A": smax_A, "cond_AP": smax_AP / smin_AP,
                "cond_uniform_mode_AuPinv": float(su[0] / su[-1])}
    # f = 0 gives x_1 = 0 (g0 = 0.75 per dimension), f = 0.5 gives x_1 = 1/4 (g0 = 0.625) for nl = 2
    info = {"initial_offsets": spectra(offs["electron"], offs["ion"]),
            "shift_g0_max": spectra([0.0] * 3, [0.0] * 3), "shift_g0_min": spectra([0.5] * 3, [0.5] * 3)}
    checks = {"Au_vs_ecsim_form_rel": chk_Au, "curlcurl_symbol_max_antihermitian": herm,
              "curlcurl_symbol_min_eigenvalue": psd, "curlcurl_symbol_at_k0": c0,
              "curlcurl_row_abs_sum_grid_units": row_abs, "curlcurl_row_abs_sum_hand_bound": 10.0,
              "row_entries_max": ROW_ENTRIES_MAX,
              "curlcurl_offsets_within_3x3x3": all(max(abs(c) for c in key) <= 1 for i in range(3) for j in range(3)
                                                   for key in C[i][j])}
    checks["passed"] = bool(chk_Au <= 1e-13 and herm <= 1e-14 and psd >= -1e-14 and c0 <= 1e-14
                            and max(row_abs) <= 10.0 + 1e-12 and checks["curlcurl_offsets_within_3x3x3"])
    return {"curl_curl_scale_cs": cs, "curlcurl_abs_matrix_times_cs": (cs * Cabs).tolist(),
            "mass_abs_norms": [float(np.linalg.norm(np.abs(k), 2)) for k in Kt],
            "kappa_abs": kappa_abs, "sigma_uniform": [float(s) for s in sv_u], "norm_inv_Au": inv_Au,
            "cond_uniform_mode_exact": float(sv_u[0] / sv_u[-1]), "kappa_res": kappa_res,
            "information_spectra": info, "checks": checks}


def tau_v3(p):
    """tau_v3 = max(1e-14, C eps kappa_res), C = 50, kappa_res the larger of the two polarization settings of this
    (unit mode, case), rounded up to two significant digits (the value declared in gcv05v3_params_*)."""
    out = {"C": TAU_V3_C, "eps_machine": EPS_MACHINE, "floor": TAU_V3_FLOOR, "row_entries_max": ROW_ENTRIES_MAX}
    kmax = 0.0
    ok = True
    for pol in ("on", "off"):
        q = dict(p)
        q["polarization"] = [pol]
        rc = residual_conditioning(build_model(q), q)
        out["residual_conditioning_pol_" + pol] = rc
        kmax = max(kmax, rc["kappa_res"])
        ok = ok and rc["checks"]["passed"]
    out["kappa_res_max"] = kmax
    out["tau_v3_exact"] = max(TAU_V3_FLOOR, TAU_V3_C * kmax * EPS_MACHINE)
    out["tau_v3_declared_value"] = round_up_2sig(out["tau_v3_exact"])
    out["checks_passed"] = bool(ok)
    return out


# ------------------------------------------------------------------------------------------------
def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    import numpy as np
    p = read_params(sys.argv[1])
    md = build_model(p)
    N = int(p["n_steps"][0])
    tau = float(p["solver_tol"][0])
    vp0 = D(p["v_parallel0_electron"][0])
    vi0 = [D(v) for v in p["v0_ion"]]
    mu = D(p["mu_electron"][0])
    x0 = [D(0), D(0), D(0), vp0] + vi0

    L, F = descriptor(md)
    G = energy_matrix(md, L)
    Pmap = midpoint_propagator(L, F, md["dt"])
    traj = [x0]
    for _ in range(N):
        traj.append(matvec(Pmap, traj[-1]))
    trans = [transition(md, traj[k], traj[k + 1]) for k in range(N)]
    W = [quad(G, x) for x in traj]

    # V2: invariant and field-equation identity in decimal arithmetic
    w_drift = max(abs(w - W[0]) for w in W) / W[0]
    fe = D(0)
    Escale = max(vnorm(x[0:3]) for x in traj)
    for k in range(N):
        lhs = [traj[k + 1][i] - traj[k][i] for i in range(3)]
        rhs = [-md["kappa"] * md["dt"] * v for v in trans[k]["J_push"]]
        fe = max(fe, vnorm([a - c for a, c in zip(lhs, rhs)]) / Escale)
    v2_ok = w_drift <= D("1e-40") and fe <= D("1e-40")

    # V1: float64 ECSIM / Phase-1 algebraic form
    f64 = ecsim_form(md, x0, N)
    ref = {"traj": traj, "trans": trans}
    v1 = metrics_vs(ref, f64, md, G)
    v1_ok = all(isinstance(v1[k], float) and v1[k] <= 1e-12 for k in ("A1_E", "A2_vpar", "A3_v_ion", "A5_Vprime",
                                                                       "G1_gcv03_first_step", "G2_gcv03_all_steps"))

    # V3, V4
    v3 = dispersion_check(md, L, F, Pmap)
    v4 = convergence_check(md, L, F, G, x0, N, max(v3["omega_roots_abs"]))

    selfcheck = {
        "V1_float64_ecsim_form_vs_decimal": v1, "V1_passed": bool(v1_ok),
        "V2_decimal_energy_drift": float(w_drift), "V2_field_equation_identity": float(fe), "V2_passed": bool(v2_ok),
        "V3_dispersion": v3, "V4_convergence": v4,
    }
    selfcheck["passed"] = bool(v1_ok and v2_ok and v3["passed"] and v4["passed"])

    bd = bounds(md, G, traj, trans, f64, tau)

    # defect scenarios and sensitivities (information; README section 13)
    sc = {}
    defects = {
        "exb_sign_flipped_deposit_and_push": {"exb_dep": -1.0, "exb_push": -1.0},
        "exb_missing_in_push_only": {"exb_push": 0.0},
        "gc_block_transposed_in_deposit": {"transpose_dep": True},
        "parallel_factor_dt_instead_of_dt_over_2": {"a_dep": 2.0, "a_push": 2.0},
        "parallel_factor_doubled_in_push_only": {"a_push": 2.0},
    }
    if md["pol"]:
        defects.update({
            "polarization_missing_deposit_and_push": {"pol_dep": 0.0, "pol_push": 0.0},
            "polarization_in_deposit_only": {"pol_push": 0.0},
            "polarization_in_push_only": {"pol_dep": 0.0},
            "polarization_dt_instead_of_theta_dt": {"pol_dep": float(md["theta"]), "pol_push": float(md["theta"])},
        })
    for name, o in defects.items():
        sc[name] = metrics_vs(ref, ecsim_form(md, x0, N, o), md, G)
    delta = 1e-6
    sens = {}
    terms = {"parallel_a": ("a_dep", "a_push"), "exb": ("exb_dep", "exb_push")}
    if md["pol"]:
        terms["polarization_P"] = ("pol_dep", "pol_push")
    for name, keys in terms.items():
        mm = metrics_vs(ref, ecsim_form(md, x0, N, {keys[0]: 1.0 + delta, keys[1]: 1.0 + delta}), md, G)
        worst = max(mm[k] for k in ("A1_E", "A2_vpar", "A3_v_ion") if isinstance(mm[k], float))
        sens[name] = {"metrics_at_rel_defect_1e-6": mm,
                      "min_detectable_rel_defect_A1_A3": 1e-8 * delta / worst if worst > 0 else None}

    # derived parameters
    v3d = v3
    dt = float(md["dt"])
    cu = float(md["c_unit"])
    h = float(md["h"])
    Vp = [[float(v) for v in t["Vprime_e"]] for t in trans]
    absV = [math.sqrt(sum(c * c for c in v)) for v in Vp]
    vi_abs = [float(vnorm(x[4:7])) for x in traj]
    Eperp_max = max(float(vnorm([x[i] - dot(x[0:3], md["b"]) * md["b"][i] for i in range(3)])) for x in traj)
    derived = {
        "omega_pe_dt": math.sqrt(v3d["omega_pe2"]) * dt, "omega_pi_dt": math.sqrt(v3d["omega_pi2"]) * dt,
        "abs_Omega_e_dt": abs(v3d["Omega_e"]) * dt, "Omega_i_dt": v3d["Omega_i"] * dt,
        "s_e_polarization_ratio": float(md["kappa"] * md["n"] * md["m"][0] / md["absB"] ** 2),
        "s_i_ion_polarization_ratio": float(md["kappa"] * md["n"] * md["m"][1] / md["absB"] ** 2),
        "omega_parallel_dt": v3d["omega_roots_abs"][-1] * dt,
        "omega_perp_dt": v3d["omega_perp_closed_form"] * dt,
        "c_dt_over_h": cu * dt / h,
        "vpar0_over_c": float(vp0) / cu,
        "max_Vprime_over_c": max(absV) / cu,
        "max_ExB_drift_over_c": Eperp_max / float(md["absB"]) / cu,
        "max_electron_displacement_per_step_cells": max(absV) * dt / h,
        "electron_displacement_bound_cells": sum(absV) * dt / h,
        "ion_displacement_bound_cells": sum(vi_abs) * dt / h,
        "electron_vperp_from_mu_over_c": math.sqrt(2.0 * float(mu) * float(md["absB"]) / float(md["m"][0])) / cu,
        "energy_density_W0": float(W[0]),
        "max_field_energy_fraction": max(float(dot(x[0:3], x[0:3]) / (2 * md["kappa"]) / W[0]) for x in traj),
        "max_polarization_energy_fraction": (max(float((quad(G, x[0:3] + [D(0)] * 4) - dot(x[0:3], x[0:3]) / (2 * md["kappa"])) / W[0])
                                                 for x in traj) if md["pol"] else 0.0),
        "electron_to_ion_kinetic_energy_t0": float(md["m"][0] * vp0 * vp0 / (md["m"][1] * dot(vi0, vi0))),
        "max_abs_E": float(Escale), "max_abs_vpar": float(max(abs(x[3]) for x in traj)),
        "max_abs_v_ion": max(vi_abs), "max_abs_Vprime": max(absV),
        "max_abs_J_e_push": max(float(vnorm(t["J_e"])) for t in trans),
        "abs_J_e_push_first_step": float(vnorm(trans[0]["J_e"])),
    }

    out = {
        "test": "GCV-05 / GCV-03 (provisional)",
        "oracle": "implicit-midpoint map of the uniform cold plasma (GC electrons, full-orbit protons), 50-digit decimal",
        "params_file": sys.argv[1],
        "unit_mode": md["mode"], "case": p["case"][0], "polarization": md["pol"], "n_steps": N,
        "declared_constants": {
            "AMU_kg": str(AMU_KG), "ElectronCharge_C": str(E_CHARGE_C),
            "m_electron_kg": str(M_ELECTRON_AMU * AMU_KG), "q_electron_C": str(Q_ELECTRON_E * E_CHARGE_C),
            "m_ion_kg": str(M_HPLUS_AMU * AMU_KG), "q_ion_C": str(Q_HPLUS_E * E_CHARGE_C),
            "epsilon0_code": str(EPS0_CODE), "mu0_code": str(MU0_CODE), "theta": str(THETA),
        },
        "model": {
            "q_code_units": [str(v) for v in md["q"]], "m_code_units": [str(v) for v in md["m"]],
            "n_code_units": str(md["n"]), "kappa": str(md["kappa"]), "c_unit": str(md["c_unit"]),
            "abs_B0": str(md["absB"]), "b": [str(v) for v in md["b"]],
            "particle_weight": str(md["weight"]), "cell_size": str(md["h"]), "box_length": str(md["L"]),
            "J_code_to_gauss": str(md["J_to_gauss"]), "E_code_to_gauss": str(md["E_to_gauss"]),
            "mu_electron": str(mu), "Vprime0_electron": [str(vp0 * v) for v in md["b"]],
            **md["extra"],
        },
        "derived": derived,
        "self_check": selfcheck,
        "a_priori_bounds": bd,
        "tau_v2": tau_v2(p),    # v2 definition (README section 18); additive, not used by the v1 checker
        "tau_v3": tau_v3(p),    # v3 definition (README section 21); additive, used only by the v3 checker
        "defect_scenarios": sc,
        "sensitivity": sens,
        "uniform_response_float64": {"K_code_units": f64["K"].tolist(), "alpha_ion": f64["alpha"].tolist(),
                                     "a_parallel": f64["a"].tolist(), "P_polarization": f64["P"].tolist()},
        "trajectory": {
            "t": [float(k * md["dt"]) for k in range(N + 1)],
            "E": [[float(v) for v in x[0:3]] for x in traj],
            "v_par": [float(x[3]) for x in traj],
            "v_ion": [[float(v) for v in x[4:7]] for x in traj],
            "energy_density": [float(w) for w in W],
        },
        "transitions": {   # entry k: transition k -> k+1 (step k+1)
            "E_theta": [[float(v) for v in t["E_theta"]] for t in trans],
            "Vbar_e": [[float(v) for v in t["Vbar_e"]] for t in trans],
            "Vprime_e": [[float(v) for v in t["Vprime_e"]] for t in trans],
            "J_e_push": [[float(v) for v in t["J_e"]] for t in trans],
            "J_push": [[float(v) for v in t["J_push"]] for t in trans],
            "Jhat_float64": [v.tolist() for v in f64["Jhat"]],
            "rhs_norm_float64": f64["rnorm"],
        },
    }
    with open(sys.argv[2], "w") as f:
        json.dump(out, f, indent=1)
    summ = {k: out[k] for k in ("unit_mode", "case", "polarization", "derived")}
    summ["self_check_passed"] = selfcheck["passed"]
    summ["V1"] = v1
    summ["V3"] = {k: v3[k] for k in ("max_rel_diff_continuous", "max_rel_diff_discrete_phase", "max_abs_modulus_minus_1")}
    summ["V4_orders"] = v4["observed_orders"]
    summ["bounds"] = {k: bd[k] for k in ("A1_E", "A2_vpar", "A3_v_ion", "A4_energy", "A5_Vprime", "G_gcv03_roundoff")}
    print(json.dumps(summ, indent=1))
    return 0 if selfcheck["passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
