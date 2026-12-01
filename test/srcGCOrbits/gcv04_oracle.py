#!/usr/bin/env python3
"""GCV-04 (provisional label) -- independent references, a-priori planner and evaluator for the
single-marker guiding-centre (GC) orbit test of the production push
PIC::GYROKINETIC::Mover_ECSIM_Implicit (src/pic/gyro/PHASE1_DESIGN.md sections 2.5, 5, 6).

Specification: test/srcGCOrbits/README.md (the section numbers below refer to it).
Standard library only; no production code is imported or re-used.

What is in this file
  1. Physical constants, the NORM unit system re-derived from its documented definitions (README 7).
  2. The frozen case table (README 5) -- the C++ driver has the same table; every run is checked
     against it (integrity check I3).
  3. Analytic fields B(x), dB_j/dx_i (README 6.1) and the closed-form oracles (README 6.2):
        (a) V_E = E x B/B^2, v_par^{n+1} - v_par^n = (q/m) E_par dt
        (b) V_gradB = (mu/q) B x grad|B| / B^2
        (c) V_z = (m/(q |B| r)) (v_par^2 + v_perp^2/2)        [B = B0 R0/r phi_hat]
        (d) T_b = 2 pi L / v_perp0 (on axis), adiabatic integral 2 oint ds/v_par (off axis)
  4. Independent validation of these oracles (README 6.4), subcommand 'validate':
        full-orbit Lorentz (Boris) integrations, an RK4 integration of the continuous GC equations,
        Gauss-Legendre quadrature of the bounce integral, the exact leapfrog dispersion relation.
  5. A replica of the DECLARED discretization (README 6.3 and addendum A3):
     either Phase-1 trilinear B with half-cell differences or the folded quadratic
     spline with its exact derivative, plus the affine kernel and push from the design.
     Used only (i) a priori, for the error bounds and fixture margins (subcommand 'plan'), and
     (ii) as a non-gated diagnostic of the measured orbit.
  6. The evaluator of the driver output (subcommands 'evaluate', 'group', 'cross', 'summary').

Subcommands
  validate --out FILE                 independent validation of the analytic references (README 6.4)
  plan     --out FILE                 a-priori bounds/margins for every run of README 9 (README 11)
  evaluate --run DIR --out FILE       one run (one case/level/build/np)          -> result.json
  group    --runs DIR... --group c|d1|d2 --out FILE   convergence gates over levels  -> result.json
  cross    --a DIR --b DIR --out FILE  np 1 vs np 4 (or direct vs dispatch path) trajectory comparison
  manifest --out FILE [--hash PATH ...] key=value ...
  summary  --root DIR --out FILE      collect the statuses below DIR

Addendum A2 (case s: GC markers and an absorbing internal sphere, finding F26; README "Addendum A2")
  sphere-validate --out FILE          independent validation of the case-s oracle (entry point vs bisection, design)
  sphere-plan     --out FILE          a-priori decisions, margins and bounds of every case-s run (both unit systems)
  sphere-design                       print the design starts x0_h (the frozen literals of the case-s table)
  sphere-evaluate --run DIR --out FILE  one case-s run                                    -> result.json
  sphere-status   --dir DIR --out FILE [--quick]  case-s status of one build       -> gcv04_sphere_status.json
"""

import argparse
import glob
import hashlib
import json
import math
import os
import sys

TEST_ID = "GCV-04"
MAGNETIC_PAIR = os.environ.get("AMPS_GCV04_MAGNETIC_PAIR", "phase1")

# ==================================================================================================
# Frozen acceptance constants (README section 12).  Changing any of these after the first AMPS run is
# forbidden (AGENTS.md); they are also written into every result.json.
# ==================================================================================================
TOL_EXACT = 1.0e-12        # (a), (b), d1 discrete-map/axis identities, commit-contract checks: round-off
ORDER_MIN = 1.8            # observed order, (c) in dx, (d1)/(d2) in dt
BOUND_FACTOR = 2.0         # a-priori bounds = 2 x the leading-order error coefficient (README 11)
EPS_GROWTH_FACTOR = 1.1    # (d) eps bounded: max deviation over the last bounce period <= 1.1 x first
EPS_GROWTH_FLOOR = 1.0e-14
UNIT_TOL = 1.0e-12         # unit-system consistency (I4)
CODATA_TOL = 1.0e-6        # sanity of the species table against CODATA 2018 (I5)
MARGIN_CELLS = 2.0         # the orbit must stay >= 2 cells inside the domain (fixture validity, I6)

# ==================================================================================================
# 1. Constants
# ==================================================================================================
E_CODATA2018 = 1.602176634e-19       # C (exact)
ME_CODATA2018 = 9.1093837015e-31     # kg
# AMPS species table (src/general/constants.h, constants.AtomicData.h); used ONLY by 'plan'/'validate'.
# The evaluator always uses the q, m reported by the driver (the values the push uses) and checks them.
E_AMPS = 1.602176565e-19
AMU_AMPS = 1.66053906660e-27
ME_AMPS = 0.000548579909 * AMU_AMPS
MP_KG = 1.67262192369e-27            # normalization mass of the NORM build (as GCV-01)

# NORM build: picunits normalization scales (driver main.cpp, GCV04::NormLengthSI, ...)
NORM_SCALES = (1.0e3, 1.0e5, MP_KG)  # (length m, speed m/s, mass kg)


def norm_factors(l_si, u_si, m_si):
    """Re-derivation of the NORM unit system from its documented definitions
    (src/pic/units/pic_units_normalization.h header text): CGS bases L0=100 l [cm], U0=100 u [cm/s],
    M0=1000 m [g]; rho0=M0/L0^3, B0=sqrt(rho0) U0 [G], T0=L0/U0 [s];
    SI->code: L 100/L0, v 100/U0, B 1e4/B0, E (1e6/U0)/B0, t 1/T0, m 1/(1e-3 M0), q (B0_SI T0)/(1e-3 M0).
    The physical content is checked separately through dimensionless invariants (README 7)."""
    L0 = 100.0 * l_si
    U0 = 100.0 * u_si
    M0 = 1000.0 * m_si
    rho0 = M0 / L0 ** 3
    B0G = math.sqrt(rho0) * U0
    T0 = L0 / U0
    f = {
        "Si2NoL": 100.0 / L0,
        "Si2NoV": 100.0 / U0,
        "Si2NoB": 1.0e4 / B0G,
        "Si2NoE": (1.0e6 / U0) / B0G,
        "Si2NoT": 1.0 / T0,
        "Si2NoM": 1.0 / (1.0e-3 * M0),
    }
    f["Si2NoQ"] = ((1.0 / f["Si2NoB"]) * (1.0 / f["Si2NoT"])) / (1.0e-3 * M0)
    return f


SI_FACTORS = {"Si2NoL": 1.0, "Si2NoV": 1.0, "Si2NoB": 1.0, "Si2NoE": 1.0, "Si2NoT": 1.0, "Si2NoM": 1.0, "Si2NoQ": 1.0}

# ==================================================================================================
# 2. Frozen case table (README section 5).  Dimensionless definitions; the physical scenario is SI with
#    B_ref = 10 nT and v_perp0 = 1000 km/s for an electron (rho0 = v_perp0/Omega0 ~ 569 m).
#    Lengths are in units of rho0 (a, b) or of the field scale L / R0 (c, d); positions in units of h.
# ==================================================================================================
B_REF_SI = 1.0e-8
VPERP0_SI = 1.0e6

# b and the perpendicular unit vectors of the oblique cases: b=(1,2,2)/3, e1=(2,1,-2)/3 (e1.b=0)
B_OBL = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
E1_OBL = (2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0)

CASES = {
    # ---- (a) uniform fields: E x B drift, E_par acceleration ---------------------------------------
    "a1": dict(group="a", field="uniform", b=(0.0, 0.0, 1.0), e_perp=(1.0, 0.0, 0.0),
               vE=0.1, dvpar=0.0, vpar0=0.2, Omega_dt=10.0, h_rho=4.0, nsteps=12,
               lo_h=(-8.0, -8.0, -8.0), x0_h=(0.3, 5.1, -4.3)),
    "a2": dict(group="a", field="uniform", b=(0.0, 0.0, 1.0), e_perp=(1.0, 0.0, 0.0),
               vE=0.1, dvpar=-0.05, vpar0=0.2, Omega_dt=10.0, h_rho=4.0, nsteps=12,
               lo_h=(-8.0, -8.0, -8.0), x0_h=(0.3, 5.1, 2.1)),
    "a3": dict(group="a", field="uniform", b=B_OBL, e_perp=E1_OBL,
               vE=0.1, dvpar=-0.05, vpar0=0.2, Omega_dt=10.0, h_rho=4.0, nsteps=12,
               lo_h=(-8.0, -8.0, -8.0), x0_h=(-2.3, 3.7, 1.9)),
    # ---- (b) linear-|B| slab: grad-B drift, exact in the trilinear representation --------------------
    "b1": dict(group="b", field="slab", b=(0.0, 0.0, 1.0), n=(1.0, 0.0, 0.0), L_rho=100.0,
               vpar0=0.02, Omega_dt=100.0, h_L=1.0 / 32.0, nsteps=12,
               lo_h=(-8.0, -8.0, -8.0), x0_h=(1.3, -0.7, -4.1)),
    "b2": dict(group="b", field="slab", b=B_OBL, n=E1_OBL, L_rho=100.0,
               vpar0=0.02, Omega_dt=100.0, h_L=1.0 / 32.0, nsteps=12,
               lo_h=(-8.0, -8.0, -8.0), x0_h=(0.6, -1.2, -3.4)),
    # ---- (c) vacuum field B0 R0/r phi_hat: curvature + grad-B drift, dx refinement -----------------
    # marker at the origin, axis at (-R0, 0); the domain is placed so that the origin is a cell corner
    # (offset 7,3,13 cells from the lower corner) at every level h_k = R0/(16 2^k)
    "c": dict(group="c", field="vacuum_phi", R0_rho=100.0, vpar0=1.0, Omega_dt=1.0, nsteps=8,
              levels=[1.0 / 16.0, 1.0 / 32.0, 1.0 / 64.0, 1.0 / 128.0],   # h/R0
              lo_h=(-7.0, -3.0, -13.0), x0_h=(0.0, 0.0, 0.0)),
    # ---- (d) paraxial magnetic bottle B0[(1+z^2/L^2) z_hat - (r z/L^2) r_hat], div B = 0 exactly -----
    "d1": dict(group="d1", field="bottle", L_rho=100.0, vpar0=0.5, h_L=1.0 / 8.0,
               levels=[0.2, 0.1, 0.05, 0.025],          # omega_b dt
               periods=9.25, lo_h=(-4.0, -4.0, -7.0), x0_h=(0.0, 0.0, 0.0)),
    "d2": dict(group="d2", field="bottle", L_rho=100.0, vpar0=0.5, h_L=1.0 / 8.0,
               levels=[0.2, 0.1, 0.05, 0.025],          # the d1 levels (the dx floor is negligible, README 11.4)
               periods=9.25, lo_h=(-4.0, -4.0, -7.0), x0_h=(0.5, 0.0, 0.0)),
}
N_CELLS = 16   # cells per direction of every domain (2 blocks of 8^3 cells per direction)


# ==================================================================================================
# small vector helpers
# ==================================================================================================
def add(u, v):
    return [u[0] + v[0], u[1] + v[1], u[2] + v[2]]


def sub(u, v):
    return [u[0] - v[0], u[1] - v[1], u[2] - v[2]]


def scl(a, u):
    return [a * u[0], a * u[1], a * u[2]]


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def nrm(u):
    return math.sqrt(dot(u, u))


def unit(u):
    n = nrm(u)
    return [u[0] / n, u[1] / n, u[2] / n]


def finite(x):
    return not (math.isnan(x) or math.isinf(x))


class EvalError(Exception):
    """Integrity failure -> status ERROR."""


# ==================================================================================================
# 3. Fixture in code units (mirrors the driver; README 5) and analytic fields (README 6.1)
# ==================================================================================================
def build_fixture(case, level_index, unit_mode, q_si=-E_AMPS, m_si=ME_AMPS, start="table"):
    """Return the fixture of one run in code units: the same derivation as the driver main.cpp
    (SI scenario -> code units through the unit factors).  Used by 'plan'; the evaluator rebuilds it
    from the q, m the driver reports and compares with the driver's numbers (I3)."""
    c = CASES[case]
    f = SI_FACTORS if unit_mode == "SI" else norm_factors(*NORM_SCALES)
    q = q_si * f["Si2NoQ"]
    m = m_si * f["Si2NoM"]
    B0 = B_REF_SI * f["Si2NoB"]
    vperp0 = VPERP0_SI * f["Si2NoV"]
    Omega0 = abs(q) * B0 / m
    rho0 = vperp0 / Omega0
    fx = {"case": case, "level_index": level_index, "unit_mode": unit_mode, "q": q, "m": m, "B0": B0,
          "vperp0": vperp0, "Omega0": Omega0, "rho0": rho0, "group": c["group"], "field": c["field"],
          "E": [0.0, 0.0, 0.0]}
    if c["field"] == "uniform":
        h = c["h_rho"] * rho0
        dt = c["Omega_dt"] / Omega0
        b = unit(c["b"])
        e1 = unit(c["e_perp"])
        E0 = c["vE"] * vperp0 * B0                  # |E_perp| = v_E B0
        dv = c["dvpar"] * vperp0                    # v_par increment per step
        Epar = dv * m / (q * dt)                    # (q/m) E_par dt = dv
        fx.update(h=h, dt=dt, b=b, Bvec=scl(B0, b), E=add(scl(E0, e1), scl(Epar, b)), Epar=Epar,
                  nsteps=c["nsteps"], vpar0=c["vpar0"] * vperp0)
    elif c["field"] == "slab":
        L = c["L_rho"] * rho0
        h = c["h_L"] * L
        dt = c["Omega_dt"] / Omega0
        fx.update(h=h, dt=dt, b=unit(c["b"]), n=unit(c["n"]), L=L, nsteps=c["nsteps"], vpar0=c["vpar0"] * vperp0)
    elif c["field"] == "vacuum_phi":
        R0 = c["R0_rho"] * rho0
        h = c["levels"][level_index] * R0
        dt = c["Omega_dt"] / Omega0
        fx.update(h=h, dt=dt, R0=R0, axis=[-R0, 0.0], nsteps=c["nsteps"], vpar0=c["vpar0"] * vperp0)
    elif c["field"] == "bottle":
        L = c["L_rho"] * rho0
        h = c["h_L"] * L
        omega_b = vperp0 / L                        # on-axis bounce frequency sqrt(2 mu B0/(m L^2))
        dt = c["levels"][level_index] / omega_b
        nsteps = int(math.ceil(c["periods"] * 2.0 * math.pi / c["levels"][level_index]))
        fx.update(h=h, dt=dt, L=L, omega_b=omega_b, nsteps=nsteps, vpar0=c["vpar0"] * vperp0)
    else:
        raise ValueError(c["field"])
    fx["lo"] = [c["lo_h"][d] * fx["h"] for d in range(3)]
    fx["hi"] = [fx["lo"][d] + N_CELLS * fx["h"] for d in range(3)]
    fx["x0"] = [c["x0_h"][d] * fx["h"] for d in range(3)]
    B, _ = field_B_gradB(fx, fx["x0"])
    fx["Bref"] = nrm(B)
    fx["mu"] = m * vperp0 * vperp0 / (2.0 * fx["Bref"])   # mu = m v_perp0^2/(2|B(X0)|)
    fx["theta"] = 0.5
    fx["start_placement"] = "table"
    fx["lattice_point_P"] = list(fx["x0"])
    if start == "adapted":
        # addendum A1: case c with the R1 transport point on the frozen lattice corner
        if c["field"] != "vacuum_phi":
            raise ValueError("adapted start is defined for case c only")
        x, it, res = solve_c_start(fx)
        fx["start_placement"] = "adapted"
        fx["start_solve_iterations"] = it
        fx["start_solve_residual_over_h"] = res
    return fx


def field_B_gradB(fx, x):
    """Analytic B and gradB[i][j] = dB_j/dx_i at x (code units).  README 6.1."""
    t = fx["field"]
    B0 = fx["B0"]
    if t == "uniform":
        return list(fx["Bvec"]), [[0.0] * 3 for _ in range(3)]
    if t == "slab":
        # B = B0 (1 + n.x/L) b,  dB_j/dx_i = (B0/L) n_i b_j  (div B = (B0/L) n.b = 0, n.b = 0)
        b, n, L = fx["b"], fx["n"], fx["L"]
        s = B0 * (1.0 + dot(n, x) / L)
        return scl(s, b), [[B0 / L * n[i] * b[j] for j in range(3)] for i in range(3)]
    if t == "vacuum_phi":
        # B = B0 R0 (-Y, X, 0)/r^2 with (X,Y) relative to the axis (curl B = div B = 0 off axis)
        X = x[0] - fx["axis"][0]
        Y = x[1] - fx["axis"][1]
        r2 = X * X + Y * Y
        k = B0 * fx["R0"]
        B = [-k * Y / r2, k * X / r2, 0.0]
        r4 = r2 * r2
        g = [[0.0] * 3 for _ in range(3)]
        g[0][0] = 2.0 * k * X * Y / r4             # dBx/dx
        g[1][0] = -k * (X * X - Y * Y) / r4        # dBx/dy
        g[0][1] = k * (Y * Y - X * X) / r4         # dBy/dx
        g[1][1] = -2.0 * k * X * Y / r4            # dBy/dy
        return B, g
    if t == "bottle":
        # B = B0 [ -x z/L^2, -y z/L^2, 1 + z^2/L^2 ]  (div B = 0 exactly; curl B = -(B0/L^2)(y,-x,0)... != 0)
        L2 = fx["L"] ** 2
        B = [-B0 * x[0] * x[2] / L2, -B0 * x[1] * x[2] / L2, B0 * (1.0 + x[2] * x[2] / L2)]
        g = [[0.0] * 3 for _ in range(3)]
        g[0][0] = -B0 * x[2] / L2        # dBx/dx
        g[2][0] = -B0 * x[0] / L2        # dBx/dz
        g[1][1] = -B0 * x[2] / L2        # dBy/dy
        g[2][1] = -B0 * x[1] / L2        # dBy/dz
        g[2][2] = 2.0 * B0 * x[2] / L2   # dBz/dz
        return B, g
    raise ValueError(t)


def absB(fx, x):
    return nrm(field_B_gradB(fx, x)[0])


# ==================================================================================================
# closed-form oracles (README 6.2)
# ==================================================================================================
def oracle_vE(fx):
    B = fx["Bvec"]
    return scl(1.0 / dot(B, B), cross(fx["E"], B))


def oracle_vgradB(fx, x):
    B, g = field_B_gradB(fx, x)
    aB = nrm(B)
    b = scl(1.0 / aB, B)
    gradabs = [sum(b[j] * g[i][j] for j in range(3)) for i in range(3)]
    return scl(fx["mu"] / (fx["q"] * aB * aB), cross(B, gradabs))


def oracle_vz_curv(fx, x, vpar):
    """(c): V_z = (m/(q |B| r)) (v_par^2 + v_perp^2/2) with v_perp^2/2 = mu|B|/m  (README 6.2)."""
    X = x[0] - fx["axis"][0]
    Y = x[1] - fx["axis"][1]
    r = math.sqrt(X * X + Y * Y)
    aB = fx["B0"] * fx["R0"] / r
    m, q, mu = fx["m"], fx["q"], fx["mu"]
    return (m / (q * aB * r)) * (vpar * vpar + mu * aB / m)


def bounce_period_axis(fx):
    """(d1): on the axis |B| = B0 (1 + z^2/L^2) -> harmonic, T = 2 pi L / v_perp0 for every amplitude."""
    return 2.0 * math.pi * fx["L"] / fx["vperp0"]


def gauss_legendre(n):
    """Nodes/weights on [-1,1] (Newton on P_n), double precision."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2.0 / ((1.0 - x * x) * dp * dp))
    return xs, ws


def bounce_period_adiabatic(fx, r0, nquad=96):
    """(d2): adiabatic bounce integral T = 2 oint ds / v_par along the field line through (r0, z=0) of the
    bottle field.  Field line: r^2 (1 + z^2/L^2) = r0^2 (flux function psi = r^2 B0 (1+z^2/L^2)/2).
    In this field the meridional GC motion is exactly the 1-D motion along the line in the potential
    mu|B(s)| (curl b || phi_hat _|_ grad|B|, b.curl b = 0; README 6.2), so the integral is the exact
    continuous-GC period.  Substitution z = z_m sin(t) removes the endpoint singularity."""
    L, B0, m, mu = fx["L"], fx["B0"], fx["m"], fx["mu"]
    vpar0 = fx["vpar0"]

    def line(z):
        zeta = z / L
        r = r0 / math.sqrt(1.0 + zeta * zeta)
        aB = B0 * math.sqrt((1.0 + zeta * zeta) ** 2 + (r / L) ** 2 * zeta * zeta)
        drdz = -r0 * zeta * (1.0 + zeta * zeta) ** (-1.5) / L
        return aB, math.sqrt(1.0 + drdz * drdz)

    eps = 0.5 * m * vpar0 * vpar0 + mu * line(0.0)[0]
    # mirror point: eps = mu |B(z_m)|, |B| increasing in z > 0
    lo, hi = 0.0, L
    while mu * line(hi)[0] < eps:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mu * line(mid)[0] < eps:
            lo = mid
        else:
            hi = mid
    zm = 0.5 * (lo + hi)
    xs, ws = gauss_legendre(nquad)
    s = 0.0
    for x, w in zip(xs, ws):
        t = 0.25 * math.pi * (x + 1.0)                 # t in [0, pi/2]
        z = zm * math.sin(t)
        aB, dsdz = line(z)
        v2 = 2.0 * (eps - mu * aB) / m
        if v2 <= 0.0:
            continue
        s += w * 0.25 * math.pi * dsdz * zm * math.cos(t) / math.sqrt(v2)
    return 4.0 * s, zm


# ==================================================================================================
# 4. Continuous GC equations (Littlejohn / Cary-Brizard first order; README 6.4) for the validation
# ==================================================================================================
def gc_geometry(B, g):
    aB = nrm(B)
    b = scl(1.0 / aB, B)
    gabs = [sum(b[j] * g[i][j] for j in range(3)) for i in range(3)]
    db = [[(g[i][j] - b[j] * gabs[i]) / aB for j in range(3)] for i in range(3)]
    curlb = [db[1][2] - db[2][1], db[2][0] - db[0][2], db[0][1] - db[1][0]]
    return aB, b, gabs, curlb


def gc_rhs_continuous(fx, x, vpar):
    B, g = field_B_gradB(fx, x)
    aB, b, gabs, curlb = gc_geometry(B, g)
    q, m, mu = fx["q"], fx["m"], fx["mu"]
    Bs = add(B, scl(m * vpar / q, curlb))
    Bsp = dot(b, Bs)
    Es = sub(fx["E"], scl(mu / q, gabs))
    dx = scl(1.0 / Bsp, add(scl(vpar, Bs), cross(Es, b)))
    dv = (q / m) * dot(Bs, Es) / Bsp
    return dx, dv


def rk4_gc(fx, x, vpar, dt, n, record=None):
    for k in range(n):
        k1x, k1v = gc_rhs_continuous(fx, x, vpar)
        k2x, k2v = gc_rhs_continuous(fx, add(x, scl(0.5 * dt, k1x)), vpar + 0.5 * dt * k1v)
        k3x, k3v = gc_rhs_continuous(fx, add(x, scl(0.5 * dt, k2x)), vpar + 0.5 * dt * k2v)
        k4x, k4v = gc_rhs_continuous(fx, add(x, scl(dt, k3x)), vpar + dt * k3v)
        x = add(x, scl(dt / 6.0, add(add(k1x, scl(2.0, k2x)), add(scl(2.0, k3x), k4x))))
        vpar = vpar + dt / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        if record is not None:
            record.append((k + 1, list(x), vpar))
    return x, vpar


def boris_kick(fx, x, v, dt):
    """Boris velocity update over dt at fixed x (E half kick, rotation, E half kick)."""
    qm = fx["q"] / fx["m"]
    E = fx["E"]
    B, _ = field_B_gradB(fx, x)
    vm = add(v, scl(0.5 * dt * qm, E))
    t = scl(0.5 * dt * qm, B)
    s = scl(2.0 / (1.0 + dot(t, t)), t)
    vp = add(vm, cross(vm, t))
    vplus = add(vm, cross(vp, s))
    return add(vplus, scl(0.5 * dt * qm, E))


def boris_full_orbit(fx, x, v, dt, n, sample=None):
    """Full-orbit Lorentz m dv/dt = q (E + v x B) (Boris, leapfrog-staggered), for validating the GC oracles
    physically.  Input and output velocities are at the SAME (integer) time as the positions: the start is
    staggered by a backward half kick and the end is de-staggered by a forward half kick, so that the first-order
    GC position x + (m/(qB^2)) v x B is not biased by the O(Omega dt) phase lag of v^{n+1/2}."""
    vh = boris_kick(fx, x, v, -0.5 * dt)
    for k in range(n):
        vh = boris_kick(fx, x, vh, dt)
        x = add(x, scl(dt, vh))
        if sample is not None:
            sample(k + 1, x, vh)
    return x, boris_kick(fx, x, vh, 0.5 * dt)


def gc_invariants(fx, x, v):
    """GC position (first order), and v_par, mu evaluated AT the guiding centre (validation only)."""
    X = gc_position(fx, x, v)
    B, _ = field_B_gradB(fx, X)
    b = unit(B)
    vpar = dot(v, b)
    vperp2 = dot(v, v) - vpar * vpar
    return X, vpar, fx["m"] * vperp2 / (2.0 * nrm(B))


def gc_position(fx, x, v):
    """First-order guiding centre of a full-orbit particle: X = x + (m/(q B^2)) v x B."""
    B, _ = field_B_gradB(fx, x)
    return add(x, scl(fx["m"] / (fx["q"] * dot(B, B)), cross(v, B)))


# ==================================================================================================
# 5. Replica of the declared discretization (README 6.3).  Written from PHASE1_DESIGN.md 2.3, 2.5, 6.
# ==================================================================================================
class Lattice:
    """Cell-centred B on the uniform lattice lo + (i+1/2) h (all ghost/neighbour cells carry the analytic
    field, as the driver writes them); trilinear interpolation; gradB by centred half-cell differences of
    the interpolant (the existing GetMagneticFieldGradient algorithm named by the L1 contract)."""

    def __init__(self, fx):
        self.fx = fx
        self.h = fx["h"]
        self.lo = fx["lo"]
        self.cache = {}

    def node(self, i, j, k):
        key = (i, j, k)
        v = self.cache.get(key)
        if v is None:
            x = [self.lo[0] + (i + 0.5) * self.h, self.lo[1] + (j + 0.5) * self.h, self.lo[2] + (k + 0.5) * self.h]
            v = field_B_gradB(self.fx, x)[0]
            self.cache[key] = v
        return v

    def interp(self, x):
        f = [(x[d] - self.lo[d]) / self.h - 0.5 for d in range(3)]
        i0 = [int(math.floor(f[d])) for d in range(3)]
        s = [f[d] - i0[d] for d in range(3)]
        B = [0.0, 0.0, 0.0]
        for di in (0, 1):
            wx = s[0] if di else 1.0 - s[0]
            for dj in (0, 1):
                wy = s[1] if dj else 1.0 - s[1]
                for dk in (0, 1):
                    wz = s[2] if dk else 1.0 - s[2]
                    w = wx * wy * wz
                    v = self.node(i0[0] + di, i0[1] + dj, i0[2] + dk)
                    B[0] += w * v[0]
                    B[1] += w * v[1]
                    B[2] += w * v[2]
        return B

    def B_gradB(self, x):
        if MAGNETIC_PAIR == "s2":
            return self.folded_s2(x)
        B = self.interp(x)
        g = [[0.0] * 3 for _ in range(3)]
        for d in range(3):
            xp = list(x)
            xm = list(x)
            xp[d] += 0.5 * self.h
            xm[d] -= 0.5 * self.h
            Bp = self.interp(xp)
            Bm = self.interp(xm)
            for j in range(3):
                g[d][j] = (Bp[j] - Bm[j]) / self.h
        return B, g

    def folded_s2(self, x):
        """Sum the cardinal B-spline and its derivative over the extended lattice.

        The fixture is bounded. Outside centre samples are reflections of the
        real data (D25), so the derivative is taken before reflecting indices.
        """
        support = []
        for d in range(3):
            u = (x[d] - self.lo[d]) / self.h - 0.5
            n = round((self.fx["hi"][d] - self.lo[d]) / self.h)
            axis = []
            for i in range(math.floor(u) - 1, math.floor(u) + 3):
                t = u - i
                if abs(t) <= 0.5:
                    w, dw = 0.75 - t * t, -2.0 * t
                elif abs(t) < 1.5:
                    a = 1.5 - abs(t)
                    w, dw = 0.5 * a * a, -math.copysign(a, t)
                else:
                    continue
                c = -i - 1 if i < 0 else 2 * n - i - 1 if i >= n else i
                axis.append((c, w, dw / self.h))
            support.append(axis)
        B = [0.0] * 3
        g = [[0.0] * 3 for _ in range(3)]
        for i, wi, di in support[0]:
            for j, wj, dj in support[1]:
                for k, wk, dk in support[2]:
                    sample = self.node(i, j, k)
                    for c, value in enumerate(sample):
                        B[c] += wi * wj * wk * value
                        g[0][c] += di * wj * wk * value
                        g[1][c] += wi * dj * wk * value
                        g[2][c] += wi * wj * dk * value
        return B, g


def kernel_response(B, g, vpar_n, mu, q, m, dt, theta, En, polarization=True):
    """Affine response (PHASE1_DESIGN.md 2.3), written from the design equations."""
    aB, b, gabs, curlb = gc_geometry(B, g)
    Bs = add(B, scl(m * vpar_n / q, curlb))
    Bsp = dot(b, Bs)
    if not Bsp > 0.0:
        raise EvalError("replica: B*par <= 0")
    hvec = scl(1.0 / Bsp, Bs)
    p_hat = vpar_n - 0.5 * dt * (mu / m) * dot(Bs, gabs) / Bsp
    a = scl(0.5 * dt * q / m, hvec)
    P = [[0.0] * 3 for _ in range(3)]
    if polarization:
        cp = m / (q * aB * aB * theta * dt)
        P = [[cp * ((1.0 if i == j else 0.0) - b[i] * b[j]) for j in range(3)] for i in range(3)]
    Xb = [[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]]
    gxb = cross(gabs, b)
    V_hat = [p_hat * hvec[i] - (mu / q) * gxb[i] / Bsp - sum(P[i][j] * En[j] for j in range(3)) for i in range(3)]
    A = [[hvec[i] * a[j] + Xb[i][j] / Bsp + P[i][j] for j in range(3)] for i in range(3)]
    return dict(p_hat=p_hat, a=a, V_hat=V_hat, A=A, Bstar=Bs, Bstar_par=Bsp, absB=aB, b=b)


def replica_push(lat, fx, x, vpar_n, polarization=True):
    """One push of PHASE1_DESIGN.md 2.5 at X^{n+1/2} = x (static E: E^{n+theta} = E^{n+1} = E)."""
    B, g = lat.B_gradB(x)
    th = fx["theta"]
    Eh = fx["E"]
    E1 = fx["E"]
    En = [(Eh[d] - th * E1[d]) / (1.0 - th) for d in range(3)]
    r = kernel_response(B, g, vpar_n, fx["mu"], fx["q"], fx["m"], fx["dt"], th, En, polarization)
    vbar = r["p_hat"] + dot(r["a"], Eh)
    Vbar = [r["V_hat"][i] + sum(r["A"][i][j] * Eh[j] for j in range(3)) for i in range(3)]
    vpar1 = 2.0 * vbar - vpar_n
    Vp = add(Vbar, scl((vpar1 - vbar) / r["Bstar_par"], r["Bstar"]))
    x1 = add(x, scl(fx["dt"], Vp))
    return x1, vpar1, Vp, r


# Transport rule of the declared push (README addendum A1, 2026-11-28): PHASE1_DESIGN.md 2.5 "Transport, corrected
# 2026-11-28: rule R1, explicit midpoint geometry".  "S25" = the first-draft rule (frozen README sections 1-17).
TRANSPORT_RULE = "R1"


def in_domain(fx, Y):
    return all(fx["lo"][d] <= Y[d] <= fx["hi"][d] for d in range(3))


def transport_velocity(lat, fx, Y, vpar1, polarization=True):
    """R1: V_t(Y) = V_bar(Y) + (v^{n+1} - v_bar(Y)) h(Y), kernel at Y called with v_par_n := v^{n+1}, E^{n+theta}(Y), E^n(Y)."""
    B, g = lat.B_gradB(Y)
    th = fx["theta"]
    Eh = fx["E"]
    En = [(Eh[d] - th * fx["E"][d]) / (1.0 - th) for d in range(3)]
    r = kernel_response(B, g, vpar1, fx["mu"], fx["q"], fx["m"], fx["dt"], th, En, polarization)
    vbar = r["p_hat"] + dot(r["a"], Eh)
    Vbar = [r["V_hat"][i] + sum(r["A"][i][j] * Eh[j] for j in range(3)) for i in range(3)]
    return add(Vbar, scl((vpar1 - vbar) / r["Bstar_par"], r["Bstar"]))


def replica_step(lat, fx, x, vpar_n, rule=None):
    """One step of the declared push.  Returns (X^{n+3/2}, v^{n+1}, V'(X^{n+1/2}), X* or None)."""
    x_s25, v1, Vp, _ = replica_push(lat, fx, x, vpar_n)
    if (rule or TRANSPORT_RULE) == "S25":
        return x_s25, v1, Vp, None
    xs = add(x, scl(0.5 * fx["dt"], Vp))
    if not in_domain(fx, xs):
        return x_s25, v1, Vp, None            # documented fallback of PHASE1_DESIGN.md 2.5 (R1)
    return add(x, scl(fx["dt"], transport_velocity(lat, fx, xs, v1))), v1, Vp, xs


def replica_orbit(fx, nsteps=None, rule=None):
    lat = Lattice(fx)
    x = list(fx["x0"])
    v = fx["vpar0"]
    rows = [(0, list(x), v, None)]
    n = fx["nsteps"] if nsteps is None else nsteps
    for k in range(n):
        x, v, Vp, _ = replica_step(lat, fx, x, v, rule)
        rows.append((k + 1, list(x), v, Vp))
    return rows


def solve_c_start(fx, tol=1.0e-15, itmax=50):
    """Addendum A1: start X^{1/2} such that the R1 transport point X* = X + (dt/2) V'(X) is the frozen lattice corner
    P (the table start of case c).  Fixed point X <- P - (dt/2) V'(X), with mu = m v_perp0^2/(2|B(X)|) re-evaluated at X
    (the driver's definition).  Returns (X, iterations, residual |X + (dt/2) V'(X) - P|/h)."""
    P = list(fx["x0"])
    x = list(P)
    it = 0
    for it in range(1, itmax + 1):
        set_start(fx, x)
        _, _, Vp, _ = replica_push(Lattice(fx), fx, x, fx["vpar0"])
        xn = sub(P, scl(0.5 * fx["dt"], Vp))
        d = nrm(sub(xn, x))
        x = xn
        if d <= tol * fx["h"]:
            break
    set_start(fx, x)
    _, _, Vp, _ = replica_push(Lattice(fx), fx, x, fx["vpar0"])
    return x, it, nrm(sub(add(x, scl(0.5 * fx["dt"], Vp)), P)) / fx["h"]


def set_start(fx, x):
    fx["x0"] = list(x)
    B, _ = field_B_gradB(fx, x)
    fx["Bref"] = nrm(B)
    fx["mu"] = fx["m"] * fx["vperp0"] * fx["vperp0"] / (2.0 * fx["Bref"])


# ==================================================================================================
# metric helpers shared by plan and evaluate
# ==================================================================================================
def epsilon_series(fx, X, vpar):
    """eps^{n+1/2} = 1/2 m vbar^2 + mu |B(X^{n+1/2})| with vbar = (v^n + v^{n+1})/2 (time-centred, README 10);
    analytic |B|.  eps_ref = 1/2 m v^0^2 + mu|B(X^{1/2})|."""
    m, mu = fx["m"], fx["mu"]
    eref = 0.5 * m * vpar[0] ** 2 + mu * absB(fx, X[0])
    out = []
    for n in range(len(vpar) - 1):
        vb = 0.5 * (vpar[n] + vpar[n + 1])
        out.append((0.5 * m * vb * vb + mu * absB(fx, X[n])) / eref - 1.0)
    return eref, out


def upward_crossings(t, z):
    """Upward zero crossings of the sampled z(t) (t uniform).  The crossing time is the root of the cubic
    Lagrange interpolant through the 4 samples around the sign change (README 10); exact zeros at the first
    sample are ignored."""
    out = []
    for k in range(1, len(z) - 2):
        if z[k] < 0.0 <= z[k + 1]:
            ts = t[k - 1:k + 3]
            zs = z[k - 1:k + 3]

            def p(tt):
                s = 0.0
                for i in range(4):
                    li = 1.0
                    for j in range(4):
                        if j != i:
                            li *= (tt - ts[j]) / (ts[i] - ts[j])
                    s += zs[i] * li
                return s
            a, b = t[k], t[k + 1]
            fa = p(a)
            for _ in range(200):
                mid = 0.5 * (a + b)
                fm = p(mid)
                if (fm < 0.0) == (fa < 0.0):
                    a, fa = mid, fm
                else:
                    b = mid
                if b - a <= 1e-15 * max(1.0, abs(b)):
                    break
            out.append(0.5 * (a + b))
    return out


def period_from_orbit(dt, X):
    t = [k * dt for k in range(len(X))]
    z = [x[2] for x in X]
    tc = upward_crossings(t, z)
    if len(tc) < 3:
        return None, tc
    return (tc[-1] - tc[0]) / (len(tc) - 1), tc


def order(e1, e2, ratio=2.0):
    if e1 <= 0.0 or e2 <= 0.0:
        return float("nan")
    return math.log(e1 / e2) / math.log(ratio)


# ==================================================================================================
# a-priori leading-order coefficients (README 11)
# ==================================================================================================
def c_lead_curv(fx):
    """(c) step-0 relative drift error at a lattice corner point, leading order (README 11.2):
    e0 = (1/2)(h/R0)^2 (v_par^2 - v_perp^2/2)/(v_par^2 + v_perp^2/2)."""
    vp2 = fx["vpar0"] ** 2
    vq2 = fx["vperp0"] ** 2
    return 0.5 * (vp2 - 0.5 * vq2) / (vp2 + 0.5 * vq2)


def leapfrog_T(fx):
    """Exact period of the leapfrog (kick-drift, staggered) map of the harmonic oscillator omega_b:
    sin(omega~ dt/2) = omega_b dt/2."""
    w = fx["omega_b"]
    dt = fx["dt"]
    wt = 2.0 / dt * math.asin(0.5 * w * dt)
    return 2.0 * math.pi / wt


def leapfrog_eps_sup(fx):
    """Sup over the orbit of the relative eps deviation for the exact leapfrog map on the axis (README 11.3):
    delta = f_HO tan^2(alpha), alpha = asin(omega_b dt/2), f_HO = (1/2 m v0^2)/eps_ref."""
    m, mu = fx["m"], fx["mu"]
    eho = 0.5 * m * fx["vpar0"] ** 2
    eref = eho + mu * fx["Bref"]
    al = math.asin(0.5 * fx["omega_b"] * fx["dt"])
    return eho / eref * math.tan(al) ** 2


# ==================================================================================================
# subcommand: validate (README 6.4)
# ==================================================================================================
NGYRO_DRIFT = 400   # gyro-periods of the full-orbit drift validations (displacement >> GC-transform error)


def cmd_validate(args):
    res = {"test": TEST_ID, "what": "independent validation of the analytic references (README 6.4)", "checks": {}}
    ck = res["checks"]

    # V1: E x B and E_par acceleration from the full orbit (Boris), case a3 geometry (oblique)
    fx = build_fixture("a3", 0, "SI")
    Om = fx["Omega0"]
    dt = 0.02 / Om
    b = fx["b"]
    v0 = add(scl(fx["vpar0"], b), scl(fx["vperp0"], unit(cross(b, [1.0, 0.0, 0.0]))))
    ngyro = 40
    n = int(round(ngyro * 2.0 * math.pi / (Om * dt)))
    x0 = list(fx["x0"])
    X0 = gc_position(fx, x0, v0)
    x, v = boris_full_orbit(fx, x0, v0, dt, n)
    X1 = gc_position(fx, x, v)
    T = n * dt
    vd = sub(scl(1.0 / T, sub(X1, X0)), scl(dot(scl(1.0 / T, sub(X1, X0)), b), b))
    vE = oracle_vE(fx)
    vpar_end = dot(v, b)
    vpar_exp = fx["vpar0"] + (fx["q"] / fx["m"]) * fx["Epar"] * T
    ck["V1_ExB_full_orbit"] = {"rel_err_vE": nrm(sub(vd, vE)) / nrm(vE),
                               "rel_err_vpar": abs(vpar_end - vpar_exp) / abs(vpar_exp),
                               "tolerance": 1.0e-3, "note": "Boris, Omega dt=0.02, 40 gyro-periods, GC position x+(m/qB^2) v x B"}
    ck["V1_ExB_full_orbit"]["pass"] = max(ck["V1_ExB_full_orbit"]["rel_err_vE"], ck["V1_ExB_full_orbit"]["rel_err_vpar"]) <= 1.0e-3

    # V2: grad-B drift (sign, magnitude) from the full orbit in the b1 slab, two values of rho/L.  The oracle is
    #     evaluated with mu and the position of the guiding centre of the full orbit (first-order transform);
    #     the deviation must be small and must decrease when rho/L is halved (convergence to the GC limit).
    out = []
    for Lrho in (100.0, 200.0):
        CASES["_v2"] = dict(CASES["b1"], L_rho=Lrho)
        fx = build_fixture("_v2", 0, "SI")
        Om = fx["Omega0"]
        dt = 0.02 / Om
        v0 = [0.0, fx["vperp0"], 0.0]                  # v_par = 0: pure grad-B drift
        n = int(round(NGYRO_DRIFT * 2.0 * math.pi / (Om * dt)))
        x0 = list(fx["x0"])
        X0, vp0, mu0 = gc_invariants(fx, x0, v0)
        x, v = boris_full_orbit(fx, x0, v0, dt, n)
        X1, vp1, mu1 = gc_invariants(fx, x, v)
        vd = scl(1.0 / (n * dt), sub(X1, X0))
        f2 = dict(fx, mu=0.5 * (mu0 + mu1))
        vg = scl(0.5, add(oracle_vgradB(f2, X0), oracle_vgradB(f2, X1)))
        out.append({"L_over_rho": Lrho, "rel_err": nrm(sub(vd, vg)) / nrm(vg), "vd": vd, "oracle": vg,
                    "mu_rel_change": mu1 / mu0 - 1.0})
    del CASES["_v2"]
    # first-order drift formulas have a relative error O(rho/L) (the next GC-velocity correction is O((rho/L)^2) v);
    # criterion: rel_err <= 3 rho/L at both rho/L (a bound that shrinks with rho/L -> convergence to the formula)
    ck["V2_gradB_full_orbit"] = {"runs": out, "tolerance": "rel_err <= 3 rho/L",
                                 "pass": all(o["rel_err"] <= 3.0 / o["L_over_rho"] for o in out)}

    # V3: curvature + grad-B drift from the full orbit in B0 R0/r phi_hat, two values of rho/R0 (same method)
    out = []
    for Rrho in (100.0, 200.0):
        CASES["_v3"] = dict(CASES["c"], R0_rho=Rrho)
        fx = build_fixture("_v3", 0, "SI")
        Om = fx["Omega0"]
        dt = 0.02 / Om
        x0 = list(fx["x0"])
        v0 = [0.0, fx["vpar0"], fx["vperp0"]]          # phi_hat = y_hat, r_hat = x_hat at the start
        n = int(round(NGYRO_DRIFT * 2.0 * math.pi / (Om * dt)))
        X0, vp0, mu0 = gc_invariants(fx, x0, v0)
        x, v = boris_full_orbit(fx, x0, v0, dt, n)
        X1, vp1, mu1 = gc_invariants(fx, x, v)
        vz = (X1[2] - X0[2]) / (n * dt)
        f2 = dict(fx, mu=0.5 * (mu0 + mu1))
        vz_or = 0.5 * (oracle_vz_curv(f2, X0, vp0) + oracle_vz_curv(f2, X1, vp1))
        out.append({"R0_over_rho": Rrho, "rel_err": abs(vz - vz_or) / abs(vz_or), "vz_full_orbit": vz, "vz_oracle": vz_or,
                    "mu_rel_change": mu1 / mu0 - 1.0, "vpar_rel_change": vp1 / vp0 - 1.0})
    del CASES["_v3"]
    ck["V3_curvature_full_orbit"] = {"runs": out, "tolerance": "rel_err <= 3 rho/R0",
                                     "pass": all(o["rel_err"] <= 3.0 / o["R0_over_rho"] for o in out),
                                     "sign_note": "electron (q<0), B along +phi_hat: drift along -z"}

    # V4: (c) the GC model with B*par=|B|: continuous GC RHS at X0 equals the closed form exactly
    fx = build_fixture("c", 0, "SI")
    dx, dv = gc_rhs_continuous(fx, fx["x0"], fx["vpar0"])
    vz_or = oracle_vz_curv(fx, fx["x0"], fx["vpar0"])
    ck["V4_curvature_gc_model_identity"] = {"rel_err_vz": abs(dx[2] - vz_or) / abs(vz_or), "dvpar_dt": dv,
                                            "vphi_minus_vpar": dx[1] - fx["vpar0"], "tolerance": 1e-13}
    ck["V4_curvature_gc_model_identity"]["pass"] = ck["V4_curvature_gc_model_identity"]["rel_err_vz"] <= 1e-13

    # V5: (d) bounce periods: quadrature vs analytic (axis), quadrature vs RK4 of the continuous GC (axis and
    #     off axis), full orbit on/near the axis
    fx = build_fixture("d1", 0, "SI")
    T0 = bounce_period_axis(fx)
    Tq_axis, zm_axis = bounce_period_adiabatic(fx, 0.0)
    fx2 = build_fixture("d2", 0, "SI")
    r0 = fx2["x0"][0]
    Tq_off, zm_off = bounce_period_adiabatic(fx2, r0)
    Tq_off2, _ = bounce_period_adiabatic(fx2, r0, nquad=192)
    rk = {}
    for name, f in (("axis", fx), ("off_axis", fx2)):
        Tref = T0 if name == "axis" else Tq_off
        nper = 3
        h = Tref / 4000.0
        rec = []
        rk4_gc(f, list(f["x0"]), f["vpar0"], h, int(nper * 4000 + 400), rec)
        X = [list(f["x0"])] + [r[1] for r in rec]
        Tm, tc = period_from_orbit(h, X)
        rk[name] = {"T_rk4": Tm, "T_ref": Tref, "rel_err": abs(Tm / Tref - 1.0), "n_crossings": len(tc)}
    # full orbit, electron started on the axis with v_perp (its guiding centre is at r ~ rho)
    fo = {}
    for name, f in (("axis", fx),):
        Om = f["Omega0"]
        dt = 0.05 / Om
        x0 = list(f["x0"])
        v0 = [f["vperp0"], 0.0, f["vpar0"]]
        nT = int(round(2.25 * T0 / dt))
        zs = []
        ts = []

        def samp(k, x, v):
            if k % 4 == 0:
                ts.append(k * dt)
                zs.append(x[2])
        boris_full_orbit(f, x0, v0, dt, nT, samp)
        tc = upward_crossings([0.0] + ts, [x0[2]] + zs)
        Tf = (tc[-1] - tc[0]) / (len(tc) - 1) if len(tc) >= 2 else float("nan")
        fo[name] = {"T_full_orbit": Tf, "T0": T0, "rel_err": abs(Tf / T0 - 1.0), "note": "Boris Omega dt=0.05; rho/L=0.01"}
    ck["V5_bounce_period"] = {
        "T0_axis_analytic": T0, "T_quadrature_axis": Tq_axis, "rel_quad_axis": abs(Tq_axis / T0 - 1.0),
        "zm_axis_over_L": zm_axis / fx["L"],
        "T_quadrature_offaxis_r0": Tq_off, "T_quadrature_offaxis_nquad192": Tq_off2,
        "rel_quad_conv": abs(Tq_off / Tq_off2 - 1.0), "zm_off_over_L": zm_off / fx["L"],
        "Toff_over_T0": Tq_off / T0, "rk4_gc": rk, "full_orbit": fo,
        "tolerance_quadrature": 1e-10, "tolerance_rk4": 1e-8, "tolerance_full_orbit": 2e-3}
    v5 = ck["V5_bounce_period"]
    v5["pass"] = (v5["rel_quad_axis"] <= 1e-10 and v5["rel_quad_conv"] <= 1e-10 and
                  all(r["rel_err"] <= 1e-8 for r in rk.values()) and
                  all(r["rel_err"] <= 2e-3 for r in fo.values()))

    # V6: leapfrog dispersion relation: the replica (kick-drift with exact force) vs 2 pi/omega~
    out = []
    for k in range(len(CASES["d1"]["levels"])):
        f = build_fixture("d1", k, "SI")
        # pure leapfrog of z'' = -omega_b^2 z (no lattice), independent of the replica
        w2 = f["omega_b"] ** 2
        z, v = 0.0, f["vpar0"]
        X = [[0.0, 0.0, z]]
        for n in range(f["nsteps"]):
            v = v - f["dt"] * w2 * z
            z = z + f["dt"] * v
            X.append([0.0, 0.0, z])
        Tm, tc = period_from_orbit(f["dt"], X)
        Tl = leapfrog_T(f)
        out.append({"omega_dt": CASES["d1"]["levels"][k], "T_measured_over_T_leapfrog": Tm / Tl,
                    "rel_err_vs_T0": Tm / T0 - 1.0, "lead_coeff_times_wdt2": (CASES["d1"]["levels"][k] ** 2) / 24.0})
    ck["V6_leapfrog_period_measurement"] = {
        "runs": out, "tolerance": "1e-3 x (omega dt)^2/24 at each level",
        "pass": all(abs(o["T_measured_over_T_leapfrog"] - 1.0) <= 1e-3 * o["lead_coeff_times_wdt2"] for o in out),
        "note": "the period-measurement error (cubic crossing interpolation) must be <= 1e-3 of the dt error it measures"}

    # V7: NORM unit system: dimensionless invariants of the re-derived factors (README 7)
    f = norm_factors(*NORM_SCALES)
    qn, mn = -E_AMPS * f["Si2NoQ"], ME_AMPS * f["Si2NoM"]
    B_si, dt_si, v_si, E_si = 1e-8, 1e-3, 1e6, 1e-3
    inv = {
        "Omega_dt": abs((qn / mn) * (B_si * f["Si2NoB"]) * (dt_si * f["Si2NoT"]) / ((-E_AMPS / ME_AMPS) * B_si * dt_si) - 1.0),
        "E_over_vB": abs((E_si * f["Si2NoE"]) / ((v_si * f["Si2NoV"]) * (B_si * f["Si2NoB"])) / (E_si / (v_si * B_si)) - 1.0),
        "v_dt_over_L": abs((v_si * f["Si2NoV"]) * (dt_si * f["Si2NoT"]) / (1.0 * f["Si2NoL"]) / (v_si * dt_si / 1.0) - 1.0),
        "qE_dt_over_mv": abs((qn * E_si * f["Si2NoE"] * dt_si * f["Si2NoT"]) / (mn * v_si * f["Si2NoV"]) /
                             (-E_AMPS * E_si * dt_si / (ME_AMPS * v_si)) - 1.0),
    }
    ck["V7_norm_invariants"] = {"rel_dev": inv, "tolerance": UNIT_TOL, "pass": max(inv.values()) <= UNIT_TOL}
    ck["V8_species_table_vs_CODATA2018"] = {"e_rel": E_AMPS / E_CODATA2018 - 1.0, "me_rel": ME_AMPS / ME_CODATA2018 - 1.0,
                                            "tolerance": CODATA_TOL,
                                            "pass": max(abs(E_AMPS / E_CODATA2018 - 1.0), abs(ME_AMPS / ME_CODATA2018 - 1.0)) <= CODATA_TOL}
    res["all_pass"] = all(v["pass"] for v in ck.values())
    res["status"] = "PASS" if res["all_pass"] else "FAIL"
    write_json(args.out, res)
    print("validate: %s" % res["status"])
    for k, v in ck.items():
        print("  %-36s %s" % (k, "PASS" if v["pass"] else "FAIL"))
    return 0


# ==================================================================================================
# subcommand: plan (README 11): a-priori numbers, margins, expected metrics from the replica
# ==================================================================================================
def run_list():
    """The runs of README 9: (case, level_index)."""
    out = []
    for c in ("a1", "a2", "a3", "b1", "b2"):
        out.append((c, 0))
    for c in ("c", "d1", "d2"):
        for k in range(len(CASES[c]["levels"])):
            out.append((c, k))
    return out


def margins(fx, X):
    h = fx["h"]
    mmin = float("inf")
    for x in X:
        for d in range(3):
            mmin = min(mmin, (x[d] - fx["lo"][d]) / h, (fx["hi"][d] - x[d]) / h)
    return mmin


def roundoff_budget(fx, X, vscale):
    """eps * max|X| / (dt * vscale): relative round-off of a displacement-based velocity (README 11.1)."""
    xm = max(max(abs(c) for c in x) for x in X)
    return 2.0 ** -52 * xm / (fx["dt"] * vscale)


def c_max_incell(fx, nsamp=9):
    """(c) worst in-cell |e|/(h/R0)^2 of the replica's one-step drift over a 9^3 sample of the cell (README 11.2)."""
    lat = Lattice(fx)
    h = fx["h"]
    worst = 0.0
    for i in range(nsamp):
        for j in range(nsamp):
            for k in range(nsamp):
                s = [i / (nsamp - 1.0), j / (nsamp - 1.0), k / (nsamp - 1.0)]
                x = [fx["x0"][0] + s[0] * h, fx["x0"][1] + s[1] * h, fx["x0"][2] + s[2] * h]
                x1, v1, Vp, _ = replica_push(lat, fx, x, fx["vpar0"])
                vz = oracle_vz_curv(fx, x, fx["vpar0"])
                worst = max(worst, abs(Vp[2] / vz - 1.0))
    return worst / (h / fx["R0"]) ** 2


def cmd_plan(args):
    out = {"test": TEST_ID, "what": "a-priori plan (README 11, addendum A1): margins, round-off budgets, bounds, replica predictions",
           "transport_rule": TRANSPORT_RULE, "runs": {}}
    for unit_mode in ("NORM", "SI"):
        for case, k in run_list() + [("c", k) for k in range(len(CASES["c"]["levels"]))]:
            start = "table"
            key = "%s_%s_L%d" % (unit_mode, case, k)
            if case == "c":
                start = "adapted" if key not in out["runs"] else "table"
                if start == "table":
                    key = "%s_corig_L%d" % (unit_mode, k)
            fx = build_fixture(case, k, unit_mode, start=start)
            rows = replica_orbit(fx)
            X = [r[1] for r in rows]
            v = [r[2] for r in rows]
            rec = {"unit_mode": unit_mode, "case": case, "level_index": k, "h": fx["h"], "dt": fx["dt"],
                   "nsteps": fx["nsteps"], "Omega0_dt": fx["Omega0"] * fx["dt"], "min_margin_cells": margins(fx, X)}
            if fx["group"] == "a":
                vd = oracle_vE(fx)
                rec["roundoff_budget"] = roundoff_budget(fx, X, nrm(vd))
                ex = 0.0
                for n in range(fx["nsteps"]):
                    vexp = fx["vpar0"] + (n + 1) * fx["dt"] * fx["q"] / fx["m"] * fx["Epar"]
                    dX = scl(1.0 / fx["dt"], sub(X[n + 1], X[n]))
                    ex = max(ex, nrm(sub(sub(dX, scl(dot(dX, fx["b"]), fx["b"])), vd)) / nrm(vd),
                             abs(dot(dX, fx["b"]) - vexp) / max(abs(fx["vpar0"]), nrm(vd)))
                rec["replica_max_rel_err"] = ex
            elif fx["group"] == "b":
                vd = oracle_vgradB(fx, fx["x0"])
                rec["roundoff_budget"] = roundoff_budget(fx, X, nrm(vd))
                ex = 0.0
                for n in range(fx["nsteps"]):
                    dX = scl(1.0 / fx["dt"], sub(X[n + 1], X[n]))
                    ex = max(ex, nrm(sub(sub(dX, scl(dot(dX, fx["b"]), fx["b"])), vd)) / nrm(vd))
                rec["replica_max_rel_err"] = ex
                rec["rho_over_L"] = fx["rho0"] / fx["L"]
            elif fx["group"] == "c":
                es, xs0 = c_errors(fx, X, v)
                hr = fx["h"] / fx["R0"]
                rec["eval_point0_minus_P_over_h"] = nrm(sub(xs0, fx["lattice_point_P"])) / fx["h"]
                rec["start_placement"] = fx["start_placement"]
                rec["start_solve_residual_over_h"] = fx.get("start_solve_residual_over_h")
                rec["start_solve_iterations"] = fx.get("start_solve_iterations")
                rec.update(e0=es[0], e0_over_hr2=es[0] / hr ** 2, c_lead=c_lead_curv(fx),
                           bound_step0=BOUND_FACTOR * abs(c_lead_curv(fx)) * hr ** 2,
                           orbit_max=max(abs(e) for e in es),
                           orbit_rms=math.sqrt(sum(e * e for e in es) / len(es)),
                           roundoff_budget=roundoff_budget(fx, X, abs(oracle_vz_curv(fx, fx["x0"], fx["vpar0"]))),
                           rho_over_R0=fx["rho0"] / fx["R0"])
                if k == len(CASES["c"]["levels"]) - 1:
                    rec["C_max_incell"] = c_max_incell(fx)
            elif fx["group"] in ("d1", "d2"):
                Tm, tc = period_from_orbit(fx["dt"], X)
                if fx["group"] == "d1":
                    Tref = bounce_period_axis(fx)
                else:
                    Tref = bounce_period_adiabatic(fx, fx["x0"][0])[0]
                eref, de = epsilon_series(fx, X, v)
                nper = int(round(Tref / fx["dt"]))
                rec.update(T_ref=Tref, T_replica=Tm, eT=Tm / Tref - 1.0,
                           eT_over_wdt2=(Tm / Tref - 1.0) / (fx["omega_b"] * fx["dt"]) ** 2,
                           n_crossings=len(tc), deps_max=max(abs(e) for e in de),
                           deps_first_period=max(abs(e) for e in de[:nper]),
                           deps_last_period=max(abs(e) for e in de[-nper:]),
                           max_r_over_L=max(math.hypot(x[0], x[1]) for x in X) / fx["L"])
                if fx["group"] == "d1":
                    rec.update(T_leapfrog=leapfrog_T(fx), eps_sup_leapfrog=leapfrog_eps_sup(fx))
            out["runs"][key] = rec
    write_json(args.out, out)
    for key, r in out["runs"].items():
        s = "  %-14s margin=%5.2f" % (key, r["min_margin_cells"])
        for f in ("roundoff_budget", "replica_max_rel_err", "e0", "e0_over_hr2", "bound_step0", "orbit_max", "C_max_incell",
                  "eT", "eT_over_wdt2", "deps_max", "deps_first_period", "deps_last_period", "max_r_over_L"):
            if f in r:
                s += " %s=%.4g" % (f, r[f])
        print(s)
    return 0


# ==================================================================================================
# evaluation of one run (README 10, 12)
# ==================================================================================================
def read_run(run_dir):
    mp = os.path.join(run_dir, "meta.json")
    tp = os.path.join(run_dir, "traj.dat")
    if not os.path.isfile(mp):
        raise EvalError("missing meta.json in %s" % run_dir)
    with open(mp) as f:
        meta = json.load(f)
    rows = []
    if os.path.isfile(tp):
        with open(tp) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                vals = [float(x) for x in line.split()]
                rows.append(vals)
    return meta, rows


# traj.dat columns (driver main.cpp, WriteRow)
COL = {"k": 0, "t": 1, "x": 2, "y": 3, "z": 4, "vpar": 5, "mu": 6, "Vx": 7, "Vy": 8, "Vz": 9,
       "vdx": 10, "vdy": 11, "vdz": 12, "vnormal": 13, "rank": 14, "code": 15, "count": 16}


def fixture_from_meta(meta):
    """Rebuild the fixture with the production q, m reported by the driver and compare (I3)."""
    unit_mode = meta["unit_mode"]
    f = SI_FACTORS if unit_mode == "SI" else norm_factors(*NORM_SCALES)
    q_si = meta["q_SI"]
    m_si = meta["m_SI"]
    start = "adapted" if (meta["case"] == "c" and meta.get("x0_cli", False)) else "table"
    fx = build_fixture(meta["case"], meta["level_index"], unit_mode, q_si=q_si, m_si=m_si, start=start)
    return fx, f


def check_close(name, a, b, tol, errs):
    if isinstance(a, (list, tuple)):
        sc = max(max(abs(x) for x in b), 1e-300)
        d = max(abs(x - y) for x, y in zip(a, b)) / sc
    else:
        sc = max(abs(b), 1e-300)
        d = abs(a - b) / sc
    if not (d <= tol):
        errs.append("%s: driver %r vs oracle %r (rel %.3e > %.1e)" % (name, a, b, d, tol))
    return d


def integrity(meta, rows, fx, f):
    """I1-I6 (README 12.0).  Raises EvalError on an integrity failure."""
    errs = []
    if meta.get("test") != TEST_ID:
        errs.append("meta.test != GCV-04")
    if meta.get("magnetic_pair", "phase1") != MAGNETIC_PAIR:
        errs.append("driver magnetic pair does not match the declared test configuration")
    if meta.get("driver_status") not in ("complete", "marker_lost"):
        errs.append("driver_status=%s" % meta.get("driver_status"))
    # I3: fixture (code units) equals the frozen case table evaluated with the reported q, m
    devs = {}
    devs["q"] = check_close("q", meta["q"], fx["q"], UNIT_TOL, errs)
    devs["m"] = check_close("m", meta["m"], fx["m"], UNIT_TOL, errs)
    for key in ("B0", "h", "dt", "mu", "vpar0", "vperp0"):
        devs[key] = check_close(key, meta[key], fx[key], UNIT_TOL, errs)
    for key in ("lo", "hi", "x0", "E"):
        if key == "E" and max(abs(x) for x in fx["E"]) == 0.0:
            if max(abs(x) for x in meta["E"]) != 0.0:
                errs.append("E must be zero")
            continue
        devs[key] = check_close(key, meta[key], fx[key], UNIT_TOL, errs)
    if meta["nsteps"] != fx["nsteps"]:
        errs.append("nsteps %d != %d" % (meta["nsteps"], fx["nsteps"]))
    if abs(meta["theta"] - 0.5) > 0.0:
        errs.append("theta != 0.5")
    if meta["dtTotal"] != meta["dt"]:
        errs.append("ECSIM::dtTotal != dt")
    # I4: unit factors re-derived from the documented definitions
    for key, val in f.items():
        devs["factor_" + key] = check_close(key, meta["factors"][key], val, UNIT_TOL, errs)
    # I5: species table sanity vs CODATA 2018
    if abs(abs(meta["q_SI"]) / E_CODATA2018 - 1.0) > CODATA_TOL or abs(meta["m_SI"] / ME_CODATA2018 - 1.0) > CODATA_TOL:
        errs.append("species q/m differ from CODATA 2018 by more than %.0e" % CODATA_TOL)
    if meta["q_SI"] >= 0.0:
        errs.append("electron charge must be negative")
    # trajectory sanity
    if meta.get("driver_status") == "complete" and len(rows) != meta["nsteps"] + 1:
        errs.append("traj rows %d != nsteps+1" % len(rows))
    for r in rows:
        if not all(finite(x) for x in r):
            errs.append("non-finite value in traj row %d" % int(r[0]))
            break
    if not meta.get("geometry_ok", False):
        errs.append("geometry check failed in the driver")
    # I7: read-back of the stored field at x0 with the production accessors (uniform/linear fields are represented
    #     exactly by the trilinear interpolant and its centred difference -> round-off)
    Bi, Ba = meta["field_check_B_interp"], meta["field_check_B_analytic"]
    devs["I7_B_readback"] = nrm(sub(Bi, Ba)) / nrm(Ba)
    gi, ga = meta["field_check_gradB_interp"], meta["field_check_gradB_analytic"]
    gsc = nrm(Ba) / fx["h"]
    devs["I7_gradB_readback_over_B_per_h"] = max(abs(gi[i][j] - ga[i][j]) for i in range(3) for j in range(3)) / gsc
    Es = max(nrm(fx["E"]), 1e-300)
    devs["I7_E_readback"] = nrm(sub(meta["field_check_E_interp"], fx["E"])) / Es if nrm(fx["E"]) > 0 else nrm(meta["field_check_E_interp"])
    if fx["group"] in ("a", "b"):
        if devs["I7_B_readback"] > 1e-13 or devs["I7_gradB_readback_over_B_per_h"] > 1e-12 or devs["I7_E_readback"] > 1e-13:
            errs.append("field read-back differs from the analytic field (B %.3e, gradB %.3e, E %.3e)" %
                        (devs["I7_B_readback"], devs["I7_gradB_readback_over_B_per_h"], devs["I7_E_readback"]))
    elif devs["I7_E_readback"] != 0.0:
        errs.append("E must be zero in (c), (d)")
    if errs:
        raise EvalError("; ".join(errs))
    return devs


def eval_ab(meta, rows, fx):
    """(a), (b): README 12.1/12.2.  Exactness to round-off."""
    dt = fx["dt"]
    b = fx["b"]
    X = [[r[COL["x"]], r[COL["y"]], r[COL["z"]]] for r in rows]
    v = [r[COL["vpar"]] for r in rows]
    mu = [r[COL["mu"]] for r in rows]
    if fx["group"] == "a":
        vd = oracle_vE(fx)
        dv = (fx["q"] / fx["m"]) * fx["Epar"] * dt
    else:
        vd = oracle_vgradB(fx, fx["x0"])
        dv = 0.0
    # velocity scale of the parallel checks (README 12.1): the particle speed |v| = sqrt(v_par0^2 + v_perp0^2), or the
    # largest expected |v_par| if larger.  (Round-off of the vanishing b.grad|B| or E_par terms is multiplied by kicks
    # of order v_perp, not v_par0, so the speed is the round-off scale.)
    vref = max(math.hypot(fx["vpar0"], fx["vperp0"]), max(abs(fx["vpar0"] + k * dv) for k in range(len(rows))))
    m = {"e_perp": 0.0, "e_par": 0.0, "e_vpar": 0.0, "e_dvpar": 0.0, "e_mu": 0.0, "e_gradB_dir": 0.0,
         "e_eps": 0.0, "c_V": 0.0, "c_vdrift": 0.0, "c_vnormal": 0.0}
    nsteps = len(rows) - 1
    eps0 = 0.5 * fx["m"] * v[0] ** 2 + fx["mu"] * absB(fx, X[0])
    for n in range(nsteps):
        dX = scl(1.0 / dt, sub(X[n + 1], X[n]))
        vexp = fx["vpar0"] + (n + 1) * dv
        perp = sub(dX, scl(dot(dX, b), b))
        m["e_perp"] = max(m["e_perp"], nrm(sub(perp, vd)) / nrm(vd))
        m["e_par"] = max(m["e_par"], abs(dot(dX, b) - vexp) / vref)
        m["e_vpar"] = max(m["e_vpar"], abs(v[n + 1] - vexp) / vref)
        if fx["group"] == "a" and dv != 0.0:
            m["e_dvpar"] = max(m["e_dvpar"], abs((v[n + 1] - v[n]) - dv) / abs(dv))
        m["e_mu"] = max(m["e_mu"], abs(mu[n + 1] - mu[0]) / mu[0])
        if fx["group"] == "b":
            # no motion along grad|B| (constant |B| along the orbit)
            m["e_gradB_dir"] = max(m["e_gradB_dir"], abs(dot(dX, fx["n"])) / nrm(vd))
            e = 0.5 * fx["m"] * v[n + 1] ** 2 + fx["mu"] * absB(fx, X[n + 1])
            m["e_eps"] = max(m["e_eps"], abs(e / eps0 - 1.0))
        # commit contract (PHASE1_DESIGN.md 2.5): V = V', v_drift = V' - v_par^{n+1} b, v_perp = sqrt(2 mu |B(X^{n+1/2})|/m)
        r = rows[n + 1]
        Vs = [r[COL["Vx"]], r[COL["Vy"]], r[COL["Vz"]]]
        vds = [r[COL["vdx"]], r[COL["vdy"]], r[COL["vdz"]]]
        m["c_V"] = max(m["c_V"], nrm(sub(Vs, dX)) / nrm(dX))
        m["c_vdrift"] = max(m["c_vdrift"], nrm(sub(vds, sub(dX, scl(v[n + 1], b)))) / nrm(vd))
        vn = math.sqrt(2.0 * fx["mu"] * absB(fx, X[n]) / fx["m"])
        m["c_vnormal"] = max(m["c_vnormal"], abs(r[COL["vnormal"]] / vn - 1.0))
    gated = ["e_perp", "e_par", "e_vpar", "e_mu"]
    if fx["group"] == "a" and dv != 0.0:
        gated.append("e_dvpar")
    if fx["group"] == "b":
        gated += ["e_gradB_dir", "e_eps"]
    contract = ["c_V", "c_vdrift", "c_vnormal"]
    checks = {k: {"value": m[k], "tolerance": TOL_EXACT, "pass": m[k] <= TOL_EXACT} for k in gated + contract}
    extra = {"oracle_drift": vd, "dvpar_per_step": dv, "vref": vref}
    if fx["group"] == "b":
        extra["rho_over_L"] = fx["rho0"] / fx["L"]
        extra["frozen_literal_bound_2rhoL2"] = 2.0 * (fx["rho0"] / fx["L"]) ** 2
        extra["frozen_literal_pass"] = m["e_perp"] <= extra["frozen_literal_bound_2rhoL2"]
    return checks, m, extra


def c_errors(fx, X, v, rule=None):
    """(c) per-step relative z-drift error at the point where the transport velocity is evaluated (README 10.2 and
    addendum A1): S25: X^n with v^n (frozen definition); R1: X*_n = X^n + (dt/2) V'(X^n) (reconstructed with the
    replica's V', which equals the production value to round-off) with v^{n+1}.  Returns (errors, X*_0)."""
    dt = fx["dt"]
    lat = Lattice(fx)
    es = []
    xs0 = None
    for n in range(len(X) - 1):
        vz = (X[n + 1][2] - X[n][2]) / dt
        xe, ve = X[n], v[n]
        if (rule or TRANSPORT_RULE) == "R1":
            _, _, Vp, _ = replica_push(lat, fx, X[n], v[n])
            xs = add(X[n], scl(0.5 * dt, Vp))
            if in_domain(fx, xs):
                xe, ve = xs, v[n + 1]
        if n == 0:
            xs0 = xe
        es.append(vz / oracle_vz_curv(fx, xe, ve) - 1.0)
    return es, xs0


def eval_c_run(meta, rows, fx):
    dt = fx["dt"]
    X = [[r[COL["x"]], r[COL["y"]], r[COL["z"]]] for r in rows]
    v = [r[COL["vpar"]] for r in rows]
    es, xs0 = c_errors(fx, X, v)
    hr = fx["h"] / fx["R0"]
    out = {"e0": es[0], "e0_over_hr2": es[0] / hr ** 2, "orbit_max": max(abs(e) for e in es),
           "orbit_rms": math.sqrt(sum(e * e for e in es) / len(es)), "h_over_R0": hr,
           "vphi0_rel": (X[1][1] - X[0][1]) / dt / fx["vpar0"] - 1.0,
           "vr0_over_vz": (X[1][0] - X[0][0]) / dt / abs(oracle_vz_curv(fx, X[0], v[0])),
           "mu_rel_max": max(abs(r[COL["mu"]] / rows[0][COL["mu"]] - 1.0) for r in rows),
           "rho_over_R0": fx["rho0"] / fx["R0"], "transport_rule": TRANSPORT_RULE,
           "start_placement": fx["start_placement"], "eval_point0": xs0,
           "eval_point0_minus_P_over_h": nrm(sub(xs0, fx["lattice_point_P"])) / fx["h"],
           "start_solve_residual_over_h": fx.get("start_solve_residual_over_h"),
           "start_solve_iterations": fx.get("start_solve_iterations")}
    eref, de = epsilon_series(fx, X, v)
    out["deps_max"] = max(abs(e) for e in de)
    # transport diagnostic (README 10.3; not gated): mean radial velocity of the orbit (exact GC: r = R0) and the
    # value predicted for the declared transport rule X^{n+3/2} = X^{n+1/2} + dt V'(X^{n+1/2}) (tangent steps):
    # r_N^2 = r_0^2 + sum (v_par dt)^2  ->  <v_r> ~ v_par^2 dt / (2 R0)
    r = [math.hypot(x[0] - fx["axis"][0], x[1] - fx["axis"][1]) for x in X]
    N = len(rows) - 1
    out["vr_mean_over_vz"] = (r[-1] - r[0]) / (N * dt) / abs(oracle_vz_curv(fx, X[0], v[0]))
    rpred = math.sqrt(r[0] ** 2 + sum((v[n + 1] * dt) ** 2 for n in range(N)))
    out["vr_tangent_rule_over_vz"] = (rpred - r[0]) / (N * dt) / abs(oracle_vz_curv(fx, X[0], v[0]))
    return out


def eval_d_run(meta, rows, fx):
    dt = fx["dt"]
    X = [[r[COL["x"]], r[COL["y"]], r[COL["z"]]] for r in rows]
    v = [r[COL["vpar"]] for r in rows]
    Tm, tc = period_from_orbit(dt, X)
    if fx["group"] == "d1":
        Tref = bounce_period_axis(fx)
    else:
        Tref = bounce_period_adiabatic(fx, fx["x0"][0])[0]
    eref, de = epsilon_series(fx, X, v)
    nper = int(round(Tref / dt))
    out = {"T_ref": Tref, "T_measured": Tm, "eT": (Tm / Tref - 1.0) if Tm else None, "n_crossings": len(tc),
           "omega_b_dt": fx["omega_b"] * dt, "deps_max": max(abs(e) for e in de),
           "deps_first_period": max(abs(e) for e in de[:nper]), "deps_last_period": max(abs(e) for e in de[-nper:]),
           "mu_rel_max": max(abs(r[COL["mu"]] / rows[0][COL["mu"]] - 1.0) for r in rows),
           "max_r_over_L": max(math.hypot(x[0], x[1]) for x in X) / fx["L"]}
    out["eps_sup_leapfrog"] = leapfrog_eps_sup(fx)
    L = fx["L"]
    if fx["x0"][0] != 0.0:
        # flux-surface drift (diagnostic): psi = r^2 (1 + z^2/L^2) is constant along the exact GC meridional motion
        psi0 = fx["x0"][0] ** 2
        out["psi_drift_end"] = (X[-1][0] ** 2 + X[-1][1] ** 2) * (1.0 + (X[-1][2] / L) ** 2) / psi0 - 1.0
    per = [max(abs(e) for e in de[p * nper:(p + 1) * nper]) for p in range(len(de) // nper)]
    out["deps_per_period"] = per
    if fx["group"] == "d1":
        # discrete-map identity on the axis (README 12.4 D1-map) and axis confinement (D1-axis)
        w2 = fx["omega_b"] ** 2
        zm = fx["vpar0"] / fx["omega_b"]
        rv = rz = 0.0
        for n in range(len(rows) - 1):
            rv = max(rv, abs(v[n + 1] - v[n] + dt * w2 * X[n][2]) / (fx["omega_b"] * zm))
            rz = max(rz, abs(X[n + 1][2] - X[n][2] - dt * v[n + 1]) / zm)
        out.update(map_resid_v=rv, map_resid_z=rz, axis_dev_over_L=out["max_r_over_L"],
                   T_leapfrog=leapfrog_T(fx), T_over_Tleapfrog=Tm / leapfrog_T(fx) - 1.0 if Tm else None)
    return out


def replica_diag(fx, rows, nmax=None):
    """Non-gated diagnostic: max deviation of the measured orbit from the replica of the declared scheme."""
    n = len(rows) - 1 if nmax is None else min(nmax, len(rows) - 1)
    rep = replica_orbit(fx, n)
    dx = 0.0
    dv = 0.0
    for k in range(n + 1):
        X = [rows[k][COL["x"]], rows[k][COL["y"]], rows[k][COL["z"]]]
        dx = max(dx, nrm(sub(X, rep[k][1])) / fx["h"])
        dv = max(dv, abs(rows[k][COL["vpar"]] - rep[k][2]) / fx["vperp0"])
    return {"max_dX_over_h": dx, "max_dvpar_over_vperp0": dv, "steps_compared": n}


def cmd_evaluate(args):
    res = {"test": TEST_ID, "run": os.path.abspath(args.run), "status": "ERROR", "acceptance_constants": acceptance_constants()}
    try:
        meta, rows = read_run(args.run)
        res.update(case=meta.get("case"), level_index=meta.get("level_index"), unit_mode=meta.get("unit_mode"),
                   n_ranks=meta.get("n_ranks"), push_path=meta.get("push_path"))
        fx, f = fixture_from_meta(meta)
        res["fixture_deviation"] = integrity(meta, rows, fx, f)
        res["margin_cells"] = margins(fx, [[r[COL["x"]], r[COL["y"]], r[COL["z"]]] for r in rows])
        codes = sorted(set(int(r[COL["code"]]) for r in rows[1:]))
        counts = sorted(set(int(r[COL["count"]]) for r in rows))
        res["push_return_codes"] = codes
        res["marker_counts"] = counts
        lost = meta.get("driver_status") == "marker_lost" or counts != [1]
        if lost:
            # the expected orbit stays >= MARGIN_CELLS inside the domain (plan); a lost marker means the push
            # moved it far off the expected orbit (FAIL), unless the fixture margin itself was violated (ERROR)
            rep = replica_orbit(fx)
            if margins(fx, [r[1] for r in rep]) < MARGIN_CELLS:
                raise EvalError("fixture margin violated by the expected orbit")
            res["status"] = "FAIL"
            res["reason"] = "marker lost at step %s (expected orbit stays inside)" % meta.get("lost_step")
            write_json(args.out, res)
            return 0
        expected_codes = [-100] if meta.get("push_path") == "moveparticles" else [meta["code_motion_finished"]]
        if codes != expected_codes:
            res["status"] = "FAIL"
            res["reason"] = "push returned codes %s (expected %s)" % (codes, expected_codes)
            write_json(args.out, res)
            return 0
        if res["margin_cells"] < MARGIN_CELLS:
            raise EvalError("orbit came within %.2f cells of the domain boundary (fixture invalid)" % res["margin_cells"])
        g = fx["group"]
        if g in ("a", "b"):
            checks, metrics, extra = eval_ab(meta, rows, fx)
            res.update(checks=checks, metrics=metrics, extra=extra)
            res["status"] = "PASS" if all(c["pass"] for c in checks.values()) else "FAIL"
        else:
            if g == "c":
                res["metrics"] = eval_c_run(meta, rows, fx)
            else:
                res["metrics"] = eval_d_run(meta, rows, fx)
            # per-run status for the level runs: COMPLETE (the gates are evaluated by 'group' over the levels)
            res["status"] = "COMPLETE"
        res["replica_diagnostic"] = replica_diag(fx, rows, 400)
    except EvalError as e:
        res["status"] = "ERROR"
        res["error"] = str(e)
    write_json(args.out, res)
    print("evaluate %s: %s" % (args.run, res["status"]))
    return 0


# ==================================================================================================
# group gates over levels (README 12.3-12.5)
# ==================================================================================================
def cmd_group(args):
    res = {"test": TEST_ID, "group": args.group, "status": "ERROR", "acceptance_constants": acceptance_constants(), "levels": []}
    try:
        runs = []
        for d in args.runs:
            rp = os.path.join(d, "result.json")
            if not os.path.isfile(rp):
                raise EvalError("missing %s" % rp)
            with open(rp) as f:
                r = json.load(f)
            if r["status"] == "ERROR":
                raise EvalError("level run %s is ERROR: %s" % (d, r.get("error", r.get("reason"))))
            runs.append((d, r))
        runs.sort(key=lambda t: t[1]["level_index"])
        if any(r["status"] == "FAIL" for _, r in runs):
            res["status"] = "FAIL"
            res["reason"] = "a level run failed: " + "; ".join(r.get("reason", "") for _, r in runs if r["status"] == "FAIL")
            write_json(args.out, res)
            return 0
        units = set(r["unit_mode"] for _, r in runs)
        if len(units) != 1:
            raise EvalError("mixed unit modes")
        ncase = len(CASES[args.group]["levels"])
        if [r["level_index"] for _, r in runs] != list(range(ncase)):
            raise EvalError("levels %s != 0..%d" % ([r["level_index"] for _, r in runs], ncase - 1))
        checks = {}
        if args.group == "c":
            hr = [r["metrics"]["h_over_R0"] for _, r in runs]
            e0 = [abs(r["metrics"]["e0"]) for _, r in runs]
            om = [r["metrics"]["orbit_max"] for _, r in runs]
            fx0 = build_fixture("c", 0, runs[0][1]["unit_mode"])
            cl = abs(c_lead_curv(fx0))
            for i, (h, e) in enumerate(zip(hr, e0)):
                bnd = BOUND_FACTOR * cl * h * h
                checks["C1_step0_bound_L%d" % i] = {"value": e, "bound": bnd, "pass": e <= bnd}
                bo = BOUND_FACTOR * C_MAX_INCELL_FROZEN * h * h
                checks["C3_orbit_bound_L%d" % i] = {"value": om[i], "bound": bo, "pass": om[i] <= bo}
                lit = 2.0 * runs[i][1]["metrics"]["rho_over_R0"] ** 2 + bnd
                checks["C1_frozen_literal_L%d" % i] = {"value": e, "bound": lit, "pass": e <= lit, "gating": False}
            for i in range(len(e0) - 1):
                p = order(e0[i], e0[i + 1], hr[i] / hr[i + 1])
                checks["C2_order_L%d_L%d" % (i, i + 1)] = {"value": p, "min": ORDER_MIN, "pass": p >= ORDER_MIN}
            res["orbit_rms_orders"] = [order(runs[i][1]["metrics"]["orbit_rms"], runs[i + 1][1]["metrics"]["orbit_rms"],
                                             hr[i] / hr[i + 1]) for i in range(len(runs) - 1)]
        else:
            wdt = [r["metrics"]["omega_b_dt"] for _, r in runs]
            eT = [r["metrics"]["eT"] for _, r in runs]
            if any(x is None for x in eT):
                res["status"] = "FAIL"
                res["reason"] = "no bounce period measured at some level"
                write_json(args.out, res)
                return 0
            de = [r["metrics"]["deps_max"] for _, r in runs]
            for i, (w, e) in enumerate(zip(wdt, eT)):
                bde = BOUND_FACTOR * runs[i][1]["metrics"]["eps_sup_leapfrog"]
                if args.group == "d1":
                    bnd = BOUND_FACTOR * DT_COEFF_FROZEN * w * w
                    m = runs[i][1]["metrics"]
                    checks["D1_map_L%d" % i] = {"value": max(m["map_resid_v"], m["map_resid_z"]), "tolerance": TOL_EXACT,
                                                "pass": max(m["map_resid_v"], m["map_resid_z"]) <= TOL_EXACT}
                    checks["D1_axis_L%d" % i] = {"value": m["axis_dev_over_L"], "tolerance": TOL_EXACT,
                                                 "pass": m["axis_dev_over_L"] <= TOL_EXACT}
                else:
                    bnd = BOUND_FACTOR * DT_COEFF_FROZEN * w * w + D2_FLOOR_FROZEN
                checks["DT_bound_L%d" % i] = {"value": abs(e), "bound": bnd, "pass": abs(e) <= bnd}
                checks["DE_bound_L%d" % i] = {"value": de[i], "bound": bde, "pass": de[i] <= bde}
                m = runs[i][1]["metrics"]
                lim = EPS_GROWTH_FACTOR * m["deps_first_period"] + EPS_GROWTH_FLOOR
                checks["DE_bounded_L%d" % i] = {"value": m["deps_last_period"], "bound": lim, "pass": m["deps_last_period"] <= lim}
            for i in range(len(eT) - 1):
                p = order(abs(eT[i]), abs(eT[i + 1]), wdt[i] / wdt[i + 1])
                checks["DT_order_L%d_L%d" % (i, i + 1)] = {"value": p, "min": ORDER_MIN, "pass": p >= ORDER_MIN}
                pe = order(de[i], de[i + 1], wdt[i] / wdt[i + 1])
                checks["DE_order_L%d_L%d" % (i, i + 1)] = {"value": pe, "min": ORDER_MIN, "pass": pe >= ORDER_MIN}
        res["checks"] = checks
        res["levels"] = [{"run": d, "metrics": r["metrics"], "replica_diagnostic": r.get("replica_diagnostic")} for d, r in runs]
        res["unit_mode"] = runs[0][1]["unit_mode"]
        res["status"] = "PASS" if all(c["pass"] for c in checks.values() if c.get("gating", True)) else "FAIL"
    except EvalError as e:
        res["status"] = "ERROR"
        res["error"] = str(e)
    write_json(args.out, res)
    print("group %s: %s" % (args.group, res["status"]))
    return 0


# Frozen a-priori constants derived by 'plan' BEFORE the first AMPS run (README 11).  The values are the
# replica's numbers rounded UP (conservative); see README 11 for the derivation and plan.json.
C_MAX_INCELL_FROZEN = 0.51     # (c) worst in-cell |e|/(h/R0)^2 (replica: 0.500018 -> rounded up)
DT_COEFF_FROZEN = 1.0 / 24.0   # (d1, d2) leading |eT|/(omega_b dt)^2 of a second-order (leapfrog) bounce
D2_FLOOR_FROZEN = 1.0e-6       # (d2) dx allowance of |eT| at h = L/8 (replica lattice effect <= 1.6e-7, x5 rounded up)


def acceptance_constants():
    return {"TOL_EXACT": TOL_EXACT, "ORDER_MIN": ORDER_MIN, "BOUND_FACTOR": BOUND_FACTOR,
            "EPS_GROWTH_FACTOR": EPS_GROWTH_FACTOR, "EPS_GROWTH_FLOOR": EPS_GROWTH_FLOOR, "UNIT_TOL": UNIT_TOL,
            "CODATA_TOL": CODATA_TOL, "MARGIN_CELLS": MARGIN_CELLS, "C_MAX_INCELL_FROZEN": C_MAX_INCELL_FROZEN,
            "DT_COEFF_FROZEN": DT_COEFF_FROZEN, "D2_FLOOR_FROZEN": D2_FLOOR_FROZEN}


# ==================================================================================================
# cross comparison, manifest, summary
# ==================================================================================================
def cmd_cross(args):
    res = {"test": TEST_ID, "a": os.path.abspath(args.a), "b": os.path.abspath(args.b), "status": "ERROR"}
    try:
        ma, ra = read_run(args.a)
        mb, rb = read_run(args.b)
        if len(ra) != len(rb) or len(ra) == 0:
            raise EvalError("different trajectory lengths %d %d" % (len(ra), len(rb)))
        h = ma["h"]
        vs = ma["vperp0"]
        dx = max(max(abs(ra[k][COL[c]] - rb[k][COL[c]]) for c in ("x", "y", "z")) for k in range(len(ra))) / h
        dv = max(abs(ra[k][COL["vpar"]] - rb[k][COL["vpar"]]) for k in range(len(ra))) / vs
        bit = all(ra[k][2:14] == rb[k][2:14] for k in range(len(ra)))
        res.update(max_dX_over_h=dx, max_dvpar_over_vperp0=dv, bitwise_identical=bit, tolerance=TOL_EXACT,
                   status="PASS" if max(dx, dv) <= TOL_EXACT else "FAIL",
                   ranks_a=ma.get("n_ranks"), ranks_b=mb.get("n_ranks"), path_a=ma.get("push_path"), path_b=mb.get("push_path"),
                   ranks_visited_b=sorted(set(int(r[COL["rank"]]) for r in rb)))
    except EvalError as e:
        res["error"] = str(e)
    write_json(args.out, res)
    print("cross: %s" % res["status"])
    return 0


def cmd_buildstatus(args):
    """Overall GCV-04 status of one build (README 16): gated items and non-gated diagnostics."""
    cfg = args.dir
    gated = {}
    for c in ("a1", "a2", "a3", "b1", "b2"):
        gated["case_" + c] = os.path.join(cfg, "runs", "%s_L0_np1_direct" % c, "result.json")
    for g in ("c", "d1", "d2"):
        gated["group_" + g] = os.path.join(cfg, "groups", g + ".json")
    if not args.quick:
        for ck in ("a1_L0", "a3_L0", "b2_L0", "c_L1", "d2_L0"):
            gated["np1_vs_np4_" + ck] = os.path.join(cfg, "cross", ck + "_np1_vs_np4.json")
    diag = {}
    diag["c_original_start_UNGATED"] = os.path.join(cfg, "groups", "c_original_start.json")
    if not args.quick:
        for ck in ("a3_L0", "c_L1"):
            diag["dispatch_" + ck] = os.path.join(cfg, "cross", ck + "_direct_vs_moveparticles.json")
    out = {"test": TEST_ID, "build_dir": os.path.abspath(cfg), "quick": bool(args.quick), "gated": {}, "diagnostics": {}}
    for k, p in gated.items():
        if not os.path.isfile(p):
            out["gated"][k] = "ERROR (missing %s)" % os.path.relpath(p, cfg)
            continue
        with open(p) as f:
            out["gated"][k] = json.load(f).get("status", "ERROR")
    for k, p in diag.items():
        if k == "c_original_start_UNGATED" and os.path.isfile(p):
            with open(p) as f:
                d = json.load(f)
            out["diagnostics"][k] = {"status_under_frozen_thresholds": d.get("status"),
                                     "failing": [c for c, v in d.get("checks", {}).items() if not v["pass"] and v.get("gating", True)]}
        elif os.path.isfile(p):
            with open(p) as f:
                d = json.load(f)
            out["diagnostics"][k] = {"agreement": d.get("status"), "bitwise_identical": d.get("bitwise_identical"),
                                     "max_dX_over_h": d.get("max_dX_over_h")}
        else:
            out["diagnostics"][k] = "missing"
    st = [v.split()[0] for v in out["gated"].values()]
    counts = {}
    for v in st:
        counts[v] = counts.get(v, 0) + 1
    out["counts"] = counts
    out["status"] = "ERROR" if "ERROR" in st else ("FAIL" if "FAIL" in st else ("PASS" if all(v == "PASS" for v in st) else "ERROR"))
    if args.quick and out["status"] == "PASS":
        out["status"] = "PASS (quick: np 4 not run; not a record)"
    write_json(args.out, out)
    print("GCV-04 build status: %s %s" % (out["status"], counts))
    return 0


def cmd_startpoint(args):
    """Addendum A1: print the adapted start X^{1/2} of case c (code units of the build) for the driver's -x0."""
    fx = build_fixture("c", args.level, args.unit.upper(), start="adapted")
    if args.out:
        write_json(args.out, {"test": TEST_ID, "case": "c", "level_index": args.level, "unit_mode": args.unit.upper(),
                              "x0_adapted": fx["x0"], "lattice_point_P": fx["lattice_point_P"],
                              "iterations": fx["start_solve_iterations"], "residual_over_h": fx["start_solve_residual_over_h"],
                              "mu": fx["mu"], "transport_rule": TRANSPORT_RULE})
    print("%.17e %.17e %.17e" % tuple(fx["x0"]))
    return 0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_manifest(args):
    man = {"test": TEST_ID}
    for kv in args.kv:
        if "=" in kv:
            k, v = kv.split("=", 1)
            man[k] = v
    hashes = {}
    for pat in args.hash or []:
        for p in sorted(glob.glob(pat)):
            if os.path.isfile(p):
                hashes[p] = sha256(p)
    man["sha256"] = hashes
    write_json(args.out, man)
    return 0


def cmd_summary(args):
    out = {"test": TEST_ID, "root": os.path.abspath(args.root), "results": {}, "counts": {}}
    for p in sorted(glob.glob(os.path.join(args.root, "**", "result.json"), recursive=True)):
        with open(p) as f:
            r = json.load(f)
        key = os.path.relpath(p, args.root)
        out["results"][key] = r.get("status")
        out["counts"][r.get("status")] = out["counts"].get(r.get("status"), 0) + 1
    write_json(args.out, out)
    for k, v in out["results"].items():
        print("  %-60s %s" % (k, v))
    print("counts:", out["counts"])
    return 0


# ==================================================================================================
# Addendum A2 (2026-11-29): case s -- GC markers and an absorbing internal sphere (finding F26, Phase 1c)
#
#   README "Addendum A2" is the specification.  Production path exercised (build without _TARGET_):
#     PIC::GYROKINETIC::Mover_ECSIM_Implicit -> GCImplicitBodyContact (branch "no target", _CUDA_MODE_ off)
#       -> PIC::Mover::RegisteredInternalSphereInteraction(spec,ptr,xInit,xFinal,vFinal,dt,startNode,newNode)
#       -> the registered sphere's ParticleSphereInteraction (the driver's absorbing callback, which records
#          the point, velocity, time step, block and sphere it receives).
#   Oracle (independent of the production contact kernel src/pic/pic_sphere_contact.h, which is not used):
#     * the closed-form GC line in uniform B and static uniform E: v_par constant (E.b = 0), no polarization
#       (E^{n+theta} = E^n), V = v_par b + E x b/|B|, X^{k+1/2} = X^{1/2} + k dt V, X*_k = X^{1/2} + (k-1/2) dt V;
#     * case sdp (linear E, one step): the closed-form R1 points X* = X + (dt/2) V(X), X^{3/2} = X + dt V(X*);
#     * the analytic line-sphere entry point in the closest-approach form (validated against bisection);
#     * the declared contact rule (src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md section 18, header of
#       pic_sphere_contact.h, written from the text): per push the predictor path X^{n+1/2} -> X* is tested first,
#       then the step X^{n+1/2} -> X^{n+3/2}; a segment that starts outside (or on) the sphere contacts it at its
#       first entry point; a segment that starts inside contacts it only if it ends inside.
#   Units: code units of the build (NORM or SI); all lengths of the checks are reported in units of h.
# ==================================================================================================
SPHERE_TOL_CONTACT = 1.0e-10   # S3: |x_callback - x_entry| / h
SPHERE_TOL_TRAJ = 1.0e-10      # S6: max over the rows before the event of |X^{k+1/2} - X_closed(k)| / h
SPHERE_TOL_CB_V = 1.0e-10      # S4: |v_callback - V_stage| / |V_stage|
SPHERE_DECIDE = 10.0           # support rule: every a-priori bound <= threshold/10, every decision margin >= 10 x bound
SPHERE_CV = 1000.0             # a-priori bound of the relative round-off of one production transport velocity [EPS]
EPS = 2.0 ** -52               # machine epsilon of IEEE double
TOL_FIELD_READBACK = 1.0e-13   # I7, as in cases a and b

# Dimensionless fixture (units: h for lengths; v_perp0 for velocities; Omega0 for rates).  Every case s uses
# uniform B = B0 (1,2,2)/3 and E = E0 (2,1,-2)/3 (E.b = 0) with v_E = E0/B0 = 0.12 v_perp0, v_par0 = 0.16 v_perp0,
# |V| = 0.2 v_perp0, Omega0 dt = 10, h = rho0, so that one step moves the marker by ell = |V| dt = 2 h along
# u = V/|V| = (10,2,11)/15.  The sphere has centre (0.37,-0.21,0.13) h (it straddles the 8 blocks) and radius h.
SPHERE_COMMON = dict(b=B_OBL, e_perp=E1_OBL, vE=0.12, vpar0=0.16, Omega_dt=10.0, h_rho=1.0, lo_h=(-8.0, -8.0, -8.0))
SPHERE_C_H = (0.37, -0.21, 0.13)
SPHERE_R_H = 1.0
SPHERE_SHEAR_DIR = (10.0, 2.0, 11.0)   # g of case sdp (normalized by both programs): the direction of V(X^{1/2})

# Geometric design (units of h; phi: angle of the impact vector in the (n1, n2) plane perpendicular to u, see
# sphere_unit_geometry).  'expect' is the event under the declared rule: (push index k, stage).
SPHERE_DESIGN = {
    # (a) chord: step 3 enters at s = 0.55 and leaves at s = 0.95 of the step; X* (s = 0.5) and the end are outside
    "sa": dict(kind="chord", k=3, s_in=0.55, half_chord=0.4, phi_deg=30.0, nsteps=5, expect=(3, "step")),
    # (b) end inside: step 3 enters at s = 0.65 with impact parameter 0.6 R; X* outside, the end 0.37 R deep
    "sb": dict(kind="chord", k=3, s_in=0.65, half_chord=0.8, phi_deg=110.0, nsteps=5, expect=(3, "step")),
    # (c) near miss: the line passes 1e-10 h outside the sphere at s = 0.25 of step 3 (inside both segments)
    "sc": dict(kind="miss", k=3, s_c=0.25, miss=1.0e-10, phi_deg=200.0, nsteps=5, expect=None),
    # (d) the predictor X* of step 3 is inside (entry at s = 0.30, exit 0.80), both end points outside
    "sd": dict(kind="chord", k=3, s_in=0.30, half_chord=0.5, phi_deg=290.0, nsteps=5, expect=(3, "predictor")),
    # (d') sheared E: the predictor path of step 1 enters the sphere and X* is inside, but the R1 step
    #      X^{1/2} + dt V(X*) turns by ~17 deg away from the centre and misses it by ~0.14 h
    "sdp": dict(kind="predictor_only", s_c=0.55, d=0.85, kappa_Omega=0.1, nsteps=1, expect=(1, "predictor")),
    # (e) outward from 1e-10 h above the surface, radially
    "se1": dict(kind="outward", above=1.0e-10, cos_out=1.0, nsteps=3, expect=None),
    # (e') outward from the surface itself (|X - c| = R to round-off, either side), 60 deg from the normal
    "se2": dict(kind="outward", above=0.0, cos_out=0.5, nsteps=3, expect=None),
}

# Frozen case table of case s (identical to the s rows of CaseTable/SphereCaseTable in main.cpp; I3).  x0_h are
# the design starts (sphere_design_x0), printed with 17 significant digits; sphere-validate checks them (VS2).
SPHERE_CASES = {
    "sa": dict(field="uniform", nsteps=5, kappa_Omega=0.0, expect=(3, "step"),
               x0_h=(-2.72658648922981683e+00, -1.53139117726622409e+00, -4.31466843210630646e+00)),
    "sb": dict(field="uniform", nsteps=5, kappa_Omega=0.0, expect=(3, "step"),
               x0_h=(-3.38919364701743486e+00, -6.43863528913777294e-01, -4.69184877018164226e+00)),
    "sc": dict(field="uniform", nsteps=5, kappa_Omega=0.0, expect=None,
               x0_h=(-3.17124430253320533e+00, -4.69602682987376729e-02, -2.81669422164276906e+00)),
    "sd": dict(field="uniform", nsteps=5, kappa_Omega=0.0, expect=(3, "predictor"),
               x0_h=(-3.47379907665757326e+00, -1.43771748432741364e+00, -3.10696129679722022e+00)),
    "sdp": dict(field="uniform_B_linear_E", nsteps=1, kappa_Omega=0.1, expect=(1, "predictor"),
                x0_h=(-7.99999999999997380e-02, -1.15000000000000013e+00, -7.89999999999999925e-01)),
    "se1": dict(field="uniform", nsteps=3, kappa_Omega=0.0, expect=None,
                x0_h=(1.03666666673333330e+00, -7.66666666533332986e-02, 8.63333333406666736e-01)),
    "se2": dict(field="uniform", nsteps=3, kappa_Omega=0.0, expect=None,
                x0_h=(1.28068360252295910e+00, 1.45341801261479636e-01, -8.06836025229590303e-02)),
}
SPHERE_RUNS = ("sa", "sb", "sc", "sd", "sdp", "se1", "se2")


def sphere_unit_geometry():
    """Dimensionless line geometry of case s: b, e1, e_hat = e1 x b, u = V/|V|, ell = |V| dt / h, and the unit
    vectors n1 = (0.8 e_hat - 0.6 b) (perpendicular to u in the (b, e_hat) plane; the turning direction of sdp)
    and n2 = u x n1."""
    cm = SPHERE_COMMON
    b = unit(cm["b"])
    e1 = unit(cm["e_perp"])
    eh = cross(e1, b)
    Vn = add(scl(cm["vpar0"], b), scl(cm["vE"], eh))      # V / v_perp0
    ell = nrm(Vn) * cm["Omega_dt"] / cm["h_rho"]           # |V| dt / h  (rho0 = v_perp0/Omega0)
    u = unit(Vn)
    n1 = unit(sub(scl(0.8, eh), scl(0.6, b)))
    n2 = cross(u, n1)
    return dict(b=b, e1=e1, eh=eh, u=u, ell=ell, n1=n1, n2=n2)


def sphere_design_x0(case):
    """The start X^{1/2} of a case s in units of h, from its geometric design (README addendum A2, A2.5)."""
    g = sphere_unit_geometry()
    ds = SPHERE_DESIGN[case]
    c = list(SPHERE_C_H)
    R = SPHERE_R_H
    u, ell, n1, n2 = g["u"], g["ell"], g["n1"], g["n2"]
    if ds["kind"] in ("chord", "miss"):
        phi = math.radians(ds["phi_deg"])
        w = add(scl(math.cos(phi), n1), scl(math.sin(phi), n2))
        if ds["kind"] == "chord":
            d = math.sqrt(R * R - ds["half_chord"] ** 2)
            tau_c = (ds["k"] - 1) + ds["s_in"] + ds["half_chord"] / ell
        else:
            d = R + ds["miss"]
            tau_c = (ds["k"] - 1) + ds["s_c"]
        return sub(add(c, scl(d, w)), scl(tau_c * ell, u))
    if ds["kind"] == "predictor_only":
        return sub(add(c, scl(ds["d"], n1)), scl(ds["s_c"] * ell, u))
    if ds["kind"] == "outward":
        sn = math.sqrt(max(0.0, 1.0 - ds["cos_out"] ** 2))
        nh = add(scl(ds["cos_out"], u), scl(sn, n2))
        return add(c, scl(R + ds["above"], nh))
    raise ValueError(ds["kind"])


def sphere_fixture(case, unit_mode, q_si=-E_AMPS, m_si=ME_AMPS):
    """Fixture of one case-s run in code units (the derivation of the driver main.cpp, BuildFixture)."""
    sc = SPHERE_CASES[case]
    cm = SPHERE_COMMON
    f = SI_FACTORS if unit_mode == "SI" else norm_factors(*NORM_SCALES)
    q = q_si * f["Si2NoQ"]
    m = m_si * f["Si2NoM"]
    B0 = B_REF_SI * f["Si2NoB"]
    vperp0 = VPERP0_SI * f["Si2NoV"]
    Omega0 = abs(q) * B0 / m
    rho0 = vperp0 / Omega0
    h = cm["h_rho"] * rho0
    dt = cm["Omega_dt"] / Omega0
    b = unit(cm["b"])
    e1 = unit(cm["e_perp"])
    E0 = cm["vE"] * vperp0 * B0                 # |E_perp| = v_E B0
    fx = {"case": case, "level_index": 0, "unit_mode": unit_mode, "group": "s", "field": sc["field"], "q": q, "m": m,
          "B0": B0, "vperp0": vperp0, "Omega0": Omega0, "rho0": rho0, "h": h, "dt": dt, "b": b, "e1": e1,
          "Bvec": scl(B0, b), "E": scl(E0, e1), "Epar": 0.0, "nsteps": sc["nsteps"], "vpar0": cm["vpar0"] * vperp0,
          "Eshear": B0 * sc["kappa_Omega"] * Omega0, "g": unit(SPHERE_SHEAR_DIR), "theta": 0.5}
    fx["lo"] = [cm["lo_h"][d] * h for d in range(3)]
    fx["hi"] = [fx["lo"][d] + N_CELLS * h for d in range(3)]
    fx["x0"] = [sc["x0_h"][d] * h for d in range(3)]
    fx["c"] = [SPHERE_C_H[d] * h for d in range(3)]
    fx["R"] = SPHERE_R_H * h
    fx["Bref"] = B0 * nrm(b)
    fx["mu"] = m * vperp0 * vperp0 / (2.0 * fx["Bref"])
    return fx


def sphere_E(fx, x):
    """Analytic E (code units): E0 e1 (+ Eshear (g.(x - X^{1/2})) e1 for the linear-E case sdp)."""
    E = list(fx["E"])
    if fx["field"] == "uniform_B_linear_E":
        s = fx["Eshear"] * dot(fx["g"], sub(x, fx["x0"]))
        E = add(E, scl(s, fx["e1"]))
    return E


def sphere_V(fx, x):
    """First-order GC velocity in the uniform B with static E perpendicular to b: v_par0 b + E x b / B0 (v_par is
    constant because E.b = 0; the polarization drift vanishes because E^{n+theta} = E^n)."""
    return add(scl(fx["vpar0"], fx["b"]), scl(1.0 / fx["B0"], cross(sphere_E(fx, x), fx["b"])))


def sphere_orbit(fx):
    """Closed-form positions X[j] = X^{j+1/2} (j = 0..n), predictor points P[j] (j = 1..n) and the stage velocities
    VS[j] = (V'(X[j-1]), V_t(P[j])) of the declared R1 transport."""
    x0, dt, n = fx["x0"], fx["dt"], fx["nsteps"]
    X, P, VS = [list(x0)], [None], [None]
    if fx["field"] == "uniform":
        V = sphere_V(fx, x0)
        for j in range(1, n + 1):
            X.append(add(x0, scl(j * dt, V)))
            P.append(add(x0, scl((j - 0.5) * dt, V)))
            VS.append((V, V))
    else:
        for j in range(1, n + 1):
            A = X[-1]
            Vp = sphere_V(fx, A)
            Ps = add(A, scl(0.5 * dt, Vp))
            Vt = sphere_V(fx, Ps)
            X.append(add(A, scl(dt, Vt)))
            P.append(Ps)
            VS.append((Vp, Vt))
    return X, P, VS


def sphere_segment(A, B, c, R):
    """Classification of the straight segment A -> B against the sphere |x - c| = R by the declared rule, with the
    analytic entry point in the closest-approach form:
      s_c = -(A-c).(B-A)/|B-A|^2, d_perp = |A - c + s_c (B-A)|, s_in = s_c - sqrt(R^2 - d_perp^2)/|B-A| ."""
    d = sub(B, A)
    L2 = dot(d, d)
    L = math.sqrt(L2)
    p = sub(A, c)
    out = {"L": L, "r_start": nrm(p) - R, "r_end": nrm(sub(B, c)) - R, "p_norm": nrm(p), "pd": dot(p, d)}
    s_c = -dot(p, d) / L2 if L2 > 0.0 else 0.0
    dperp = nrm(add(p, scl(s_c, d)))
    s_cl = min(max(s_c, 0.0), 1.0)
    out.update(s_c=s_c, dperp=dperp, r_min=nrm(add(p, scl(s_cl, d))) - R)
    kind = "None"
    if out["r_start"] >= 0.0 and L2 > 0.0 and dperp < R:
        half = math.sqrt(R * R - dperp * dperp) / L
        s_in = s_c - half
        if 0.0 <= s_in <= 1.0:
            kind = "Entry"
            out.update(s_in=s_in, s_out=s_c + half, x=add(A, scl(s_in, d)), cos_psi=math.sqrt(R * R - dperp * dperp) / R,
                       half_chord=half * L)
    if kind == "None" and out["r_end"] < 0.0:
        kind = "EndInside"
        q = sub(B, c)
        out.update(s_in=1.0, x=add(c, scl(R / nrm(q), q)))
    out["kind"] = kind
    return out




def sphere_decision_margin(seg, R):
    """Length by which the segment ends may move without changing its classification (README A2.11):
      Entry     : min(R - d_perp, (1 - s_in) L cos(psi), r_start)   (the line keeps hitting the sphere, the entry
                  stays inside the segment, the start stays outside);
      EndInside : -r_end;
      None      : max(r_min if the start is outside, min(p.d/(L + 2|p|), r_end) if the segment moves outward (p.d > 0));
                  the second form is the outward rule, which also decides a start on the surface."""
    if seg["kind"] == "Entry":
        return min(R - seg["dperp"], (1.0 - seg["s_in"]) * seg["L"] * seg["cos_psi"], seg["r_start"])
    if seg["kind"] == "EndInside":
        return -seg["r_end"]
    m = -float("inf")
    if seg["r_start"] >= 0.0:
        m = seg["r_min"]
    if seg["pd"] > 0.0:
        m = max(m, min(seg["pd"] / (seg["L"] + 2.0 * seg["p_norm"]), seg["r_end"]))
    return m


def sphere_plan_fixture(fx):
    """A-priori analysis of one case-s fixture (README A2.11): the expected event under the declared rule, every
    decision with its margin and bound, the contact/trajectory/velocity bounds, the domain margin, and the outcome
    the pre-Phase-1c rule (end point only, radial projection) would give.  Lengths in units of h."""
    h = fx["h"]
    X, P, VS = sphere_orbit(fx)
    Xh = [scl(1.0 / h, x) for x in X]
    Ph = [None] + [scl(1.0 / h, p) for p in P[1:]]
    ch = scl(1.0 / h, fx["c"])
    Rh = fx["R"] / h
    n = fx["nsteps"]
    pts = Xh + Ph[1:]
    Xm = max(max(abs(v) for v in x) for x in pts)
    ell = max(max(nrm(v[0]), nrm(v[1])) for v in VS[1:]) * fx["dt"] / h
    # per-step position bound: the production velocity (relative round-off <= SPHERE_CV EPS, which also covers the
    # trilinear-interpolation round-off of the linear E of sdp), the product dt V and the addition X + dt V, plus the
    # oracle's own evaluation of x0 + j dt V; units of h
    b_step = (SPHERE_CV * ell + 2.0 * math.sqrt(3.0) * (Xm + ell)) * EPS

    def b_line(j):
        return j * b_step + 2.0 * math.sqrt(3.0) * (Xm + j * ell) * EPS

    decisions = []
    event = None
    for j in range(1, n + 1):
        for stage, B, iv in (("predictor", Ph[j], 0), ("step", Xh[j], 1)):
            seg = sphere_segment(Xh[j - 1], B, ch, Rh)
            m = sphere_decision_margin(seg, Rh)
            decisions.append({"step": j, "stage": stage, "kind": seg["kind"], "margin_h": m, "bound_h": b_line(j),
                              "decidable": m >= SPHERE_DECIDE * b_line(j)})
            if seg["kind"] != "None":
                event = {"step": j, "stage": stage, "kind": seg["kind"], "x_entry_h": seg["x"], "s_in": seg["s_in"],
                         "cos_psi": seg.get("cos_psi"), "A_h": Xh[j - 1], "B_h": B, "V_stage": VS[j][iv],
                         "p_norm_h": seg["p_norm"]}
                break
        if event is not None:
            break
    # bounds of the gated measurements
    k_last = (event["step"] - 1) if event is not None else n
    bounds = {"B_step_h": b_step, "B_traj_h": b_line(max(k_last, 0)), "B_cb_v_rel": (SPHERE_CV + 8.0) * EPS}
    if event is not None:
        cs = event["cos_psi"] if event["cos_psi"] else 1.0
        cinf = max(abs(v) for v in ch)
        bounds["B_line_event_h"] = b_line(event["step"])
        bounds["B_contact_h"] = (2.0 * b_line(event["step"]) / cs +
                                 EPS * (16.0 * (event["p_norm_h"] ** 2 + Rh * Rh) / (Rh * cs) + 8.0 * (Rh + cinf)))
    # domain margin (I6) of the expected line over all n steps (the marker continues if it is not absorbed)
    mcell = float("inf")
    for x in pts:
        for d in range(3):
            mcell = min(mcell, x[d] - fx["lo"][d] / h, fx["hi"][d] / h - x[d])
    # the pre-Phase-1c rule (end point of the step only, radial projection): discrimination diagnostics (VS4)
    pre = None
    for j in range(1, n + 1):
        q = sub(Xh[j], ch)
        if nrm(q) < Rh:
            pre = {"step": j, "x_h": add(ch, scl(Rh / nrm(q), q))}
            break
    min_end_margin = min(nrm(sub(Xh[j], ch)) - Rh for j in range(1, (event["step"] if event else n) + 1))
    checks = {
        "decisions": all(d["decidable"] for d in decisions),
        "traj_bound": bounds["B_traj_h"] <= SPHERE_TOL_TRAJ / SPHERE_DECIDE,
        "cb_v_bound": bounds["B_cb_v_rel"] <= SPHERE_TOL_CB_V / SPHERE_DECIDE,
        "contact_bound": (event is None) or (bounds["B_contact_h"] <= SPHERE_TOL_CONTACT / SPHERE_DECIDE),
        "domain_margin": mcell >= MARGIN_CELLS,
    }
    return {"event": event, "decisions": decisions, "bounds": bounds, "domain_margin_cells": mcell, "Xm_h": Xm,
            "step_length_h": ell, "pre1c_rule_event": pre, "min_end_point_margin_h_up_to_event": min_end_margin,
            "orbit_h": Xh, "predictors_h": Ph[1:], "decidability_checks": checks, "decidable": all(checks.values())}


def sphere_acceptance_constants():
    return {"SPHERE_TOL_CONTACT": SPHERE_TOL_CONTACT, "SPHERE_TOL_TRAJ": SPHERE_TOL_TRAJ, "SPHERE_TOL_CB_V": SPHERE_TOL_CB_V,
            "SPHERE_DECIDE": SPHERE_DECIDE, "SPHERE_CV": SPHERE_CV, "EPS": EPS, "TOL_FIELD_READBACK": TOL_FIELD_READBACK,
            "UNIT_TOL": UNIT_TOL, "CODATA_TOL": CODATA_TOL, "MARGIN_CELLS": MARGIN_CELLS}


def bisect_entry(A, B, c, R, s_hi, it=200):
    """Independent root of f(s) = |A + s (B-A) - c|^2 - R^2 on [0, s_hi] (f(0) >= 0 > f(s_hi)) by bisection."""
    d = sub(B, A)

    def f(s):
        y = sub(add(A, scl(s, d)), c)
        return dot(y, y) - R * R

    lo, hi = 0.0, s_hi
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if f(mid) >= 0.0:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    return s, add(A, scl(s, d))


def sphere_dimensionless_fixture(case):
    """The case-s fixture in units of (h, v_perp0, Omega0): used by sphere-validate (unit-system independent)."""
    sc = SPHERE_CASES[case]
    cm = SPHERE_COMMON
    b = unit(cm["b"])
    e1 = unit(cm["e_perp"])
    fx = {"case": case, "group": "s", "field": sc["field"], "h": 1.0, "dt": cm["Omega_dt"] / cm["h_rho"],
          "B0": 1.0, "b": b, "e1": e1, "E": scl(cm["vE"], e1), "vpar0": cm["vpar0"], "nsteps": sc["nsteps"],
          "Eshear": sc["kappa_Omega"], "g": unit(SPHERE_SHEAR_DIR), "c": list(SPHERE_C_H), "R": SPHERE_R_H,
          "x0": list(sc["x0_h"]), "lo": list(cm["lo_h"]), "hi": [cm["lo_h"][d] + N_CELLS for d in range(3)]}
    return fx


def cmd_sphere_validate(args):
    """Independent validation of the case-s oracle (README A2.6.3)."""
    res = {"test": TEST_ID, "addendum": "A2", "what": "validation of the case-s oracle (README A2.6.3)", "checks": {}}
    ck = res["checks"]
    g = sphere_unit_geometry()
    # VS0: the dimensionless line geometry: ell = 2, u = (10,2,11)/15, n1, n2 orthonormal to u
    dev = max(abs(g["ell"] - 2.0), nrm(sub(g["u"], unit(SPHERE_SHEAR_DIR))), abs(dot(g["u"], g["n1"])),
              abs(dot(g["u"], g["n2"])), abs(dot(g["n1"], g["n2"])), abs(nrm(g["n1"]) - 1.0), abs(nrm(g["n2"]) - 1.0))
    ck["VS0_line_geometry"] = {"max_dev": dev, "tolerance": 1.0e-14, "pass": dev <= 1.0e-14}
    vs1, vs2, vs3, vs5 = {}, {}, {}, {}
    vs4 = {}
    for case in SPHERE_RUNS:
        # VS2: frozen literal start = design start
        xd = sphere_design_x0(case)
        vs2[case] = nrm(sub(xd, list(SPHERE_CASES[case]["x0_h"])))
        fx = sphere_dimensionless_fixture(case)
        pl = sphere_plan_fixture(fx)
        ev = pl["event"]
        exp = SPHERE_CASES[case]["expect"]
        # VS3: the declared-rule classification of the design gives the frozen expected event
        got = None if ev is None else (ev["step"], ev["stage"])
        vs3[case] = {"expected": exp, "classified": got, "pass": (None if exp is None else tuple(exp)) == got,
                     "decidable": pl["decidable"]}
        if ev is not None:
            # VS1: closest-approach entry point vs bisection of |x(s) - c|^2 = R^2
            seg = sphere_segment(ev["A_h"], ev["B_h"], fx["c"], fx["R"])
            sb_, xb = bisect_entry(ev["A_h"], ev["B_h"], fx["c"], fx["R"], seg["s_c"])
            vs1[case] = nrm(sub(xb, ev["x_entry_h"]))
            # VS5: the entry point is on the sphere
            vs5[case] = abs(nrm(sub(ev["x_entry_h"], fx["c"])) - fx["R"])
            # VS4: discrimination power of the case against the pre-Phase-1c rule (end point only, radial projection)
            pre = pl["pre1c_rule_event"]
            if pre is None or pre["step"] != ev["step"]:
                vs4[case] = {"pre1c_rule": "no contact at the expected step (end points outside by >= %.3g h)" %
                             pl["min_end_point_margin_h_up_to_event"],
                             "margin_h": pl["min_end_point_margin_h_up_to_event"],
                             "pass": pl["min_end_point_margin_h_up_to_event"] >= SPHERE_DECIDE * pl["bounds"]["B_line_event_h"]}
            else:
                dproj = nrm(sub(pre["x_h"], ev["x_entry_h"]))
                vs4[case] = {"pre1c_rule": "contact at the expected step at the radial projection of the end point",
                             "projection_minus_entry_h": dproj, "pass": dproj >= 1.0e6 * SPHERE_TOL_CONTACT}
        if case == "sdp":
            # VS6: the sdp step X^{1/2} -> X^{1/2} + dt V_t(X*) misses the sphere; X* is inside
            X, P, VS = sphere_orbit(fx)
            full = sphere_segment(X[0], X[1], fx["c"], fx["R"])
            star_depth = fx["R"] - nrm(sub(P[1], fx["c"]))
            turn = math.degrees(math.acos(max(-1.0, min(1.0, dot(unit(VS[1][0]), unit(VS[1][1]))))))
            ck["VS6_sdp_full_step_misses"] = {"full_step_kind": full["kind"], "full_step_r_min_h": full["r_min"],
                                              "X_star_depth_h": star_depth, "turn_deg": turn,
                                              "pass": full["kind"] == "None" and full["r_min"] >= 0.05 and star_depth > 0.05}
    ck["VS1_entry_vs_bisection"] = {"dev_h": vs1, "tolerance": 1.0e-13, "pass": all(v <= 1.0e-13 for v in vs1.values())}
    ck["VS2_frozen_start_vs_design"] = {"dev_h": vs2, "tolerance": 1.0e-15, "pass": all(v <= 1.0e-15 for v in vs2.values())}
    ck["VS3_design_classification"] = {"cases": vs3, "pass": all(v["pass"] and v["decidable"] for v in vs3.values())}
    ck["VS4_discrimination_vs_pre1c_rule"] = {"cases": vs4, "pass": all(v["pass"] for v in vs4.values())}
    ck["VS5_entry_on_sphere"] = {"dev_h": vs5, "tolerance": 1.0e-14, "pass": all(v <= 1.0e-14 for v in vs5.values())}
    res["status"] = "PASS" if all(v["pass"] for v in ck.values()) else "FAIL"
    write_json(args.out, res)
    print("sphere-validate: %s" % res["status"])
    for k, v in ck.items():
        print("  %-36s %s" % (k, "PASS" if v["pass"] else "FAIL"))
    return 0


def cmd_sphere_design(args):
    """Print the design starts x0_h (units of h) of case s with 17 significant digits (the frozen literals)."""
    for case in SPHERE_RUNS:
        x = sphere_design_x0(case)
        print("%-4s %.17e %.17e %.17e" % (case, x[0], x[1], x[2]))
    return 0


def cmd_sphere_plan(args):
    out = {"test": TEST_ID, "addendum": "A2", "what": "a-priori plan of case s (README A2.11)",
           "acceptance_constants": sphere_acceptance_constants(), "runs": {}}
    for unit_mode in ("NORM", "SI"):
        for case in SPHERE_RUNS:
            fx = sphere_fixture(case, unit_mode)
            pl = sphere_plan_fixture(fx)
            ev = pl["event"]
            rec = {"unit_mode": unit_mode, "case": case, "h": fx["h"], "dt": fx["dt"], "Omega0_dt": fx["Omega0"] * fx["dt"],
                   "nsteps": fx["nsteps"], "expected_event": None if ev is None else {"step": ev["step"], "stage": ev["stage"],
                   "kind": ev["kind"], "x_entry_h": ev["x_entry_h"], "cos_psi": ev["cos_psi"]},
                   "frozen_expect": SPHERE_CASES[case]["expect"], "decisions": pl["decisions"], "bounds": pl["bounds"],
                   "domain_margin_cells": pl["domain_margin_cells"], "pre1c_rule_event": pl["pre1c_rule_event"],
                   "decidability_checks": pl["decidability_checks"], "decidable": pl["decidable"],
                   "min_decision_margin_over_bound": min(d["margin_h"] / d["bound_h"] for d in pl["decisions"])}
            out["runs"]["%s_%s" % (unit_mode, case)] = rec
    write_json(args.out, out)
    for k, r in out["runs"].items():
        ev = r["expected_event"]
        print("  %-9s event=%-16s decidable=%s margin/bound>=%.3g B_contact=%s domain=%.2f" % (
            k, "none" if ev is None else "%d/%s" % (ev["step"], ev["stage"]), r["decidable"],
            r["min_decision_margin_over_bound"], "%.3g" % r["bounds"]["B_contact_h"] if "B_contact_h" in r["bounds"] else "-",
            r["domain_margin_cells"]))
    return 0


def sphere_integrity(meta, sph, rows, fx, f):
    """I1-I7 of case s (README A2.12.0).  Raises EvalError on an integrity failure; returns the deviations."""
    errs = []
    devs = {}
    if meta.get("test") != TEST_ID or sph.get("test") != TEST_ID:
        errs.append("meta.test/sphere.test != GCV-04")
    if meta.get("driver_status") not in ("complete", "absorbed", "marker_lost"):
        errs.append("driver_status=%s" % meta.get("driver_status"))
    # I3: fixture = frozen table evaluated with the reported q, m
    devs["q"] = check_close("q", meta["q"], fx["q"], UNIT_TOL, errs)
    devs["m"] = check_close("m", meta["m"], fx["m"], UNIT_TOL, errs)
    for key in ("B0", "h", "dt", "mu", "vpar0", "vperp0"):
        devs[key] = check_close(key, meta[key], fx[key], UNIT_TOL, errs)
    for key in ("lo", "hi", "x0", "E", "b"):
        devs[key] = check_close(key, meta[key], fx[key], UNIT_TOL, errs)
    devs["sphere_center"] = check_close("sphere_center", sph["sphere_center"], fx["c"], UNIT_TOL, errs)
    devs["sphere_radius"] = check_close("sphere_radius", sph["sphere_radius"], fx["R"], UNIT_TOL, errs)
    devs["e1"] = check_close("e1", sph["e1"], fx["e1"], UNIT_TOL, errs)
    devs["g"] = check_close("g", sph["g"], fx["g"], UNIT_TOL, errs)
    if fx["Eshear"] == 0.0:
        if sph["Eshear"] != 0.0:
            errs.append("Eshear must be zero")
    else:
        devs["Eshear"] = check_close("Eshear", sph["Eshear"], fx["Eshear"], UNIT_TOL, errs)
    if meta["field"] != fx["field"]:
        errs.append("field %s != %s" % (meta["field"], fx["field"]))
    if meta["nsteps"] != fx["nsteps"]:
        errs.append("nsteps %d != %d" % (meta["nsteps"], fx["nsteps"]))
    if abs(meta["theta"] - 0.5) > 0.0:
        errs.append("theta != 0.5")
    if meta["dtTotal"] != meta["dt"]:
        errs.append("ECSIM::dtTotal != dt")
    # I4, I5
    for key, val in f.items():
        devs["factor_" + key] = check_close(key, meta["factors"][key], val, UNIT_TOL, errs)
    if abs(abs(meta["q_SI"]) / E_CODATA2018 - 1.0) > CODATA_TOL or abs(meta["m_SI"] / ME_CODATA2018 - 1.0) > CODATA_TOL:
        errs.append("species q/m differ from CODATA 2018 by more than %.0e" % CODATA_TOL)
    if meta["q_SI"] >= 0.0:
        errs.append("electron charge must be negative")
    # I2: rows
    n = meta["nsteps"]
    if meta.get("driver_status") == "complete" and len(rows) != n + 1:
        errs.append("traj rows %d != nsteps+1" % len(rows))
    if meta.get("driver_status") in ("absorbed", "marker_lost") and len(rows) != meta.get("lost_step", -1) + 1:
        errs.append("traj rows %d != lost_step+1" % len(rows))
    for r in rows:
        if not all(finite(x) for x in r):
            errs.append("non-finite value in traj row %d" % int(r[0]))
            break
        if int(r[COL["count"]]) not in (0, 1):
            errs.append("marker count %d in row %d" % (int(r[COL["count"]]), int(r[0])))
            break
    if not meta.get("geometry_ok", False):
        errs.append("geometry check failed in the driver")
    if not sph.get("sphere_registered", False) or sph.get("n_internal_boundaries") != 1:
        errs.append("the sphere is not the only registered internal boundary")
    # I7: field read-back at x0 (meta) and at the sphere centre (sphere.json), production accessors
    Bs = fx["B0"]
    devs["I7_B_readback_x0"] = nrm(sub(meta["field_check_B_interp"], fx["Bvec"])) / Bs
    gi = meta["field_check_gradB_interp"]
    devs["I7_gradB_readback_x0_over_B_per_h"] = max(abs(gi[i][j]) for i in range(3) for j in range(3)) / (Bs / fx["h"])
    Ex0 = sphere_E(fx, meta["x0"])
    devs["I7_E_readback_x0"] = nrm(sub(meta["field_check_E_interp"], Ex0)) / nrm(Ex0)
    Ec = sphere_E(fx, sph["sphere_center"])
    devs["I7_B_readback_c"] = nrm(sub(sph["field_check_center_B_interp"], fx["Bvec"])) / Bs
    devs["I7_E_readback_c"] = nrm(sub(sph["field_check_center_E_interp"], Ec)) / max(nrm(Ec), nrm(Ex0))
    for key in ("I7_B_readback_x0", "I7_E_readback_x0", "I7_B_readback_c", "I7_E_readback_c"):
        if not (devs[key] <= TOL_FIELD_READBACK):
            errs.append("%s = %.3e > %.0e" % (key, devs[key], TOL_FIELD_READBACK))
    if not (devs["I7_gradB_readback_x0_over_B_per_h"] <= 1.0e-12):
        errs.append("gradB read-back %.3e > 1e-12" % devs["I7_gradB_readback_x0_over_B_per_h"])
    if errs:
        raise EvalError("; ".join(errs))
    return devs


def cmd_sphere_evaluate(args):
    """One case-s run -> result.json (README A2.10, A2.12)."""
    res = {"test": TEST_ID, "addendum": "A2", "run": os.path.abspath(args.run), "status": "ERROR",
           "acceptance_constants": sphere_acceptance_constants()}
    try:
        meta, rows = read_run(args.run)
        sp = os.path.join(args.run, "sphere.json")
        if not os.path.isfile(sp):
            raise EvalError("missing sphere.json in %s" % args.run)
        with open(sp) as fh:
            sph = json.load(fh)
        res.update(case=meta.get("case"), unit_mode=meta.get("unit_mode"), n_ranks=meta.get("n_ranks"),
                   push_path=meta.get("push_path"), production_branch=sph.get("capability", {}).get("branch"))
        cap = sph.get("capability", {})
        if not cap.get("available", False):
            res["status"] = "SKIPPED"
            res["reason"] = "production capability not built: %s" % cap
            write_json(args.out, res)
            print("sphere-evaluate %s: SKIPPED" % args.run)
            return 0
        case = meta["case"]
        if case not in SPHERE_CASES:
            raise EvalError("case %s is not a case-s run" % case)
        if meta.get("magnetic_pair", "phase1") != MAGNETIC_PAIR:
            raise EvalError("driver magnetic pair does not match the declared test configuration")
        unit_mode = meta["unit_mode"]
        f = SI_FACTORS if unit_mode == "SI" else norm_factors(*NORM_SCALES)
        fx = sphere_fixture(case, unit_mode, q_si=meta["q_SI"], m_si=meta["m_SI"])
        res["fixture_deviation"] = sphere_integrity(meta, sph, rows, fx, f)
        # the oracle line is built from the REPORTED fixture numbers (equal to the table to UNIT_TOL, I3), so that the
        # comparison measures the push and the contact, not the fixture derivation
        fxr = dict(fx)
        fxr.update(x0=meta["x0"], E=meta["E"], b=meta["b"], B0=meta["B0"], dt=meta["dt"], vpar0=meta["vpar0"], h=meta["h"],
                   lo=meta["lo"], hi=meta["hi"], c=sph["sphere_center"], R=sph["sphere_radius"], e1=sph["e1"],
                   Eshear=sph["Eshear"], g=sph["g"])
        pl = sphere_plan_fixture(fxr)
        res["a_priori"] = {"bounds": pl["bounds"], "decidability_checks": pl["decidability_checks"],
                           "domain_margin_cells": pl["domain_margin_cells"],
                           "min_decision_margin_over_bound": min(d["margin_h"] / d["bound_h"] for d in pl["decisions"]),
                           "decisions": pl["decisions"]}
        if not pl["decidable"]:
            raise EvalError("not decidable: %s" % {k: v for k, v in pl["decidability_checks"].items() if not v})
        ev = pl["event"]
        exp = SPHERE_CASES[case]["expect"]
        if (None if exp is None else tuple(exp)) != (None if ev is None else (ev["step"], ev["stage"])):
            raise EvalError("the oracle event %s differs from the frozen expectation %s" % (ev, exp))
        h = fxr["h"]
        n = meta["nsteps"]
        direct = meta.get("push_path") == "direct"
        cfin = meta["code_motion_finished"]
        cleft = sph["code_left_domain"]
        counts = [int(r[COL["count"]]) for r in rows]
        codes = [int(r[COL["code"]]) for r in rows]
        k_gone = next((k for k, cnt in enumerate(counts) if cnt == 0), None)
        cbs = sph.get("callbacks", [])
        res["observed"] = {"marker_removed_at_step": k_gone, "callback_count": len(cbs), "callback_steps": [c["step"] for c in cbs],
                           "driver_status": meta.get("driver_status"), "rows": len(rows)}
        res["expected"] = None if ev is None else {"step": ev["step"], "stage": ev["stage"], "x_entry_h": ev["x_entry_h"],
                                                    "cos_psi": ev["cos_psi"]}
        checks = {}
        # S6: closed-form trajectory before the event
        X, P, VS = sphere_orbit(fxr)
        k_end = (ev["step"] - 1) if ev is not None else n
        e_traj = 0.0
        for k in range(0, min(k_end, len(rows) - 1) + 1):
            if counts[k] != 1:
                break
            xr = [rows[k][COL["x"]], rows[k][COL["y"]], rows[k][COL["z"]]]
            e_traj = max(e_traj, nrm(sub(xr, X[k])) / h)
        checks["S6_trajectory"] = {"value": e_traj, "tolerance": SPHERE_TOL_TRAJ, "pass": e_traj <= SPHERE_TOL_TRAJ}
        diag = {}
        if ev is not None:
            k = ev["step"]
            checks["S1_outcome"] = {"expected_step": k, "observed_step": k_gone, "pass": k_gone == k}
            checks["S2_callback_count"] = {"expected": 1, "observed": len(cbs), "pass": len(cbs) == 1}
            cb = cbs[0] if cbs else None
            if cb is not None:
                xcb = scl(1.0 / h, cb["x"])
                dpt = nrm(sub(xcb, ev["x_entry_h"]))
                dv = nrm(sub(cb["v"], ev["V_stage"])) / nrm(ev["V_stage"])
                wiring = {"step": cb["step"] == k, "spec": cb["spec"] == meta["electron_spec"], "sphere_pointer": bool(cb["sphere_pointer_ok"]),
                          "node_found": bool(cb["node_found"]), "x_in_node_box": bool(cb["x_in_node_box"])}
                ch = scl(1.0 / h, fxr["c"])
                Rh = fxr["R"] / h
                qend = sub(ev["B_h"], ch)
                proj = add(ch, scl(Rh / nrm(qend), qend))
                diag.update(callback_x_h=xcb, callback_on_sphere_dev_h=abs(nrm(sub(xcb, ch)) - Rh),
                            callback_minus_radial_projection_of_stage_end_h=nrm(sub(xcb, proj)),
                            callback_dt_over_dt_minus_1=cb["dt"] / fxr["dt"] - 1.0, callback_rank=cb.get("rank"),
                            callback_v=cb["v"], stage_velocities={"V_predictor": VS[k][0], "V_step": VS[k][1]},
                            callback_v_minus_V_predictor_rel=nrm(sub(cb["v"], VS[k][0])) / nrm(VS[k][0]),
                            callback_v_minus_V_step_rel=nrm(sub(cb["v"], VS[k][1])) / nrm(VS[k][1]))
            else:
                dpt, dv, wiring = None, None, None
            checks["S3_contact_point"] = {"value_h": dpt, "tolerance": SPHERE_TOL_CONTACT, "a_priori_bound_h": pl["bounds"]["B_contact_h"],
                                          "pass": dpt is not None and dpt <= SPHERE_TOL_CONTACT}
            checks["S4_callback_velocity"] = {"value_rel": dv, "tolerance": SPHERE_TOL_CB_V, "stage": ev["stage"],
                                              "pass": dv is not None and dv <= SPHERE_TOL_CB_V}
            checks["S5_callback_wiring"] = {"value": wiring, "pass": wiring is not None and all(wiring.values())}
            exp_codes = ([-100] * k) if not direct else ([cfin] * (k - 1) + [cleft])
            got_codes = codes[1:k + 1]
            checks["S7_return_codes"] = {"expected": exp_codes, "observed": got_codes, "pass": got_codes == exp_codes}
            checks["S8_marker_removed"] = {"count_at_event": counts[k] if k < len(counts) else None, "rows": len(rows),
                                           "pass": k < len(counts) and counts[k] == 0 and len(rows) == k + 1}
        else:
            checks["S1_outcome"] = {"expected_step": None, "observed_step": k_gone, "pass": k_gone is None}
            checks["S2_callback_count"] = {"expected": 0, "observed": len(cbs), "pass": len(cbs) == 0}
            exp_codes = ([-100] * n) if not direct else ([cfin] * n)
            checks["S7_return_codes"] = {"expected": exp_codes, "observed": codes[1:], "pass": codes[1:] == exp_codes}
            checks["S8_marker_kept"] = {"counts": counts, "pass": counts == [1] * (n + 1)}
        # diagnostic: did the measured marker pass through the body without absorption?
        ch = scl(1.0 / h, fxr["c"])
        Rh = fxr["R"] / h
        rmin = float("inf")
        for k in range(1, len(rows)):
            if counts[k] != 1 or counts[k - 1] != 1:
                continue
            A = scl(1.0 / h, [rows[k - 1][COL["x"]], rows[k - 1][COL["y"]], rows[k - 1][COL["z"]]])
            B = scl(1.0 / h, [rows[k][COL["x"]], rows[k][COL["y"]], rows[k][COL["z"]]])
            rmin = min(rmin, sphere_segment(A, B, ch, Rh)["r_min"])
        diag["measured_steps_min_distance_to_surface_h"] = rmin if rmin != float("inf") else None
        diag["pre1c_rule_event_a_priori"] = pl["pre1c_rule_event"]
        if "surface_loss" in sph:
            expected = [[0.0]*6 for _ in range(2)]
            if ev is not None:
                stage = 0 if ev["stage"] == "predictor" else 1
                # All case-s fixtures have unit represented weight, uniform
                # B and E perpendicular to B, so vpar does not accelerate.
                # Evaluate the prescribed E at the independent entry point.
                point = scl(h, ev["x_entry_h"])
                vE = scl(1.0/fxr["B0"], cross(sphere_E(fxr, point), fxr["b"]))
                m, vpar = meta["m"], fxr["vpar0"]
                energy = 0.5*m*vpar*vpar + meta["mu"]*fxr["B0"]
                if meta["polarization_enabled"]:
                    energy += 0.5*m*dot(vE, vE)
                momentum = scl(m, add(scl(vpar, fxr["b"]), vE))
                expected[stage] = [1.0, meta["q"], energy, *momentum]
            count_ok, error = True, 0.0
            for scope in ("step", "cumulative"):
                records = sph["surface_loss"][scope]
                if len(records) != 2 or any(len(row) != 6 or not all(math.isfinite(x) for x in row) for row in records):
                    raise EvalError("invalid surface-loss ledger")
                for observed, target in zip(records, expected):
                    count_ok = count_ok and observed[0] == target[0]
                    if target[0] == 0.0:
                        count_ok = count_ok and observed == target
                    else:
                        for i in (1, 2):
                            error = max(error, abs(observed[i]/target[i] - 1.0))
                        error = max(error, nrm(sub(observed[3:], target[3:]))/nrm(target[3:]))
            res["surface_accounting_smoke"] = {"status": "PASS" if count_ok and error <= 1e-11 else "FAIL",
                    "counts_and_empty_stages": count_ok, "max_relative_error": error,
                    "threshold": 1e-11, "expected": expected}
        res["checks"] = checks
        res["diagnostics"] = diag
        res["status"] = "PASS" if all(c["pass"] for c in checks.values()) else "FAIL"
        if res["status"] == "FAIL":
            order_ = ["S1_outcome", "S2_callback_count", "S3_contact_point", "S4_callback_velocity", "S5_callback_wiring",
                      "S6_trajectory", "S7_return_codes", "S8_marker_removed", "S8_marker_kept"]
            res["first_failing"] = next(c for c in order_ if c in checks and not checks[c]["pass"])
    except EvalError as e:
        res["status"] = "ERROR"
        res["error"] = str(e)
    write_json(args.out, res)
    print("sphere-evaluate %s: %s" % (args.run, res["status"]))
    return 0


def cmd_sphere_status(args):
    """Status of case s in one build (README A2.12.4) -> gcv04_sphere_status.json.  Separate from gcv04_status.json
    (README 12.7 is unchanged)."""
    cfg = args.dir
    gated = {}
    for c in SPHERE_RUNS:
        gated[c] = os.path.join(cfg, "runs", "%s_L0_np1_direct" % c, "result.json")
    if not args.quick:
        for c in ("sa", "sb"):
            gated[c + "_np4"] = os.path.join(cfg, "runs", "%s_L0_np4_direct" % c, "result.json")
    diag_runs = {"sb_moveparticles_UNGATED": os.path.join(cfg, "runs", "sb_L0_np1_moveparticles", "result.json")}
    out = {"test": TEST_ID, "addendum": "A2", "build_dir": os.path.abspath(cfg), "quick": bool(args.quick), "gated": {},
           "first_failing": {}, "diagnostics": {}}
    for k, p in gated.items():
        if not os.path.isfile(p):
            out["gated"][k] = "ERROR (missing %s)" % os.path.relpath(p, cfg)
            continue
        with open(p) as fh:
            r = json.load(fh)
        out["gated"][k] = r.get("status", "ERROR")
        if r.get("status") == "FAIL":
            out["first_failing"][k] = r.get("first_failing")
    for k, p in diag_runs.items():
        if os.path.isfile(p):
            with open(p) as fh:
                out["diagnostics"][k] = json.load(fh).get("status")
        else:
            out["diagnostics"][k] = "missing"
    # np 4 vs np 1: the callback point and velocity bitwise (diagnostic)
    for c in ("sa", "sb"):
        a = os.path.join(cfg, "runs", "%s_L0_np1_direct" % c, "sphere.json")
        b = os.path.join(cfg, "runs", "%s_L0_np4_direct" % c, "sphere.json")
        if os.path.isfile(a) and os.path.isfile(b):
            with open(a) as fh:
                ja = json.load(fh)
            with open(b) as fh:
                jb = json.load(fh)
            ca, cb = ja.get("callbacks", []), jb.get("callbacks", [])
            out["diagnostics"]["%s_np1_vs_np4_callbacks_bitwise" % c] = (
                [(x["step"], x["x"], x["v"]) for x in ca] == [(x["step"], x["x"], x["v"]) for x in cb])
    st = [v.split()[0] for v in out["gated"].values()]
    counts = {}
    for v in st:
        counts[v] = counts.get(v, 0) + 1
    out["counts"] = counts
    if "ERROR" in st:
        out["status"] = "ERROR"
    elif "FAIL" in st:
        out["status"] = "FAIL"
    elif all(v == "PASS" for v in st):
        out["status"] = "PASS"
    elif "SKIPPED" in st:
        out["status"] = "SKIPPED"
    else:
        out["status"] = "ERROR"
    if args.quick and out["status"] == "PASS":
        out["status"] = "PASS (quick: np 4 not run; not a record)"
    write_json(args.out, out)
    print("GCV-04 case s status: %s %s" % (out["status"], counts))
    return 0


def write_json(path, obj):
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=False, default=lambda o: None)
        f.write("\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub_ = p.add_subparsers(dest="cmd")
    s = sub_.add_parser("validate")
    s.add_argument("--out", required=True)
    s = sub_.add_parser("plan")
    s.add_argument("--out", required=True)
    s = sub_.add_parser("evaluate")
    s.add_argument("--run", required=True)
    s.add_argument("--out", required=True)
    s = sub_.add_parser("group")
    s.add_argument("--group", required=True, choices=["c", "d1", "d2"])
    s.add_argument("--runs", nargs="+", required=True)
    s.add_argument("--out", required=True)
    s = sub_.add_parser("cross")
    s.add_argument("--a", required=True)
    s.add_argument("--b", required=True)
    s.add_argument("--out", required=True)
    s = sub_.add_parser("manifest")
    s.add_argument("--out", required=True)
    s.add_argument("--hash", action="append")
    s.add_argument("kv", nargs="*")
    s = sub_.add_parser("startpoint")
    s.add_argument("--level", type=int, required=True)
    s.add_argument("--unit", required=True, choices=["norm", "si", "NORM", "SI"])
    s.add_argument("--out")
    s = sub_.add_parser("buildstatus")
    s.add_argument("--dir", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--quick", action="store_true")
    s = sub_.add_parser("summary")
    s.add_argument("--root", required=True)
    s.add_argument("--out", required=True)
    # addendum A2 (case s, absorbing internal sphere)
    s = sub_.add_parser("sphere-validate")
    s.add_argument("--out", required=True)
    s = sub_.add_parser("sphere-plan")
    s.add_argument("--out", required=True)
    s = sub_.add_parser("sphere-design")
    s = sub_.add_parser("sphere-evaluate")
    s.add_argument("--run", required=True)
    s.add_argument("--out", required=True)
    s = sub_.add_parser("sphere-status")
    s.add_argument("--dir", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--quick", action="store_true")
    a = p.parse_args()
    fn = {"validate": cmd_validate, "plan": cmd_plan, "evaluate": cmd_evaluate, "group": cmd_group,
          "cross": cmd_cross, "manifest": cmd_manifest, "summary": cmd_summary, "buildstatus": cmd_buildstatus,
          "startpoint": cmd_startpoint, "sphere-validate": cmd_sphere_validate, "sphere-plan": cmd_sphere_plan,
          "sphere-design": cmd_sphere_design, "sphere-evaluate": cmd_sphere_evaluate,
          "sphere-status": cmd_sphere_status}.get(a.cmd)
    if fn is None:
        p.print_help()
        return 2
    return fn(a)


if __name__ == "__main__":
    sys.exit(main())
