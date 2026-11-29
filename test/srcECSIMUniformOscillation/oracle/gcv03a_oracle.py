#!/usr/bin/python3 -I
"""
GCV-03a (provisional ID) -- independent oracle for the uniform (k=0) cold magnetized
two-species plasma oscillation advanced by the production ECSIM/Lapenta2017 step.

Nothing in this script is taken from an AMPS run.  It uses only
  * the declared run-time inputs (gcv03a_params_{norm,si}.txt, also read by the driver),
  * the declared physical constants/species data of the code base, hard-coded below with
    their source locations (the checker verifies them against the values the executable
    reports in gcv03a_code_manifest.txt; a mismatch is an ERROR, not a FAIL),
  * an independent re-implementation of the documented SI->NORM formulas of
    src/pic/units/pic_units_normalization.h (build(), si2no_q, si2no_m) for the default
    normalization of PIC::Units::InitializeAMUChargeNormalization (src/pic/units/units.cpp).

Physical model (uniform fields, all particles of species s share one velocity v_s):

    NORM (Gaussian form, c = 1):   dE/dt   = -4*pi * sum_s q_s n_s v_s
                                   dv_s/dt = (q_s/m_s) (E + v_s x B0)            (c = 1)
    SI:                            dE/dt   = -(1/eps0) * sum_s q_s n_s v_s
                                   dv_s/dt = (q_s/m_s) (E + v_s x B0)

    (B0 is constant: curl E = 0 for a uniform E.)

Discrete map (theta = 1/2 ECSIM field solve + Lapenta2017 mover, see README.md section 3):
the implicit-midpoint (Crank-Nicolson) map of the linear ODE dX/dt = A X,
    X = (E, v_e, v_i) in R^9,
    X^{n+1} = (I - dt/2 A)^{-1} (I + dt/2 A) X^n .
It is evaluated in 50-digit decimal arithmetic (primary oracle) and, as an algebraic
cross-check, in float64 with the ECSIM/Lapenta formulation
    alpha_s = (I + beta_s [B0]x)^{-1},  beta_s = q_s dt/(2 m_s),
    K = sum_s q_s n_s beta_s alpha_s,   Jhat = sum_s q_s n_s alpha_s v_s^n,
    (I + kappa theta dt K) E^{n+theta} = E^n - kappa theta dt Jhat,
    v_s^{n+1} = 2 alpha_s (v_s^n + beta_s E^{n+theta}) - v_s^n,
    E^{n+1}   = 2 E^{n+theta} - E^n,          kappa = 4 pi (NORM) or 1/eps0 (SI).
The discrete energy density  w = sum_s m_s n_s |v_s|^2/2 + |E|^2/(2 kappa)  is an exact
invariant of this map.

Usage:  gcv03a_oracle.py <params.txt> <out.json>
Exit codes: 0 success, 2 oracle self-consistency/infrastructure error.
"""
import json
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
D = Decimal

# ----------------------------------------------------------------------------------------------
# Declared constants (code base values, NOT CODATA unless stated); source locations recorded.
# ----------------------------------------------------------------------------------------------
PI = D("3.14159265358979323846264338327950288419716939937510")
AMU_KG = D("1.66053906660E-27")            # src/general/constants.AtomicData.h:11  (_AMU_)
E_CHARGE_C = D("1.602176565E-19")          # src/general/constants.h:31  (ElectronCharge)
M_ELECTRON_AMU = D("0.000548579909")       # src/general/constants.AtomicData.h:12 (_ELECTRON__MASS_)
M_HPLUS_AMU = D("1.0")                     # input/species.input:200-202 (H_PLUS mass=1.0*_AMU_)
Q_ELECTRON_E = D("-1")                     # input/species.input:3-5 (ELECTRON charge=-1)
Q_HPLUS_E = D("1.0")                       # input/species.input:200-202 (H_PLUS charge=1.0)
# ECSIM SI mode: LightSpeed = 1/sqrt(epsilon0*mu0)*1e2 [cm/s] with these file-scope constants
EPS0_CODE = D("8.85418782e-12")            # src/pic/pic_field_solver_ecsim.cpp:191
MU0_CODE = D("1.25663706e-6")              # src/pic/pic_field_solver_ecsim.cpp:192
# The Gaussian<->SI factors charge_conv=0.1*c[cm/s], E_conv=1e6/c[cm/s], B_conv=1e4
# (src/pic/pic_field_solver_ecsim.cpp:210-214) are the standard ones for mu0 = 4*pi*1e-7 H/m.
MU0_REF = 4 * PI * D("1e-7")
EPS0_CODATA2018 = D("8.8541878128e-12")    # only for the reported sensitivity, not the oracle

SPECIES = [  # (name, mass [kg], charge [C]); order of the state vector: electron, ion
    ("ELECTRON", M_ELECTRON_AMU * AMU_KG, Q_ELECTRON_E * E_CHARGE_C),
    ("H_PLUS", M_HPLUS_AMU * AMU_KG, Q_HPLUS_E * E_CHARGE_C),
]


def read_params(fname):
    """Parse 'key value [value ...]' lines; '#' starts a comment.  Values stay strings."""
    p = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            tok = line.split()
            p[tok[0]] = tok[1:]
    return p


def norm_factors():
    """Independent implementation of picunits::build() (pic_units_normalization.h:226-369)
    for the scales chosen in PIC::Units::InitializeAMUChargeNormalization (units.cpp):
        mSI = AMU, lSI = 1e-7*e^2/AMU, uSI = 1e6 m/s.
    Documented formulas:
        L0 = 100 lSI [cm], U0 = 100 uSI [cm/s], M0 = 1000 mSI [g],
        rho0 = M0/L0^3, B0_G = sqrt(rho0)*U0, T0 = L0/U0,
        No2SiB = B0_G/1e4 [T], No2SiT = T0 [s], No2SiM = 1e-3*M0 [kg],
        Si2NoQ = No2SiB*No2SiT/No2SiM, Si2NoM = 1/No2SiM,
        q_no = q_SI*Si2NoQ, m_no = m_SI*Si2NoM."""
    mSI = AMU_KG
    lSI = D("1e-7") * E_CHARGE_C * E_CHARGE_C / mSI
    uSI = D("1e6")
    L0 = 100 * lSI
    U0 = 100 * uSI
    M0 = 1000 * mSI
    rho0 = M0 / (L0 * L0 * L0)
    B0G = rho0.sqrt() * U0
    T0 = L0 / U0
    No2SiB = B0G / D("1e4")
    No2SiT = T0
    No2SiM = D("1e-3") * M0
    return {"Si2NoQ": No2SiB * No2SiT / No2SiM, "Si2NoM": 1 / No2SiM,
            "lSI_m": lSI, "uSI_mps": uSI, "mSI_kg": mSI}


def mat_vec(A, x):
    return [sum((A[i][j] * x[j] for j in range(len(x))), D(0)) for i in range(len(A))]


def solve_dec(A, B):
    """Solve A X = B (A n x n, B n x m) by Gaussian elimination with partial pivoting (Decimal)."""
    n = len(A)
    m = len(B[0])
    M = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        if M[piv][c] == 0:
            raise ZeroDivisionError("singular matrix in oracle")
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                for k in range(c, n + m):
                    M[r][k] -= f * M[c][k]
    return [[M[i][n + j] / M[i][i] for j in range(m)] for i in range(n)]


def build_model(p, eps0_si=None):
    """Return the model dictionary (all Decimal) for the declared inputs."""
    mode = p["unit_mode"][0].upper()
    n_dens = D(p["number_density"][0])
    B0 = [D(x) for x in p["B0"]]
    dt = D(p["dt"][0])
    if mode == "NORM":
        f = norm_factors()
        q = [s[2] * f["Si2NoQ"] for s in SPECIES]
        m = [s[1] * f["Si2NoM"] for s in SPECIES]
        kappa = 4 * PI
        c_unit = D(1)                       # LightSpeed = 1 (pic_field_solver_ecsim.cpp:195)
        extra = {k: str(v) for k, v in f.items()}
    elif mode == "SI":
        q = [s[2] for s in SPECIES]
        m = [s[1] for s in SPECIES]
        c_m = 1 / (EPS0_CODE * MU0_CODE).sqrt()     # [m/s], = LightSpeed/100
        eps0 = (1 / (MU0_REF * c_m * c_m)) if eps0_si is None else eps0_si
        kappa = 1 / eps0
        c_unit = c_m
        extra = {"c_m_per_s": str(c_m), "LightSpeed_cm_per_s": str(100 * c_m),
                 "eps0_effective": str(eps0), "mu0_reference": str(MU0_REF)}
    else:
        raise ValueError("unit_mode must be NORM or SI")
    return {"mode": mode, "q": q, "m": m, "n": [n_dens, n_dens], "B0": B0, "dt": dt,
            "kappa": kappa, "c_unit": c_unit, "extra": extra}


def ode_matrix(md):
    """A (9x9) of dX/dt = A X,  X = (E, v_e, v_i).
       dE/dt = -kappa sum_s q_s n_s v_s ;  dv_s/dt = (q_s/m_s) E - (q_s/m_s) [B0]x v_s,
       with [B]x v = B x v, so v x B = -[B]x v (B0 already divided by c=1 in NORM)."""
    A = [[D(0)] * 9 for _ in range(9)]
    Bx, By, Bz = md["B0"]
    cross = [[D(0), -Bz, By], [Bz, D(0), -Bx], [-By, Bx, D(0)]]   # [B]x
    for s in range(2):
        o = 3 + 3 * s
        qm = md["q"][s] / md["m"][s]
        for i in range(3):
            A[i][o + i] = -md["kappa"] * md["q"][s] * md["n"][s]
            A[o + i][i] = qm
            for j in range(3):
                A[o + i][o + j] = -qm * cross[i][j]
    return A


def propagate_dec(md, x0, nsteps):
    A = ode_matrix(md)
    h = md["dt"] / 2
    I = [[D(1) if i == j else D(0) for j in range(9)] for i in range(9)]
    L = [[I[i][j] - h * A[i][j] for j in range(9)] for i in range(9)]
    R = [[I[i][j] + h * A[i][j] for j in range(9)] for i in range(9)]
    P = solve_dec(L, R)
    traj = [x0]
    x = x0
    for _ in range(nsteps):
        x = mat_vec(P, x)
        traj.append(x)
    return traj


def energy_density(md, x):
    w = sum((x[i] * x[i] for i in range(3)), D(0)) / (2 * md["kappa"])
    for s in range(2):
        v2 = sum((x[3 + 3 * s + i] ** 2 for i in range(3)), D(0))
        w += md["m"][s] * md["n"][s] * v2 / 2
    return w


def propagate_ecsim_float(md, x0, nsteps):
    """float64 cross-check in the ECSIM/Lapenta algebraic form; also returns ||r_n|| of the
    theta-solve  (I + kappa theta dt K) dE = -kappa theta dt (Jhat + K E^n),  dE = E^{n+theta}-E^n."""
    import numpy as np
    kappa = float(md["kappa"])
    dt = float(md["dt"])
    th = 0.5
    B = np.array([float(b) for b in md["B0"]])
    Bx = np.array([[0.0, -B[2], B[1]], [B[2], 0.0, -B[0]], [-B[1], B[0], 0.0]])
    q = [float(v) for v in md["q"]]
    m = [float(v) for v in md["m"]]
    n = [float(v) for v in md["n"]]
    beta = [q[s] * dt / (2 * m[s]) for s in range(2)]
    alpha = [np.linalg.inv(np.eye(3) + beta[s] * Bx) for s in range(2)]   # v = w + beta v x B
    K = sum(q[s] * n[s] * beta[s] * alpha[s] for s in range(2))
    Au = np.eye(3) + kappa * th * dt * K
    x = np.array([float(v) for v in x0])
    traj = [x.copy()]
    rnorm = []
    for _ in range(nsteps):
        E = x[0:3]
        v = [x[3:6], x[6:9]]
        Jhat = sum(q[s] * n[s] * alpha[s] @ v[s] for s in range(2))
        rhs = -kappa * th * dt * (Jhat + K @ E)
        dE = np.linalg.solve(Au, rhs)
        rnorm.append(float(np.linalg.norm(rhs)))
        Eth = E + dE
        vn = [2.0 * alpha[s] @ (v[s] + beta[s] * Eth) - v[s] for s in range(2)]
        x = np.concatenate([2.0 * Eth - E, vn[0], vn[1]])
        traj.append(x.copy())
    return traj, rnorm, float(np.linalg.norm(Au, 2))


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    p = read_params(sys.argv[1])
    md = build_model(p)
    N = int(p["n_steps"][0])
    v_e = [D(v) for v in p["v0_electron"]]
    v_i = [D(v) for v in p["v0_ion"]]
    x0 = [D(0), D(0), D(0)] + v_e + v_i
    tau = float(p["solver_tol"][0])
    ncell = int(p["cells_per_dim"][0])
    L = D(p["xmax"][0]) - D(p["xmin"][0])
    h = L / ncell
    nlat = int(p["particles_per_cell_dim"][0])

    traj = propagate_dec(md, x0, N)
    w = [energy_density(md, x) for x in traj]
    w0 = w[0]
    rel_w_drift = max(abs(wi - w0) for wi in w) / w0

    # float64 cross-check of the reduction algebra (ECSIM form vs implicit midpoint)
    traj_f, rnorm, Au_norm = propagate_ecsim_float(md, x0, N)

    def vnorm(x, a, b):
        return float(sum((x[i] * x[i] for i in range(a, b)), D(0)).sqrt())
    maxE = max(vnorm(x, 0, 3) for x in traj)
    maxve = max(vnorm(x, 3, 6) for x in traj)
    maxvi = max(vnorm(x, 6, 9) for x in traj)
    import numpy as np
    xf = np.array(traj_f)
    xd = np.array([[float(v) for v in x] for x in traj])
    cross = {
        "E": float(np.max(np.linalg.norm(xf[:, 0:3] - xd[:, 0:3], axis=1)) / maxE),
        "v_electron": float(np.max(np.linalg.norm(xf[:, 3:6] - xd[:, 3:6], axis=1)) / maxve),
        "v_ion": float(np.max(np.linalg.norm(xf[:, 6:9] - xd[:, 6:9], axis=1)) / maxvi),
    }
    cross_ok = all(v <= 1.0e-12 for v in cross.values()) and float(rel_w_drift) <= 1.0e-30

    # derived plasma parameters (in the units actually used)
    kappa = md["kappa"]
    wp2 = sum((kappa * md["n"][s] * md["q"][s] ** 2 / md["m"][s] for s in range(2)), D(0))
    wpe = (kappa * md["n"][0] * md["q"][0] ** 2 / md["m"][0]).sqrt()
    absB = sum((b * b for b in md["B0"]), D(0)).sqrt()
    wce = abs(md["q"][0]) * absB / md["m"][0]        # B0 already Gaussian/c (NORM) or SI
    wci = abs(md["q"][1]) * absB / md["m"][1]
    dt = md["dt"]
    cdt_h = float(md["c_unit"] * dt / h)
    bhat = [b / absB for b in md["B0"]]
    ve_par = sum((v_e[i] * bhat[i] for i in range(3)), D(0))
    ve_abs = sum((v * v for v in v_e), D(0)).sqrt()

    # a-priori error bounds implied by the GMRES relative tolerance tau (README section 6)
    gamma = (D(2) / kappa).sqrt() * (1 + wp2 * dt * dt / 4).sqrt()
    S = sum(rnorm)
    e_w = tau * float(gamma) * S
    nc = ncell ** 3
    sq = nc ** 0.5
    w0f = float(w0)
    bounds = {
        "uniform_mode_E": float((2 * kappa).sqrt()) * e_w / maxE,
        "uniform_mode_v_electron": float((2 / (md["m"][0] * md["n"][0])).sqrt()) * e_w / maxve,
        "uniform_mode_v_ion": float((2 / (md["m"][1] * md["n"][1])).sqrt()) * e_w / maxvi,
        "pointwise_E": sq * float((2 * kappa).sqrt()) * e_w / maxE,
        "pointwise_v_electron": sq * float((2 / (md["m"][0] * md["n"][0])).sqrt()) * e_w / maxve,
        "pointwise_v_ion": sq * float((2 / (md["m"][1] * md["n"][1])).sqrt()) * e_w / maxvi,
        "energy": (2.0 * w0f ** 0.5 * e_w + e_w * e_w) / w0f,
        "B_pointwise": 4.0 * sq * cdt_h * tau * S / (float(absB) * float(md["c_unit"])),
        "inputs": {"tau": tau, "sum_rhs_norm": S, "gamma": float(gamma), "N_corners": nc,
                   "max_norm_Au": Au_norm},
    }

    # sensitivity of the SI oracle to the vacuum-permittivity value (information only)
    sens = None
    if md["mode"] == "SI":
        md2 = build_model(p, eps0_si=EPS0_CODATA2018)
        traj2 = propagate_dec(md2, x0, N)
        sens = {
            "eps0_effective": md["extra"]["eps0_effective"],
            "eps0_CODATA2018": str(EPS0_CODATA2018),
            "rel_diff_eps0": float((1 / md["kappa"] - EPS0_CODATA2018) / EPS0_CODATA2018),
            "max_rel_E_difference_vs_CODATA_oracle":
                max(vnorm([a - b for a, b in zip(x1, x2)], 0, 3) for x1, x2 in zip(traj, traj2)) / maxE,
        }

    out = {
        "test": "GCV-03a (provisional)",
        "oracle": "implicit-midpoint map of the uniform cold two-species plasma, 50-digit decimal",
        "params_file": sys.argv[1],
        "unit_mode": md["mode"],
        "n_steps": N,
        "declared_constants": {
            "AMU_kg": str(AMU_KG), "ElectronCharge_C": str(E_CHARGE_C),
            "m_electron_kg": str(SPECIES[0][1]), "q_electron_C": str(SPECIES[0][2]),
            "m_ion_kg": str(SPECIES[1][1]), "q_ion_C": str(SPECIES[1][2]),
            "epsilon0_code": str(EPS0_CODE), "mu0_code": str(MU0_CODE),
        },
        "model": {
            "q_code_units": [str(v) for v in md["q"]],
            "m_code_units": [str(v) for v in md["m"]],
            "n_code_units": [str(v) for v in md["n"]],
            "kappa": str(kappa), "c_unit": str(md["c_unit"]),
            "particle_weight": str(md["n"][0] * h ** 3 / nlat ** 3),
            "cell_size": str(h),
            **md["extra"],
        },
        "derived": {
            "omega_pe_dt": float(wpe * dt), "omega_p_total_dt": float(wp2.sqrt() * dt),
            "Omega_ce_dt": float(wce * dt), "Omega_ci_dt": float(wci * dt),
            "c_dt_over_h": cdt_h,
            "electron_vpar_over_v": float(ve_par / ve_abs),
            "electron_displacement_cells": float(ve_abs * dt * N / h),
            "max_abs_E": maxE, "max_abs_v_electron": maxve, "max_abs_v_ion": maxvi,
            "energy_density_w0": float(w0),
            "field_energy_fraction_max": max(float(sum((x[i] ** 2 for i in range(3)), D(0)) /
                                                   (2 * kappa) / w0) for x in traj),
        },
        "self_check": {
            "decimal_energy_drift": float(rel_w_drift),
            "float64_ecsim_form_vs_decimal_max_rel_diff": cross,
            "passed": bool(cross_ok),
        },
        "a_priori_bounds_from_solver_tol": bounds,
        "si_eps0_sensitivity": sens,
        "trajectory": {
            "t": [float(n * dt) for n in range(N + 1)],
            "E": [[float(v) for v in x[0:3]] for x in traj],
            "v_electron": [[float(v) for v in x[3:6]] for x in traj],
            "v_ion": [[float(v) for v in x[6:9]] for x in traj],
            "energy_density": [float(v) for v in w],
        },
    }
    with open(sys.argv[2], "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: out[k] for k in ("unit_mode", "derived", "self_check",
                                           "a_priori_bounds_from_solver_tol",
                                           "si_eps0_sensitivity")}, indent=1))
    return 0 if cross_ok else 2


if __name__ == "__main__":
    sys.exit(main())
