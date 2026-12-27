#!/usr/bin/env python3
"""O fine-structure level populations along the radial flow (plan Step 4; proposal section 3.3 and test T5a).
Written 2026-12-26 ("implement the proposal").

Levels (index): 0 = 2p4 3P2, 1 = 3P1, 2 = 3P0 (the absorbers of 130.217 / 130.486 / 130.603 nm), 3 = 1D2, 4 = 1S0
(metastable; they do not absorb the triplet).

Steady 1-D radial transport of the level fluxes F_i(r) = n_i V r^2 (per steradian), V the transport speed:
    dF_i/dr = r^2 P_i(r) + sum_j [R_ji F_j - R_ij F_i] / V(r)
- P_i(r) = sum over the O-producing channels of the SA1982_VH run of k_ch n_parent(r) y_ch,i: H2O and OH densities of
  the run (pic.H2O / pic.OH, same output), rates at r_h of the run (i3.in, run log), nascent split y_ch from
  rt_physics_data.o_state_sources (jsplit = channel | statistical | relaxed);
- R_ij: radiative decays (NIST: 63.185 and 145.535 um; 630.0 / 636.4 / 639.2 nm; 557.7 / 297.2 / 295.8 nm); triplet
  pumping redistribution 3P_i -> 3s 3S1 -> 3P_j at the thin rate (direct + Bowen per-atom rate at the comet's
  heliocentric velocity, x branch_j; an upper bound, about 1e-6 1/s); optional collisional relaxation (jcoll) at the
  rate nu(r) = sum_X CollFreq(O,X)/n_O of the run (momentum-transfer collisions; an upper bound for fine-structure
  changes) towards the Boltzmann distribution of the 3P levels at the local H2O translational temperature, the 1D2
  level quenched into the same distribution;
- V(r) (jflow): 'vr' = radial bulk speed of O (pic.O "Vx", floored at V_FLOOR); 'vrms' = sqrt(V_r^2 + k(T_par +
  2 T_tan)/m), the faster closure (younger atoms at a given r): the two bracket the age of ballistic O.
- loss of O (ionization) is the same for every level and does not change the fractions; it is not included.
Integration: exact exponential of each step with coefficients frozen at the step midpoint (augmented-matrix expm), on
N_GRID log-spaced radii from the first O shell to the domain edge; F_i = 0 at the inner edge. Output p_i = F_i/sum F
(the five fractions sum to 1); the 130.4-nm absorbers are p_0, p_1, p_2 times the AMPS O density.
The closure assumes that O moves radially at V; the real O is ballistic (plan: "Caveat to report"), hence the two
closures.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rt_physics_data as PD  # noqa: E402

KB = 1.380649e-23
AMU = 1.66053906660e-27
M_O = 15.9994
V_FLOOR = 50.0                 # m/s, floor of the transport speed (inner shells with ~0 sampled bulk speed)
N_GRID = 3000
LEVELS = ("3P2", "3P1", "3P0", "1D2", "1S0")
E_3P_CM = np.array([0.0, 158.265, 226.977])   # NIST energies of 3P2, 3P1, 3P0 (cm^-1, the NIST rows' Ei/Ek)
G_3P = np.array([5.0, 3.0, 1.0])
HC_K = 1.438776877                              # hc/k in cm K


def read_profile(path):
    """All columns of a pic.<SP>.s=<i>.out=<k>.dat file: dict name -> array (rows with n > 0)."""
    lines = Path(path).read_text().splitlines()
    names = [n.strip().strip('"').strip() for n in lines[0].split("=", 1)[1].split('",')]
    rows = np.array([[float(x) for x in ln.split()] for ln in lines[1:]
                     if ln.strip() and ln.lstrip()[0] in "0123456789.-"])
    d = {n: rows[:, i] for i, n in enumerate(names)}
    ok = d["Number Density[1/m^3]"] > 0
    return {k: v[ok] for k, v in d.items()}


def profile_file(run, sp, out):
    fs = [p for p in (Path(run) / "PT/plots").glob(f"pic.{sp}.s=*.out={out}.dat") if "brightness" not in p.name]
    if len(fs) != 1:
        raise SystemExit(f"{run}: expected one profile of {sp}, output {out}: {fs}")
    return fs[0]


def rate_matrix(rad, pump=None, branch=None, nu=0.0, t_coll=None):
    """6x... rate matrix M (5x5) with M[to, from] = R(from -> to), M[i, i] = -sum_out (columns sum to 0)."""
    idx = {n: i for i, n in enumerate(LEVELS)}
    M = np.zeros((5, 5))
    for (a, b), A in rad.items():
        M[idx[b], idx[a]] += A
    if pump is not None:                    # 3P_i -> 3P_j by triplet scattering (i != j)
        for i in range(3):
            for j in range(3):
                if i != j:
                    M[j, i] += pump[i] * branch[j]
    if nu > 0.0:
        pb = G_3P * np.exp(-HC_K * E_3P_CM / max(t_coll, 1.0))
        pb /= pb.sum()
        for i in (0, 1, 2, 3):
            for j in range(3):
                if i != j:
                    M[j, i] += nu * pb[j]
    M[np.diag_indices(5)] = 0.0
    M[np.diag_indices(5)] = -M.sum(axis=0)
    return M


def solve(r, prod, V, Mfun):
    """Integrate dF/dr = r^2 prod(r) + M(r) F / V(r) on the radii r (increasing), F(r[0]) = 0.
    prod: (N, 5) production per volume (m^-3 s^-1) per level at r; V: (N,) m/s; Mfun(k) -> 5x5 matrix at the midpoint
    of step k. Returns F (N, 5)."""
    F = np.zeros((len(r), 5))
    aug = np.zeros((6, 6))
    for k in range(len(r) - 1):
        h = r[k + 1] - r[k]
        rm = 0.5 * (r[k] + r[k + 1])
        Vm = 0.5 * (V[k] + V[k + 1])
        bm = rm ** 2 * 0.5 * (prod[k] + prod[k + 1])
        aug[:5, :5] = Mfun(k) * (h / Vm)
        aug[:5, 5] = bm * h
        E = expm(aug)
        F[k + 1] = E[:5, :5] @ F[k] + E[:5, 5]
    return F


def populations(run, out, case, jsplit="channel", jflow="vr", jcoll=False, jpump=True, n_grid=N_GRID):
    """Level fractions p (N, 5) on radii r (m) for the case's run; dict with r, p and diagnostics."""
    ci = PD.case_inputs(run, case)
    pO = read_profile(profile_file(run, "O", out))
    pW = read_profile(profile_file(run, "H2O", out))
    pH = read_profile(profile_file(run, "OH", out))
    r0, r1 = pO["X"][0], pO["X"][-1]
    r = np.geomspace(r0, r1, n_grid)
    lr = np.log(r)

    def at(p, name, log=False):
        x = np.log(p["X"])
        y = p[name]
        if log:
            return np.where((r >= p["X"][0]) & (r <= p["X"][-1]), np.exp(np.interp(lr, x, np.log(y))), 0.0)
        return np.interp(lr, x, y)

    nW, nOH = at(pW, "Number Density[1/m^3]", True), at(pH, "Number Density[1/m^3]", True)
    nO = at(pO, "Number Density[1/m^3]", True)
    vr = at(pO, "Vx [m/s]")
    tpar, ttan = at(pO, "Parallel Translational Temperature [K]"), at(pO, "Tangential Translational Temperature [K]")
    kom = KB / (M_O * AMU)
    if jflow == "vr":
        V = np.maximum(vr, V_FLOOR)
    elif jflow == "vrms":
        V = np.maximum(np.sqrt(vr ** 2 + kom * (tpar + 2 * ttan)), V_FLOOR)
    else:
        raise ValueError(jflow)
    parent = {"H2O": nW, "OH": nOH}
    chans = PD.o_state_sources(ci, jsplit)
    prod = np.zeros((len(r), 5))
    for sp, k, y, _ in chans:
        prod += k * parent[sp][:, None] * y[None, :]
    rad = PD.o_level_rates()
    trip = PD.o_triplet("nist")
    pumps = PD.o_pumps(ci)
    i0 = int(np.argmin(np.abs(pumps["v"] - ci["rdot_km_s"])))
    g_thin = pumps["direct"][:, i0] + pumps["bowen"][:, i0] if jpump else None
    nu = np.zeros_like(r)
    tW = at(pW, "Translational Temperature [K]")
    if jcoll:
        cf = sum(at(pO, k) for k in pO if k.startswith("Coll Freq("))
        nu = np.where(nO > 0, cf / np.maximum(nO, 1e-300), 0.0)
    rm_nu = 0.5 * (nu[1:] + nu[:-1])
    rm_t = 0.5 * (tW[1:] + tW[:-1])
    if not jcoll:
        M0 = rate_matrix(rad, g_thin, trip["branch"])
        Mfun = lambda k: M0  # noqa: E731
    else:
        Mfun = lambda k: rate_matrix(rad, g_thin, trip["branch"], rm_nu[k], rm_t[k])  # noqa: E731
    F = solve(r, prod, V, Mfun)
    tot = F.sum(axis=1)
    p = np.where(tot[:, None] > 0, F / np.where(tot > 0, tot, 1.0)[:, None], np.array([1., 0, 0, 0, 0])[None, :])
    first = np.argmax(tot > 0)
    p[:first] = p[first]
    # conservation: sum F = int r^2 sum(prod) dr (trapezoid on the same steps; exact for the midpoint source)
    src = np.concatenate([[0.0], np.cumsum(0.5 * (r[1:] + r[:-1])) * 0 + np.cumsum(
        (0.5 * (r[1:] + r[:-1])) ** 2 * 0.5 * (prod[1:].sum(1) + prod[:-1].sum(1)) * np.diff(r))])
    cons = float(np.max(np.abs(tot[1:] - src[1:]) / np.maximum(src[1:], 1e-300)))
    return {"r": r, "p": p, "V": V, "nu": nu, "floor_fraction": float(np.mean(V <= V_FLOOR * (1 + 1e-12))),
            "channels": [(c[3], c[0], c[1], c[2].tolist()) for c in chans], "conservation_max_rel": cons,
            "g_thin_pump": None if g_thin is None else g_thin.tolist(), "jsplit": jsplit, "jflow": jflow,
            "jcoll": bool(jcoll), "jpump": bool(jpump), "rates": {f"{a}->{b}": A for (a, b), A in rad.items()}}


if __name__ == "__main__":
    run = PD.ROOT / "validation_runs/i3_qfit_campaign_20261123/sa1982_vh/case3_np128/production"
    for js, jf, jc in (("channel", "vr", False), ("channel", "vrms", False), ("channel", "vr", True),
                       ("statistical", "vr", False)):
        res = populations(run, 6, 3, js, jf, jc)
        r = res["r"]
        print(js, jf, jc, "cons", res["conservation_max_rel"], "floor", res["floor_fraction"])
        for rk in (3e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9):
            i = np.argmin(abs(r - rk))
            print(f"  r = {r[i] / 1e3:9.0f} km  p = " + " ".join(f"{x:.3f}" for x in res["p"][i]),
                  f" V = {res['V'][i]:.0f}", f" nu = {res['nu'][i]:.2e}")
