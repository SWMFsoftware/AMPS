#!/usr/bin/env python3
"""Atomic, molecular, solar and chemistry inputs of the proposal-physics RT (rt_full.py). Written 2026-12-26 for the
user's request "implement the proposal" (plan: plan-for-review.md, Steps 2-7 and 9; data approved 2026-12-26).

Every number used here is read from an archived file; nothing is typed in by hand except unit constants and the
values that the proposal itself quotes for its Koskinen (2010) benchmark (used only for a labelled sensitivity case).

Files (reference/physics_data/, SHA-256 in reference/physics_data/SHA256SUMS; downloaded 2026-12-27 UTC by
validation_runs/i3_rt_proposal_physics_20261226/scripts/download_data.py, raw copies and URLs in its raw/ directory):
  nist_asd/o_i_lines_60_150um.csv      O I 3P1-3P2 (63.185 um) and 3P0-3P1 (145.535 um) A values
  nist_asd/o_i_lines_2950_2980A.csv    O I 1S0-3P2, 1S0-3P1 A values
  nist_asd/o_i_lines_5570_5590A.csv    O I 1S0-1D2 (557.7 nm) A value
  nist_asd/o_i_lines_6290_6400A.csv    O I 1D2-3P2,1,0 (630.0, 636.4, 639.2 nm) A values (M1 and E2 rows summed)
  nist_asd/h_i_lines_1025_1026A.csv    H I Ly-beta (1s-3 multiplet: wavelength, f)
  nist_asd/h_i_lines_1215_1216A.csv    H I Ly-alpha (1s-2 multiplet: wavelength, f)
  leiden_photo/{H2O,CO2,OH,CO}_0.1nm.txt  Leiden database photoabsorption / photodissociation cross sections (cm^2)
Repository files (unchanged; the AMPS O I and H Ly-alpha g models use the same ones):
  src/models/resonance_fluorescence/reference/g_factors/o_i_nist_asd/o_i_lines_1020_1310A_vacuum.csv (O I triplet and
    Ly-beta pump lines), .../o_i_lines_11270_11310A_air.csv (3d 3D -> 3p 3P cascade), .../o_i_1304_kvb2022/*
    (Killen et al. 2022 g values of the three triplet lines), .../o_i_sumer2001_bass2000/sumer_disk_center_1019_1032A.txt
    (SUMER Ly-beta atlas), .../h_lya_ikl2020/table1v4.txt (IKL 2020 Ly-alpha profile model). They are read through
    src/models/resonance_fluorescence/tools/generate_reference_tables.py, the generator of the AMPS tables, so the
    pumps here are the AMPS pumps.
Run inputs (read, never written): the case block of the run's i3.in (photolysis rates at 1 AU, solar fluxes,
heliocentric distance and radial velocity) and the run log (installed SA1982_VH OH dissociation rate).
"""
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _find_root():
    for p in [HERE] + list(HERE.parents):
        if (p / "src/models/resonance_fluorescence/tools/generate_reference_tables.py").exists():
            return p
    raise SystemExit("AMPS repository root not found above " + str(HERE))


ROOT = _find_root()
DATA = HERE / "reference/physics_data"          # named proposal_data until 2026-12-27
sys.path.insert(0, str(ROOT / "src/models/resonance_fluorescence/tools"))
import generate_reference_tables as GRT  # noqa: E402  (the AMPS table generator: readers, NIST helpers, O tables)

C_KM_S = 299792.458
C_M_S = 299792458.0
H_PLANCK = 6.62607015e-34
AU_M = 1.495978707e11
PI_E2_MEC = 2.654008854e-6          # pi e^2 / (m_e c) in m^2 Hz (same constant as optical_depth.py)


# ------------------------------------------------------------------------------------------------ NIST helpers
def nist(path):
    """Rows of a NIST ASD lines1.pl CSV file (format=2) as dicts of strings ('=""x""' quoting removed)."""
    return GRT.nist_rows(Path(path))


def _num(s):
    s = s.strip().rstrip("+").rstrip("*")
    return float(s) if s else float("nan")


def _a_sum(rows, term_i, j_i, term_k, j_k, conf_i="2s2.2p4", conf_k="2s2.2p4"):
    """Sum of A over the NIST rows of one transition (M1 and E2 rows of a forbidden line are separate rows)."""
    sel = [r for r in rows if (r["conf_i"], r["term_i"], r["J_i"], r["conf_k"], r["term_k"], r["J_k"])
           == (conf_i, term_i, j_i, conf_k, term_k, j_k)]
    if not sel:
        raise SystemExit(f"NIST: no row {conf_i} {term_i} J={j_i} - {conf_k} {term_k} J={j_k}")
    return math.fsum(_num(r["Aki(s^-1)"]) for r in sel), sel


# ------------------------------------------------------------------------------------------------ O I triplet
# Proposal Rev 7.0, section 3.3 table "OI-K2010-v1" (Koskinen et al. 2010, Table 1): f and A of 1302, 1304, 1306.
# Used ONLY for the labelled atomic-data sensitivity case "koskinen" (plan: recommendation "Atomic baseline").
KOSKINEN_AS_QUOTED_IN_PROPOSAL = {"f": (0.04887, 0.04877, 0.04873), "A": (3.204e8, 1.911e8, 6.352e7)}


def o_triplet(atomic="nist"):
    """O I 2p4 3P_J - 3s 3S1 lines, J = 2, 1, 0: dict(lam [m] (3), f (3), A [1/s] (3), branch (3), source).
    legacy : the 2026-12-23 RT (f = 0.0520 and lambda = 130.217 nm for all three, branches 5:3:1)
    nist   : NIST ASD (repository file, accuracy A): Ritz vacuum wavelengths, f, A; branches = A / sum(A)
    koskinen: NIST wavelengths with the f and A that the proposal quotes from Koskinen et al. (2010)"""
    rows = nist(GRT.O_NIST_UV)
    lam, f, A = [], [], []
    for j in ("2", "1", "0"):
        r = GRT.nist_line(rows, GRT.GROUND, j, GRT.UPPER_3S[:2], GRT.UPPER_3S[2])
        lam.append(float(r["ritz_wl_vac(A)"]) * 1e-10)
        f.append(float(r["fik"]))
        A.append(float(r["Aki(s^-1)"]))
    lam, f, A = np.array(lam), np.array(f), np.array(A)
    if atomic == "legacy":
        return {"lam": np.full(3, 130.217e-9), "f": np.full(3, 0.0520), "A": A, "branch": np.array([5., 3., 1.]) / 9,
                "source": "legacy 2026-12-23 RT: f = 0.0520, lambda = 130.217 nm for all lines, branches 5:3:1"}
    if atomic == "koskinen":
        f = np.array(KOSKINEN_AS_QUOTED_IN_PROPOSAL["f"])
        A = np.array(KOSKINEN_AS_QUOTED_IN_PROPOSAL["A"])
        src = "Koskinen et al. 2010 f and A as quoted in the proposal (section 3.3); NIST wavelengths"
    elif atomic == "nist":
        src = "NIST ASD v5.12 (repository file o_i_lines_1020_1310A_vacuum.csv, accuracy A)"
    else:
        raise ValueError(atomic)
    return {"lam": lam, "f": f, "A": A, "branch": A / A.sum(), "source": src}


def o_level_rates():
    """Radiative rates (1/s) among O 3P2, 3P1, 3P0, 1D2, 1S0 from the downloaded NIST files (M1 + E2 rows summed).
    Returns dict {(from, to): A} with level names '3P2','3P1','3P0','1D2','1S0' and the rows used."""
    fir = nist(DATA / "nist_asd/o_i_lines_60_150um.csv")
    red = nist(DATA / "nist_asd/o_i_lines_6290_6400A.csv")
    grn = nist(DATA / "nist_asd/o_i_lines_5570_5590A.csv")
    uv = nist(DATA / "nist_asd/o_i_lines_2950_2980A.csv")
    out = {}
    out["3P1", "3P2"], _ = _a_sum(fir, "3P", "2", "3P", "1")      # lower 3P2, upper 3P1 (63.185 um)
    out["3P0", "3P1"], _ = _a_sum(fir, "3P", "1", "3P", "0")      # 145.535 um
    for j in ("2", "1", "0"):
        out["1D2", "3P" + j], _ = _a_sum(red, "3P", j, "1D", "2")
    out["1S0", "1D2"], _ = _a_sum(grn, "1D", "2", "1S", "0")
    for j in ("2", "1"):
        out["1S0", "3P" + j], _ = _a_sum(uv, "3P", j, "1S", "0")
    return out


# ------------------------------------------------------------------------------------------------ H I lines
def h_line(which):
    """H I Ly-alpha ('lya') or Ly-beta ('lyb'): (lambda [m], f) of the whole 1s-n multiplet row of NIST ASD."""
    path = DATA / ("nist_asd/h_i_lines_1215_1216A.csv" if which == "lya" else "nist_asd/h_i_lines_1025_1026A.csv")
    n = "2" if which == "lya" else "3"
    rows = [r for r in nist(path) if r["conf_k"] == n and r["conf_i"] == "1s"]
    if len(rows) != 1:
        raise SystemExit(f"NIST {path.name}: expected one 1s-{n} multiplet row, found {len(rows)}")
    return float(rows[0]["ritz_wl_vac(A)"]) * 1e-10, float(rows[0]["fik"])


# ------------------------------------------------------------------------------------------------ continuum
def leiden(species):
    """Leiden database file of a molecule: (wavelength nm, photoabsorption cm^2, photodissociation cm^2)."""
    p = DATA / f"leiden_photo/{species}_0.1nm.txt"
    d = np.loadtxt(p, comments="#")
    return d[:, 0], d[:, 1], d[:, 2]


def sigma_abs_m2(species, lam_m):
    """Photoabsorption cross section (m^2) of a molecule at wavelength lam_m (m), linear interpolation in the
    0.1-nm Leiden table."""
    wl, ab, _ = leiden(species)
    return float(np.interp(lam_m * 1e9, wl, ab)) * 1e-4


CONTINUUM_SPECIES = ("H2O", "CO2", "OH")   # CO: absorption at these wavelengths is in discrete A-X band lines that
#                                           the 0.1-nm Leiden grid smears out (no line data): out of scope (plan Step 0)


# ------------------------------------------------------------------------------------------------ run inputs
def case_block(run, case):
    """Key = value pairs of '#begin case: <case>' in the run's i3.in (comments dropped)."""
    txt = (Path(run) / "i3.in").read_text().splitlines()
    out, inside = {}, False
    for ln in txt:
        s = ln.split("!", 1)[0].strip()
        if s.startswith("#begin case:"):
            inside = s.split(":", 1)[1].strip() == str(case)
        elif s.startswith("#end case"):
            inside = False
        elif inside and "=" in s:
            k, v = s.split("=", 1)
            out[k.strip()] = v.strip()
    if not out:
        raise SystemExit(f"{run}/i3.in: no case block {case}")
    return out


def sa1982_oh_rate_1au(run, case):
    """Installed OH -> O + H rate at 1 AU (1/s) of the SA1982_VH run, from the run log line
    'Chemistry.TableRate.OH_O_H_SA1982=rate_1au_s-1=...'."""
    log = Path(run) / f"case{case}.run.log"
    for ln in log.read_text(errors="replace").splitlines():
        m = re.search(r"Chemistry\.TableRate\.OH_O_H_SA1982=rate_1au_s-1=([0-9.eE+-]+)", ln)
        if m:
            return float(m.group(1))
    raise SystemExit(f"{log}: no installed OH_O_H_SA1982 rate")


def case_inputs(run, case):
    b = case_block(run, case)
    rh = float(b["heliocentric_distance_au"])
    k = {key.split("chemistry.rate.")[1].replace("_1au_s-1", ""): float(v) / rh ** 2
         for key, v in b.items() if key.startswith("chemistry.rate.")}
    return {"rh_au": rh, "rdot_km_s": float(b["brightness.heliocentric_radial_velocity_km_s"]),
            "lya_flux_1au_cm2": float(b["brightness.solar_lya_flux_1au_photon_cm-2_s-1"]),
            "triplet_flux_1au_cm2": float(b["brightness.solar_oi1304_triplet_flux_1au_photon_cm-2_s-1"]),
            "lyb_flux_1au_cm2": float(b["brightness.solar_lyb_flux_1au_photon_cm-2_s-1"]),
            "k_at_rh": k, "k_oh_diss_sa1982_at_rh": sa1982_oh_rate_1au(run, case) / rh ** 2}


# ------------------------------------------------------------------------------------------------ solar pumps
V_GRID_KM_S = np.round(np.arange(-200.0, 200.0 + 1e-9, 0.1), 1)   # common heliocentric-velocity grid of the pumps


def ikl2020_rate(v_km_s, lya_flux_1au_cm2, rh_au):
    """H Ly-alpha photon scattering rate per atom (1/s) at r_h vs heliocentric radial velocity (km/s): the IKL 2020
    profile model as evaluated by AMPS (resonance_fluorescence.cpp::EvaluateH), ported line by line."""
    coef = {name: (beta, alpha) for name, beta, alpha in GRT.read_h()}
    P = {k: b * (1.0 + a * lya_flux_1au_cm2 / 4.25e11) for k, (b, a) in coef.items()}
    v = np.asarray(v_km_s, float)
    norm = (v - P["muK"]) ** 2 / (2 * P["sigmaK"] ** 2 * P["kappa"])
    kap = P["AK"] * (1.0 + norm) ** (-P["kappa"] - 1.0)
    rev = P["AR"] / (P["sigmaR"] * math.sqrt(2 * math.pi)) * np.exp(-(v - (P["muK"] + P["dmu"])) ** 2
                                                                      / (2 * P["sigmaR"] ** 2))
    mu = kap - rev + P["abkg"] * v + P["bbkg"]
    lam = 121.56701e-9
    p_ph = H_PLANCK / lam
    f_grav = 1.327124421864553e20 * 1.6735328e-27 / AU_M ** 2
    return mu * f_grav / p_ph / rh_au ** 2


def _bowen_branch(upper_j):
    """Fraction of 3d 3D*_J' decays into 3p 3P (11287 A; the cascade that ends in 3s 3S1 and gives one triplet photon),
    as generate_reference_tables.oxygen_atomic_data computes it (NIST A values)."""
    uv, ir = nist(GRT.O_NIST_UV), nist(GRT.O_NIST_IR)
    direct = [float(r["Aki(s^-1)"]) for r in uv if (r["conf_i"], r["term_i"]) == GRT.GROUND
              and (r["conf_k"], r["term_k"], r["J_k"]) == (*GRT.UPPER_3D, upper_j)]
    casc = [float(r["Aki(s^-1)"]) for r in ir if (r["conf_i"], r["term_i"]) == GRT.MIDDLE_3P
            and (r["conf_k"], r["term_k"], r["J_k"]) == (*GRT.UPPER_3D, upper_j)]
    return math.fsum(casc) / (math.fsum(casc) + math.fsum(direct))


def bowen_pump_lines():
    """Ly-beta pump lines 2p4 3P_J -> 3d 3D*_J' for J = 2, 1, 0: {J: [(lambda A, f, cascade branching), ...]}."""
    uv = nist(GRT.O_NIST_UV)
    out = {}
    for j in ("2", "1", "0"):
        out[j] = []
        for r in uv:
            if (r["conf_i"], r["term_i"], r["J_i"]) == (*GRT.GROUND, j) and (r["conf_k"], r["term_k"]) == GRT.UPPER_3D:
                out[j].append((float(r["ritz_wl_vac(A)"]), float(r["fik"]), _bowen_branch(r["J_k"])))
    return out


def o_pumps(ci):
    """Per-atom O I triplet photon rates (1/s) at r_h vs heliocentric radial velocity (V_GRID_KM_S), for absorbers
    in 3P2, 3P1, 3P0: direct (130.2/130.5/130.6 nm, Killen et al. 2022 g values, scaled as AMPS scales the J = 2 one:
    x 0.352^2 x F_triplet(case)/F_reference / r_h^2) and Ly-beta Bowen (SUMER atlas, normalised as the AMPS Bowen table:
    atlas integral over 1024-1028 A = the case's FISM2 Ly-beta flux; pump lines and cascade branchings from NIST).
    Outside a table's velocity range the end value is used (AMPS excludes such atoms; they are < 1e-4 of O here)."""
    ot = GRT.oxygen_tables()
    scale = (ci["triplet_flux_1au_cm2"] * 1e4) / ot["reference_flux_m2"] / ci["rh_au"] ** 2
    direct = []
    for name in ("1302", "1304", "1306"):
        v, g = GRT.read_kvb(name)
        direct.append(np.interp(V_GRID_KM_S, v, np.array(g) * GRT.KVB_DISTANCE_AU ** 2) * scale)
    wl, inten = GRT.read_atlas(GRT.O_SUMER_LYB)
    wl, inten = np.array(wl), np.array(inten)
    lyb_int = GRT.integrate_linear(list(wl), list(inten), *GRT.LYB_WINDOW_A)
    lines = bowen_pump_lines()
    bowen = []
    for j in ("2", "1", "0"):
        tot = np.zeros_like(V_GRID_KM_S)
        for lam_a, f, br in lines[j]:
            tot += GRT.line_coefficient(lam_a, f) * br * np.interp(lam_a / (1.0 + V_GRID_KM_S / C_KM_S), wl, inten)
        bowen.append(tot / lyb_int * 1e-4 * ci["lyb_flux_1au_cm2"] * 1e4 / ci["rh_au"] ** 2)
    # check against the AMPS J = 2 tables (same generator): direct and Bowen within the AMPS velocity ranges
    vk = np.array(ot["kvb_grid"])
    amps_direct = np.interp(V_GRID_KM_S, vk, np.array(ot["kvb_rate"])) * scale
    m = np.abs(V_GRID_KM_S) <= 48.0
    chk_d = float(np.max(np.abs(direct[0][m] / amps_direct[m] - 1)))
    vs = np.array(ot["sumer_grid"])
    amps_b = np.interp(V_GRID_KM_S, vs, np.array(ot["bowen_rate"])) * ci["lyb_flux_1au_cm2"] * 1e4 / ci["rh_au"] ** 2
    m = np.abs(V_GRID_KM_S) <= 100.0
    chk_b = float(np.max(np.abs(bowen[0][m] / amps_b[m] - 1)))
    return {"v": V_GRID_KM_S, "direct": np.array(direct), "bowen": np.array(bowen), "bowen_lines": lines,
            "check_direct_J2_vs_amps_max_rel": chk_d, "check_bowen_J2_vs_amps_max_rel": chk_b}


def h_pump(ci):
    return {"v": V_GRID_KM_S, "rate": ikl2020_rate(V_GRID_KM_S, ci["lya_flux_1au_cm2"], ci["rh_au"])}


# ------------------------------------------------------------------------------------------------ O state sources
def o_state_sources(ci, jsplit="channel"):
    """O production channels of the SA1982_VH run and the nascent distribution over (3P2, 3P1, 3P0, 1D2, 1S0).
    Returns list of (parent species, rate at r_h [1/s], nascent fractions (5), label).
    channel    : H2O -> H2 + O as O(1D) (standard assignment; AMPS does not label the state: an assumption);
                 H2O -> 2H + O as O(3P), 5:3:1; OH -> O + H (SA1982_VH lumped rate of the run) split over O(3P),
                 O(1D), O(1S) in proportion to the case's STATE_RESOLVED channel rates (same i3.in; Bisikalo et al.
                 2015 / Bryans and Pesnell 2012 via photochemistry_channels.csv), O(3P) 5:3:1.
    statistical: every O atom born in 3P with 5:3:1.
    relaxed    : every O atom born in 3P2 (the AMPS g-model assumption)."""
    k = ci["k_at_rh"]
    stat = np.array([5., 3., 1., 0., 0.]) / 9
    if jsplit == "statistical":
        y1d = y3p = yoh = stat
    elif jsplit == "relaxed":
        y1d = y3p = yoh = np.array([1., 0., 0., 0., 0.])
    elif jsplit == "channel":
        y1d = np.array([0., 0., 0., 1., 0.])
        y3p = stat
        tot = k["OH_O3P_H"] + k["OH_O1D_H"] + k["OH_O1S_H"]
        yoh = (k["OH_O3P_H"] * stat + k["OH_O1D_H"] * np.array([0, 0, 0, 1., 0]) +
               k["OH_O1S_H"] * np.array([0, 0, 0, 0, 1.])) / tot
    else:
        raise ValueError(jsplit)
    return [("H2O", k["H2O_H2_O"], y1d, "H2O -> H2 + O"), ("H2O", k["H2O_2H_O"], y3p, "H2O -> 2H + O"),
            ("OH", ci["k_oh_diss_sa1982_at_rh"], yoh, "OH -> O + H (SA1982_VH)")]


if __name__ == "__main__":
    print("O triplet NIST:", o_triplet("nist"))
    print("O levels:", o_level_rates())
    print("H lya:", h_line("lya"), "lyb:", h_line("lyb"))
    for s in ("H2O", "CO2", "OH", "CO"):
        print(s, [f"{sigma_abs_m2(s, l) * 1e4:.3g}" for l in (102.58e-9, 121.567e-9, 130.217e-9, 130.486e-9, 130.603e-9)])
    sys.path.insert(0, str(ROOT / "srcHartley2/i3/tools"))
    run3 = ROOT / "validation_runs/i3_qfit_campaign_20261123/sa1982_vh/case3_np128/production"
    ci = case_inputs(run3, 3)
    print(ci)
    op = o_pumps(ci)
    print("bowen lines", op["bowen_lines"], "checks", op["check_direct_J2_vs_amps_max_rel"], op["check_bowen_J2_vs_amps_max_rel"])
    i0 = np.argmin(abs(V_GRID_KM_S - ci["rdot_km_s"]))
    print("at rdot: direct", op["direct"][:, i0], "bowen", op["bowen"][:, i0], "H", h_pump(ci)["rate"][i0])
    for s in o_state_sources(ci):
        print(s)
