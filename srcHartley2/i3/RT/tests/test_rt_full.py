#!/usr/bin/env python3
"""Unit tests of the proposal-physics RT (rt_full.py, rt_o_populations.py, rt_physics_data.py), plan Steps 1-8.
Criteria written 2026-12-26 before the first run of this file; they are not changed after a failure.

  T1  table (Step 1): nearest-node density of the uniform ln r table vs the legacy np.interp (log-log) on the case-5
      H and O profiles: max relative difference <= 6e-4 (half a node, dl = 2.2e-4, |dln n/dln r| <= ~2.5) and mean
      |relative difference| <= 2e-4
  T2  geometry (Step 1): node positions of geometry() vs the legacy sinh formula: max |dt| / max(|t|, r_nuc) <= 1e-9
  T3  atomic (Step 2, proposal T5a): branches = A / sum(A) to 1e-12; NIST branches within 0.1 pp of the normalised
      NIST A values; NIST f within 1% of the legacy 0.0520
  T4  populations (Step 4, T5a): (a) no source, one-level decay at constant speed: F(r) = exp(-A (r - r0) / V) to
      0.5 pp; (b) sum of the five fractions = 1 to 1e-8 and level fluxes conserve the production to 1e-6 (case 3);
      (c) jsplit = relaxed gives 3P2 = 1 to 1e-12; statistical with radiative rates x 0 gives 5:3:1 to 1e-12;
      radiative rates x 1e6 give 3P2 >= 0.999 beyond r = 2 r0
  T5  phase function (Step 5): sphere mean of 1 + W (3 mu^2 - 1)/4 = 1 to 1e-12; Ly-a values 7/6, 11/12, 47/48 at
      mu = 1, 0, 1/2; O blend sum_j b_j w_2 w_j = 0 for 5:3:1 (1e-15) and |.| <= 5e-4 for the NIST branches;
      rejection sampler <mu^2> = 1/3 + W/15 within 4 sigma (W = 1/3 and W = -0.5, 400k draws)
  T6  continuum (Step 7): sum(kappa_c dt) along a ray through a uniform kappa equals kappa x path length to 1e-12
  T7  shadow (Step 8): fraction of isotropic Sun directions blocked by the nucleus at r = 1.5, 3, 10 R_n equals
      [1 - sqrt(1 - (R_n/r)^2)]/2 within 4 sigma (400k directions)
  T8  pumps (Step 3): the J = 2 direct and Bowen pumps equal the AMPS tables (same generator) to 1e-12; the H Ly-a
      rate at the comet's heliocentric velocity equals i3_cases.csv h_lya_ikl2020_g_at_rh_s-1 to 1e-6 (cases 3, 5)
Run: python3 tests/test_rt_full.py   (or pytest); exit status 1 if any test fails. Prints PASS / FAIL per test.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.dont_write_bytecode = True
import rt_physics_data as PD  # noqa: E402
import rt_o_populations as POP  # noqa: E402
import rt_full as R  # noqa: E402

OD = R.OD
RUNS = {c: PD.ROOT / f"validation_runs/i3_qfit_campaign_20261123/sa1982_vh/case{c}_np128/production" for c in (3, 5)}
OUT = 6


def test_t1_table():
    for sp in ("H", "O"):
        p = OD.profile(RUNS[5], sp, OUT)
        tab = R.Table(p["r"])
        n, vr, tp, tt = R.legacy_profile_on(tab, p)
        tab.add("n", n, log=True)
        tab.add("vr", vr)
        tab.freeze()
        r = np.geomspace(p["r"][0], p["r"][-1], 200001)[1:-1]
        i, w = tab.locate(r)
        mine = tab.get(i, w, ["n"])[0]
        ref = OD.at(p, r)[0]
        rel = np.abs(mine / ref - 1)
        assert rel.max() <= 6e-4 and rel.mean() <= 2e-4, (sp, rel.max(), rel.mean())
        vref = OD.at(p, r)[1]
        assert np.max(np.abs(tab.get(i, w, ["vr"])[0] - vref)) <= 1e-9 * np.max(np.abs(vref)), sp


def test_t2_geometry():
    rng = np.random.default_rng(1)
    r_nuc, r_edge, M = 2.5e3, 4e9, 256
    x = np.geomspace(3e3, 3e9, 500)[:, None] * R.iso(500, rng)
    d = R.iso(500, rng)
    s, rr, cc, dt, blk = R.geometry(x, d, r_nuc, r_edge, M)
    t0 = np.sum(x * d, axis=1)
    pv = x - t0[:, None] * d
    p = np.linalg.norm(pv, axis=1)
    bl = (p < r_nuc) & (t0 < 0.0)
    t_end = np.maximum(np.where(bl, -np.sqrt(np.maximum(r_nuc ** 2 - p ** 2, 0)), np.sqrt(np.maximum(r_edge ** 2 - p ** 2, 0))), t0)
    a = np.maximum(p, 0.2 * r_nuc)
    u0, u1 = np.arcsinh(t0 / a), np.arcsinh(t_end / a)
    te = a[:, None] * np.sinh(u0[:, None] + (u1 - u0)[:, None] * (np.arange(M + 1) / M)[None, :])
    ref = te - t0[:, None]
    err = np.max(np.abs(s - ref) / np.maximum(np.abs(te).max(1, keepdims=True), r_nuc))
    assert err <= 1e-9 and np.array_equal(blk, bl), err


def test_t3_atomic():
    tr = PD.o_triplet("nist")
    assert np.allclose(tr["branch"], tr["A"] / tr["A"].sum(), atol=1e-12, rtol=0)
    rows = PD.nist(PD.GRT.O_NIST_UV)
    A = np.array([float(PD.GRT.nist_line(rows, PD.GRT.GROUND, j, PD.GRT.UPPER_3S[:2], PD.GRT.UPPER_3S[2])["Aki(s^-1)"])
                  for j in ("2", "1", "0")])
    assert np.max(np.abs(tr["branch"] - A / A.sum())) <= 1e-3
    assert np.max(np.abs(tr["f"] / 0.0520 - 1)) <= 0.01
    k = PD.o_triplet("koskinen")
    assert np.allclose(k["branch"], k["A"] / k["A"].sum(), atol=1e-12, rtol=0)


def test_t4_populations():
    # (a) one-level decay, no source
    r = np.linspace(1e6, 5e7, 4001)
    V = np.full_like(r, 1000.0)
    A = 8.91e-5
    M = np.zeros((5, 5))
    M[0, 1], M[1, 1] = A, -A
    F = np.zeros((len(r), 5))
    F[0, 1] = 1.0
    aug = np.zeros((6, 6))
    from scipy.linalg import expm
    for k in range(len(r) - 1):
        aug[:5, :5] = M * ((r[k + 1] - r[k]) / V[k])
        F[k + 1] = expm(aug)[:5, :5] @ F[k]
    exact = np.exp(-A * (r - r[0]) / V)
    assert np.max(np.abs(F[:, 1] - exact)) <= 0.005
    # (b) real case: sum of fractions and conservation
    res = POP.populations(RUNS[3], OUT, 3, "channel", "vr", False)
    assert np.max(np.abs(res["p"].sum(1) - 1)) <= 1e-8
    assert res["conservation_max_rel"] <= 1e-6, res["conservation_max_rel"]
    # (c) limits
    rel = POP.populations(RUNS[3], OUT, 3, "relaxed", "vr", False, jpump=False)
    assert np.max(np.abs(rel["p"][:, 0] - 1)) <= 1e-12
    saved = POP.PD.o_level_rates
    try:
        POP.PD.o_level_rates = lambda: {k: 0.0 for k in saved()}
        st = POP.populations(RUNS[3], OUT, 3, "statistical", "vr", False, jpump=False)
        assert np.max(np.abs(st["p"][1:] - np.array([5, 3, 1, 0, 0]) / 9)) <= 1e-12
        POP.PD.o_level_rates = lambda: {k: v * 1e6 for k, v in saved().items()}
        fast = POP.populations(RUNS[3], OUT, 3, "statistical", "vr", False, jpump=False)
        far = fast["r"] >= 2 * fast["r"][0]
        assert fast["p"][far, 0].min() >= 0.999, fast["p"][far, 0].min()
    finally:
        POP.PD.o_level_rates = saved


def test_t5_phase():
    x, w = np.polynomial.legendre.leggauss(20)
    for W in (1 / 3, -0.5, 1.0, 0.01):
        assert abs(0.5 * np.sum(w * R.phase_fn(W, x)) - 1) <= 1e-12
    assert abs(R.phase_fn(1 / 3, 1.0) - 7 / 6) <= 1e-15
    assert abs(R.phase_fn(1 / 3, 0.0) - 11 / 12) <= 1e-15
    assert abs(R.phase_fn(1 / 3, 0.5) - 47 / 48) <= 1e-15
    b531 = np.array([5, 3, 1]) / 9
    assert abs(R.O_W[0] * np.sum(b531 * R.O_W)) <= 1e-15
    bn = PD.o_triplet("nist")["branch"]
    assert abs(R.O_W[0] * np.sum(bn * R.O_W)) <= 5e-4
    rng = np.random.default_rng(3)
    n = 400000
    kin = np.repeat(np.array([[0.0, 0.0, 1.0]]), n, 0)
    for W in (1 / 3, -0.5):
        k = R.sample_phase_dir(kin, np.full(n, W), rng)
        mu2 = k[:, 2] ** 2
        assert abs(mu2.mean() - (1 / 3 + W / 15)) <= 4 * mu2.std() / math.sqrt(n), (W, mu2.mean())


def test_t6_continuum():
    rng = np.random.default_rng(4)
    x = np.geomspace(1e4, 1e9, 300)[:, None] * R.iso(300, rng)
    d = R.iso(300, rng)
    s, rr, cc, dt, blk = R.geometry(x, d, 2.5e3, 4e9)
    kappa = 3.7e-8
    path = s[:, -1]
    assert np.max(np.abs(np.sum(kappa * dt, axis=1) - kappa * path) / np.maximum(kappa * path, 1e-300)) <= 1e-12


def test_t7_shadow():
    rng = np.random.default_rng(5)
    Rn, n = 2.5e3, 400000
    for fac in (1.5, 3.0, 10.0):
        x = np.repeat(np.array([[fac * Rn, 0.0, 0.0]]), n, 0)
        d = R.iso(n, rng)
        blk = R.geometry(x, d, Rn, 4e9, 8)[4]
        f = blk.mean()
        exact = (1 - math.sqrt(1 - (1 / fac) ** 2)) / 2
        assert abs(f - exact) <= 4 * math.sqrt(exact * (1 - exact) / n), (fac, f, exact)


def test_t8_pumps():
    cases = {int(r["case_id"]): r for r in csv.DictReader(open(PD.ROOT / "srcHartley2/i3/reference/i3_cases.csv"))}
    for c in (3, 5):
        ci = PD.case_inputs(RUNS[c], c)
        op = PD.o_pumps(ci)
        assert op["check_direct_J2_vs_amps_max_rel"] <= 1e-12 and op["check_bowen_J2_vs_amps_max_rel"] <= 1e-12
        g = PD.ikl2020_rate(np.array([ci["rdot_km_s"]]), ci["lya_flux_1au_cm2"], ci["rh_au"])[0]
        ref = float(cases[c]["h_lya_ikl2020_g_at_rh_s-1"])
        assert abs(g / ref - 1) <= 1e-6, (c, g, ref)


# ---- added 2026-12-26 after the first run of this file (criteria declared before the first run of these two):
# T4d  the fast-decay limit with a source (replaces nothing; T4(c) "3P2 >= 0.999" FAILED in the first run because the
#      declared limit ignored the atoms born in 3P1/3P0 at every r): with radiative rates x 1e6 and the statistical
#      split, the local quasi-steady balance gives F_0 = r^2 V P_0 / A_01 and F_1 = r^2 V (P_1 + P_0) / A_12; the ODE
#      p_1 and p_0 must equal F_1/F_tot and F_0/F_tot within 2% (relative) for r >= 2 r0
# T8b  the Python port of the IKL 2020 H Ly-a rate equals the AMPS C++ function (resonance_fluorescence.cpp,
#      compiled unchanged by ../scripts/ikl_driver.cpp) to 1e-12 relative on -100..100 km/s (cases 3 and 5)
def test_t4d_fast_limit_balance():
    saved = POP.PD.o_level_rates
    try:
        POP.PD.o_level_rates = lambda: {k: v * 1e6 for k, v in saved().items()}
        fast = POP.populations(RUNS[3], OUT, 3, "statistical", "vr", False, jpump=False)
        rates = POP.PD.o_level_rates()
    finally:
        POP.PD.o_level_rates = saved
    ci = PD.case_inputs(RUNS[3], 3)
    pW = POP.read_profile(POP.profile_file(RUNS[3], "H2O", OUT))
    pH = POP.read_profile(POP.profile_file(RUNS[3], "OH", OUT))
    r = fast["r"]
    nW = np.exp(np.interp(np.log(r), np.log(pW["X"]), np.log(pW["Number Density[1/m^3]"])))
    nOH = np.exp(np.interp(np.log(r), np.log(pH["X"]), np.log(pH["Number Density[1/m^3]"])))
    ptot = sum(k * {"H2O": nW, "OH": nOH}[sp] for sp, k, y, _ in PD.o_state_sources(ci, "statistical"))
    P1, P0 = ptot * 3 / 9, ptot * 1 / 9
    Ftot = np.concatenate([[0.0], np.cumsum(0.5 * (ptot[1:] * r[1:] ** 2 + ptot[:-1] * r[:-1] ** 2) * np.diff(r))])
    V = fast["V"]
    F0 = r ** 2 * V * P0 / rates["3P0", "3P1"]
    F1 = r ** 2 * V * (P1 + P0) / rates["3P1", "3P2"]
    far = r >= 2 * r[0]
    for j, Fj in ((1, F1), (2, F0)):
        rel = np.abs(fast["p"][far, j] / (Fj[far] / Ftot[far]) - 1)
        assert rel.max() <= 0.02, (j, rel.max())


def test_t8b_ikl_port_vs_amps_cpp():
    # builds tests/ikl_driver.cpp with the unchanged AMPS resonance_fluorescence.cpp in a temporary directory
    import subprocess
    import tempfile
    mod = PD.ROOT / "src/models/resonance_fluorescence"
    tmp = tempfile.TemporaryDirectory(dir=HERE)          # not /tmp: mounted noexec on the compute nodes
    exe = Path(tmp.name) / "ikl_driver"
    subprocess.run(["g++", "-O2", "-std=c++17", f"-I{mod}", "-o", str(exe), str(HERE / "ikl_driver.cpp"),
                    str(mod / "resonance_fluorescence.cpp")], check=True, capture_output=True)
    for c in (3, 5):
        ci = PD.case_inputs(RUNS[c], c)
        out = subprocess.run([str(exe), str(ci["rh_au"]), repr(ci["lya_flux_1au_cm2"]), "-100", "100", "0.5"],
                             capture_output=True, text=True, check=True).stdout.split()
        v = np.array(out[0::3], float)
        g_cpp = np.array(out[1::3], float)
        g_py = PD.ikl2020_rate(v, ci["lya_flux_1au_cm2"], ci["rh_au"])
        assert np.max(np.abs(g_py / g_cpp - 1)) <= 1e-12, (c, np.max(np.abs(g_py / g_cpp - 1)))


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted((k, v) for k, v in globals().items() if k.startswith("test_")):
        try:
            fn()
            print("PASS", name)
        except AssertionError as e:
            fails += 1
            print("FAIL", name, e)
        except Exception as e:  # noqa: BLE001
            fails += 1
            print("ERROR", name, type(e).__name__, e)
    sys.exit(1 if fails else 0)
