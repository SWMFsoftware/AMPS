#!/usr/bin/env python3
"""Optical depth of the H Ly-alpha, O I 130.4-nm and OH (0,0) emissions near the nucleus, cases 3 and 5 of the
Figure-4 plots (user request 2026-12-23: "evaluate if the brightness closer to the comet is optically thick or
optically thin"). Diagnostic only: nothing here changes the plotted (optically thin) brightness.

The AMPS brightness is computed optically thin (i3.in brightness.emission.* = THIN). For H and O the run also writes
a conservative line-centre optical depth tau0 = sigma0 * N (CometBrightnessMath.h::LineCenterOpticalDepth) with
sigma0 from a fixed Doppler width (i3.in: H b = 8 km/s, O b = 1 km/s; tau provenance tags). This script adds an
estimate that uses the run's own velocity distribution instead of a fixed width:

  along the line of sight at impact parameter b, each point at r = sqrt(b^2 + s^2) contributes a drifting Gaussian
  in the line-of-sight velocity, mean V_r(r) s/r and variance (k/m) [T_par(r) (s/r)^2 + T_tan(r) (b/r)^2], with
  the run's density n, radial bulk speed V_r (= "Vx", the DIM1 radial component), and radial / tangential
  translational temperatures (pic.<species>.s=<i>.out=<out>.dat). Phi(v) is the column-weighted sum (normalised).
  tau(v) = S * N * Phi(v), S = (pi e^2 / m_e c) f lambda (velocity-integrated cross section).
  tau_peak = S N max(Phi); tau_mean = S N int Phi^2 dv (the mean optical depth seen by a photon emitted with the
  same velocity distribution); b_eff = 1 / (sqrt(pi) max Phi) (the Doppler b of a Gaussian with the same peak).
  Sunward: tau seen by atoms at r on the Sun-facing radial line, from the absorbers between r and the domain edge:
  tau_sun(r) = S int_r^R n(r') G(V_r(r) - V_r(r'); sigma_par^2(r) + sigma_par^2(r')) dr'
  (G a normalised Gaussian of the velocity difference). Atoms behind the nucleus see more than this.
N used for the optical depths is the plotted column: N_run(b) * C(b) * Q_user / Q_run (as the brightness).

Line data (named, not fitted):
  O I 130.217 nm (3P2 -> 3S1), f = 0.0520 (the run's tau provenance tag). Upper bound: all O in J = 2; with the
    statistical J = 2:1:0 = 5:3:1 ground-level split the strongest line has 5/9 of that (reported as well).
  H Ly-alpha 121.567 nm, f = 0.4164 (the run's tau provenance tag).
  OH A-X (0,0) 308.5 nm: no line data in the run. Order-of-magnitude upper bound only: the whole (0,0) band
    strength f00 = 1.0e-3 put into one line (real rotational lines carry a fraction of it).
Outputs: <out>/data/optical_depth.json, <out>/figures/optical_depth.png (log-log tau vs b).
Run from any directory on a compute node:
  python3 srcHartley2/i3/RT/optical_depth.py --out DIR [--user-table CSV] [--campaign DIR] [--np NP]

Repository copy (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/optical_depth_122326.py: paths and
options only. The brightness weights of the bin averages follow --user-table (the 2026-12-23 run had the AMPS O I
brightness for case 3, i.e. the 20261219 table). profile(), at() and the constants are used by rt_thick_correction.py.
"""
import json
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
ROOT = HERE.parents[2]                         # AMPS repository root
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
import make_scaled_comparison as S  # noqa: E402  (scaled(), read_user(); the run loader L and helpers H)
import make_figure4 as F4  # noqa: E402  (read_obs(), common options)

L, H = S.L, S.H
np, plt = H.np, H.plt

KB = 1.380649e-23                 # J/K
AMU = 1.66053906660e-27           # kg
PI_E2_MEC = 2.654008854e-6        # pi e^2/(m_e c) in m^2 Hz (0.02654 cm^2 Hz)
LINES = {  # key: (species file, mass amu, f, lambda m, deck sigma0 m^2 or None, note)
    "H": ("H", 1.00794, 0.4164, 121.567e-9, 9.5e-18, "H Ly-alpha 121.567 nm, f = 0.4164"),
    "O": ("O", 15.9994, 0.0520, 130.217e-9, 1.0e-17, "O I 130.217 nm, f = 0.0520, all O in J = 2 (upper bound)"),
    "OH": ("OH", 17.00734, 1.0e-3, 308.5e-9, None, "OH (0,0) 308.5 nm, whole band f00 = 1e-3 in one line "
                                                  "(order-of-magnitude upper bound)"),
}
O_J2_STATISTICAL = 5.0 / 9.0
CASES = (3, 5)
OBS_BINS = {3: [(0.0, 0.2645e5), (0.2645e5, 0.7934e5)], 5: [(0.0, 0.9197e5), (0.9197e5, 2.7591e5)]}  # km


def profile(run, sp, out):
    """Radial profile of species sp: r (m), n (m^-3), V_r (m/s), T_par, T_tan (K) from pic.<sp>.s=*.out=<out>.dat."""
    files = [p for p in (run / "PT/plots").glob(f"pic.{sp}.s=*.out={out}.dat") if "brightness" not in p.name]
    if len(files) != 1:
        raise SystemExit(f"{run}: expected one velocity file for {sp} output {out}, found {files}")
    lines = files[0].read_text().splitlines()
    names = [v.strip().strip('"') for v in lines[0].split("=", 1)[1].split('",')]
    names = [n.strip().strip('"').strip() for n in names]
    col = {n: i for i, n in enumerate(names)}
    rows = np.array([[float(x) for x in ln.split()] for ln in lines[1:] if ln.strip() and ln.lstrip()[0] in "0123456789.-"])
    need = ("X", "Number Density[1/m^3]", "Vx [m/s]", "Parallel Translational Temperature [K]",
            "Tangential Translational Temperature [K]")
    missing = [n for n in need if n not in col]
    if missing:
        raise SystemExit(f"{files[0]}: missing {missing}")
    r, n, v, tp, tt = (rows[:, col[k]] for k in need)
    ok = n > 0
    return {"file": L.rel(files[0]), "sha256": H.sha256(files[0]), "r": r[ok], "n": n[ok],
            "vr": v[ok], "tpar": tp[ok], "ttan": tt[ok]}


def at(p, r):
    """Profile values at radii r (log-r interpolation; n log-log; zero outside the sampled range)."""
    lr, lrp = np.log(r), np.log(p["r"])
    inside = (r >= p["r"][0]) & (r <= p["r"][-1])
    n = np.where(inside, np.exp(np.interp(lr, lrp, np.log(p["n"]))), 0.0)
    return n, np.interp(lr, lrp, p["vr"]), np.interp(lr, lrp, p["tpar"]), np.interp(lr, lrp, p["ttan"])


def los_phi(p, b, mass, r_edge):
    """Column-weighted line-of-sight velocity distribution Phi(v) (s/m) on a velocity grid, and the column."""
    smax = math.sqrt(max(r_edge ** 2 - b ** 2, 0.0))
    s = np.concatenate(([0.0], np.geomspace(max(b * 1e-3, 1.0), smax, 4000)))
    r = np.hypot(b, s)
    n, vr, tp, tt = at(p, r)
    w = np.zeros_like(s)
    w[1:] += 0.5 * np.diff(s)
    w[:-1] += 0.5 * np.diff(s)
    cos, sin = s / r, b / r
    sig2 = KB / (mass * AMU) * (tp * cos ** 2 + tt * sin ** 2)
    sig = np.sqrt(np.maximum(sig2, KB * 10.0 / (mass * AMU)))   # floor: 10 K (sparse cells with ~0 sampled T)
    mu = vr * cos
    a = n * w                                     # both halves (+s and -s) carry the same weight
    keep = a > a.max() * 1e-12
    a, mu, sig = a[keep], mu[keep], sig[keep]
    vmax = float(np.max(np.abs(mu) + 6 * sig))
    dv = float(np.min(sig)) / 6.0
    v = np.arange(-vmax, vmax + dv, dv)
    phi = np.zeros_like(v)
    for k in range(0, len(a), 500):               # chunks: both halves, mean +mu and -mu
        aa, m, sg = a[k:k + 500, None], mu[k:k + 500, None], sig[k:k + 500, None]
        g = (np.exp(-0.5 * ((v - m) / sg) ** 2) + np.exp(-0.5 * ((v + m) / sg) ** 2)) / (math.sqrt(2 * math.pi) * sg)
        phi += np.sum(aa * g, axis=0)
    column = 2.0 * float(np.sum(a))
    phi /= float(np.sum(phi) * dv)
    return v, phi, column


def sunward(p, r0, mass, r_edge):
    """Effective sunward optical depth per unit S for atoms at r0 on the Sun-facing radial line (m^-2 s/m)."""
    r = np.geomspace(r0, r_edge, 3000)
    n, vr, tp, _ = at(p, r)
    _, vr0, tp0, _ = at(p, np.array([r0]))
    s2 = KB / (mass * AMU) * (tp + tp0[0])
    g = np.exp(-0.5 * (vr - vr0[0]) ** 2 / s2) / np.sqrt(2 * math.pi * s2)
    return float(np.trapezoid(n * g, r))


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F4.add_arguments(parser)
    F4.configure(parser.parse_args(argv))
    user = S.read_user()
    res = {"method": __doc__.split("\n\n")[1], "cases": {}}
    bgrid_km = np.geomspace(1e2, 1e6, 61)
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), sharex=True)
    for i, c in enumerate(CASES):
        out = L.output_of(c)
        d = H.load(L.RUNS[c], c, out)
        if d["variants"].get("OH_LOSS") != "SA1982_VH" or not d["converged"]:
            raise SystemExit(f"case {c}: not the converged SA1982_VH output")
        qr = user[c]["q"] / d["q_h2o"]
        u = user[c]
        rc = res["cases"][str(c)] = {"output": out, "q_ratio": qr, "r_edge_km": d["r_edge"] / 1e3, "lines": {}}
        for j, key in enumerate(("H", "O", "OH")):
            sp, mass, f, lam, sig0, note = LINES[key]
            Sint = PI_E2_MEC * f * lam                               # m^3/s
            p = profile(d["run"], sp, out)
            ncol = d["cols"][key][f"Column Density {H.LINE[key] if key in H.LINE else H.KVB} [m^-2]"]
            nplot = ncol * H.edge_of(d, key) * qr                    # the column behind the plotted brightness
            bright = S.scaled(d, key, u)
            rows, check = [], []
            for bkm in bgrid_km:
                b = bkm * 1e3
                if b > 2.0 / 3.0 * d["r_edge"]:
                    break
                v, phi, col_mine = los_phi(p, b, mass, d["r_edge"])
                N = float(H.loglog_interp(np.array([b]), d["b"], nplot)[0])
                Nrun = float(H.loglog_interp(np.array([b]), d["b"], ncol)[0])
                dv = v[1] - v[0]
                rows.append({"b_km": float(bkm), "N_plot_m-2": N, "tau_peak": Sint * N * float(phi.max()),
                             "tau_mean": Sint * N * float(np.sum(phi ** 2) * dv),
                             "b_eff_km_s": 1.0 / (math.sqrt(math.pi) * float(phi.max())) / 1e3,
                             "tau0_run_diagnostic": (sig0 * N) if sig0 else None,
                             "tau_sun_radial": Sint * qr * sunward(p, b, mass, d["r_edge"])})
                check.append(col_mine / Nrun)
            tb = np.array([r["b_km"] for r in rows]) * 1e3
            tm = np.array([r["tau_mean"] for r in rows])
            tpk = np.array([r["tau_peak"] for r in rows])
            ts = np.array([r["tau_sun_radial"] for r in rows])

            def b_at(tau, level):
                above = np.where(tau >= level)[0]
                return float(tb[above[-1]] / 1e3) if above.size else 0.0

            bins = []
            for lo, hi in OBS_BINS[c]:
                lo_m, hi_m = lo * 1e3, hi * 1e3
                grid = np.linspace(max(lo_m, tb[0]), hi_m, 2000)
                br = H.loglog_interp(grid, d["b"], bright)
                tg = np.exp(np.interp(np.log(grid), np.log(tb), np.log(tm)))
                bins.append({"bin_km": [lo, hi], "brightness_weighted_tau_mean": float(np.sum(br * tg) / np.sum(br)),
                             "brightness_fraction_tau_mean_gt_1": float(np.sum(br[tg > 1]) / np.sum(br)),
                             "brightness_fraction_tau_mean_gt_0.1": float(np.sum(br[tg > 0.1]) / np.sum(br))})
            rc["lines"][key] = {"line": note, "S_m3_s-1": Sint, "velocity_profile": p["file"],
                                "velocity_profile_sha256": p["sha256"],
                                "column_check_profile_over_run_median": float(np.median(check)),
                                "b_km_where_tau_mean_ge_1": b_at(tm, 1.0), "b_km_where_tau_mean_ge_0.1": b_at(tm, 0.1),
                                "b_km_where_tau_sun_ge_1": b_at(ts, 1.0), "b_km_where_tau_sun_ge_0.1": b_at(ts, 0.1),
                                "observation_bins": bins, "rows": rows}
            if key == "O":
                rc["lines"][key]["statistical_J2_factor"] = O_J2_STATISTICAL
            ax = axes[i, j]
            ax.loglog(tb / 1e3, tm, color="#0b0b0b", lw=2, label="τ mean (run velocities)")
            ax.loglog(tb / 1e3, tpk, color="#0b0b0b", lw=1.2, ls="--", label="τ peak (run velocities)")
            if sig0:
                ax.loglog(tb / 1e3, [r["tau0_run_diagnostic"] for r in rows], color="#2a6fdb", lw=1.4, ls=":",
                          label="τ0 run diagnostic (fixed b)")
            ax.loglog(tb / 1e3, ts, color="#d9480f", lw=1.4, ls="-.", label="τ sunward (radial)")
            for lo, hi in OBS_BINS[c]:
                ax.axvspan(max(lo, 1e2), hi, color="#e4e3df", zorder=0)
            ax.axhline(1.0, color="#52514e", lw=0.8)
            ax.axhline(0.1, color="#52514e", lw=0.8, ls=":")
            ax.set_ylim(1e-3, 3e2)
            ax.set_title(f"case {c}  {key}" + ("  (upper bound)" if key == "OH" else ""), fontsize=11)
            if i == 1:
                ax.set_xlabel("impact parameter / radius (km)")
            if j == 0:
                ax.set_ylabel("optical depth")
            print(f"case {c} {key:2s}: tau_mean >= 1 to {b_at(tm, 1.0):.3g} km, >= 0.1 to {b_at(tm, 0.1):.3g} km; "
                  f"sunward >= 1 to {b_at(ts, 1.0):.3g} km; column check {np.median(check):.3f}; bins "
                  + "; ".join(f"<tau> {x['brightness_weighted_tau_mean']:.3g}, f(tau>1) "
                              f"{x['brightness_fraction_tau_mean_gt_1']:.2f}" for x in bins))
    axes[0, 0].legend(fontsize=8, loc="lower left")
    fig.text(0.5, 0.005, "Grey bands: the first two observation bins of the archive plots. OH: whole (0,0) band "
             "strength in one line (upper bound). O: all O in J = 2 (upper bound; statistical split 5/9 of it).",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(L.out_path("figures/optical_depth.png"), dpi=150)
    res["inputs"] = {"campaign": L.rel(L.CAMPAIGN), "user_table": L.rel(S.USER), "user_table_sha256": H.sha256(S.USER),
                     "script": L.rel(__file__), "script_sha256": H.sha256(Path(__file__))}
    L.out_path("data/optical_depth.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
