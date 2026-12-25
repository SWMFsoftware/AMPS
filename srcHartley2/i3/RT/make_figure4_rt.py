#!/usr/bin/env python3
"""Figure-4 comparison plots (122326.zip: cases 3 and 5; H Ly-alpha, O I 130.4 nm, OH (0,0)) with the optically thin
model and the radiative-transfer-corrected model, in the archive format (linear x, log y) and log-log.

Repository version (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/make_figure4_o3g105_rt_122326.py
(user request 2026-12-24: "add the RT-corrected curve to the g=1.05e-6 plots"): paths and options are new; the
one-off check of the thin curves against the earlier CSV is dropped (make_figure4.py makes the same thin curves).

Curves (red), per case and line; no AMPS rerun and no Monte Carlo here:
- solid: the optically thin model, scaled() of ../tools/make_scaled_comparison.py with --user-table (default
  ../tools/inputs/user_q_h2o_and_g_20261224.csv): B = g_user * N_AMPS(b) * C_edge(b) * Q_user / Q_run * 1e-10 R
  (/1e3 for kR); case 3 O I g = 1.05e-6 s^-1, case 5 O I g = 5e-6 s^-1 in that table;
- dashed: thin model x C(rho), with C the RT correction of --rt-json (default reference/rt_correction_20261223.json,
  the production run of 2026-12-23, job 248338; or the output of rt_thick_correction.py): azimuthal average, H Ly-alpha
  and O I 130.4 with all O in J=2 (the baseline). C is interpolated log-log in rho onto the AMPS impact-parameter grid
  (finite positive bins; np.interp clamps at the ends). C is a ratio: a constant g cancels, and the optical depth uses
  the run's density x Q_user/Q_run, so C does not depend on the O I g. C is not smoothed: its per-rho Monte Carlo noise
  is visible where the curve is steep (inside ~1e3 km).
- OH (0,0): optically thin (tau_mean <= 0.12 in the first bin, an upper bound; optical_depth.py), no RT curve.
Check (stop on failure): bin-1 RT/thin recomputed here equals the rt_thick_correction bin value to |diff| <= C_ROUND_TOL
for the lines whose thin model is of the same kind (g x column, or the AMPS brightness) as in the RT run. The JSON
stores C rounded to 4 decimals (|dC| <= 5e-5 at every rho node, also after the log-log interpolation, to first order),
while the RT run's bin values used the unrounded C; a bin mean of C is a weighted average, so its error is <= 5e-5.
Observations (black): --obs (default ../tools/inputs/iuvs_archive122326_digitized.csv, raster digitization of the
archive's plots).
Outputs (<out>/): case{3,5}_{H,O,OH}_rt.png (200 dpi) and .eps, the same with _rt_loglog, figure4_combined_rt.png,
figure4_combined_rt_loglog.png, figure4_rt_values.json.
Run from any directory (on Voyager on a compute node):
  python3 srcHartley2/i3/RT/make_figure4_rt.py --out DIR [--rt-json JSON] [--user-table CSV] [--campaign DIR]
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
sys.path.insert(0, str(HERE.parent / "tools"))
import make_figure4 as F  # noqa: E402  (draw, read_obs, PANEL, CASES, LINES, sha256, RED, X_LOG_MIN, to_loglog)
G = F                                          # the log-log helpers are in make_figure4 as well

S, L, H = F.S, F.L, F.H
np, plt = H.np, H.plt
from matplotlib.lines import Line2D  # noqa: E402

ROOT = F.ROOT
RTJSON = HERE / "reference/rt_correction_20261223.json"   # --rt-json
RT_TAG = {"H": "H", "O": "O_J2"}                     # OH: no RT correction
SECTOR = "azimuthal_average"
C_ROUND_TOL = 6e-5                                   # 5e-5 rounding bound of the stored C, + margin for interpolation
KEY_THIN = "optically thin"
KEY_RT = "with radiative transfer"
NOTE_OH = "optically thin; no RT correction"
LEGEND_BELOW = ("Red solid: model, optically thin.   Red dashed: model with the radiative-transfer correction "
                "(azimuthal average; O I with all O in J=2).   OH(0,0): optically thin, no correction.   "
                "{case3}   Black: IUVS (digitized from the archive plots).")


def gtxt(g):
    """1.05e-06 -> '1.05e-6' (legend text)."""
    m, e = f"{g:.6e}".split("e")
    return f"{float(m):g}e{int(e)}"


def case3_text(u):
    g = u["g"]["O"]
    if g is None:
        return "Case 3 O I: AMPS O I brightness $\\times$ Q$_{user}$/Q$_{run}$."
    return f"Case 3 O I: g = {gtxt(g)} s$^{{-1}}$ $\\times$ column."


def kind(u, key):
    """Kind of thin model: the AMPS O I brightness (velocity-dependent g) or g x column."""
    return "amps_brightness" if (key == "O" and u["g"]["O"] is None) else "g_x_column"


def corr_curve(d, rho, C):
    """C(rho) on the AMPS impact-parameter grid d['b'] (m): log-log interpolation, finite positive bins."""
    ok = np.isfinite(C) & (C > 0)
    return np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rho[ok]), np.log(C[ok])))


def panel(ax, c, key, d, ys, yr, ob, u, loglog, key_inside):
    obd = dict(ob, xl=np.maximum(ob["xl"], G.X_LOG_MIN)) if loglog else ob
    F.draw(ax, c, key, d, ys, obd, u, True)
    if yr is not None:
        bb = d["b"] / 1e8
        P = F.PANEL[key]
        ok = np.isfinite(yr) & (yr > 0)
        beyond = np.where(ok & (bb > P["xmax"]))[0]
        ok &= bb <= (bb[beyond[0]] if beyond.size else np.inf)
        ax.plot(bb[ok], yr[ok], color=F.RED, lw=1.6, ls=(0, (5, 3)), zorder=3)
    if loglog:
        G.to_loglog(ax, key, d, ys, True)
    if key_inside:
        if yr is not None:
            ax.legend(handles=[Line2D([], [], color=F.RED, lw=1.6, label=KEY_THIN),
                               Line2D([], [], color=F.RED, lw=1.6, ls=(0, (5, 3)), label=KEY_RT)],
                      loc="upper right", bbox_to_anchor=(0.995, 0.86), frameon=False, fontsize=12, handlelength=2.6)
        else:
            ax.text(0.985, 0.815, NOTE_OH, transform=ax.transAxes, ha="right", va="top", fontsize=12)


def main(argv=None):
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.default": "regular", "axes.unicode_minus": False,
                         "ps.fonttype": 42, "axes.edgecolor": "black", "axes.labelcolor": "black",
                         "xtick.color": "black", "ytick.color": "black", "text.color": "black",
                         "xtick.labelcolor": "black", "ytick.labelcolor": "black", "axes.grid": False})
    import argparse
    global RTJSON
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F.add_arguments(parser)
    parser.add_argument("--rt-json", type=Path, default=RTJSON, help="RT correction (default: %(default)s)")
    args = parser.parse_args(argv)
    F.configure(args)
    RTJSON = Path(args.rt_json).resolve()
    runs, _, _ = L.load_runs()
    user = S.read_user()
    ucase = {c: user[c] for c in F.CASES}
    obs = F.read_obs()
    rt = json.loads(RTJSON.read_text())
    # thin-model kind of each RT entry; a JSON without the field is the 2026-12-23 production run, made with the
    # 20261219 table: case 3 O I from the AMPS brightness, all other lines g x column
    kinds = {(e["case"], e["line"]): e.get("thin_model_kind", "amps_brightness" if (e["case"] == 3 and e["line"] != "H")
                                             else "g_x_column") for e in rt["results"]}
    rho = np.array(rt["rho_km"], dtype=float)
    Cs = {(e["case"], e["line"]): np.array(e[SECTOR]["C"], dtype=float) for e in rt["results"]}
    prodbins = {(e["case"], e["line"]): e[SECTOR]["bins"] for e in rt["results"]}

    thin, corr, checks = {}, {}, {}
    values = {"inputs": {
        "rt_correction": L.rel(RTJSON), "rt_correction_sha256": F.sha256(RTJSON),
        "user_table": L.rel(S.USER), "user_table_sha256": F.sha256(S.USER), "campaign": L.rel(L.CAMPAIGN),
        "observations": L.rel(F.OBS), "observations_sha256": F.sha256(F.OBS),
        "script": L.rel(__file__), "script_sha256": F.sha256(__file__),
        "thin_script": L.rel(F.__file__), "thin_script_sha256": F.sha256(F.__file__)},
        "rt_selection": f"{SECTOR}; H: H, O: O_J2 (all O in J=2); OH: none",
        "case3_o_thin_model": F.o_model(ucase[3]), "cases": {}}
    for c in F.CASES:
        d, u = runs[c], ucase[c]
        vc = values["cases"][str(c)] = {"lines": {}}
        for key in F.LINES:
            ys = S.scaled(d, key, u)
            thin[c, key] = ys
            tag = RT_TAG.get(key)
            yr = ys * corr_curve(d, rho, Cs[c, tag]) if tag else None
            corr[c, key] = yr
            ob = obs[c, key]
            rows = []
            for k_, (a_, b_) in enumerate(zip(ob["xl"], ob["xu"])):
                t1 = H.bin_average(d["b"], ys, a_ * 1e8, b_ * 1e8)
                row = {"bin": int(ob["bin"][k_]), "x_1e5km": float(ob["x"][k_]), "obs": float(ob["y"][k_]),
                       "thin_over_obs_bin_mean": t1 / ob["y"][k_]}
                if tag:
                    r1 = H.bin_average(d["b"], yr, a_ * 1e8, b_ * 1e8)
                    row.update({"rt_over_thin_bin_mean": r1 / t1, "rt_over_obs_bin_mean": r1 / ob["y"][k_]})
                rows.append(row)
            inside = ob["x"] * 1e8 <= d["b"][np.isfinite(ys) & (ys > 0)].max()
            gm = lambda v: float(np.exp(np.mean(np.log(np.asarray(v)[np.isfinite(v)]))))
            tc = np.full(len(ob["x"]), np.nan)
            tc[inside] = H.loglog_interp(ob["x"][inside] * 1e8, d["b"], ys) / ob["y"][inside]
            ent = {"bins": rows, "geomean_thin_over_obs_bin_mean": gm([r["thin_over_obs_bin_mean"] for r in rows]),
                   "geomean_thin_over_obs_centre": gm(tc)}
            if tag:
                rc = np.full(len(ob["x"]), np.nan)
                rc[inside] = H.loglog_interp(ob["x"][inside] * 1e8, d["b"], yr) / ob["y"][inside]
                ent.update({"geomean_rt_over_obs_bin_mean": gm([r["rt_over_obs_bin_mean"] for r in rows]),
                            "geomean_rt_over_obs_centre": gm(rc)})
                if kinds[c, tag] == kind(u, key):     # same kind of thin model as in the RT run: C must agree
                    p1 = prodbins[c, tag][0]["rt_over_thin"]
                    checks[f"case{c}_{key}_bin1_rt_over_thin_vs_production"] = [rows[0]["rt_over_thin_bin_mean"], p1]
                    if abs(rows[0]["rt_over_thin_bin_mean"] - p1) > C_ROUND_TOL:
                        raise SystemExit(f"case {c} {key}: bin-1 RT/thin {rows[0]['rt_over_thin_bin_mean']} != {p1}")
            vc["lines"][key] = ent
            for ll in (False, True):
                fig, ax = plt.subplots(figsize=(8.0, 6.0))
                panel(ax, c, key, d, ys, yr, ob, u, ll, True)
                fig.subplots_adjust(left=0.15, right=0.95, bottom=0.155, top=0.95)
                for ext, kw in (("png", {"dpi": 200}), ("eps", {})):
                    fig.savefig(L.out_path(f"case{c}_{key}_rt{'_loglog' if ll else ''}.{ext}"), **kw)
                plt.close(fig)
            msg = f"case {c} {key:2s}: thin/obs {ent['geomean_thin_over_obs_bin_mean']:.3f} (bin mean)"
            if tag:
                msg += (f", RT/obs {ent['geomean_rt_over_obs_bin_mean']:.3f}; bin 1 RT/thin "
                        f"{rows[0]['rt_over_thin_bin_mean']:.3f}, thin/obs {rows[0]['thin_over_obs_bin_mean']:.3f}, "
                        f"RT/obs {rows[0]['rt_over_obs_bin_mean']:.3f}")
            print(msg)
    values["checks"] = checks
    for ll in (False, True):
        fig, axes = plt.subplots(2, 3, figsize=(24.0, 12.6))
        for i, c in enumerate(F.CASES):
            for j, key in enumerate(F.LINES):
                panel(axes[i, j], c, key, runs[c], thin[c, key], corr[c, key], obs[c, key], ucase[c], ll, False)
        fig.subplots_adjust(left=0.06, right=0.985, bottom=0.11, top=0.97, wspace=0.27, hspace=0.3)
        fig.text(0.5, 0.012, LEGEND_BELOW.format(case3=case3_text(ucase[3])), ha="center", va="bottom", fontsize=13)
        fig.savefig(L.out_path(f"figure4_combined_rt{'_loglog' if ll else ''}.png"), dpi=150)
        plt.close(fig)
    L.out_path("figure4_rt_values.json").write_text(json.dumps(values, indent=1))
    print("checks:", json.dumps(checks))


if __name__ == "__main__":
    main()
