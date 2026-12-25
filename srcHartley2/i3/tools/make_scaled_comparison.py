#!/usr/bin/env python3
"""AMPS brightness rescaled to user-given Q(H2O) and effective g-factors, compared with MAVEN/IUVS
(user request 2026-12-19), in a linear and a log-log version.

Copy of validation_runs/i3_qfit_campaign_20261123/report_20261124/scripts/make_scaled_comparison.py (2026-12-21),
made to run from git on 2026-12-24: paths and options only, the computation is unchanged (--user-table and the
options of make_qfit_comparison_linlog.py). Its scaled() and read_user() are used by make_figure4.py and ../RT.

Inputs
- Runs: the converged SA1982_VH runs of the q-fit campaign (make_qfit_comparison_linlog.py, whose loader, checks and
  options are reused: SA1982_VH, converged; by default ratios equal to the campaign's expected_results.json).
- --user-table (default inputs/user_q_h2o_and_g_20261224.csv): Q(H2O) with its uncertainty and the OH (0-0) and H Lyman-alpha g
  (photons s^-1 at the case r_h) given by the user. The Table-2 rows are assigned to cases 1-6 by order; the
  script checks that the intervals between the rows agree within 0.2 d with those between the mid-times of
  the case observations (srcHartley2/i3/reference/i3_cases.csv), and that (r, V) of the g table equal the
  r_h and rdot of each run.

Scaling (linear in Q(H2O); collisions are not rerun)
- OH and H:  B [R] = g_user * N_AMPS(b) * C(b) * Q_user / Q_run * 1e-10,
  N_AMPS = column density of the brightness table (m^-2), C = edge-correction factor N_full/N_trunc
  (srcHartley2/visualization/comet_edge_correction.py; a column ratio, independent of Q and g). The AMPS
  velocity-dependent g is replaced by the single user g. The script checks that the AMPS tables obey
  B[R] = g_eff * N * 1e-10.
- O I 130.4 nm (direct KVB2022 + Ly-beta Bowen): where the user gives an effective O I g (column
  g_oi1304_s-1; 5e-6 s^-1 for case 6 (2026-12-19) and case 5 (2026-12-21); 1.05e-6 s^-1 for case 3 (2026-12-24,
  table version 20261224)), B [R] = g_user * N_O * C_O * Q_user/Q_run
  * 1e-10, replacing the AMPS direct + Bowen g; otherwise only Q is rescaled:
  B = B_AMPS(b) * C_O(b) * Q_user / Q_run (AMPS O I g-factors kept).
- Figures show only the rescaled model (user request 2026-12-21: "show only the scaled model results without
  the original ones"); band: Q_user +- sigma. O I panels without an IUVS profile quote the rescaled brightness at
  2e4 km (left edge of the log-log axis) and 1e5 km. The rescaled/as-run factors (Q x.., g x..) are written to
  the JSON only (see factors()).
- Sensitivity (JSON and README only): keeping the AMPS velocity dependence of g and rescaling it so that
  the bulk g (at rdot) equals the user g: B = B_AMPS * C * Q_user/Q_run * g_user/g_bulk_AMPS, g_bulk from
  inputs/oh_h_gfactor_cases_final.csv (copy of the report's data/oh_h_gfactor_cases_final.csv).
model/obs: OH and H at the IUVS point centres (log-log interpolation); O (case 5) model mean over each bin.

Outputs (<out>/plots, <out>/data):
  scaled_q_g_vs_iuvs_{loglog,linear}.png, scaled_q_g_model_over_iuvs_{loglog,linear}.png,
  scaled_q_g_vs_iuvs_points.csv, scaled_q_g_vs_iuvs.json
Run from any directory:
    python3 srcHartley2/i3/tools/make_scaled_comparison.py --out DIR [--user-table CSV] [--campaign DIR] [--np NP]
Reads run output only; writes only under <out>/plots and <out>/data; refuses to overwrite a file (--force).
"""
import csv
import json
import sys
from datetime import datetime
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_qfit_comparison_linlog as L  # noqa: E402  (loader, checks, ratio figure; imports T and H)

H, T = L.H, L.T
np, plt, Line2D = H.np, H.plt, H.Line2D
INK, MUTED, S1 = H.INK, H.MUTED, H.S1
OKEY, CASES, X_LOG = L.OKEY, L.CASES, L.X_LOG
ROOT = L.ROOT
USER = L.HERE / "inputs/user_q_h2o_and_g_20261224.csv"      # --user-table
GTAB = L.HERE / "inputs/oh_h_gfactor_cases_final.csv"        # bulk g of the runs (sensitivity entry only)
CASES_CSV = ROOT / "srcHartley2/i3/reference/i3_cases.csv"
TAG = "scaled_q_g"


def read_user():
    rows = {int(r["case"]): r for r in H.read_commented_csv(USER)}
    ref = {int(r["case_id"]): r for r in csv.DictReader(open(CASES_CSV))}

    def mid(r):
        t0, t1 = (datetime.fromisoformat(r[k].replace("Z", "+00:00"))
                  for k in ("observation_start_utc", "observation_end_utc"))
        return (t0.timestamp() + t1.timestamp()) / 2 / 86400.0

    user = {}
    for c in CASES:
        u = rows[c]
        dt_user = float(u["t_minus_perihelion_d"]) - float(rows[1]["t_minus_perihelion_d"])
        dt_obs = mid(ref[c]) - mid(ref[1])
        if abs(dt_user - dt_obs) > 0.2:
            raise SystemExit(f"case {c}: Table-2 interval {dt_user:.2f} d vs observation mid-times {dt_obs:.2f} d")
        user[c] = {"q": float(u["q_h2o_1e28_s-1"]) * 1e28, "q_sigma": float(u["q_h2o_sigma_1e28_s-1"]) * 1e28,
                   "g": {"OH": float(u["g_oh00_s-1"]), "H": float(u["g_h_lya_s-1"]),
                         "O": float(u["g_oi1304_s-1"]) if u.get("g_oi1304_s-1", "").strip() else None},
                   "r": float(u["r_au"]), "v": float(u["v_km_s"]), "t_d": float(u["t_minus_perihelion_d"]),
                   "dt_obs_d": dt_obs, "dt_user_d": dt_user}
    return user


def add_user_argument(parser):
    parser.add_argument("--user-table", type=Path, default=USER,
                        help="Q(H2O) and g-factor table (default: %(default)s)")


def configure_user(args):
    global USER
    USER = Path(args.user_table).resolve()


def check_tables(d, c):
    """AMPS brightness tables: B[R] = g_eff * N * 1e-10 (the convention used for the rescaling)."""
    lines = [(sp, H.LINE[sp]) for sp in ("OH", "H")] + [("O", H.KVB), ("O", H.BOWEN)]
    for sp, line in lines:
        col = d["cols"][sp]
        n = col[f"Column Density {line} [m^-2]"]
        g = col[f"Effective Photon g Factor {line} [s^-1]"]
        b = col[f"Brightness {line} [R]"]
        ok = n > 0
        if not np.allclose(b[ok], g[ok] * n[ok] * 1e-10, rtol=1e-6, atol=0):
            raise SystemExit(f"case {c} {sp}: brightness table is not g_eff * N * 1e-10")


def scaled(d, key, u, factor=1.0):
    """Rescaled, edge-corrected brightness: OH and H in kR (user g); O in R (user g if given, else Q only)."""
    qr = factor * u["q"] / d["q_h2o"]
    if key == "O" and u["g"]["O"] is None:
        return T.corrected(d, OKEY) * qr
    if key == "O":
        n = d["cols"]["O"][f"Column Density {H.KVB} [m^-2]"]
        return u["g"]["O"] * n * H.edge_of(d, "O") * qr * 1e-10
    n = d["cols"][key][f"Column Density {H.LINE[key]} [m^-2]"]
    return u["g"][key] * n * H.edge_of(d, key) * qr * 1e-10 / 1e3


def model_at(d, key, p, y):
    m = np.full(len(p["x"]), np.nan)
    if key == "O":
        m[:] = [H.bin_average(d["b"], y, a * 1e8, b * 1e8) for a, b in zip(p["xl"], p["xu"])]
    else:
        m[p["inside"]] = H.loglog_interp(p["x"][p["inside"]] * 1e8, d["b"], y)
    return m


O_G_CASES = []                                # cases with a user O I g (filled in main)
FACTOR_B = (2e7, 2.0 / 3.0)                   # factor range: b from 2e4 km (m) to this fraction of the domain radius
O_QUOTE_KM = (2e4, 1e5)                       # O I values quoted where there is no IUVS profile (inside both axes)


def factors(d, key, u):
    """Rescaled curve over the AMPS-as-run curve (JSON only; the figures show only the rescaled model).
    ys/yrun = (Q_user/Q_run) * (g_user/g_AMPS(b)) (the edge correction cancels), over FACTOR_B; g_AMPS is the
    g applied along the line of sight and varies with b where the line is velocity-sensitive. O I without a
    user g: g factor 1 (only Q rescaled)."""
    b = d["b"]
    ys = scaled(d, key, u)
    yrun = T.corrected(d, OKEY if key == "O" else key)
    ok = (b >= FACTOR_B[0]) & (b <= FACTOR_B[1] * d["r_edge"]) & (yrun > 0) & np.isfinite(ys)
    f = ys[ok] / yrun[ok]
    qr = u["q"] / d["q_h2o"]
    return {"b_range_m": [FACTOR_B[0], FACTOR_B[1] * d["r_edge"]], "q_factor": qr,
            "g_factor_min": float(f.min() / qr), "g_factor_max": float(f.max() / qr),
            "total_min": float(f.min()), "total_max": float(f.max())}


def amps_g_o(d):
    """Column-weighted AMPS O I 130.4 effective g (direct KVB2022 + Bowen) over b <= 2/3 of the domain, s^-1."""
    b = d["b"]
    n = d["cols"]["O"][f"Column Density {H.KVB} [m^-2]"]
    ok = (b <= 2.0 / 3.0 * d["r_edge"]) & (n > 0)
    return float(1e10 * np.trapezoid(H.bright(d, OKEY)[ok] * b[ok], b[ok]) / np.trapezoid(n[ok] * b[ok], b[ok]))


def o_note():
    """Footnote text for the cases with a user O I g, grouped by g value."""
    groups = {}
    for c, g in O_G_CASES:
        groups.setdefault(g, []).append(c)
    return ", ".join(f"case{'s' if len(cs) > 1 else ''} {' and '.join(map(str, cs))}: B = g $\\times$ N$_O$ $\\times$ "
                     f"edge corr. $\\times$ Q/Q$_{{run}}$ with the given g = {H.sci(g, 1)} s$^{{-1}}$"
                     for g, cs in groups.items()) or "none"


def clear_text(fig, panels, pad=0.025):
    """Raise the top of each panel's y-axis until no curve, Q band or IUVS point (with its bars) lies under
    the panel text (the text box is opaque and would hide data). Works in axes-fraction coordinates after the
    layout: the text is anchored in axes coordinates, so its box does not move when the y-limit changes.
    panels: (ax, text, [(x_lo, x_hi, y_top), ...]) in data units; pad: margin in axes fraction (covers the
    1.5-pt bbox pad)."""
    renderer = fig.canvas.get_renderer()
    for ax, txt, segs in panels:
        box = txt.get_window_extent(renderer).transformed(ax.transAxes.inverted())
        x0 = ax.transData.inverted().transform(ax.transAxes.transform((box.x0 - pad, 0.0)))[0]
        under = [yt[xh >= x0] for xl, xh, yt in segs]
        under = np.concatenate(under) if under else np.empty(0)
        under = under[np.isfinite(under)]
        if under.size == 0:
            continue
        ymax, f0 = under.max(), box.y0 - pad
        bot, top = ax.get_ylim()
        if ax.get_yscale() == "log":
            need = 10.0 ** (np.log10(bot) + (np.log10(ymax) - np.log10(bot)) / f0)
        else:
            need = bot + (ymax - bot) / f0
        if need > top:
            ax.set_ylim(bot, need)


def draw_grid(runs, pts, spts, ssum, user, linear, path):
    fig, axes = plt.subplots(3, 6, figsize=(19, 11.4), dpi=300)
    panels = []
    for j, c in enumerate(CASES):
        d, u = runs[c], user[c]
        r_plot = 2.0 / 3.0 * d["r_edge"]
        bb = d["b"]
        xmax_case = L.nice_ceil(1.08 * max(pts[c, sp]["xu"].max() for sp in ("OH", "H")))
        for i, key in enumerate(("OH", "H", "O")):
            ax = axes[i, j]
            p = pts.get((c, key))
            xmin = 0.0 if linear else X_LOG[0]
            xmax = (L.nice_ceil(1.08 * p["xu"].max()) if p is not None else xmax_case) if linear else X_LOG[1]
            ok = (bb <= r_plot) & (bb / 1e8 >= xmin) & (bb / 1e8 <= xmax)
            ys = scaled(d, key, u)
            ok &= np.isfinite(ys) & (ys > 0)
            x = bb[ok] / 1e8
            rel = u["q_sigma"] / u["q"]
            ax.fill_between(x, ys[ok] * (1 - rel), ys[ok] * (1 + rel), color=S1, alpha=0.22, lw=0, zorder=2)
            ax.plot(x, ys[ok], color=S1, lw=1.6, zorder=4)
            qtxt = f"Q(H$_2$O) = {H.sci(u['q'])} s$^{{-1}}$"
            if p is not None:
                xerr = [p["x"] - np.maximum(p["xl"], xmin), p["xu"] - p["x"]]
                ax.errorbar(p["x"], p["y"], yerr=[p["y"] - p["yl"], p["yu"] - p["y"]], xerr=xerr, fmt="o",
                            ms=3.6, color=INK, ecolor=MUTED, elinewidth=0.7, capsize=0, zorder=5)
                s = ssum[c, key]
                text = (f"model/IUVS: {s['geomean']:.2f} (geo. mean),\n"
                        f"{s['min']:.2f}-{s['max']:.2f} over {s['n_points']} "
                        f"{'bins (bin means)' if key == 'O' else 'points'}")
            else:
                oc = [float(H.loglog_interp(np.array([km * 1e3]), bb, ys)[0]) for km in O_QUOTE_KM]
                text = (f"no MAVEN/IUVS O I profile\n"
                        f"{oc[0]:.3g} R at 2$\\times$10$^4$ km,\n{oc[1]:.3g} R at 10$^5$ km")
            if key == "O" and u["g"]["O"] is not None:
                head = (f"{qtxt}\ng = {H.sci(u['g']['O'], 1)} s$^{{-1}}$ (AMPS O I g:\n"
                        f"{H.sci(amps_g_o(d), 2)} s$^{{-1}}$, direct + Bowen)")
            elif key == "O":
                head = f"{qtxt}\nAMPS O I g (only Q rescaled)"
            else:
                head = f"{qtxt}\ng = {H.sci(u['g'][key])} s$^{{-1}}$"
            txt = ax.text(0.97, 0.96, head + "\n" + text, transform=ax.transAxes, ha="right", va="top", color=INK,
                    fontsize=6.9, linespacing=1.45, zorder=6,
                    bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none", "pad": 1.5})
            segs = [(x, x, ys[ok] * (1 + rel))]
            if p is not None:
                segs.append((np.maximum(p["xl"], xmin), p["xu"], p["yu"]))
            panels.append((ax, txt, segs))
            if linear:
                ax.set_xlim(0.0, xmax)
                xref = p["x"].min() if p is not None else 0.04 * xmax
                yref = float(H.loglog_interp(np.array([xref * 1e8]), bb, ys)[0]) * (1 + rel)
                ax.set_ylim(0.0, 1.6 * max(yref, p["yu"].max() if p is not None else 0.0))
            else:
                ax.set_xscale("log"); ax.set_yscale("log")
                ax.set_xlim(*X_LOG)
                if key == "O":
                    lo, hi = ys[ok].min(), ys[ok].max()
                    if p is not None:
                        lo, hi = min(lo, p["y"].min()), max(hi, p["yu"].max())
                    ax.set_ylim(0.4 * lo, 14.0 * hi)
                else:
                    win = (x > 0.2) & (x < 20.0)
                    lo = min(p["y"].min(), ys[ok][win].min())
                    hi = max(p["yu"].max(), ys[ok][x > 0.2].max())
                    ax.set_ylim(max(1e-3, 0.4 * lo), 10.0 * hi)
            H.style(ax)
            name = {"OH": "OH (0-0)", "H": "H Lyman-alpha", "O": "O I 130.4 nm"}[key]
            ax.set_title(T.title(c, name, d), color=INK, loc="left", fontsize=8.4, linespacing=1.35)
            if i == 2:
                ax.set_xlabel("Distance from comet (10$^5$ km)")
            if j == 0:
                ax.set_ylabel({"OH": "OH brightness (kR)", "H": "H brightness (kR)",
                               "O": "O I 130.4 nm brightness (R)"}[key])
    handles = [Line2D([], [], color=INK, ls="none", marker="o", ms=3.6, label="MAVEN/IUVS"),
               Line2D([], [], color=S1, lw=1.6, label="AMPS rescaled to the given Q(H$_2$O) and g (band: Q $\\pm$ 1$\\sigma$)")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.032), ncol=2, frameon=False, fontsize=8.0)
    outs = ", ".join(str(runs[c]["out"]) for c in CASES)
    scale = ("Linear axes; the distance axis of each panel ends just past the last IUVS bin." if linear
             else "Log-log axes.")
    fig.text(0.5, 0.004,
             f"{L.CAMPAIGN_LABEL} (SA1982_VH), converged output of each run ({outs}), rescaled linearly in Q(H$_2$O) "
             "(collisions not rerun). OH and H: B = g $\\times$ N$_{AMPS}$ $\\times$ edge correction $\\times$ "
             f"Q/Q$_{{run}}$ with the given g (replaces the AMPS velocity-dependent g). {scale}\n"
             f"O I 130.4 nm: AMPS direct (KVB2022) + Ly$\\beta$ Bowen $\\times$ Q/Q$_{{run}}$, except {o_note()}. Curves edge-corrected, "
             "drawn to 2/3 of the domain radius; optically thin. model/IUVS: OH and H at the point centre, O mean over each bin.",
             ha="center", va="bottom", color=MUTED, fontsize=7.6, linespacing=1.4)
    for _ in range(2):                        # second pass: the first y-limit change can move tick labels
        fig.tight_layout(rect=(0, 0.06, 1, 1))
        clear_text(fig, panels)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    L.add_arguments(parser)
    add_user_argument(parser)
    args = parser.parse_args(argv)
    L.configure_from(args)
    configure_user(args)
    runs, pts, summ = L.load_runs()
    user = read_user()
    O_G_CASES[:] = [(c, user[c]['g']['O']) for c in CASES if user[c]['g']['O'] is not None]
    gtab = {int(r["case"]): r for r in H.read_commented_csv(GTAB)}
    spts, ssum, alt = {}, {}, {}
    for c in CASES:
        d, u = runs[c], user[c]
        if abs(u["r"] - d["rh"]) > 1e-9 or abs(u["v"] - d["rdot"]) > 1e-9:
            raise SystemExit(f"case {c}: g table (r, V) = ({u['r']}, {u['v']}) is not the run's ({d['rh']}, {d['rdot']})")
        check_tables(d, c)
        for key in ("OH", "H", "O"):
            if (c, key) not in pts:
                continue
            p = dict(pts[c, key])
            p["model"] = model_at(d, key, p, scaled(d, key, u))
            spts[c, key] = p
            ssum[c, key] = L.summary(p)
            if key != "O":
                g_bulk = float(gtab[c][f"{key}_g_bulk_rh"])
                ya = T.corrected(d, key) * u["q"] / d["q_h2o"] * u["g"][key] / g_bulk
                pa = dict(pts[c, key]); pa["model"] = model_at(d, key, pa, ya)
                alt[c, key] = dict(L.summary(pa), g_bulk_amps_rh=g_bulk)
        print(f"case {c}: Q {u['q']:.3g} (run {d['q_h2o']:.4g}, x{u['q'] / d['q_h2o']:.3f}); model/obs "
              f"OH {ssum[c, 'OH']['geomean']:.3f} (as run {summ[c, 'OH']['geomean']:.3f}), "
              f"H {ssum[c, 'H']['geomean']:.3f} (as run {summ[c, 'H']['geomean']:.3f})"
              + (f", O {ssum[c, 'O']['geomean']:.3f}" if (c, "O") in ssum else ""))

    written = []
    outs = ", ".join(str(runs[c]["out"]) for c in CASES)
    for linear in (False, True):
        tag = "linear" if linear else "loglog"
        name = f"{TAG}_vs_iuvs_{tag}.png"
        draw_grid(runs, pts, spts, ssum, user, linear, L.out_path(f"plots/{name}"))
        written.append(f"plots/{name}")
        name = f"{TAG}_model_over_iuvs_{tag}.png"
        note = (f"AMPS ({L.CAMPAIGN_LABEL}, SA1982_VH, outputs {outs}) rescaled to the given Q(H$_2$O) and g: OH and H "
                "B = g $\\times$ N $\\times$ edge corr. $\\times$ Q/Q$_{run}$; O I Q-scaled only, "
                f"except {o_note()}. "
                f"{'Linear axes.' if linear else 'Log-log axes.'}\nBars: IUVS uncertainty where given. The 1$\\sigma$ "
                "of Q (2-8%) moves all points of a case together. OH and H: model at the point centre; O: model mean over "
                "each IUVS bin.")
        L.draw_ratio(runs, spts, ssum, linear, L.out_path(f"plots/{name}"), note=note)
        written.append(f"plots/{name}")

    with open(L.out_path(f"data/{TAG}_vs_iuvs_points.csv"), "w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["case", "line", "point", "distance_1e5_km", "observed", "observed_lower", "observed_upper",
                    "model_rescaled", "model_as_run", "unit", "rescaled_over_observed", "as_run_over_observed"])
        for (c, key), p in sorted(spts.items()):
            for k in range(len(p["x"])):
                ok = p["inside"][k]
                w.writerow([c, key, k + 1, f"{p['x'][k]:.4f}", f"{p['y'][k]:.5g}", f"{p['yl'][k]:.5g}",
                            f"{p['yu'][k]:.5g}", f"{p['model'][k]:.5g}", f"{pts[c, key]['model'][k]:.5g}",
                            "R" if key == "O" else "kR",
                            f"{p['model'][k] / p['y'][k]:.4f}" if ok else "nan",
                            f"{pts[c, key]['model'][k] / p['y'][k]:.4f}" if ok else "nan"])
    written.append(f"data/{TAG}_vs_iuvs_points.csv")
    out = {"inputs": {"user_table": L.rel(USER), "user_table_sha256": L.sha256(USER),
                      "runs_checked_against": L.rel(L.STORED) if L.CHECK_REFERENCE else "not checked",
                      "script_sha256": L.sha256(__file__)},
           "method": {"OH_H": "B = g_user * N_AMPS * edge * Q_user/Q_run * 1e-10 R",
                      "O": "B = (direct KVB2022 + Bowen)_AMPS * edge * Q_user/Q_run; where g_oi1304 is given: "
                           "B = g_user * N_O * edge * Q_user/Q_run * 1e-10 R",
                      "sensitivity_keep_amps_g_shape": "B = B_AMPS * edge * Q_user/Q_run * g_user/g_bulk_AMPS(rh)"},
           "cases": {}}
    for c in CASES:
        d, u = runs[c], user[c]
        out["cases"][str(c)] = {
            "output": d["out"], "q_run_s-1": d["q_h2o"], "q_user_s-1": u["q"], "q_user_sigma_s-1": u["q_sigma"],
            "q_ratio": u["q"] / d["q_h2o"], "g_user_s-1": u["g"],
            "o1304_amps_g_eff_column_weighted_s-1": amps_g_o(d),
            "table2_interval_d": u["dt_user_d"], "observation_midtime_interval_d": u["dt_obs_d"],
            "model_over_obs_rescaled": {k: ssum[c, k] for k in ("OH", "H", "O") if (c, k) in ssum},
            "model_over_obs_as_run": {k: summ[c, k] for k in ("OH", "H", "O") if (c, k) in summ},
            "model_over_obs_sensitivity_keep_amps_g_shape": {k: alt[c, k] for k in ("OH", "H")},
            "rescaled_over_as_run_curve": {k: factors(d, k, u) for k in ("OH", "H", "O")}}
    L.out_path(f"data/{TAG}_vs_iuvs.json").write_text(json.dumps(out, indent=1))
    written.append(f"data/{TAG}_vs_iuvs.json")
    print("sensitivity (AMPS g shape kept): " + "; ".join(
        f"case {c} OH {alt[c, 'OH']['geomean']:.3f} H {alt[c, 'H']['geomean']:.3f}" for c in CASES))
    print("wrote", ", ".join(written))


if __name__ == "__main__":
    main()
