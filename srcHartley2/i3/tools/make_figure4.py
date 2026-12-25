#!/usr/bin/env python3
"""Figure-4 comparison plots of 122326.zip (cases 3 and 5; H Lyman-alpha, O I 130.4 nm, OH (0,0)): the AMPS q-fit runs
rescaled to the user Q(H2O) and g-factors, against the MAVEN/IUVS profiles of the archive plots, in the archive format
(linear x, log y) and in a log-log version.

Repository version (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/make_figure4_122326.py (panel
layout, observation reader and drawing, copied verbatim) and make_figure4_o3g105_122326.py (log-log axes and the main
loop, copied without its one-off checks against the earlier curves). With the default table it makes the current
figures (the case3_O_g105 set of 2026-12-24).

Model (red), per case and line; no AMPS rerun:
  B = g_user * N_AMPS(b) * C(b) * Q_user / Q_run * 1e-10 R (/1e3 for kR): scaled() of make_scaled_comparison.py, with
  N_AMPS the column density of the converged q-fit run (SA1982_VH), C(b) the edge correction, and Q_user, g_user from
  --user-table (default inputs/user_q_h2o_and_g_20261224.csv: the OH (0,0) and H Ly-alpha g of every case; O I g =
  5e-6 s^-1 for case 5 and 1.05e-6 s^-1 for case 3). A case without an O I g in the table gets the AMPS O I brightness
  (direct KVB2022 + Ly-beta Bowen, velocity-dependent g) x C(b) x Q_user/Q_run instead.
Observations (black): --obs (default inputs/iuvs_archive122326_digitized.csv, a raster digitization of the archive's
own plots made on 2026-12-23). Panel layout, axis ranges, labels, time labels and resolutions follow the archive plots.
Log-log version: log x from X_LOG_MIN (1e5 km units) to the archive's x end; y from the archive's lower end, the top
raised where the model would reach the panel text; the central bin's bar starts at 0 and is drawn from the axis edge.
Outputs (<out>/): case{3,5}_{H,O,OH}.png (200 dpi) and .eps, the same with _loglog, figure4_combined.png,
figure4_combined_loglog.png, figure4_model_curves.csv (curves to the archive's x end), figure4_values.json (Q, g, scale
factors, model/obs at every point, at the bin centre and as the bin mean).
Run from any directory (on Voyager on a compute node):
  python3 srcHartley2/i3/tools/make_figure4.py --out DIR [--user-table CSV] [--obs CSV] [--campaign DIR] [--np NP]
"""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/tools
sys.path.insert(0, str(HERE))
import make_scaled_comparison as S  # noqa: E402  (scaled(), read_user(); the run loader L and helpers H)

L, H = S.L, S.H
np, plt = H.np, H.plt
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter  # noqa: E402

ROOT = L.ROOT
OBS = HERE / "inputs/iuvs_archive122326_digitized.csv"   # --obs

RED = "#eb3218"                                      # the archive's model red (235, 50, 24)

# Panel layout of the archive plots (axis ends, ticks, labels) and their annotations, copied from the plots.
PANEL = {
    "H": {"ylabel": "H Ly-$\\alpha$ Radiance (kR)", "unit": "kR", "ylim": (0.01, 30.0), "xmax": 20.0, "xstep": 5.0,
          "xminor": 1.0, "yfmt": "{:.2f}"},
    "O": {"ylabel": "O 130.4 nm Radiance (R)", "unit": "R", "ylim": (1.0, 3000.0), "xmax": 15.0, "xstep": 2.0,
          "xminor": 0.5, "yfmt": "{:.0f}"},
    "OH": {"ylabel": "OH(0,0) Radiance (kR)", "unit": "kR", "ylim": (0.01, 30.0), "xmax": 10.0, "xstep": 2.0,
           "xminor": 0.5, "yfmt": "{:.2f}"},
}
LABEL = {3: {"time": "Oct 09 16:57", "res": "5.3e+04"}, 5: {"time": "Oct 29 17:32", "res": "1.8e+05"}}
CASES = (3, 5)
LINES = ("H", "O", "OH")
X_LOG_MIN = 0.05                                     # 1e5 km: 5000 km, inside both cases' first bins
TEXT_FRAC = 0.80                                     # log-log: model kept below this fraction of the panel height


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_obs():
    obs = {}
    for r in H.read_commented_csv(OBS):
        k = (int(r["case"]), r["species"])
        o = obs.setdefault(k, {f: [] for f in ("bin", "x", "xl", "xu", "y", "yl", "yu")})
        num = lambda s: float(s) if s.strip() else np.nan
        for f, col in (("bin", "bin"), ("x", "distance_1e5_km"), ("xl", "distance_lower_1e5_km"),
                       ("xu", "distance_upper_1e5_km"), ("y", "radiance"), ("yl", "radiance_lower"),
                       ("yu", "radiance_upper")):
            o[f].append(num(r[col]))
    return {k: {f: np.array(v) for f, v in o.items()} for k, o in obs.items()}


def draw(ax, c, key, d, ys, ob, u, big):
    P = PANEL[key]
    bb = d["b"] / 1e8
    ok = np.isfinite(ys) & (ys > 0)
    beyond = np.where(ok & (bb > P["xmax"]))[0]
    ok &= bb <= (bb[beyond[0]] if beyond.size else np.inf)   # one grid point past the axis end; the axis clips it
    ax.plot(bb[ok], ys[ok], color=RED, lw=1.6 if big else 1.4, zorder=3, solid_capstyle="butt")
    # observations: connecting line, bin bars, uncertainty bars, centre dots (IDL style of the archive)
    ax.plot(ob["x"], ob["y"], color="black", lw=1.3, zorder=4)
    ax.hlines(ob["y"], ob["xl"], ob["xu"], color="black", lw=1.5, zorder=5)
    e = np.isfinite(ob["yl"]) | np.isfinite(ob["yu"])
    if e.any():
        lo = np.where(np.isfinite(ob["yl"]), ob["yl"], ob["y"])
        hi = np.where(np.isfinite(ob["yu"]), ob["yu"], ob["y"])
        ax.vlines(ob["x"][e], lo[e], hi[e], color="black", lw=1.5, zorder=5)
    ax.plot(ob["x"], ob["y"], "o", color="black", ms=2.6, zorder=6)
    ax.set_yscale("log")
    ax.set_xlim(0.0, P["xmax"])
    ax.set_ylim(*P["ylim"])
    dec = [10.0 ** k for k in range(int(np.log10(P["ylim"][0])), int(np.ceil(np.log10(P["ylim"][1]))))]
    ax.yaxis.set_major_locator(FixedLocator(dec))
    ax.set_yticklabels([P["yfmt"].format(v) for v in dec])
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10)))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_locator(FixedLocator(np.arange(0.0, P["xmax"] + 1e-9, P["xstep"])))
    ax.xaxis.set_minor_locator(FixedLocator(np.arange(0.0, P["xmax"] + 1e-9, P["xminor"])))
    ax.set_xticklabels([f"{v:g}" for v in np.arange(0.0, P["xmax"] + 1e-9, P["xstep"])])
    fs = 1.0 if big else 0.8
    ax.tick_params(which="both", direction="out", top=True, right=True, labelsize=13 * fs, width=1.1)
    ax.tick_params(which="major", length=9 * fs)
    ax.tick_params(which="minor", length=4.5 * fs)
    ax.tick_params(axis="x", which="major", labelsize=17 * fs, pad=6)
    for s in ax.spines.values():
        s.set_linewidth(1.3)
    ax.set_xlabel("Relative Distance at Comet (10$^5$ km)", fontsize=16 * fs)
    ax.set_ylabel(P["ylabel"], fontsize=12.5 * fs)
    t = 12.5 * fs
    ax.text(0.015, 0.975, f"Q(H2O)={u['q']:.2e} s$^{{-1}}$".replace("e+", "e+"), transform=ax.transAxes,
            ha="left", va="top", fontsize=t)
    ax.text(0.015, 0.895, "Model", transform=ax.transAxes, ha="left", va="top", fontsize=t, color=RED)
    ax.text(0.985, 0.975, LABEL[c]["time"], transform=ax.transAxes, ha="right", va="top", fontsize=t)
    ax.text(0.985, 0.895, f"$\\Delta$={LABEL[c]['res']} km", transform=ax.transAxes, ha="right", va="top",
            fontsize=t)


def nice_up(v):
    """Smallest 1-2-3-5 x 10^k value >= v."""
    k = math.floor(math.log10(v))
    for m in (1, 2, 3, 5, 10):
        if m * 10 ** k >= v * (1 - 1e-12):
            return m * 10 ** k
    return 10 ** (k + 1)


def to_loglog(ax, key, d, ys, big):
    """Turn a panel drawn by F.draw into the log-log version."""
    P = PANEL[key]
    ax.set_xscale("log")
    ax.set_xlim(X_LOG_MIN, P["xmax"])
    ax.xaxis.set_major_locator(LogLocator(base=10))
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    bb = d["b"] / 1e8
    ok = np.isfinite(ys) & (ys > 0) & (bb >= X_LOG_MIN) & (bb <= P["xmax"])
    lo, top = P["ylim"]
    need = 10 ** (math.log10(lo) + (math.log10(ys[ok].max()) - math.log10(lo)) / TEXT_FRAC)
    if need > top:
        top = nice_up(need)
    ax.set_ylim(lo, top)
    dec = [10.0 ** k for k in range(int(round(math.log10(lo))), int(math.floor(math.log10(top))) + 1)]
    ax.yaxis.set_major_locator(FixedLocator(dec))
    ax.set_yticklabels([P["yfmt"].format(v) for v in dec])
    fs = 1.0 if big else 0.8
    ax.tick_params(axis="x", which="major", labelsize=17 * fs, pad=6)
    return top


def o_model(u):
    """Text of the O I 130.4 model of a case (figure4_values.json)."""
    g = u["g"]["O"]
    if g is None:
        return "AMPS O I brightness (direct KVB2022 + Ly-beta Bowen) x edge correction x Q_user/Q_run"
    return f"g x N_O x edge correction x Q_user/Q_run x 1e-10 with g = {g:g} s^-1"


def add_arguments(parser):
    L.add_arguments(parser)
    S.add_user_argument(parser)
    parser.add_argument("--obs", type=Path, default=OBS, help="digitized IUVS profiles (default: %(default)s)")


def configure(args):
    global OBS
    L.configure_from(args)
    S.configure_user(args)
    OBS = Path(args.obs).resolve()


def line_values(d, key, ys, ob):
    """Model/obs of one panel: at the bin centres (log-log interpolation) and as bin means (figure4_values.json)."""
    inside = ob["x"] * 1e8 <= d["b"][np.isfinite(ys) & (ys > 0)].max()
    centre = np.full(len(ob["x"]), np.nan)
    centre[inside] = H.loglog_interp(ob["x"][inside] * 1e8, d["b"], ys)
    binmean = np.array([H.bin_average(d["b"], ys, a * 1e8, b * 1e8) for a, b in zip(ob["xl"], ob["xu"])])
    r_c, r_b = centre / ob["y"], binmean / ob["y"]
    return {"unit": PANEL[key]["unit"], "n_points": int(len(ob["x"])),
            "model_over_obs_at_centre": [round(float(v), 4) for v in r_c],
            "model_over_obs_bin_mean": [round(float(v), 4) for v in r_b],
            "geomean_centre": float(np.exp(np.mean(np.log(r_c[np.isfinite(r_c)])))),
            "geomean_bin_mean": float(np.exp(np.mean(np.log(r_b[np.isfinite(r_b)])))),
            "model_at_1e5km": float(H.loglog_interp(np.array([1e8]), d["b"], ys)[0])}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.default": "regular", "axes.unicode_minus": False,
                         "ps.fonttype": 42, "axes.edgecolor": "black", "axes.labelcolor": "black",
                         "xtick.color": "black", "ytick.color": "black", "text.color": "black",
                         "xtick.labelcolor": "black", "ytick.labelcolor": "black", "axes.grid": False})


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    add_arguments(parser)
    configure(parser.parse_args(argv))
    style()
    runs, _, _ = L.load_runs()
    user = S.read_user()
    obs = read_obs()
    for k, o in obs.items():
        if np.any(o["y"] <= 0):
            raise SystemExit(f"non-positive observed radiance in {k}")
    curves = {}
    values = {"inputs": {
        "user_table": L.rel(S.USER), "user_table_sha256": sha256(S.USER),
        "observations": L.rel(OBS), "observations_sha256": sha256(OBS),
        "campaign": L.rel(L.CAMPAIGN), "reference_check": L.rel(L.REFERENCE) if L.CHECK_REFERENCE else "off",
        "scaling_script": L.rel(S.__file__), "scaling_script_sha256": sha256(S.__file__),
        "script": L.rel(__file__), "script_sha256": sha256(__file__)},
        "o1304_model": {str(c): o_model(user[c]) for c in CASES}, "cases": {}}
    for c in CASES:
        d, u = runs[c], user[c]
        vc = values["cases"][str(c)] = {"output": d["out"], "q_run_s-1": d["q_h2o"], "q_user_s-1": u["q"],
                                        "q_ratio": u["q"] / d["q_h2o"], "g_s-1": dict(u["g"]), "lines": {}}
        for key in LINES:
            ys = S.scaled(d, key, u)                      # kR for OH and H, R for O
            curves[c, key] = ys
            ob = obs[c, key]
            vc["lines"][key] = line_values(d, key, ys, ob)
            for ll in (False, True):
                fig, ax = plt.subplots(figsize=(8.0, 6.0))
                obd = dict(ob, xl=np.maximum(ob["xl"], X_LOG_MIN)) if ll else ob
                draw(ax, c, key, d, ys, obd, u, True)
                if ll:
                    vc["lines"][key]["loglog_ytop"] = to_loglog(ax, key, d, ys, True)
                fig.subplots_adjust(left=0.15, right=0.95, bottom=0.155, top=0.95)
                for ext, kw in (("png", {"dpi": 200}), ("eps", {})):
                    fig.savefig(L.out_path(f"case{c}_{key}{'_loglog' if ll else ''}.{ext}"), **kw)
                plt.close(fig)
            print(f"case {c} {key:2s}: model/obs geomean {vc['lines'][key]['geomean_centre']:.3f} (centre), "
                  f"{vc['lines'][key]['geomean_bin_mean']:.3f} (bin mean); {len(ob['x'])} points")
    for ll in (False, True):
        fig, axes = plt.subplots(2, 3, figsize=(24.0, 12.0))
        for i, c in enumerate(CASES):
            for j, key in enumerate(LINES):
                ob = obs[c, key]
                obd = dict(ob, xl=np.maximum(ob["xl"], X_LOG_MIN)) if ll else ob
                draw(axes[i, j], c, key, runs[c], curves[c, key], obd, user[c], True)
                if ll:
                    to_loglog(axes[i, j], key, runs[c], curves[c, key], True)
        fig.subplots_adjust(left=0.06, right=0.985, bottom=0.08, top=0.97, wspace=0.27, hspace=0.3)
        fig.savefig(L.out_path(f"figure4_combined{'_loglog' if ll else ''}.png"), dpi=150)
        plt.close(fig)
    with open(L.out_path("figure4_model_curves.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "line", "distance_1e5_km", "model_radiance", "unit"])
        for (c, key), ys in sorted(curves.items()):
            bb = runs[c]["b"] / 1e8
            ok = np.isfinite(ys) & (ys > 0) & (bb <= PANEL[key]["xmax"] * 1.001)
            for x, y in zip(bb[ok], ys[ok]):
                w.writerow([c, key, f"{x:.6g}", f"{y:.6g}", PANEL[key]["unit"]])
    L.out_path("figure4_values.json").write_text(json.dumps(values, indent=1))
    print("wrote", L.REPORT)


if __name__ == "__main__":
    main()
