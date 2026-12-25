#!/usr/bin/env python3
"""Model-vs-MAVEN/IUVS comparison of the converged i3_qfit_campaign_20261123 runs, in a linear and a
log-log version (user preference, 2026-11-30: every model-vs-observation figure in both versions).

Copy of validation_runs/i3_qfit_campaign_20261123/report_20261124/scripts/make_qfit_comparison_linlog.py
(2026-11-30), made to run from git on 2026-12-24: paths and options only, the computation is unchanged
(--campaign, --np, --reference, --no-reference-check, --out, --force). It is also the run loader of
make_scaled_comparison.py, make_figure4.py and ../RT/*.py.

Runs: <campaign>/sa1982_vh/caseN_np<NP>/production (--campaign, default validation_runs/i3_qfit_campaign_20261123;
--np, default 128), SA1982_VH OH loss (lumped OH -> O + H, not state-resolved), Q(H2O) fitted to MAVEN/IUVS OH;
the last output of each run, which is the window in which it converged (6, 6, 6, 8, 6, 9 for cases 1-6 of the
campaign). The script stops if a run is not SA1982_VH or not converged.
Shown as run, not scaled.

What is computed (unchanged from srcHartley2/i3/tools/make_qfit_figures.py, whose functions are imported):
- brightness = AMPS brightness table x edge-correction factor (srcHartley2/visualization/
  comet_edge_correction.py); curves are drawn to 2/3 of the domain radius;
- OH (0-0) and H Lyman-alpha: model/obs at each MAVEN/IUVS point inside the tabulated range, the model
  interpolated log-log at the point centre;
- O I 130.4 nm = direct (KVB2022 solar line) + Ly-beta Bowen; case 5 only has an IUVS profile (digitized
  slide); model/obs there = model mean over each IUVS bin / IUVS. (The earlier figures quote IUVS/model;
  here all three ratios are model/obs.)
Reference check (default on): the output indices and the summary ratios must equal those of --reference
(default ../campaigns/qfit_20261123/expected_results.json, made from the campaign report's qfit_numbers_final.json)
to 1e-9, i.e. the runs must be the campaign's. A rerun is stochastic: use --no-reference-check (the last output of
each run is then used; it must be converged) and compare with ../campaigns/qfit_20261123/scripts/compare_results.py.

Figures (300 dpi, <out>/plots/):
  qfit_vs_iuvs_final_loglog.png, qfit_vs_iuvs_final_linear.png       brightness, 3 lines x 6 cases
  qfit_model_over_iuvs_final_loglog.png, ..._linear.png             model/obs at every IUVS point
Data (<out>/data/): qfit_vs_iuvs_final_points.csv (every IUVS point), qfit_vs_iuvs_final.json (summary,
SHA-256 of the run files used).
Run from any directory:
    python3 srcHartley2/i3/tools/make_qfit_comparison_linlog.py --out DIR [--campaign DIR] [--np NP]
Reads run output only; writes only under <out>/plots and <out>/data; refuses to overwrite a file (--force).
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent        # srcHartley2/i3/tools
ROOT = HERE.parents[2]                        # AMPS repository root
sys.path.insert(0, str(HERE))
import i3_figure_helpers as H  # noqa: E402
import make_qfit_figures as T  # noqa: E402  (corrected, maven_ratio, geo, at_km, title)

np, plt, Line2D, P = H.np, H.plt, H.Line2D, H.P
INK, MUTED, S1 = H.INK, H.MUTED, H.S1
OKEY = T.OKEY
CASES = list(H.CASES)
MARKERS = ("o", "s", "^", "D", "v", "P")      # secondary encoding of the case (colour = SLOTS[c-1])
X_LOG = T.X_LIM                               # 10^5 km

# Configuration: configure() sets these from the command line of every script that uses this loader
# (make_scaled_comparison.py, make_figure4.py, ../RT/*.py).
CAMPAIGN = ROOT / "validation_runs/i3_qfit_campaign_20261123"   # --campaign: holds sa1982_vh/caseN_np<NP>/production
NP = 128                                                         # --np
REFERENCE = HERE.parent / "campaigns/qfit_20261123/expected_results.json"   # --reference
CHECK_REFERENCE = True                                           # --no-reference-check sets False
REPORT = None                                                    # --out: output directory
FORCE = False                                                    # --force: overwrite existing output files
RUNS, CAMPAIGN_LABEL = {}, CAMPAIGN.name
STORED = REFERENCE


def configure(campaign=None, np_=None, reference=None, check_reference=None, out=None, force=None):
    """Set the run directories, the reference and the output directory (module globals used by all scripts)."""
    global CAMPAIGN, NP, REFERENCE, STORED, CHECK_REFERENCE, REPORT, FORCE, RUNS, CAMPAIGN_LABEL
    if campaign is not None:
        CAMPAIGN = Path(campaign).resolve()
    if np_ is not None:
        NP = int(np_)
    if reference is not None:
        REFERENCE = STORED = Path(reference).resolve()
    if check_reference is not None:
        CHECK_REFERENCE = bool(check_reference)
    if out is not None:
        REPORT = Path(out).resolve()
    if force is not None:
        FORCE = bool(force)
    RUNS = {c: CAMPAIGN / f"sa1982_vh/case{c}_np{NP}/production" for c in CASES}
    CAMPAIGN_LABEL = CAMPAIGN.name


def add_arguments(parser, out_required=True):
    """The common options: run directories, reference check, output directory."""
    parser.add_argument("--campaign", type=Path, default=CAMPAIGN,
                        help="directory with sa1982_vh/caseN_np<NP>/production (default: %(default)s)")
    parser.add_argument("--np", type=int, default=NP, help="MPI ranks in the run directory names (default: 128)")
    parser.add_argument("--reference", type=Path, default=REFERENCE,
                        help="reference results of the campaign (default: %(default)s)")
    parser.add_argument("--no-reference-check", action="store_true",
                        help="rerun: use the last output of each run and do not compare with the reference")
    parser.add_argument("--out", type=Path, required=out_required, help="output directory (created if needed)")
    parser.add_argument("--force", action="store_true", help="overwrite existing output files")


def configure_from(args):
    configure(campaign=args.campaign, np_=args.np, reference=args.reference,
              check_reference=not args.no_reference_check, out=getattr(args, "out", None), force=args.force)


def rel(path):
    """Path relative to the AMPS root when inside it, else absolute (provenance records)."""
    p = Path(path).resolve()
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return str(p)


def out_path(name):
    """<out>/<name>: creates the parent directory; refuses to overwrite an existing file unless --force."""
    if REPORT is None:
        raise SystemExit("no output directory (--out)")
    p = REPORT / name
    if p.exists() and not FORCE:
        raise SystemExit(f"refusing to overwrite {p} (use --force or another --out)")
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def output_of(c):
    """Output index used for case c: the last output written by the run; with the reference check it must be the
    campaign's converged output (6, 6, 6, 8, 6, 9 for cases 1-6)."""
    out = max(H.outputs_of(RUNS[c]))
    if CHECK_REFERENCE:
        want = int(json.loads(REFERENCE.read_text())["cases"][str(c)]["output"])
        if out != want:
            raise SystemExit(f"case {c}: last output {out}, expected {want} (reference {REFERENCE.name})")
    return out


def ref_o5(stored):
    """Case-5 O I IUVS/model (geometric mean of the bin means) of the reference file (expected_results.json, or the
    report's qfit_numbers_final.json)."""
    c5 = stored["cases"][str(H.OBS_CASE)]
    v = c5.get("O_case5_iuvs_over_model_binmean", c5.get("o_case5_obs_over_model_binmean"))
    return v["geomean"]


configure()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def obs_errors(ob):
    lo = np.where(np.isnan(ob["y_lower"]), ob["y"], ob["y_lower"])
    hi = np.where(np.isnan(ob["y_upper"]), ob["y"], ob["y_upper"])
    return lo, hi


def points_ohh(c, sp, d):
    """Every MAVEN/IUVS point of (case, species) and the model at its centre (as T.maven_ratio)."""
    _, ob = P.read_reference(P.DEFAULT_REFERENCE_DIR, c, sp)
    y = T.corrected(d, sp)
    ok = np.isfinite(y) & (y > 0)
    inside = ob["x"] * 1e8 <= d["b"][ok].max()
    model = np.full(len(ob["x"]), np.nan)
    model[inside] = H.loglog_interp(ob["x"][inside] * 1e8, d["b"], y)
    lo, hi = obs_errors(ob)
    return {"x": ob["x"], "xl": ob["x_lower"], "xu": ob["x_upper"], "y": ob["y"], "yl": lo, "yu": hi,
            "model": model, "inside": inside, "method": "log-log interpolation at the point centre"}


def points_o5(d):
    rows = H.read_commented_csv(H.OBS_CSV)
    x = np.array([float(r["distance_1e5_km"]) for r in rows])
    xl = np.array([float(r["distance_lower_1e5_km"]) for r in rows])
    xu = np.array([float(r["distance_upper_1e5_km"]) for r in rows])
    y = np.array([float(r["radiance_R"]) for r in rows])
    if xu.max() * 1e8 > 2.0 / 3.0 * d["r_edge"]:
        raise SystemExit("an observed O bin lies beyond 2/3 of the domain radius")
    model = np.array([H.bin_average(d["b"], T.corrected(d, OKEY), a * 1e8, b * 1e8) for a, b in zip(xl, xu)])
    return {"x": x, "xl": xl, "xu": xu, "y": y, "yl": y, "yu": y, "model": model,
            "inside": np.ones(len(x), bool), "method": "model mean over the IUVS bin"}


def summary(p):
    r = p["model"][p["inside"]] / p["y"][p["inside"]]
    return {"geomean": T.geo(r), "min": float(r.min()), "max": float(r.max()), "n_points": int(len(r)),
            "n_points_total": int(len(p["x"]))}


def nice_ceil(v):
    """Round up to 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8 x 10^k (axis limits of the linear version)."""
    k = 10.0 ** np.floor(np.log10(v))
    for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * k >= v * (1 - 1e-12):
            return m * k
    return 10 * k


def load_runs():
    stored = json.loads(STORED.read_text()) if CHECK_REFERENCE else None
    if stored is None:
        print("reference check off (--no-reference-check): last output of each run, not compared with the campaign")
    runs, pts, summ = {}, {}, {}
    for c in CASES:
        out = output_of(c)
        d = H.load(RUNS[c], c, out)
        if d["variants"].get("OH_LOSS") != "SA1982_VH":
            raise SystemExit(f"case {c}: not SA1982_VH ({d['variants']})")
        if not d["converged"]:
            raise SystemExit(f"case {c}: output {out} is not the converged window")
        runs[c] = d
        for sp in ("OH", "H"):
            pts[c, sp] = points_ohh(c, sp, d)
            summ[c, sp] = summary(pts[c, sp])
            if stored is not None:
                ref = stored["cases"][str(c)][f"{sp}_model_over_obs"]
                if (abs(summ[c, sp]["geomean"] / ref["geomean"] - 1) > 1e-9
                        or summ[c, sp]["n_points"] != ref["n_points"]):
                    raise SystemExit(f"case {c} {sp}: {summ[c, sp]} differs from {STORED.name} {ref}")
        print(f"case {c}: output {out} ({H.status(d)}), Q(H2O) {d['q_h2o']:.4g}, "
              f"model/obs OH {summ[c, 'OH']['geomean']:.3f}, H {summ[c, 'H']['geomean']:.3f}")
    c5 = H.OBS_CASE
    pts[c5, "O"] = points_o5(runs[c5])
    summ[c5, "O"] = summary(pts[c5, "O"])
    if stored is not None:
        ref = ref_o5(stored)
        if abs(summ[c5, "O"]["geomean"] * ref - 1) > 1e-9:
            raise SystemExit(f"case 5 O: model/obs {summ[c5, 'O']['geomean']} is not 1/{ref}")
    return runs, pts, summ


def curve(d, key, xmin):
    b = d["b"]
    y = T.corrected(d, key)
    ok = np.isfinite(y) & (y > 0) & (b <= 2.0 / 3.0 * d["r_edge"]) & (b / 1e8 >= xmin)
    return b[ok] / 1e8, y[ok]


def draw_grid(runs, pts, summ, linear, path):
    fig, axes = plt.subplots(3, 6, figsize=(19, 11.4), dpi=300)
    for j, c in enumerate(CASES):
        d = runs[c]
        xmax_case = nice_ceil(1.08 * max(pts[c, sp]["xu"].max() for sp in ("OH", "H")))
        for i, key in enumerate(("OH", "H", "O")):
            ax = axes[i, j]
            ykey = OKEY if key == "O" else key
            x, y = curve(d, ykey, 0.0 if linear else X_LOG[0])
            p = pts.get((c, key))
            if linear:
                xmax = nice_ceil(1.08 * p["xu"].max()) if p is not None else xmax_case
                keep = x <= xmax
                x, y = x[keep], y[keep]
            ax.plot(x, y, color=S1, lw=1.6, zorder=3)
            if p is not None:
                xerr = [p["x"] - np.maximum(p["xl"], 0.0 if linear else X_LOG[0]), p["xu"] - p["x"]]
                ax.errorbar(p["x"], p["y"], yerr=[p["y"] - p["yl"], p["yu"] - p["y"]], xerr=xerr, fmt="o",
                            ms=3.6, color=INK, ecolor=MUTED, elinewidth=0.7, capsize=0, zorder=5)
                s = summ[c, key]
                what = "model bin mean / IUVS" if key == "O" else "model/IUVS"
                text = (f"{what}: {s['geomean']:.2f} (geo. mean),\n"
                        f"{s['min']:.2f}-{s['max']:.2f} over {s['n_points']} "
                        f"{'bins' if key == 'O' else 'points'}")
                if key == "OH":
                    text = f"Q(H$_2$O) = {H.sci(d['q_h2o'])} s$^{{-1}}$ (fitted to OH)\n" + text
            else:
                oc = {km: T.at_km(d, OKEY, km) for km in (1e4, 1e5)}
                text = (f"no MAVEN/IUVS O I profile for this case\n"
                        f"{oc[1e4]:.3g} R at 10$^4$ km, {oc[1e5]:.3g} R at 10$^5$ km")
            if key == "O":
                # as in the earlier final figure: where the O line-centre optical depth exceeds 0.1
                spans = H.flagged_spans(d["b"], d["cols"]["O"][f"Tau Threshold Exceeded {H.KVB}"])
                tau_km = max((hi for _, hi in spans), default=0.0) / 1e3
                text += ("\nline-centre $\\tau_0$ > 0.1 for b $\\leq$ "
                         f"{tau_km / 1e5:.2g}$\\times$10$^5$ km" if tau_km > 0 else "\nline-centre $\\tau_0$ $\\leq$ 0.1")
            ax.text(0.97, 0.96, text, transform=ax.transAxes, ha="right", va="top", color=INK, fontsize=7.0,
                    linespacing=1.45, zorder=6)
            if linear:
                ax.set_xlim(0.0, xmax)
                # top: 1.3 x the larger of the highest observed value (upper bar) and the model at the
                # innermost point centre (or at 4% of the axis); the curve leaves the panel at small b.
                xref = p["x"].min() if p is not None else 0.04 * xmax
                yref = float(H.loglog_interp(np.array([xref * 1e8]), d["b"], T.corrected(d, ykey))[0])
                top = 1.3 * max(yref, p["yu"].max() if p is not None else 0.0)
                ax.set_ylim(0.0, top)
                ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3), useMathText=True)
            else:
                ax.set_xscale("log"); ax.set_yscale("log")
                ax.set_xlim(*X_LOG)
                shown = y[(x >= X_LOG[0])]
                lo, hi = shown.min(), shown.max()
                if p is not None:
                    lo, hi = min(lo, p["y"].min()), max(hi, p["yu"].max())
                if key == "O":
                    ax.set_ylim(0.4 * lo, 12.0 * hi)
                else:
                    win = (x * 1e8 > 2e7) & (x * 1e8 < 2e9)
                    lo = min(p["y"].min(), y[win].min())
                    hi = max(p["yu"].max(), y[x * 1e8 > 2e7].max())
                    ax.set_ylim(max(1e-3, 0.4 * lo), 8.0 * hi)
            H.style(ax)
            name = {"OH": "OH (0-0)", "H": "H Lyman-alpha", "O": "O I 130.4 nm"}[key]
            ax.set_title(T.title(c, name, d), color=INK, loc="left", fontsize=8.4, linespacing=1.35)
            if i == 2:
                ax.set_xlabel("Distance from comet (10$^5$ km)")
            if j == 0:
                ax.set_ylabel({"OH": "OH brightness (kR)", "H": "H brightness (kR)",
                               "O": "O I 130.4 nm brightness (R)"}[key])
    handles = [Line2D([], [], color=INK, ls="none", marker="o", ms=3.6, label="MAVEN/IUVS (bars: bin width, uncertainty)"),
               Line2D([], [], color=S1, lw=1.6, label="AMPS, SA1982_VH OH loss, Q(H$_2$O) fitted to OH, converged; "
                                                       "O I: direct (KVB2022) + Ly$\\beta$ Bowen")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.032), ncol=2, frameon=False, fontsize=8.0)
    outs = ", ".join(str(runs[c]["out"]) for c in CASES)
    scale = ("Linear axes; the distance axis of each panel ends just past the last IUVS bin (cases without an O I "
             "profile: the range of their OH and H points)." if linear else "Log-log axes.")
    fig.text(0.5, 0.004,
             f"{CAMPAIGN_LABEL}: converged output of each run ({outs} for cases 1-6; output K = iterations "
             f"K x 10000 + 1 to (K + 1) x 10000), shown as run (not scaled). {scale}\n"
             f"All curves edge-corrected, drawn to 2/3 of the domain radius ({H.sci(runs[1]['r_edge'], 1)} m). Model O comes "
             "from H$_2$O only (no CO/CO$_2$ photolysis or electron impact in I3); optically thin brightness. "
             "OH and H model/IUVS: model at the point centre; O: model mean over each IUVS bin.",
             ha="center", va="bottom", color=MUTED, fontsize=7.8, linespacing=1.4)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def draw_ratio(runs, pts, summ, linear, path, note=None):
    """note: footnote text replacing the default one (used by make_scaled_comparison.py)."""
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6), dpi=300, gridspec_kw={"width_ratios": [1, 1.25, 1]})
    panels = (("OH", "(a) OH (0-0): model / MAVEN/IUVS at each point"),
              ("H", "(b) H Lyman-alpha: model / MAVEN/IUVS at each point"),
              ("O", f"(c) O I 130.4 nm, case {H.OBS_CASE}: model bin mean / MAVEN/IUVS"))
    allr = np.concatenate([pts[k]["model"][pts[k]["inside"]] / pts[k]["y"][pts[k]["inside"]] for k in pts])
    allr_lo = np.concatenate([pts[k]["model"][pts[k]["inside"]] / pts[k]["yu"][pts[k]["inside"]] for k in pts])
    allr_hi = np.concatenate([pts[k]["model"][pts[k]["inside"]] / pts[k]["yl"][pts[k]["inside"]] for k in pts])
    for ax, (key, ttl) in zip(axes, panels):
        xmax = 0.0
        for c in CASES:
            if (c, key) not in pts:
                continue
            p = pts[c, key]
            m = p["inside"]
            x, r = p["x"][m], p["model"][m] / p["y"][m]
            rlo, rhi = p["model"][m] / p["yu"][m], p["model"][m] / p["yl"][m]
            col, mk = H.SLOTS[c - 1], MARKERS[c - 1]
            ax.plot(x, r, color=col, lw=0.9, zorder=3)
            ax.errorbar(x, r, yerr=[r - rlo, rhi - r], fmt=mk, ms=4.6, color=col, mec="white", mew=0.6,
                        elinewidth=0.7, capsize=0, zorder=4)
            xmax = max(xmax, x.max())
        ax.axhline(1.0, color=MUTED, lw=0.9, zorder=2)
        if linear:
            ax.set_xlim(0.0, nice_ceil(1.08 * xmax))
            ax.set_ylim(0.0, nice_ceil(1.08 * max(2.0, allr_hi.max())))
        else:
            ax.set_xscale("log")
            ax.set_xlim(0.2, nice_ceil(1.3 * xmax))
            ax.set_yscale("log")
            H.ratio_axis(ax, min(0.4, 0.85 * allr_lo.min()), max(2.0, 1.15 * allr_hi.max()))
        H.style(ax)
        ax.set_title(ttl, loc="left", color=INK, fontsize=8.8)
        ax.set_xlabel("Distance from comet (10$^5$ km)")
        if key == "OH":
            ax.set_ylabel("model / observed")
    handles = []
    for c in CASES:
        d = runs[c]
        lab = (f"Case {c}: r$_h$ {d['rh']:.2f} AU, $\\dot r$ {d['rdot']:+.1f} km/s; geo. mean OH "
               f"{summ[c, 'OH']['geomean']:.2f}, H {summ[c, 'H']['geomean']:.2f}")
        if (c, "O") in summ:
            lab += f", O {summ[c, 'O']['geomean']:.2f}"
        handles.append(Line2D([], [], color=H.SLOTS[c - 1], marker=MARKERS[c - 1], ms=4.6, mec="white", mew=0.6,
                              lw=0.9, label=lab))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.065), ncol=3, frameon=False, fontsize=7.6)
    outs = ", ".join(str(runs[c]["out"]) for c in CASES)
    fig.text(0.5, 0.006, note if note is not None else
             f"{CAMPAIGN_LABEL}, SA1982_VH, converged output of each run ({outs}); model edge-corrected, not "
             f"scaled. {'Linear axes.' if linear else 'Log-log axes.'} Bars: the IUVS uncertainty where given "
             "(model / upper and model / lower).\nOH and H: model at the point centre; O: model mean over each IUVS "
             "bin (the earlier figures quote the inverse, IUVS/model). Q(H$_2$O) of every case was fitted to the OH "
             "points.",
             ha="center", va="bottom", color=MUTED, fontsize=7.4, linespacing=1.4)
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    add_arguments(parser)
    configure_from(parser.parse_args(argv))
    runs, pts, summ = load_runs()
    written = []
    for linear in (False, True):
        tag = "linear" if linear else "loglog"
        for name, fn in ((f"qfit_vs_iuvs_final_{tag}.png", draw_grid),
                         (f"qfit_model_over_iuvs_final_{tag}.png", draw_ratio)):
            fn(runs, pts, summ, linear, out_path(f"plots/{name}"))
            written.append(f"plots/{name}")

    with open(out_path("data/qfit_vs_iuvs_final_points.csv"), "w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["case", "line", "output", "point", "distance_1e5_km", "distance_lower_1e5_km",
                    "distance_upper_1e5_km", "observed", "observed_lower", "observed_upper", "model", "unit",
                    "model_over_observed", "model_method"])
        for (c, key), p in sorted(pts.items()):
            for k in range(len(p["x"])):
                r = p["model"][k] / p["y"][k] if p["inside"][k] else float("nan")
                w.writerow([c, key, runs[c]["out"], k + 1, f"{p['x'][k]:.4f}", f"{p['xl'][k]:.4f}", f"{p['xu'][k]:.4f}",
                            f"{p['y'][k]:.5g}", f"{p['yl'][k]:.5g}", f"{p['yu'][k]:.5g}", f"{p['model'][k]:.5g}",
                            "R" if key == "O" else "kR", f"{r:.4f}", p["method"]])
    written.append("data/qfit_vs_iuvs_final_points.csv")
    summary_json = {
        "campaign": rel(CAMPAIGN), "oh_loss": "SA1982_VH",
        "o_model": "direct OI_1304_TRIPLET_DIRECT_KVB2022 + OI_1304_TRIPLET_LYB_BOWEN_SUMER2001, edge-corrected",
        "checked_against": rel(STORED) if CHECK_REFERENCE else "not checked (--no-reference-check)",
        "script_sha256": sha256(__file__),
        "cases": {str(c): {"run": rel(RUNS[c]), "output": runs[c]["out"],
                           "iterations": runs[c]["iterations"], "converged": runs[c]["converged"],
                           "q_h2o_s-1": runs[c]["q_h2o"], "rh_au": runs[c]["rh"], "rdot_km_s": runs[c]["rdot"],
                           "brightness_file_sha256": runs[c]["sha256"],
                           "model_over_obs": {k: summ[c, k] for k in ("OH", "H", "O") if (c, k) in summ}}
                  for c in CASES}}
    out_path("data/qfit_vs_iuvs_final.json").write_text(json.dumps(summary_json, indent=1))
    written.append("data/qfit_vs_iuvs_final.json")
    print("case 5 O model/obs (bin means):", ", ".join(f"{v:.2f}" for v in pts[5, "O"]["model"] / pts[5, "O"]["y"]),
          f"geo. mean {summ[5, 'O']['geomean']:.3f}")
    print("wrote", ", ".join(written))


if __name__ == "__main__":
    main()
