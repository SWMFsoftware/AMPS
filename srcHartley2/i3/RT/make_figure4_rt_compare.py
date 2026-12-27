#!/usr/bin/env python3
"""Figure-4 comparison plots with both radiative-transfer models: the optically thin model, the earlier RT correction
(2026-12-23) and the new proposal-physics RT model (2026-12-26), with the IUVS observations.
User request 2026-12-26: "regenerate the plot showing original calculated brightness, observed, old and new RT model".
User decision 2026-12-27: apply the thin-model factors of the new physics to the new-RT curve (default since then).

Curves, per case and line (no AMPS rerun and no Monte Carlo here):
- red solid: the optically thin model (make_figure4_rt.py / ../tools/make_scaled_comparison.py scaled(), user table
  ../tools/inputs/user_q_h2o_and_g_20261224.csv; case 3 O I g = 1.05e-6 s^-1 x column);
- red dashed: thin x C_old, C_old from --rt-old (default reference/rt_correction_20261223.json): rt_thick_correction.py,
  one-level O with all O in J=2 (entry O_J2), flat solar pump, isotropic scattering, no continuum absorption;
- blue solid: thin x Phi x C_new, both from --rt-new (default reference/rt_correction_20261226.json): rt_full.py full
  set (NIST atomic data, solar line shapes, evolved O level populations, dipole phase functions, attenuated Bowen
  pump, continuum absorption by H2O/OH/CO2, point-Sun flux).
  C_new = thick / thin_full: the transfer effect relative to a thin model with the same excitation physics.
  Phi(rho) = thin-model factor of the new physics = excitation_per_atom(rho) x phase_factor_P(rho) / g_ref
           = thin_full / thin_ref / g_ref (azimuthal average of the RT JSON; g_ref = "systematics"."g_ref_s-1"):
  the optically thin brightness per atom of the full excitation physics (Ly-alpha phase function and solar line
  shape over the H velocity distribution; O evolved level populations, solar line shapes, phase function and the
  unattenuated Bowen pump; point-Sun flux variation), divided by the direct + Bowen rate g_ref of one atom at rest in
  the comet frame at the heliocentric velocity rdot (H in 1s, O in 3P2). The user's g is thus read as the g of such an
  atom. Bin means of Phi (bins 1-3): Ly-alpha 0.928-0.929 (case 3), 0.956 (case 5); O I 0.936-0.991 (case 3),
  1.026-1.032 (case 5).
  --no-thin-factors gives blue = thin x C_new (Phi = 1): the figures of 2026-12-26.
- OH (0,0): optically thin, no correction. Black: IUVS (digitized from the archive plots).
C and Phi are interpolated log-log in rho onto the AMPS impact-parameter grid (as make_figure4_rt.corr_curve); the
log-log interpolation of the product equals the product of the interpolations (same finite positive nodes).
Checks (stop on failure), for lines whose thin model is of the same kind (make_figure4_rt.kind) as in that RT run:
- bin-1 RT/thin with C alone, recomputed here, equals each JSON's own bin value to <= C_TOL (C stored to 5 decimals in
  the new file, 4 in the old one: C_TOL 6e-5 covers both);
- with the factors applied: the bin means of Phi (bins 1-3), recomputed here, equal the JSON's
  "systematics"."thin_level_factor_bins" (make_rt_reference.py, same arrays and bin weighting) to <= PHI_TOL.
Outputs (<out>/): case{3,5}_{H,O,OH}_rt_compare{,_loglog}.{png,eps}, figure4_combined_rt_compare{,_loglog}.png,
figure4_rt_compare_values.json.
Run (on Voyager on a compute node):
  python3 srcHartley2/i3/RT/make_figure4_rt_compare.py --out DIR [--rt-old JSON] [--rt-new JSON] [--no-thin-factors]
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_figure4_rt as B  # noqa: E402  (thin model, observations, panel style, kind(), corr_curve())

F, G, S, L, H = B.F, B.G, B.S, B.L, B.H
np, plt = B.np, B.plt
Line2D = B.Line2D

RT_OLD = HERE / "reference/rt_correction_20261223.json"
RT_NEW = HERE / "reference/rt_correction_20261226.json"
TAG_OLD = {"H": "H", "O": "O_J2"}
TAG_NEW = {"H": "H", "O": "O"}
BLUE = "#1f4fd8"
C_TOL = 6e-5
PHI_TOL = 1e-6        # same arrays and bin weighting as make_rt_reference.py: only floating-point summation order differs
DASH = (0, (5, 3))
KEYS = ("optically thin", "earlier RT (12-23)", "new RT (12-26)")
KEY_NEW_PHI = "new RT + excitation (12-26)"
# combined figure, text below the panels: one line without the factors (the 2026-12-26 layout), two with them
LEGEND_BELOW = {False: ("Red solid: model, optically thin.   Red dashed: earlier radiative-transfer correction "
                        "(2026-12-23).   Blue: new radiative-transfer correction (2026-12-26).   OH(0,0): optically "
                        "thin.   {case3}   Black: IUVS (digitized from the archive plots)."),
                True: ("Red solid: model, optically thin.   Red dashed: earlier radiative-transfer correction "
                       "(2026-12-23).   Blue: new radiative-transfer model (2026-12-26) with its excitation factor "
                       "(Ly-\u03b1 phase function; O level populations).\nOH(0,0): optically thin.   {case3}   "
                       "Black: IUVS (digitized from the archive plots).")}
BOTTOM = {False: 0.11, True: 0.135}
PHI_DEFINITION = ("Phi = excitation_per_atom x phase_factor_P / g_ref (azimuthal average) = thin brightness per atom "
                  "of the full excitation physics / direct + Bowen rate of one atom at rest at rdot (H 1s, O 3P2)")


def load_rt(path, tags, need_phi=False):
    """C(rho), bin values, thin-model kinds and (need_phi) Phi(rho) and its bin means for every (case, line)."""
    rt = json.loads(Path(path).read_text())
    rho = np.array(rt["rho_km"], dtype=float)
    C, bins, kinds, phi, phib = {}, {}, {}, {}, {}
    for e in rt["results"]:
        k = (e["case"], e["line"])
        C[k] = np.array(e[B.SECTOR]["C"], dtype=float)
        bins[k] = e[B.SECTOR]["bins"]
        kinds[k] = e.get("thin_model_kind", "amps_brightness" if (e["case"] == 3 and e["line"] != "H")
                         else "g_x_column")
        if need_phi:
            sy, az = e.get("systematics") or {}, e.get("azimuthal_average", {})
            if "g_ref_s-1" not in sy or "excitation_per_atom" not in az or "phase_factor_P" not in az:
                raise SystemExit(f"{path}: case {k[0]} {k[1]} has no thin-model factors (systematics.g_ref_s-1, "
                                 "azimuthal_average.excitation_per_atom/phase_factor_P); use --no-thin-factors")
            phi[k] = (np.array(az["excitation_per_atom"], dtype=float) * np.array(az["phase_factor_P"], dtype=float)
                      / float(sy["g_ref_s-1"]))
            phib[k] = sy.get("thin_level_factor_bins", [])
    return rt, rho, C, bins, kinds, phi, phib


def curve(ax, d, y, key, **kw):
    bb = d["b"] / 1e8
    P = F.PANEL[key]
    ok = np.isfinite(y) & (y > 0)
    beyond = np.where(ok & (bb > P["xmax"]))[0]
    ok &= bb <= (bb[beyond[0]] if beyond.size else np.inf)
    ax.plot(bb[ok], y[ok], **kw)


def panel(ax, c, key, d, ys, yo, yn, ob, u, loglog, key_inside, key_new):
    obd = dict(ob, xl=np.maximum(ob["xl"], G.X_LOG_MIN)) if loglog else ob
    F.draw(ax, c, key, d, ys, obd, u, True)
    if yo is not None:
        curve(ax, d, yo, key, color=F.RED, lw=1.6, ls=DASH, zorder=3)
        curve(ax, d, yn, key, color=BLUE, lw=1.8, zorder=3.5)
    if loglog:
        G.to_loglog(ax, key, d, ys, True)
    if key_inside:
        if yo is not None:
            ax.legend(handles=[Line2D([], [], color=F.RED, lw=1.6, label=KEYS[0]),
                               Line2D([], [], color=F.RED, lw=1.6, ls=DASH, label=KEYS[1]),
                               Line2D([], [], color=BLUE, lw=1.8, label=key_new)],
                      loc="upper right", bbox_to_anchor=(0.995, 0.86), frameon=False, fontsize=12, handlelength=2.6)
        else:
            ax.text(0.985, 0.815, B.NOTE_OH, transform=ax.transAxes, ha="right", va="top", fontsize=12)


def main(argv=None):
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.default": "regular", "axes.unicode_minus": False,
                         "ps.fonttype": 42, "axes.edgecolor": "black", "axes.labelcolor": "black",
                         "xtick.color": "black", "ytick.color": "black", "text.color": "black",
                         "xtick.labelcolor": "black", "ytick.labelcolor": "black", "axes.grid": False})
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F.add_arguments(parser)
    parser.add_argument("--rt-old", type=Path, default=RT_OLD, help="earlier RT correction (default: %(default)s)")
    parser.add_argument("--rt-new", type=Path, default=RT_NEW, help="new RT correction (default: %(default)s)")
    parser.add_argument("--no-thin-factors", action="store_true",
                        help="do not apply the thin-model factors Phi of the new physics (the 2026-12-26 figures)")
    args = parser.parse_args(argv)
    F.configure(args)
    apply_phi = not args.no_thin_factors
    key_new = KEY_NEW_PHI if apply_phi else KEYS[2]
    rt_old, rho_o, C_o, bins_o, kinds_o, _, _ = load_rt(args.rt_old, TAG_OLD)
    rt_new, rho_n, C_n, bins_n, kinds_n, phi_n, phib_n = load_rt(args.rt_new, TAG_NEW, need_phi=apply_phi)
    runs, _, _ = L.load_runs()
    user = S.read_user()
    ucase = {c: user[c] for c in F.CASES}
    obs = F.read_obs()
    values = {"inputs": {
        "rt_old": L.rel(Path(args.rt_old).resolve()), "rt_old_sha256": F.sha256(args.rt_old),
        "rt_new": L.rel(Path(args.rt_new).resolve()), "rt_new_sha256": F.sha256(args.rt_new),
        "user_table": L.rel(S.USER), "user_table_sha256": F.sha256(S.USER), "campaign": L.rel(L.CAMPAIGN),
        "observations": L.rel(F.OBS), "observations_sha256": F.sha256(F.OBS),
        "script": L.rel(__file__), "script_sha256": F.sha256(__file__),
        "base_script": L.rel(B.__file__), "base_script_sha256": F.sha256(B.__file__)},
        "rt_selection": {"old": f"{B.SECTOR}; {TAG_OLD}", "new": f"{B.SECTOR}; {TAG_NEW}"},
        "new_rt_thin_level_factors_applied": apply_phi,
        "new_rt_thin_level_factor_definition": PHI_DEFINITION,
        "new_rt_thin_level_factors": {f"case{e['case']}_{e['line']}": e.get("systematics")
                                      for e in rt_new["results"]},
        "case3_o_thin_model": F.o_model(ucase[3]), "cases": {}}
    checks, thin, old, new = {}, {}, {}, {}
    for c in F.CASES:
        d, u = runs[c], ucase[c]
        vc = values["cases"][str(c)] = {"lines": {}}
        for key in F.LINES:
            ys = S.scaled(d, key, u)
            thin[c, key] = ys
            to, tn = TAG_OLD.get(key), TAG_NEW.get(key)
            yo = ys * B.corr_curve(d, rho_o, C_o[c, to]) if to else None
            if tn:
                cn = B.corr_curve(d, rho_n, C_n[c, tn])
                fn = B.corr_curve(d, rho_n, phi_n[c, tn]) if apply_phi else np.ones_like(cn)
                yc, yf = ys * cn, ys * fn                 # thin x C_new, thin x Phi
                yn = ys * fn * cn                         # plotted: thin x Phi x C_new
            else:
                yc = yf = yn = None
            old[c, key], new[c, key] = yo, yn
            ob = obs[c, key]
            rows = []
            for k_, (a_, b_) in enumerate(zip(ob["xl"], ob["xu"])):
                t1 = H.bin_average(d["b"], ys, a_ * 1e8, b_ * 1e8)
                row = {"bin": int(ob["bin"][k_]), "x_1e5km": float(ob["x"][k_]), "obs": float(ob["y"][k_]),
                       "thin_over_obs": t1 / ob["y"][k_]}
                if to:
                    r_o = H.bin_average(d["b"], yo, a_ * 1e8, b_ * 1e8)
                    r_n = H.bin_average(d["b"], yn, a_ * 1e8, b_ * 1e8)
                    row.update({"old_rt_over_thin": r_o / t1, "new_rt_over_thin": r_n / t1,
                                "old_rt_over_obs": r_o / ob["y"][k_], "new_rt_over_obs": r_n / ob["y"][k_],
                                "new_minus_old_rt_over_thin": (r_n - r_o) / t1,
                                "new_C_over_thin": H.bin_average(d["b"], yc, a_ * 1e8, b_ * 1e8) / t1,
                                "new_thin_factor": H.bin_average(d["b"], yf, a_ * 1e8, b_ * 1e8) / t1})
                    if k_ < len(bins_n[c, tn]) and bins_n[c, tn][k_].get("rt_over_thin_err") is not None:
                        row["new_C_over_thin_err_mc"] = bins_n[c, tn][k_]["rt_over_thin_err"]
                rows.append(row)
            gm = lambda v: float(np.exp(np.mean(np.log(np.asarray(v)[np.isfinite(v)]))))  # noqa: E731
            ent = {"bins": rows, "geomean_thin_over_obs": gm([r["thin_over_obs"] for r in rows])}
            if to:
                ent["geomean_old_rt_over_obs"] = gm([r["old_rt_over_obs"] for r in rows])
                ent["geomean_new_rt_over_obs"] = gm([r["new_rt_over_obs"] for r in rows])
                for nm, bins, kinds, tag, col in (("old", bins_o, kinds_o, to, "old_rt_over_thin"),
                                                  ("new", bins_n, kinds_n, tn, "new_C_over_thin")):
                    if kinds[c, tag] == B.kind(u, key):
                        p1 = bins[c, tag][0]["rt_over_thin"]
                        checks[f"case{c}_{key}_{nm}_bin1_vs_rt_json"] = [rows[0][col], p1]
                        if abs(rows[0][col] - p1) > C_TOL:
                            raise SystemExit(f"case {c} {key} {nm}: bin-1 RT/thin {rows[0][col]} != {p1}")
                if apply_phi and kinds_n[c, tn] == B.kind(u, key):
                    pb = phib_n[c, tn]
                    if not pb:
                        raise SystemExit(f"case {c} {key}: no systematics.thin_level_factor_bins in {args.rt_new}")
                    for k_, p_ in enumerate(pb):
                        checks[f"case{c}_{key}_phi_bin{k_ + 1}_vs_rt_json"] = [rows[k_]["new_thin_factor"], p_]
                        if abs(rows[k_]["new_thin_factor"] - p_) > PHI_TOL:
                            raise SystemExit(f"case {c} {key}: bin-{k_ + 1} Phi {rows[k_]['new_thin_factor']} != {p_}")
            vc["lines"][key] = ent
            for ll in (False, True):
                fig, ax = plt.subplots(figsize=(8.0, 6.0))
                panel(ax, c, key, d, ys, yo, yn, ob, u, ll, True, key_new)
                fig.subplots_adjust(left=0.15, right=0.95, bottom=0.155, top=0.95)
                for ext, kw in (("png", {"dpi": 200}), ("eps", {})):
                    fig.savefig(L.out_path(f"case{c}_{key}_rt_compare{'_loglog' if ll else ''}.{ext}"), **kw)
                plt.close(fig)
            msg = f"case {c} {key:2s}: thin/obs {ent['geomean_thin_over_obs']:.3f}"
            if to:
                msg += (f", old RT/obs {ent['geomean_old_rt_over_obs']:.3f}, new RT/obs "
                        f"{ent['geomean_new_rt_over_obs']:.3f}; bin 1 RT/thin old {rows[0]['old_rt_over_thin']:.4f}"
                        f" new {rows[0]['new_rt_over_thin']:.4f} (Phi {rows[0]['new_thin_factor']:.4f}, C "
                        f"{rows[0]['new_C_over_thin']:.4f})")
            print(msg)
    values["checks"] = checks
    for ll in (False, True):
        fig, axes = plt.subplots(2, 3, figsize=(24.0, 12.6))
        for i, c in enumerate(F.CASES):
            for j, key in enumerate(F.LINES):
                panel(axes[i, j], c, key, runs[c], thin[c, key], old[c, key], new[c, key], obs[c, key], ucase[c],
                      ll, False, key_new)
        fig.subplots_adjust(left=0.06, right=0.985, bottom=BOTTOM[apply_phi], top=0.97, wspace=0.27, hspace=0.3)
        fig.text(0.5, 0.012, LEGEND_BELOW[apply_phi].format(case3=B.case3_text(ucase[3])), ha="center",
                 va="bottom", fontsize=12.5, linespacing=1.6)
        fig.savefig(L.out_path(f"figure4_combined_rt_compare{'_loglog' if ll else ''}.png"), dpi=150)
        plt.close(fig)
    L.out_path("figure4_rt_compare_values.json").write_text(json.dumps(values, indent=1))
    print("checks:", json.dumps(checks))


if __name__ == "__main__":
    main()
