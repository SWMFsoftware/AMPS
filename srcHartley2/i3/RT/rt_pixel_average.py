#!/usr/bin/env python3
"""Sensitivity of the radiative-transfer correction to the pixel averaging (user request 2026-12-23, RT estimate).

The plotted bin means (and rt_thick_correction.py) average the brightness 1-D along a line through the
nucleus (i3_figure_helpers.bin_average). That weights the innermost impact parameters strongly, where the RT
correction is largest. An IUVS spatial element is a 2-D pixel. This script also averages the thin and RT-corrected
brightness over square pixels of side = the bin width (the archive's Delta label equals the bin width), centred at
the bin centres along the slit (bin 1 centred on the nucleus), with the azimuthally averaged C(rho).
Input: --rt-json (default <out>/data/rt_correction.json); output: <out>/data/rt_pixel_average.json.
Run from any directory on a compute node:
  python3 srcHartley2/i3/RT/rt_pixel_average.py --out DIR [--rt-json JSON] [--user-table CSV] [--campaign DIR]

Repository copy (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/rt_pixel_average_122326.py: paths
and options only; the thin model follows --user-table (the 2026-12-23 run: the 20261219 table).
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
sys.path.insert(0, str(HERE))
import optical_depth as OD  # noqa: E402  (imports the tools: S, L, H, F4)

S, L, H, F = OD.S, OD.L, OD.H, OD.F4
np = H.np


def pixel_mean(b_m, y, xc_m, w_m, n=800):   # even n: no node on the nucleus (cell-centred grid)
    """Mean of the azimuthally symmetric y(b) over a square of side w centred at (xc, 0); b, xc, w in m."""
    h = w_m / n
    xs = xc_m - w_m / 2 + h * (np.arange(n) + 0.5)
    ys = -w_m / 2 + h * (np.arange(n) + 0.5)
    X, Y = np.meshgrid(xs, ys)
    R = np.hypot(X, Y)
    R = np.maximum(R, b_m[0])
    return float(np.mean(H.loglog_interp(R.ravel(), b_m, y)))


def add_rt_json_argument(parser):
    parser.add_argument("--rt-json", type=Path, default=None,
                        help="RT correction of rt_thick_correction.py (default: <out>/data/rt_correction.json)")


def rt_json_path(args):
    return Path(args.rt_json).resolve() if args.rt_json else L.REPORT / "data/rt_correction.json"


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F.add_arguments(parser)
    add_rt_json_argument(parser)
    args = parser.parse_args(argv)
    F.configure(args)
    rt = json.loads(rt_json_path(args).read_text())
    rho = np.array(rt["rho_km"])
    user = S.read_user()
    obs = F.read_obs()
    out = {"method": __doc__.split("\n\n")[1], "results": []}
    for e in rt["results"]:
        c, tag = e["case"], e["line"]
        key = "H" if tag == "H" else "O"
        d = H.load(L.RUNS[c], c, L.output_of(c))
        uc = user[c]
        thin = S.scaled(d, key, uc)
        C = np.array(e["azimuthal_average"]["C"], dtype=float)
        ok = np.isfinite(C) & (C > 0)
        Cb = np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rho[ok]), np.log(C[ok])))
        rtb = thin * Cb
        ob = obs[c, key]
        rows = []
        for k, (xl, xu) in enumerate(zip(ob["xl"], ob["xu"])):
            w = (xu - xl) * 1e8
            xc = 0.0 if xl == 0 else 0.5 * (xl + xu) * 1e8
            wpix = 2 * xu * 1e8 if xl == 0 else w          # bin 1: folded half-width -> full pixel [-xu, xu]
            t2, r2 = pixel_mean(d["b"], thin, xc, wpix), pixel_mean(d["b"], rtb, xc, wpix)
            t1 = H.bin_average(d["b"], thin, xl * 1e8, xu * 1e8)
            r1 = H.bin_average(d["b"], rtb, xl * 1e8, xu * 1e8)
            rows.append({"bin": int(ob["bin"][k]), "obs": float(ob["y"][k]),
                         "rt_over_thin_1d": r1 / t1, "rt_over_thin_2d_pixel": r2 / t2,
                         "thin_over_obs_1d": t1 / ob["y"][k], "rt_over_obs_1d": r1 / ob["y"][k],
                         "thin_over_obs_2d_pixel": t2 / ob["y"][k], "rt_over_obs_2d_pixel": r2 / ob["y"][k]})
        out["results"].append({"case": c, "line": tag, "bins": rows})
        print(f"case {c} {tag:14s} " + "; ".join(
            f"bin {r['bin']}: RT/thin 1-D {r['rt_over_thin_1d']:.3f}, 2-D {r['rt_over_thin_2d_pixel']:.3f}"
            for r in rows[:3]))
    out["inputs"] = {"rt_json": L.rel(rt_json_path(args)), "rt_json_sha256": H.sha256(rt_json_path(args)),
                     "user_table": L.rel(S.USER), "user_table_sha256": H.sha256(S.USER)}
    L.out_path("data/rt_pixel_average.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
