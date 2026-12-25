#!/usr/bin/env python3
"""Bin-level comparison of the RT correction between independent Monte Carlo realizations: the M256 / M512 check runs
of rt_thick_correction.py (128k samples each, case 5, ray resolution M = 256 and 512 nodes, their own random streams)
and the production run, for the first three observation bins (1-D bin means as the figures). Prints only.

Repository copy (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/rt_check_bins_122326.py: the same
computation, wrapped in main() with the common options and --rt-json.
Run from any directory:
  python3 srcHartley2/i3/RT/rt_check_bins.py --out DIR [--rt-json JSON] [--user-table CSV] [--campaign DIR]
(--out is required by the common options; nothing is written.)
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
sys.path.insert(0, str(HERE))
import rt_pixel_average as RP  # noqa: E402  (--rt-json; imports optical_depth and the tools)

OD = RP.OD
S, L, H, F = OD.S, OD.L, OD.H, OD.F4
np = H.np


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F.add_arguments(parser)
    RP.add_rt_json_argument(parser)
    args = parser.parse_args(argv)
    F.configure(args)
    rt = json.loads(RP.rt_json_path(args).read_text())
    rho = np.array(rt["rho_km"])
    user, obs = S.read_user(), F.read_obs()
    d = H.load(L.RUNS[5], 5, L.output_of(5))

    def binvals(C, key):
        C = np.array(C, dtype=float)
        ok = np.isfinite(C) & (C > 0)
        thin = S.scaled(d, key, user[5])
        Cb = np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rho[ok]), np.log(C[ok])))
        ob = obs[5, key]
        return [H.bin_average(d["b"], thin * Cb, a * 1e8, b * 1e8) / H.bin_average(d["b"], thin, a * 1e8, b * 1e8)
                for a, b in list(zip(ob["xl"], ob["xu"]))[:3]]

    prod = {e["line"]: e["azimuthal_average"]["C"] for e in rt["results"] if e["case"] == 5}
    for key, tag, a, b in (("H", "H", "M256_H5", "M512_H5"), ("O", "O_J2", "M256_O5", "M512_O5")):
        print(key, "production", np.round(binvals(prod[tag], key), 3), "| M256",
              np.round(binvals(rt["checks"][a]["C"], key), 3), "| M512", np.round(binvals(rt["checks"][b]["C"], key), 3))


if __name__ == "__main__":
    main()
