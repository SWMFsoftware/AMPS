#!/usr/bin/env python3
"""Checks, feature table and the new reference RT correction from the production runs of rt_full.py (2026-12-26).

Inputs:
- the rt_full output JSONs (--prod, a glob; required), made from the runs given by the common options;
- the AMPS runs and the user table, through the common options of ../tools (as rt_full.py and the figure scripts):
  --campaign DIR (holds sa1982_vh/caseN_np<NP>/production), --np, --reference / --no-reference-check (a rerun),
  --user-table, --obs; they must be the same as for the rt_full run (the bin means use the runs' thin model);
- the baseline of check K4 (--old-reference, default reference/rt_correction_20261223.json): an output of
  rt_thick_correction.py. K4 is SKIPPED when its profiles (SHA-256) or its q_ratio differ from the rt_full run,
  i.e. when it was made from other runs or another Q table; after an AMPS rerun pass the rt_thick_correction.py
  output of the new runs.
Checks (criteria declared 2026-12-26 before the production results were read; PASS / FAIL / SKIPPED, stop nothing):
  K1 budget: |relative_imbalance| <= 1e-12 in every entry (injected = escaped + nucleus + absorbed + left).
  K2 thin limit (all opacities x 1e-6, full physics): |C_bin - 1| <= 3 sigma_bin + 1e-3, IUVS bins 1-3, H and O.
  K3 ray resolution (M = 512 vs 256 nodes per ray, full physics, same seeds): |dC_bin| <= 3 sqrt(s1^2 + s2^2),
     bins 1-3.
  K4 legacy reproduction: the new code with the legacy options vs --old-reference (H, and O_J2 for O):
     |dC_bin| <= 3 sqrt(s_new^2 + s_old^2), bins 1-3; s_old from the reference C_err (per rho node) propagated to the
     bin mean by 400 independent normal draws (nodes treated as independent; seed 1). The old bin values are
     recomputed from the old C with the current runs and user table (the stored bins of the old file may use another
     thin model; until 2026-12-26 the stored bins were used: case 3 O old bin 1 0.8674 instead of 0.8670).
Products (--out): rt_reference_build.json (checks, feature table: bins 1-3 RT/thin +- error and the change vs the
legacy set for every feature set; the brackets; P and the O thin-level factor per bin) and, with --install, the new
reference <install-dir>/rt_correction_<date>.json (default install-dir: reference/ next to this script; date: today;
full physics, H and O; same layout as the 2026-12-23 file: rho_km, results[case, line, thin_model_kind,
azimuthal_average{C, C_err, bins}, ...]; line "O" = O I 130.4 with the evolved level populations). Needs the sets
"legacy" (K4), "full" (the reference) and the check sets (K2, K3); a missing set makes its check SKIPPED.
Refuses to overwrite either file (--force has no effect here).
Usage (compute node):
  python3 make_rt_reference.py --prod "OUT/data/rt_full_*.json" --out DIR [common options]
                               [--old-reference FILE] [--install [--install-dir DIR] [--date YYYYMMDD]]
Errors of the bin values: spread of the per-sub-job bin means / sqrt(number of sub-jobs) (rt_full); a difference of
two sets uses sqrt(s1^2 + s2^2) (common seeds make the real error smaller; conservative).
"""
import argparse
import datetime
import glob
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import rt_full as R  # noqa: E402

ROOT = R.PD.ROOT
F4 = R.F4
OLD = ROOT / "srcHartley2/i3/RT/reference/rt_correction_20261223.json"
BINS = 3


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def bins_of(e, n=BINS):
    b = e["azimuthal_average"]["bins"][:n]
    return [r["rt_over_thin"] for r in b], [r["rt_over_thin_err"] for r in b]


def main():
    ap = argparse.ArgumentParser(description="checks K1-K4, feature table and reference JSON from rt_full output")
    F4.add_arguments(ap)                       # --campaign --np --reference --no-reference-check --out --force
    #                                            --user-table --obs (the same as for the rt_full run)
    ap.add_argument("--prod", required=True, help="glob of the rt_full output JSONs")
    ap.add_argument("--old-reference", type=Path, default=OLD,
                    help="rt_thick_correction.py output of the same runs, baseline of check K4 (default: %(default)s)")
    ap.add_argument("--install", action="store_true", help="also write the reference JSON of the full set")
    ap.add_argument("--install-dir", type=Path, default=HERE / "reference",
                    help="directory of the installed reference (default: %(default)s)")
    ap.add_argument("--date", default=datetime.date.today().strftime("%Y%m%d"),
                    help="date in the reference file name (default: today)")
    a = ap.parse_args()
    F4.configure(a)
    old_ref = Path(a.old_reference).resolve()
    files = sorted(glob.glob(a.prod))
    if not files:
        raise SystemExit("no production files")
    E, rho = {}, None
    for f in files:
        d = json.loads(Path(f).read_text())
        rho = np.array(d["rho_km"], float) if rho is None else rho
        if not np.allclose(rho, d["rho_km"]):
            raise SystemExit("rho grids differ")
        for e in d["results"]:
            k = (e["name"], e["case"], e["line"])
            if k in E:
                raise SystemExit(f"duplicate {k}")
            E[k] = e
    base = R.base_jobs()
    out = {"created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           "script": str(Path(__file__).resolve()), "script_sha256": sha(__file__),
           "production_files": {f: sha(f) for f in files}, "old_reference": str(old_ref),
           "old_reference_sha256": sha(old_ref), "runs": {str(c): base[c]["run"] for c in base},
           "output_index": {str(c): base[c]["out"] for c in base}, "user_table": str(R.S.USER),
           "user_table_sha256": sha(R.S.USER),
           "checks": {}, "feature_table": {}, "systematics": {}}
    ck = out["checks"]
    # K1
    imb = {f"{k[0]}|case{k[1]}|{k[2]}": e["relative_imbalance"] for k, e in E.items()}
    worst = max(abs(v) for v in imb.values())
    ck["K1_budget"] = {"max_abs_relative_imbalance": worst, "criterion": "<= 1e-12",
                       "status": "PASS" if worst <= 1e-12 else "FAIL"}
    # K2
    rows, ok = {}, True
    for (nm, c, ln), e in E.items():
        if nm != "check_thin_limit_full":
            continue
        C, s = bins_of(e)
        good = all(abs(x - 1) <= 3 * y + 1e-3 for x, y in zip(C, s))
        ok &= good
        rows[f"case{c}_{ln}"] = {"C_bins": C, "err": s, "pass": good}
    ck["K2_thin_limit"] = {"rows": rows, "criterion": "|C_bin - 1| <= 3 sigma + 1e-3, bins 1-3",
                           "status": ("PASS" if ok else "FAIL") if rows else "SKIPPED"}
    # K3
    rows, ok = {}, True
    for (nm, c, ln), e in E.items():
        if nm != "check_M512_full" or ("check_M256_full", c, ln) not in E:
            continue
        C2, s2 = bins_of(e)
        C1, s1 = bins_of(E["check_M256_full", c, ln])
        d_ = [x - y for x, y in zip(C2, C1)]
        lim = [3 * math.hypot(x, y) for x, y in zip(s1, s2)]
        good = all(abs(x) <= y for x, y in zip(d_, lim))
        ok &= good
        rows[f"case{c}_{ln}"] = {"dC_bins": d_, "limit": lim, "pass": good}
    ck["K3_ray_nodes_512_vs_256"] = {"rows": rows, "criterion": "|dC_bin| <= 3 sqrt(s1^2+s2^2), bins 1-3",
                                     "status": ("PASS" if ok else "FAIL") if rows else "SKIPPED"}
    # K4
    old = json.loads(old_ref.read_text())
    orho = np.array(old["rho_km"], float)
    rng = np.random.default_rng(1)
    rows, ok = {}, True
    for e0 in old["results"]:
        c, tag = e0["case"], e0["line"]
        ln = {"H": "H", "O_J2": "O"}.get(tag)
        if ln is None or ("legacy", c, ln) not in E:
            continue
        en = E["legacy", c, ln]
        if e0.get("profile_sha256") != en.get("profile_sha256") or abs(e0["q_ratio"] / en["q_ratio"] - 1) > 1e-12:
            rows[f"case{c}_{tag}"] = {"skipped": "old reference made from other runs or another Q table "
                                                 "(profile SHA-256 or q_ratio differ)"}
            continue
        Cn, sn = bins_of(en)
        Co = np.array(e0["azimuthal_average"]["C"], float)
        Se = np.nan_to_num(np.array(e0["azimuthal_average"]["C_err"], float))
        so_ = [r["rt_over_thin"] for r in R.bin_values(base, c, ln, orho, Co, base[c]["user"])[:BINS]]
        draws = np.array([[r["rt_over_thin"] for r in R.bin_values(base, c, ln, orho,
                                                                   np.maximum(Co + Se * rng.standard_normal(len(Co)), 1e-6),
                                                                   base[c]["user"])[:BINS]] for _ in range(400)])
        so = draws.std(axis=0, ddof=1)
        d_ = [x - y for x, y in zip(Cn, so_)]
        lim = [3 * math.hypot(x, y) for x, y in zip(sn, so)]
        good = all(abs(x) <= y for x, y in zip(d_, lim))
        ok &= good
        rows[f"case{c}_{tag}"] = {"new_legacy_bins": Cn, "new_err": sn, "old_bins": so_, "old_err": so.tolist(),
                                  "dC": d_, "limit": lim, "pass": good}
    scored = [v for v in rows.values() if "pass" in v]
    ck["K4_legacy_vs_old_reference"] = {"rows": rows, "old_reference": str(old_ref),
                                        "criterion": "|dC_bin| <= 3 sqrt(s_new^2+s_old^2), bins 1-3",
                                        "status": ("PASS" if ok else "FAIL") if scored else "SKIPPED"}
    # feature table
    ft = out["feature_table"]
    for (nm, c, ln), e in sorted(E.items(), key=lambda kv: (kv[0][1], kv[0][2], kv[0][0])):
        C, s = bins_of(e)
        row = {"bins_rt_over_thin": C, "err": s, "options": e["options"], "n_samples": e["n_samples"]}
        if ("legacy", c, ln) in E and nm != "legacy":
            C0, s0 = bins_of(E["legacy", c, ln])
            row["dC_vs_legacy"] = [x - y for x, y in zip(C, C0)]
            row["dC_err"] = [math.hypot(x, y) for x, y in zip(s, s0)]
        ft[f"case{c}|{ln}|{nm}"] = row
    # systematics of the full set: P (H) and the O thin-level factor thin_full / thin_ref (O)
    sy = out["systematics"]
    for c in (3, 5):
        for ln in ("H", "O"):
            e = E.get(("full", c, ln))
            if e is None:
                continue
            az = e["azimuthal_average"]
            # thin-level factor = (thin brightness per atom of the full physics) / (rate of one atom at rest in the
            # comet frame, in the ground level 1s (H) or 3P2 (O), direct + Bowen at the heliocentric velocity rdot):
            # excitation_per_atom (= thin_iso/thin_ref, s^-1) x P (= thin_full/thin_iso) / g_ref
            ci = R.PD.case_inputs(base[c]["run"], c)
            if ln == "H":
                hp = R.PD.h_pump(ci)
                g_ref = float(np.interp(ci["rdot_km_s"], hp["v"], hp["rate"]))
            else:
                op = R.PD.o_pumps(ci)
                g_ref = float(np.interp(ci["rdot_km_s"], op["v"], op["direct"][0]) +
                              np.interp(ci["rdot_km_s"], op["v"], op["bowen"][0]))
            fac = np.array(az["excitation_per_atom"], float) * np.array(az["phase_factor_P"], float) / g_ref
            ent = {"g_ref_s-1": g_ref,
                   "thin_level_factor_bins": R.bin_factor(base, c, ln, rho, fac, base[c]["user"])[:BINS],
                   "phase_factor_P_bins": az["bin_phase_factor_P"][:BINS]}
            # note text revised 2026-12-27 (user decision to apply the factors; the thin tally has no attenuation, so
            # the Bowen pump in the factor is the unattenuated one); rt_correction_20261226.json keeps the old text
            applied = ("not part of C; make_figure4_rt_compare.py multiplies the new-RT curve by thin_level_factor(rho)"
                       " (user decision 2026-12-27; --no-thin-factors omits it)")
            if ln == "H":
                ent["note"] = (f"thin-model factors of the full physics ({applied}): P = Ly-a phase factor; "
                               "thin_level_factor = P x (IKL2020 rate over the H velocity distribution x point-Sun "
                               "flux variation) / rate of an H atom at rest at rdot")
            else:
                ent["note"] = (f"thin-model factor of the full physics ({applied}): thin_level_factor = thin "
                               "brightness per O atom with the evolved level populations, solar line shapes, phase "
                               "function, unattenuated Bowen pump and point-Sun flux variation / (direct + Bowen rate "
                               "of a 3P2 atom at rest at rdot); C = thick / thin_full")
            sy[f"case{c}_{ln}"] = ent
    a.out.mkdir(parents=True, exist_ok=True)
    dst = a.out / "rt_reference_build.json"
    if dst.exists():
        raise SystemExit(f"{dst} exists")
    dst.write_text(json.dumps(out, indent=1, default=float))
    for k, v in ck.items():
        print(k, v["status"])
    if a.install:
        ref = Path(a.install_dir).resolve() / f"rt_correction_{a.date}.json"
        ref.parent.mkdir(parents=True, exist_ok=True)
        if ref.exists():
            raise SystemExit(f"{ref} exists")
        res = []
        for c in (3, 5):
            for ln in ("H", "O"):
                e = dict(E["full", c, ln])
                # thin model of the bin means (as make_figure4_rt.kind): the AMPS O I brightness when the user
                # table gives no O I g for the case, else g x column
                e["thin_model_kind"] = ("amps_brightness" if (ln == "O" and base[c]["user"]["g"]["O"] is None)
                                        else "g_x_column")
                e["systematics"] = sy[f"case{c}_{ln}"]
                res.append(e)
        hdr = json.loads(Path(files[0]).read_text())
        doc = {"method": hdr["method"], "selection": ("full physics set of rt_full.py (proposal-physics RT, "
                                                     "2026-12-26): C = thick / thin with the same excitation physics"),
               "full_options": hdr["full_options"], "rho_km": rho.tolist(), "results": res,
               "checks": {k: v["status"] for k, v in ck.items()}, "build": str(dst), "build_sha256": sha(dst),
               "old_reference": str(old_ref), "runs": out["runs"], "user_table": out["user_table"],
               "user_table_sha256": out["user_table_sha256"]}
        ref.write_text(json.dumps(doc, indent=1, default=float))
        print("installed", ref, sha(ref))


if __name__ == "__main__":
    main()
