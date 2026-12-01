#!/usr/bin/env python3
# ==== version-controlled copy: header added 2026-11-30, not part of the code that ran ====
# Run copy: $COPS_OUTPUT_ROOT/figures_cluster/scripts/q002_allheld_doc_inputs.py (on Voyager: /data001/highresolu_vt/cops_output/figures_cluster/scripts/q002_allheld_doc_inputs.py)
# SHA256 of the run copy = SHA256 of this file without these header lines: 37323cdf5da9c4ffb0274f326de5031b11789e9f18ff19a74ce51c25f8373510
# Cluster paths, partition and account are as run (Voyager); change them to run elsewhere (README.md).
# WHAT: the all-held candidate's summary.csv-type row and decision-1b shares for the all-fits document (2026-11-30)
# RUN: first step of jobs/q002_all_fits_summary_docx.sbatch (project .venv, numpy; reads the 12M element file)
# ==== end of header ====
"""Inputs of the all-held candidate for the summary document of all new-law fits (2026-11-30).

User 2026-11-30: "rebuild the summary word doc" (adding the candidate of FINDINGS A23 with its full figure set, the cliff
test A24 and the ranking A25). The candidate was not part of the comparison set model_vs_observations_nonneg_options_
stage2_q002/ (summary.csv, 2026-11-19), so this writes, from the candidate's own files and nothing else:
  allheld_summary_row.csv    one row with the columns of that summary.csv (old-law columns empty: no old-law counterpart)
  allheld_active_area.json   the switched-off shares of user decision 1b in the format of q002_decisions_20261121/
                             active_area.json (the definition of q002_active_area.py / checks/switched_off_1b.py;
                             option C has no imposed floor, so 'floor counted' = 'not counted')
  sources.json               file and locator of every value
Checks (exit 1 if one fails): 1b share against plausibility_v2.json and the set's switched_off_1b.txt; Q_H2O against
plausibility_v2.json; data cost against the c5 fit manifest, the c report's chain and the facts history.

    q002_allheld_doc_inputs.py --out <new folder>        (project .venv: numpy; reads the 12M element file: Slurm)
"""
import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

R = Path("/data001/highresolu_vt/cops_output")
N = R / "runs/shap8_012m_lategrid_dz1.5"
CC = N / "nonneg/localnn/slopetest_c_q002_f10_pm0.01_tploff_20261122T195607Z"
C5 = CC / "chain/c5"
FT = C5 / "ft/final/fine_tuning.json"
FTS = C5 / "tools_state_ft/finetune_state.npz"
SEEN = C5 / "tools_state_ft/fit_state/nonneg_facets.npz"
FIT = C5 / "fit/final/fit_manifest.json"
REP = C5 / "analysis/report.json"
CREP = CC / "report_138047/followup.json"
F12 = R / "figures_cluster/12M"
SET = F12 / "full_set_q002_C_f10_allheld"
FACTS = SET / "checks/facts.json"
OFF_TXT = SET / "checks/switched_off_1b.txt"
AA = F12 / "q002_decisions_20261121/active_area.json"
PV2 = F12 / "q002_plausibility/v2_138119/plausibility_v2.json"
MV = F12 / "model_vs_observations_nonneg_options_stage2_q002/summary.csv"
ELEM = N / "base_q002/elements.bin"
KEY = "C_f10_allheld_q002"
AA_KEY = "C_f10_allheld_q002_reg"     # the key the document derives from the set name (as for the ten runs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    out = Path(ap.parse_args().out)
    out.mkdir()
    ft, fit, rep, crep = (json.load(open(p)) for p in (FT, FIT, REP, CREP))
    facts, aa, pv2 = (json.load(open(p)) for p in (FACTS, AA, PV2))
    cf = ft["costs_final"]
    hist = facts["history"]
    last = hist[-1]
    src, row = {}, {}

    def put(col, val, path, loc):
        row[col] = val
        src[col] = dict(file=str(path), locator=loc)

    put("key", KEY, __file__, "constant")
    put("option", "C", __file__, "constant")
    put("model", "local basis", __file__, "constant")
    put("setting", "f 10 tpl off, all six slope multipliers held at 1, new law", __file__, "constant")
    put("label", "C f 10 templates off, all slope multipliers held at 1 (candidate), new law q_min 0.02 q_max", __file__,
        "constant")
    put("law", "new", __file__, "constant")
    put("regularized", "yes", __file__, "constant")
    put("cycles", str(len(hist)), FACTS, "len(history)")
    put("data_cost", repr(cf["cost_data"]), FT, "costs_final.cost_data")
    put("ft_delta_penalty", repr(cf["cost_delta_penalty"]), FT, "costs_final.cost_delta_penalty")
    put("ft_termination", last["ft_stop"], FACTS, "history[-1].ft_stop")
    put("ft_nfev", str(last["ft_nfev"]), FACTS, "history[-1].ft_nfev")
    put("ft_facets_at_cap", str(cf["facets_at_cap"]), FT, "costs_final.facets_at_cap")
    put("ft_active_bounds", "", __file__, "not recorded in this form")
    put("fit_data_cost", repr(fit["costs"]["data_cost"]), FIT, "costs.data_cost")
    put("fit_penalty", repr(fit["costs"]["penalty"]), FIT, "costs.penalty")
    put("fit_termination", fit["message"], FIT, "message")
    put("fit_nfev", str(fit["nfev"]), FIT, "nfev")
    put("fit_segments", str(fit["segment"]), FIT, "segment")
    put("rms_NG_all", repr(cf["rms_ln_NG"]), FT, "costs_final.rms_ln_NG")
    put("rms_RG_all", repr(cf["rms_ln_RG"]), FT, "costs_final.rms_ln_RG")
    put("rms_NG_late", repr(cf["late_window_rms_ln_NG"]), FT, "costs_final.late_window_rms_ln_NG")
    put("rms_RG_late", repr(cf["late_window_rms_ln_RG"]), FT, "costs_final.late_window_rms_ln_RG")
    for i, b in enumerate(["40_50", "50_60", "60_70", "70_80", "80_90", "90_180"]):
        put("mult_" + b, repr(float(fit["multipliers"][i + 1])), FIT, "multipliers[%d] (held at 1)" % (i + 1))
    bd = rep["bounds"]
    ab = "c_j at 0: %d nodes (%.3f of all)%s%s" % (bd["c_at_0_nodes"], bd["c_at_0_fraction_all_nodes"],
                                                   "; kappa at 0" if bd["kappa_at_0"] else "",
                                                   "; grain_B at 0" if bd["grain_B_at_0"] else "")
    put("at_bounds", ab + "; all six multipliers held at 1", REP, "bounds (c_at_0_nodes, c_at_0_fraction_all_nodes, "
        "kappa_at_0, grain_B_at_0, multipliers_at_1)")
    put("history_fit_data", " ".join("%.4e" % h["fit_data"] for h in hist), FACTS, "history[*].fit_data")
    put("history_ft_data", " ".join("%.4e" % h["ft_data"] for h in hist), FACTS, "history[*].ft_data")
    put("kappa", repr(rep["kappa"]), REP, "kappa")
    put("kappa_at_bound", str(bool(bd["kappa_at_0"])), REP, "bounds.kappa_at_0")
    ps = facts["production_seen_unseen"]["10:33:10"]
    put("Q_H2O_1033", repr(ps["Q_H2O_from_vtu"]), FACTS, "production_seen_unseen/10:33:10/Q_H2O_from_vtu")
    put("Q_H2O_seen_1033", repr(ps["Q_H2O_from_vtu"] * ps["seen_share"]), FACTS,
        "production_seen_unseen/10:33:10: Q_H2O_from_vtu x seen_share")
    put("Q_source", str(FACTS), __file__, "constant")
    for c in ("old_key", "old_data_cost", "data_cost_change", "old_Q_H2O_1033", "old_Q_H2O_seen_1033"):
        put(c, "", __file__, "no old-law counterpart (fitted only with the new law)")
    put("note", "all six slope multipliers held at 1 (candidate, FINDINGS A23); templates off; no old-law counterpart",
        __file__, "constant")
    put("root", str(CC / "chain"), __file__, "constant")
    cols = next(csv.reader(open(MV)))
    if set(cols) != set(row):
        sys.exit("columns differ from summary.csv: %s" % sorted(set(cols) ^ set(row)))
    with open(out / "allheld_summary_row.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols)
        w.writeheader()
        w.writerow(row)

    # decision 1b on the final (fine-tuned) state, the definition of q002_active_area.py / checks/switched_off_1b.py
    T = aa["T"]
    with np.load(FTS) as z:
        A = z["A_final"].astype(float)
    with np.load(SEEN) as z:
        seen = z["seen"].astype(bool)
    n = len(A)
    d = np.memmap(ELEM, dtype="<f8", mode="r", offset=12, shape=(n, 34))
    area = np.array(d[:, 6])
    orig = np.array(d[:, 32])
    t_re = 0.01 * float(np.median(orig[seen]))
    aseen = area[seen].sum()
    sh = {f: float(area[seen & (A <= f * T)].sum() / aseen) for f in (0.1, 1.0, 10.0)}
    rec = dict(data_definition="final state (chain c5 fine tuning, finetune_state.npz A_final)", state=str(FTS),
               off_T0p1=sh[0.1], off_T0p1_floor_counted=sh[0.1], off_T=sh[1.0], off_T_floor_counted=sh[1.0],
               off_T10=sh[10.0], off_T10_floor_counted=sh[10.0], passes=sh[1.0] <= aa["fail_above"],
               note="option C: no imposed floor, so 'floor counted' = 'not counted'")
    json.dump(dict(decision=aa["decision"], T=T, T_recomputed=t_re, fail_above=aa["fail_above"], source_of_T=str(AA),
                   made_by=__file__, runs={AA_KEY: rec}), open(out / "allheld_active_area.json", "w"), indent=1)
    src["active_area"] = dict(file=str(FTS), locator="A_final; seen from %s; area, srcCG AH2O from %s" % (SEEN, ELEM))
    json.dump(src, open(out / "sources.json", "w"), indent=1)

    # checks
    pr = {r["key"]: r for r in pv2["rows"]}["C_allheld"]
    txt = OFF_TXT.read_text()
    m = {k: float(v) for k, v in re.findall(r"^off (T x0\.1|T x10|T)\s+([\d.]+)$", txt, re.M)}
    ok = []

    def chk(name, a, b, tol):
        good = abs(a - b) <= tol * max(1.0, abs(b)) if tol >= 1e-4 else abs(a / b - 1.0) <= tol
        ok.append(good)
        print("%-58s %.10g vs %.10g  %s" % (name, a, b, "ok" if good else "FAIL"))

    chk("T recomputed / T of active_area.json", t_re, T, 1e-12)
    chk("off at T vs plausibility_v2.json", sh[1.0], pr["off"], 1e-12)
    chk("off at 10 T vs plausibility_v2.json", sh[10.0], pr["off_T10"], 1e-12)
    for f, k in ((0.1, "T x0.1"), (1.0, "T"), (10.0, "T x10")):
        chk("off at %s vs switched_off_1b.txt (4 decimals)" % k, sh[f], m[k], 5e-4)
    chk("Q_H2O 10:33:10 facts vs plausibility_v2.json", ps["Q_H2O_from_vtu"], pr["Q_103310"], 1e-9)
    chk("seen share facts vs plausibility_v2.json", ps["seen_share"], pr["Q_seen_share"], 1e-9)
    chk("data cost fine tuning vs plausibility_v2.json", cf["cost_data"], pr["data_cost"], 1e-12)
    chk("data cost fine tuning vs c report chain c5", cf["cost_data"], crep["chain"][-1]["data_cost"], 1e-12)
    chk("last fit data cost manifest vs facts history", fit["costs"]["data_cost"], last["fit_data"], 1e-9)
    print("allheld inputs: %s; %s" % (out, "all checks passed" if all(ok) else "CHECK FAILED"))
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
