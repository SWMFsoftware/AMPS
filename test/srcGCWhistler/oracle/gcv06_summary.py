#!/usr/bin/python3 -I
"""
GCV-06 (provisional label) -- campaign summary (README section 9): counts per status, the
amplitude-halving criterion L1 from the linearity pairs, NORM-vs-SI and np 1-vs-4 comparisons
(information), and the predecessor-gated formal status.

Usage: gcv06_summary.py --runs DIR [--predecessors FILE.json] [--definition v2|v3] --out summary.json
  DIR contains one sub-directory per run (<case>_np<N>/result.json).
  FILE.json (optional): {"GCV-05": "PASS"|..., "GCV-03a_SI": ...} as recorded by the campaign script.
  v3 (README 14.9): the GCV-05 entries are the GCV-05 *gate* statuses (scope of the user decision 2026-11-28).
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gcv06_oracle as G  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--predecessors")
    ap.add_argument("--out", required=True)
    ap.add_argument("--definition", default="v2", choices=list(G.DEFINITIONS))
    a = ap.parse_args()
    defn = a.definition
    runs = {}
    for f in sorted(glob.glob(os.path.join(a.runs, "*", "result.json"))):
        runs[os.path.basename(os.path.dirname(f))] = json.load(open(f))
    supp = set(G.case_table("supp", defn))
    ctrl = set(G.case_table("fo_control", defn))
    declared = set(G.case_table("all", defn))
    groups = {"acceptance": {}, "fo_control": {}, "supplementary": {}}
    for name, r in runs.items():
        cid = name.rsplit("_np", 1)[0]
        g = "supplementary" if cid in supp else ("fo_control" if cid in ctrl else "acceptance")
        groups[g][r["status"]] = groups[g].get(r["status"], 0) + 1
    counts = groups["acceptance"]
    summ = {"test": "GCV-06 (provisional)", "definition": defn, "runs_dir": a.runs, "counts": counts,
            "counts_by_group": groups, "runs": {}, "L1": {}, "norm_vs_si": {}, "np_comparison": {}}
    # every run must belong to the declared case table of the definition (no v2/v3 mixing)
    foreign = sorted(n for n in runs if n.rsplit("_np", 1)[0] not in declared) if defn in G.V3_LIKE else []
    summ["runs_not_in_declared_table"] = foreign
    for name, r in runs.items():
        summ["runs"][name] = {"status": r["status"], "first_failing_criterion": r.get("first_failing_criterion"),
                              "criteria": {k: v["value"] for k, v in r.get("criteria", {}).items()},
                              "omega_meas_over_wce": r.get("metrics", {}).get("omega_meas_over_wce"),
                              "errors": r.get("errors", [])}
        if defn in G.V3_LIKE:
            m_ = r.get("metrics", {})
            summ["runs"][name]["definition"] = r.get("definition")
            summ["runs"][name]["G1_nonuniform_growth_diagnostic"] = m_.get("G1_nonuniform_growth_diagnostic")
            summ["runs"][name]["true_vs_gmres_estimate_single_call"] = m_.get("true_vs_gmres_estimate_single_call")
            summ["runs"][name]["partial_diagnostics"] = m_.get("partial_diagnostics")
            summ["runs"][name]["nonconvergence_stop"] = r.get("nonconvergence_stop")
            summ["runs"][name]["error_class"] = r.get("error_class")

    def get(cid, np_=1):
        return runs.get("%s_np%d" % (cid, np_))

    # L1: amplitude halving
    thr = G.THR
    l1_ok = True
    for unit in ("norm", "si"):
        for w in (1.0, 100.0):
            big = get(G.case_id(unit, 100.0, 0.3, w, amp=G.AMP_LIN[0]))
            small = get(G.case_id(unit, 100.0, 0.3, w, amp=G.AMP_LIN[1]))
            key = "%s_r100_k0.3_w%g" % (unit, w)
            if big is None or small is None or big["status"] == "ERROR" or small["status"] == "ERROR" or \
                    "F3_purity" not in big.get("criteria", {}) or "F3_purity" not in small.get("criteria", {}):
                summ["L1"][key] = {"status": "ERROR" if (big or small) else "SKIPPED", "reason": "missing linearity run"}
                l1_ok = False
                continue
            Pb, Ps = big["criteria"]["F3_purity"]["value"], small["criteria"]["F3_purity"]["value"]
            ratio = Ps / Pb if Pb > 0 else 0.0
            ok = (Pb <= thr["L1_floor"]) or (ratio <= thr["L1_ratio_max"])
            summ["L1"][key] = {"P_eps": Pb, "P_eps_half": Ps, "ratio": ratio, "eps": list(G.AMP_LIN),
                               "threshold": {"ratio_max": thr["L1_ratio_max"], "floor": thr["L1_floor"]},
                               "status": "PASS" if ok else "FAIL",
                               "extrapolated_P_at_production_amplitude": Pb * (G.amp_eig(defn, w) / G.AMP_LIN[0]) ** 2,
                               "production_amplitude": G.amp_eig(defn, w)}
            l1_ok &= ok
    # NORM vs SI dimensionless frequency (information)
    for cid in G.case_table("norm_main", defn):
        cs = cid.replace("norm_", "si_", 1)
        a_, b_ = get(cid), get(cs)
        if a_ and b_ and a_.get("metrics", {}).get("omega_meas_over_wce") and b_.get("metrics", {}).get("omega_meas_over_wce"):
            x, y = a_["metrics"]["omega_meas_over_wce"], b_["metrics"]["omega_meas_over_wce"]
            summ["norm_vs_si"][cid[5:]] = abs(x / y - 1.0)
    # np 1 vs np 4 (information)
    for name, r in runs.items():
        if name.endswith("_np4"):
            o = runs.get(name[:-4] + "_np1")
            if o and r.get("metrics", {}).get("omega_meas") and o.get("metrics", {}).get("omega_meas"):
                summ["np_comparison"][name[:-4]] = abs(r["metrics"]["omega_meas"] / o["metrics"]["omega_meas"] - 1.0)
    # predecessor gating (AGENTS.md: a test whose predecessor is not PASS is SKIPPED / NOT QUALIFIED)
    pred = json.load(open(a.predecessors)) if a.predecessors and os.path.exists(a.predecessors) else {}
    summ["predecessors"] = pred
    # the FO control validates the oracle/driver chain on the pre-existing full-orbit path; if it is not PASS the
    # GC results cannot be interpreted (README section 9): measured status ERROR
    ctrl_ok = all(r["status"] == "PASS" for n, r in runs.items() if n.rsplit("_np", 1)[0] in ctrl)
    ran_ctrl = any(n.rsplit("_np", 1)[0] in ctrl for n in runs)
    if counts.get("ERROR", 0) or (ran_ctrl and not ctrl_ok) or foreign:
        measured = "ERROR"
    elif counts.get("FAIL", 0) or not l1_ok:
        measured = "FAIL"
    elif counts.get("SKIPPED", 0) or not counts:
        measured = "SKIPPED"
    else:
        measured = "PASS"
    summ["fo_control_all_pass"] = bool(ran_ctrl and ctrl_ok)
    summ["measured_status"] = measured
    if defn in G.V3_LIKE:
        # README 14.13 (user decision 2026-11-28): gate = every acceptance or FO-control run whose solves all
        # converged; a run stopped by the ResidualPolicy Error exit is ERROR ("not decidable without a Phase-3
        # preconditioner") and excluded; minimum coverage: every |Omega_e| dt <= 1 acceptance run and at least
        # one FO control in the gate.  The v2-style status above is kept as "all_runs_status" (information).
        summ["all_runs_status"] = measured
        excl, members, other_err = [], [], []
        for name, r in sorted(runs.items()):
            cid = name.rsplit("_np", 1)[0]
            if cid in supp:
                continue
            st = r.get("nonconvergence_stop")
            if r["status"] == "ERROR" and st is not None:
                excl.append({"run": name, "step": st.get("step"), "iSolve": st.get("iSolve"), "true_residual_at_stop": st.get("true_residual_at_stop"),
                             "message": st.get("message"), "class": r.get("error_class")})
            else:
                members.append(name)
                if r["status"] != "PASS":
                    other_err.append([name, r["status"], r.get("first_failing_criterion")])
        exset = set(e["run"] for e in excl)
        req = [n for n in runs if n.rsplit("_np", 1)[0] not in supp and n.rsplit("_np", 1)[0] not in ctrl and
               G.parse_case_id(n.rsplit("_np", 1)[0])["wcdt"] <= 1.0]
        declared_req = [c for c in G.case_table("all", defn) if c not in supp and c not in ctrl and G.parse_case_id(c)["wcdt"] <= 1.0]
        missing_req = sorted(set(declared_req) - set(n.rsplit("_np", 1)[0] for n in runs))
        cov_excluded = sorted(n for n in req if n in exset)
        fo_in_gate = [n for n in members if n.rsplit("_np", 1)[0] in ctrl]
        # L1 pairs: a pair with an excluded run is excluded with it; otherwise its status is part of the gate
        l1_gate = {}
        for key, v in (summ["L1"].items() if defn == "v3" else []):   # v3b runs no linearity pairs
            unit, _, _, w = key.split("_")
            pair = [G.case_id(unit, 100.0, 0.3, float(w[1:]), amp=x) + "_np1" for x in G.AMP_LIN]
            l1_gate[key] = "EXCLUDED" if any(p in exset for p in pair) else v["status"]
        cov_ok = not cov_excluded and not missing_req and (len(fo_in_gate) >= 1 if defn == "v3" else True)
        mst = [x[1] for x in other_err]
        l1v = list(l1_gate.values())
        if not cov_ok or foreign or "ERROR" in mst or any(v_ in ("ERROR", "SKIPPED") for v_ in l1v) and "SKIPPED" not in mst:
            gate = "ERROR"
        elif "SKIPPED" in mst:
            gate = "SKIPPED"
        elif "FAIL" in mst or "FAIL" in l1v:
            gate = "FAIL"
        else:
            gate = "PASS"
        summ["gate_v3"] = {"rule": "README 14.13", "members": members, "excluded_nonconverged": excl,
                           "non_pass_members": other_err, "L1_in_gate": l1_gate,
                           "minimum_coverage": {"ok": cov_ok, "required_le_w1_excluded": cov_excluded,
                                                "required_le_w1_missing": missing_req, "fo_controls_in_gate": fo_in_gate}}
        measured = gate
        summ["measured_status"] = gate
    gate_ok = bool(pred) and all(v == "PASS" for v in pred.values())
    summ["formal_status"] = measured if gate_ok else "SKIPPED / NOT QUALIFIED (predecessor gate not PASS: %s)" % (pred or "not recorded")
    if defn == "v3b":
        # README 14.12: the secondary BlockJacobiMass configuration is reported, never gated
        summ["gated"] = False
        summ["reported_status_not_gated"] = measured
        summ["measured_status"] = "NOT GATED (v3b secondary; reported status: %s)" % measured
        summ["formal_status"] = "NOT GATED (v3b secondary, README 14.12)"
        summ["note"] = "v3b runs only the declared NORM subset; L1, the FO control and the supplementary set are not part of v3b"
    json.dump(summ, open(a.out, "w"), indent=1)
    print("GCV-06 summary:", counts, "L1:", {k: v["status"] for k, v in summ["L1"].items()}, "measured:", measured)
    return 0


if __name__ == "__main__":
    sys.exit(main())
