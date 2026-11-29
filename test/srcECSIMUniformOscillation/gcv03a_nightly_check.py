#!/usr/bin/python3 -I
"""GCV-03a (provisional): nightly result of the registered test test/ecsim-uniform-oscillation.

Specification: README.md (same directory), sections 7 and 9 (frozen criteria A1-A7, status semantics)
and 13 (nightly registration).  This script applies no criterion of its own: it reads the result.json
written per run by oracle/gcv03a_check.py (through 'run_gcv03a.sh check') and

  * writes <rundir>/summary.json (status per run, first failing criterion, A1-A7 values);
  * prints nothing when every expected run (default: norm and si, np 1 and 4) has status PASS, and
    otherwise one line per run that is not PASS (FAIL, ERROR, SKIPPED or a missing/unreadable
    result.json) with its failing criteria, their values and thresholds, and its errors.

An empty output is written only when all expected runs PASS; a missing result is never PASS.
Exit code 0 when the evaluation was made (whatever the status), 1 on an internal error.

Usage:  gcv03a_nightly_check.py --runs <dir with <mode>_np<N>/> --summary <summary.json>
                                [--modes norm,si] [--nps 1,4]
Standard library only (numpy is needed by the oracle, not here).
"""
import argparse
import json
import math
import os
import sys

TEST_ID = "GCV-03a"
CRITERIA = ("A1", "A2", "A3", "A4", "A5", "A6", "A7")


def fmt(v):
    if isinstance(v, float):
        return "%.3e" % v if math.isfinite(v) else str(v)
    return json.dumps(v, sort_keys=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--modes", default="norm,si")
    ap.add_argument("--nps", default="1,4")
    a = ap.parse_args()

    lines, runs = [], {}
    for mode in [m for m in a.modes.split(",") if m]:
        for np_ in [n for n in a.nps.split(",") if n]:
            label = "%s_np%s" % (mode, np_)
            path = os.path.join(a.runs, label, "result.json")
            try:
                with open(path) as f:
                    r = json.load(f)
            except (OSError, ValueError) as e:
                runs[label] = {"status": "ERROR", "reason": "result.json missing or unreadable: %s" % e}
                lines.append("%s %s: ERROR: %s missing or unreadable (%s)" % (TEST_ID, label, path, e))
                continue
            st = r.get("status")
            crit = r.get("criteria", {})
            runs[label] = {"status": st, "first_failing_criterion": r.get("first_failing_criterion"),
                           "failing_criteria": r.get("failing_criteria"),
                           "criteria": {k: {"value": crit[k].get("value"), "threshold": crit[k].get("threshold"),
                                            "pass": crit[k].get("pass")} for k in CRITERIA if k in crit},
                           "first_step_exceeding": r.get("info", {}).get("first_step_exceeding"),
                           "errors": r.get("errors", r.get("reason"))}
            if st == "PASS":
                continue
            bad = ["%s=%s (threshold %s)" % (k, fmt(crit[k].get("value")), fmt(crit[k].get("threshold")))
                   for k in CRITERIA if k in crit and not crit[k].get("pass")]
            msg = "%s %s: %s" % (TEST_ID, label, st)
            if r.get("first_failing_criterion"):
                msg += " first_failing=%s" % r["first_failing_criterion"]
            if bad:
                msg += "; " + "; ".join(bad)
            first = r.get("info", {}).get("first_step_exceeding")
            if first and any(v is not None for v in first.values()):
                msg += "; first step exceeding: %s" % fmt(first)
            err = r.get("errors") or r.get("reason")
            if err:
                msg += "; errors: %s" % fmt(err)
            lines.append(msg)

    counts = {}
    for v in runs.values():
        counts[v["status"]] = counts.get(v["status"], 0) + 1
    sts = [v["status"] for v in runs.values()]
    if sts and all(s == "PASS" for s in sts):
        overall = "PASS"
    elif not sts or any(s not in ("PASS", "FAIL", "SKIPPED") for s in sts):
        overall = "ERROR"          # ERROR, a missing result or an unknown status
    elif "FAIL" in sts:
        overall = "FAIL"
    else:
        overall = "SKIPPED"        # never PASS: a required dependency was unavailable
    summary = {"test": "GCV-03a (provisional)", "registered_as": "test/ecsim-uniform-oscillation",
               "runs_dir": os.path.abspath(a.runs), "counts": counts, "runs": runs, "status": overall}
    try:
        with open(a.summary, "w") as f:
            json.dump(summary, f, indent=1)
    except OSError as e:
        lines.append("%s ERROR: cannot write %s (%s)" % (TEST_ID, a.summary, e))
    for line in lines:
        print(" ".join(line.split()))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as e:  # an internal error must never produce an empty (PASS) nightly result
        print("%s ERROR: gcv03a_nightly_check.py internal error: %s: %s" % (TEST_ID, type(e).__name__, e))
        sys.exit(1)
