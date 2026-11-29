#!/usr/bin/env python3
"""GCV-01 (provisional label): evaluation of the run-time guard cases and the nightly result file.

Specification: test/srcGCMagnetizationCurrent/README.md, sections 17 (guard cases G1/G2) and 18 (nightly).
This script does not evaluate the magnetization current: that is gcv01_oracle.py (frozen criteria A0-A6,
README section 12), whose result.json/summary.json files are only read here.  Standard library only.

Sub-commands

  guard --dir <cfg>/guard --out <cfg>/guard/result.json
      G1 (negative): the NORM executable run with -no-gc-override and AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM
          removed from the environment must stop: nonzero exit status AND the text of the production guard
          (GUARD_TEXT) in its stdout/stderr.
            PASS  both hold;  FAIL  exit status 0 (the run was not blocked);
            ERROR nonzero exit without the guard text (stopped for another reason), or missing files.
      G2 (positive): the same executable with -no-gc-override and AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1 must run:
          exit status 0, the driver's acknowledgement of -no-gc-override (ACK_TEXT), the guard's warning of an
          allowed experimental run (WARN_TEXT), and gcv01_oracle.py evaluate status PASS (the frozen A0-A6 of
          all four cases, unchanged).
            ERROR nonzero exit, oracle ERROR, missing files, or ACK_TEXT missing (option not honoured);
            FAIL  oracle FAIL, or WARN_TEXT missing (the allowed run did not pass through the guard);
            PASS  otherwise.
      Overall: PASS if G1 and G2 PASS; ERROR if either is ERROR; FAIL otherwise.

  nightly-diff --root <run dir> --label <label> [--builds norm,si,norm-moments,si-moments] [--guard-build norm]
      Prints nothing when every configuration of <root>/summary.json (written by 'gcv01_oracle.py summary')
      is PASS (np1, np4 and the cross-np comparison) and the guard result is PASS; otherwise one line per
      problem with the failing criteria and their values.  A missing file is a problem (never PASS).
      Exit code 0 when the evaluation was made (whatever the status), 1 on an internal error.
"""

import argparse
import glob
import json
import os
import sys

TEST_ID = "GCV-01"

# Text of the production guard (src/pic/pic_field_solver_ecsim.cpp, CheckGuidingCenterCouplingAllowed):
# the exit() message of a blocked run, and the warning of an explicitly allowed run.
GUARD_TEXT = "guiding-centre species with ECSIM are blocked"
WARN_TEXT = "EXPERIMENTAL guiding-centre + ECSIM coupling explicitly allowed"
# Text printed by the GCV-01 driver (main.cpp) when -no-gc-override is given.
ACK_TEXT = "GCV-01: -no-gc-override: the driver does not set ECSIM::AllowExperimentalGuidingCenterCoupling"

EXPECTED_NP = ("np1", "np4")


def _read_text(path):
    with open(path, errors="replace") as f:
        return f.read()


def _read_json(path):
    with open(path) as f:
        return json.load(f)


def _exit_code(manifest):
    return int(str(manifest["exit_code"]).strip())


def guard_negative(d):
    """G1: blocked run."""
    res = {"case": "G1_negative", "dir": d, "status": None, "criteria": {}, "info": {}}
    try:
        man = _read_json(os.path.join(d, "run_manifest.json"))
        rc = _exit_code(man)
        out = _read_text(os.path.join(d, "stdout.txt")) + _read_text(os.path.join(d, "stderr.txt"))
    except (OSError, ValueError, KeyError) as e:
        res["status"] = "ERROR"
        res["error"] = "%s: %s" % (type(e).__name__, e)
        return res
    has_text = GUARD_TEXT in out
    res["criteria"]["G1a_nonzero_exit"] = {"value": rc, "pass": rc != 0}
    res["criteria"]["G1b_guard_text"] = {"value": GUARD_TEXT, "found": has_text, "pass": has_text}
    res["info"]["command"] = man.get("command")
    res["info"]["environment"] = man.get("environment")
    # information only: the guard is the first statement of UpdateJMassMatrix(), so no case can have been
    # dumped (DumpNodes/WriteMeta follow the first UpdateJMassMatrix call)
    res["info"]["node_dump_files_written"] = sorted(os.path.basename(p) for p in glob.glob(os.path.join(d, "*.rank*.dat")))
    res["info"]["meta_files_written"] = sorted(os.path.basename(p) for p in glob.glob(os.path.join(d, "*.meta.json")))
    res["info"]["guard_exit_lines"] = [l.strip() for l in out.splitlines() if GUARD_TEXT in l][:4]
    if rc == 0:
        res["status"] = "FAIL"
        res["reason"] = "the run was not blocked (exit status 0)"
    elif not has_text:
        res["status"] = "ERROR"
        res["reason"] = "nonzero exit status %d without the guard text: the run stopped for another reason" % rc
    else:
        res["status"] = "PASS"
    return res


def guard_positive(d):
    """G2: allowed through the environment variable."""
    res = {"case": "G2_positive", "dir": d, "status": None, "criteria": {}, "info": {}}
    try:
        man = _read_json(os.path.join(d, "run_manifest.json"))
        rc = _exit_code(man)
        out = _read_text(os.path.join(d, "stdout.txt")) + _read_text(os.path.join(d, "stderr.txt"))
        orc = _read_json(os.path.join(d, "result.json"))
    except (OSError, ValueError, KeyError) as e:
        res["status"] = "ERROR"
        res["error"] = "%s: %s" % (type(e).__name__, e)
        return res
    ack, warn = ACK_TEXT in out, WARN_TEXT in out
    ost = orc.get("status")
    res["criteria"]["G2a_zero_exit"] = {"value": rc, "pass": rc == 0}
    res["criteria"]["G2b_option_acknowledged"] = {"value": ACK_TEXT, "found": ack, "pass": ack}
    res["criteria"]["G2c_guard_warning"] = {"value": WARN_TEXT, "found": warn, "pass": warn}
    res["criteria"]["G2d_oracle_A0_A6"] = {"value": ost,
                                           "cases": {c: v.get("status") for c, v in orc.get("cases", {}).items()},
                                           "pass": ost == "PASS"}
    res["info"]["command"] = man.get("command")
    res["info"]["environment"] = man.get("environment")
    if orc.get("error"):
        res["info"]["oracle_error"] = orc["error"]
    if rc != 0:
        res["status"], res["reason"] = "ERROR", "exit status %d" % rc
    elif ost == "ERROR" or ost is None:
        res["status"], res["reason"] = "ERROR", "oracle status %s: %s" % (ost, orc.get("error"))
    elif not ack:
        res["status"], res["reason"] = "ERROR", "the driver did not acknowledge -no-gc-override"
    elif ost != "PASS":
        res["status"], res["reason"] = "FAIL", "oracle status %s" % ost
    elif not warn:
        res["status"], res["reason"] = "FAIL", "no guard warning: the allowed run did not pass through the guard"
    else:
        res["status"] = "PASS"
    return res


def cmd_guard(args):
    g1 = guard_negative(os.path.join(args.dir, "negative_np1"))
    g2 = guard_positive(os.path.join(args.dir, "positive_np1"))
    sts = (g1["status"], g2["status"])
    status = "PASS" if sts == ("PASS", "PASS") else ("ERROR" if "ERROR" in sts else "FAIL")
    res = {"test": TEST_ID, "part": "run-time guard cases (README section 17)", "status": status,
           "G1": g1, "G2": g2}
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s guard %s -> %s (G1 %s, G2 %s)" % (TEST_ID, args.dir, status, g1["status"], g2["status"]))
    return 0


def _run_problems(cfg_dir, npname):
    """Lines describing the failing criteria of one run (np<P>/result.json of gcv01_oracle.py evaluate)."""
    lines = []
    try:
        r = _read_json(os.path.join(cfg_dir, npname, "result.json"))
    except (OSError, ValueError) as e:
        return ["%s: result.json missing or unreadable (%s)" % (npname, e)]
    if r.get("status") == "PASS":
        return lines
    if r.get("error"):
        lines.append("%s: %s: %s" % (npname, r.get("status"), r["error"]))
    for case, c in sorted(r.get("cases", {}).items()):
        if c.get("status") == "PASS":
            continue
        bad = ["%s=%.3e (threshold %.3e)" % (k, v["value"], v["threshold"])
               if isinstance(v.get("value"), (int, float)) and isinstance(v.get("threshold"), (int, float))
               else "%s=%s" % (k, v.get("value"))
               for k, v in sorted(c.get("criteria", {}).items()) if not v.get("pass")]
        m = c.get("metrics", {})
        ratio = ""
        if m.get("ratio_interior_min") is not None:
            ratio = " ratio_interior=[%.6g,%.6g]" % (m["ratio_interior_min"], m["ratio_interior_max"])
        lines.append("%s %s: %s:%s %s" % (npname, case, c.get("status"), ratio, "; ".join(bad)))
    if not lines:
        lines.append("%s: status %s" % (npname, r.get("status")))
    return lines


def _cross_problems(cfg_dir):
    try:
        x = _read_json(os.path.join(cfg_dir, "cross_np.json"))
    except (OSError, ValueError) as e:
        return ["cross_np.json missing or unreadable (%s)" % e]
    if x.get("status") == "PASS":
        return []
    lines = ["cross_np: %s %s" % (x.get("status"), x.get("error", ""))]
    for case, c in sorted(x.get("cases", {}).items()):
        if c.get("status") != "PASS":
            s = "cross_np %s: max_abs_dJ=%.3e (J_floor %.3e)" % (case, c["max_abs_dJ"], c["J_floor"])
            if "max_abs_dM" in c:
                s += " max_abs_dM=%.3e (M_floor %.3e)" % (c["max_abs_dM"], c["M_floor"])
            lines.append(s)
    return lines


def cmd_nightly_diff(args):
    out = []
    builds = [b for b in args.builds.split(",") if b]
    summ_path = os.path.join(args.root, "summary.json")
    try:
        summ = _read_json(summ_path)
        cfgs = summ.get("configurations", {})
    except (OSError, ValueError) as e:
        out.append("%s ERROR: %s missing or unreadable (%s)" % (TEST_ID, summ_path, e))
        cfgs = None
    if cfgs is not None:
        for b in builds:
            name = "%s_%s" % (args.label, b)
            e = cfgs.get(name)
            cfg_dir = os.path.join(args.cfg_root or args.root, name)
            if e is None:
                out.append("%s %s: ERROR: configuration missing from summary.json" % (TEST_ID, name))
                continue
            runs = sorted(e.get("runs", {}))
            if e.get("status") == "PASS" and tuple(runs) == EXPECTED_NP:
                continue
            head = "%s %s: %s" % (TEST_ID, name, e.get("status"))
            cs = e.get("config_status", {})
            if cs.get("status") not in (None, "COMPLETE"):
                head += " (config_status %s: %s)" % (cs.get("status"), cs.get("message"))
            if tuple(runs) != EXPECTED_NP:
                head += " (runs present: %s, expected %s)" % (",".join(runs) or "none", ",".join(EXPECTED_NP))
            out.append(head)
            for npname in EXPECTED_NP:
                out.extend("%s %s %s" % (TEST_ID, name, l) for l in _run_problems(cfg_dir, npname))
            out.extend("%s %s %s" % (TEST_ID, name, l) for l in _cross_problems(cfg_dir))
        extra = sorted(set(cfgs) - set("%s_%s" % (args.label, b) for b in builds))
        if extra:
            out.append("%s ERROR: unexpected configurations in summary.json: %s" % (TEST_ID, ", ".join(extra)))
    if args.guard_build:
        gpath = os.path.join(args.cfg_root or args.root, "%s_%s" % (args.label, args.guard_build), "guard", "result.json")
        try:
            g = _read_json(gpath)
            if g.get("status") != "PASS":
                out.append("%s guard: %s" % (TEST_ID, g.get("status")))
                for key in ("G1", "G2"):
                    c = g.get(key, {})
                    if c.get("status") != "PASS":
                        bad = ["%s=%s" % (k, v.get("value")) for k, v in sorted(c.get("criteria", {}).items())
                               if not v.get("pass")]
                        out.append("%s guard %s: %s: %s %s %s" % (TEST_ID, key, c.get("status"), c.get("reason", ""),
                                                                  c.get("error", ""), "; ".join(bad)))
        except (OSError, ValueError) as e:
            out.append("%s guard ERROR: %s missing or unreadable (%s)" % (TEST_ID, gpath, e))
    for line in out:
        print(" ".join(line.split()))
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    g = sub.add_parser("guard")
    g.add_argument("--dir", required=True)
    g.add_argument("--out", required=True)
    n = sub.add_parser("nightly-diff")
    n.add_argument("--root", required=True, help="directory with summary.json")
    n.add_argument("--cfg-root", default=None, help="directory with the <label>_<build> configurations (default --root)")
    n.add_argument("--label", required=True)
    n.add_argument("--builds", default="norm,si,norm-moments,si-moments")
    n.add_argument("--guard-build", default="norm", help="configuration holding guard/result.json ('' = no guard)")
    args = p.parse_args()
    if args.cmd == "guard":
        return cmd_guard(args)
    if args.cmd == "nightly-diff":
        return cmd_nightly_diff(args)
    p.print_help()
    return 2


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as e:  # an internal error must never produce an empty (PASS) nightly result
        print("%s ERROR: gcv01_checks.py internal error: %s: %s" % (TEST_ID, type(e).__name__, e))
        sys.exit(1)
