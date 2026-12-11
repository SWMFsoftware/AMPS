#!/usr/bin/env python3
"""Run the linked four-rank compact experiments in new directories.

The Table mode runs and scores the compact slab as two separate make stages.
The development mode also runs the signed interface pair and checks archived
state identity before a replay. Both modes require a solver receipt showing
which inverse GMRES applied.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

ARMS = ("archived", "identity", "volume", "vacuum-diagonal", "scalar-jacobi", "point-jacobi")
CASES = (("compact-slab", "weak", 2), ("compact-interface", "plus", 2),
         ("compact-interface", "minus", -2))


def records(path):
    rows = [v for v in (path/"fw-amr.jsonl").read_bytes().splitlines(keepends=True)
            if v.startswith(b"FW_AMR ")]
    if [json.loads(v[7:])["step"] for v in rows] != list(range(5)):
        raise ValueError("incomplete or duplicate wave records")
    return b"".join(rows)


def applied_preconditioner(run, arm, exit_status):
    if exit_status:
        raise ValueError(f"linked executable exited with status {exit_status}")
    lines = (run/"run.log").read_text().splitlines()
    rows = [dict(token.split("=", 1) for token in line.split()[1:])
            for line in lines if line.startswith("FW_NODAL_PC ")]
    if [int(r["step"]) for r in rows] != [1, 2, 3, 4] or any(
            r["arm"] != arm or (arm != "archived" and
            not (0 < int(r["candidate_calls"]) == int(r["columns"]))) for r in rows):
        raise ValueError("unexpected applied preconditioner receipt")
    return rows


def check_compact(base, arm, binary_sha256, method_input, scorer, env):
    """Bind scores to the binary, selected input, and four live solves."""
    receipt_path = base/"receipt.json"
    score_path = base/"weak-score.json"
    try:
        receipt = json.loads(receipt_path.read_text())
        run = base/"weak"
        if (receipt["binary_sha256"] != binary_sha256 or
                receipt["method_sha256"] != hashlib.sha256(method_input).hexdigest() or
                (run/"method.in").read_bytes() != method_input or
                set(receipt["runs"]) != {"weak"}):
            raise ValueError("compact receipt does not match the selected input or executable")
        result = receipt["runs"]["weak"]
        result["solves"] = applied_preconditioner(run, arm, result["exit"])
        with score_path.open("w") as out:
            code = subprocess.run([sys.executable, str(scorer), str(run),
                                   "--nightly-method", "composite-nodal"],
                                  env=env, stdout=out).returncode
        verdict = json.loads(score_path.read_text())
        result["status"] = verdict["status"]
        receipt_path.write_text(json.dumps(receipt, indent=2)+"\n")
    except (OSError, KeyError, ValueError) as error:
        if base.is_dir():
            score_path.write_text(json.dumps(dict(status="ERROR", detail=str(error)), indent=2)+"\n")
        print(f"{arm}: ERROR: {error}", file=sys.stderr)
        return False
    print(f"{arm}: {result['status']} ({score_path})")
    return code == 0 and result["status"] == "PASS"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--weak-reference", type=Path)
    parser.add_argument("--interface-reference", type=Path)
    parser.add_argument("--compact-stage", choices=("run", "check"),
                        help="Table stage for the four-step compact slab")
    parser.add_argument("--launcher", default="mpirun -np 4",
                        help="MPI launch command for four ranks")
    parser.add_argument("--arms", nargs="+", choices=ARMS)
    args = parser.parse_args()
    if not args.compact_stage and (args.weak_reference is None or args.interface_reference is None):
        parser.error("the development suite requires both archive references")
    arms = args.arms or (ARMS[1:] if args.compact_stage else ARMS)
    if len(set(arms)) != len(arms):
        parser.error("--arms values must be distinct")
    launcher = shlex.split(args.launcher)
    binary = args.binary.resolve()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    driver_dir = Path(__file__).resolve().parent
    scorer = driver_dir/"oracle/score_amr_decision.py"
    input_dir = driver_dir.parents[1]/"input/test/ecsim-method"
    binary_sha256 = hashlib.sha256(binary.read_bytes()).hexdigest()
    args.output.mkdir(exist_ok=True, parents=True)
    failed = False
    for arm in arms:
        method_file = input_dir/f"composite-nodal-{arm}.in"
        method_input = method_file.read_bytes()
        base = args.output/arm
        if args.compact_stage == "check":
            failed |= not check_compact(base, arm, binary_sha256, method_input, scorer, env)
            continue
        base.mkdir(exist_ok=False)
        receipt = {
            "binary_sha256": binary_sha256,
            "method_file": method_file.name,
            "method_sha256": hashlib.sha256(method_input).hexdigest(),
            "runs": {},
        }
        for geometry, side, sign in (CASES[:1] if args.compact_stage else CASES):
            run = base/side
            (run/"PT/plots").mkdir(parents=True)
            (run/"method.in").write_bytes(method_input)
            command = [*launcher, str(binary), "--analytic-fast-wave-amr", "method.in",
                       geometry, "mixed", "128", str(sign), "4", "1200"]
            start = time.monotonic()
            with (run/"run.log").open("w") as log:
                proc = subprocess.run(command, cwd=run, env=env, stdout=log, stderr=subprocess.STDOUT)
            result = dict(command=command, exit=proc.returncode, elapsed_s=time.monotonic()-start)
            receipt["runs"][side] = result
            if args.compact_stage:
                failed |= proc.returncode != 0
                (base/"receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")
                continue
            try:
                result["solves"] = applied_preconditioner(run, arm, result["exit"])
                if arm == "archived":
                    ref = args.weak_reference if side == "weak" else args.interface_reference/side
                    a, b = records(run), records(ref)
                    result["records_sha256"] = hashlib.sha256(a).hexdigest()
                    result["archive_sha256"] = hashlib.sha256(b).hexdigest()
                    if a != b:
                        raise ValueError("dump-enabled baseline differs from archive")
                    for step in (1,4):
                        snapshots = list(run.glob(f"nodal-pc-step{step}-*.f64"))
                        if len(snapshots) != 5:
                            raise ValueError("missing state or owner records")
                        result.setdefault("snapshots", {}).update(
                            (p.name, hashlib.sha256(p.read_bytes()).hexdigest()) for p in snapshots)
                result["status"] = "PASS"
            except (OSError, KeyError, ValueError) as error:
                result.update(status="ERROR", detail=str(error))
                failed = True
            (base/"receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")
        if args.compact_stage:
            continue
        for name, where, flag in (("weak", base/"weak", "--nightly-method"),
                                  ("interface", base, "--nightly-interface")):
            with (base/f"{name}-score.json").open("w") as out:
                ret = subprocess.run([sys.executable, str(scorer), str(where), flag, "composite-nodal"],
                                     env=env, stdout=out)
            failed |= bool(ret.returncode)
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
