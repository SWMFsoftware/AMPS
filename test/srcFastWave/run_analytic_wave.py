#!/usr/bin/env python3
"""Run and archive the cold fast-wave verification matrix through AMPS."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import itertools
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys

METHODS = ("native", "edge-face", "composite-nodal")
SCORER = Path(__file__).resolve().parent / "oracle" / "score_analytic_wave.py"
ORACLE_HASHES = {
    "fw_bloch.py": "b34bbe930c680f9f1bd36f22dde0213e32f2b3b439226d8705b9554488307563",
    "fw_nonlinear.py": "18ab58c889761919b51be5e2d7566f985a58d192e822da1c852283f45d4f0ede",
}


def case_grid(stage):
    if stage == "smoke":
        for method, ranks, blocks, sign in itertools.product(METHODS, (1, 4), (2, 8), (0, 2, -2)):
            yield method, ranks, blocks, 128, sign, 8, 2, 0, 0
    elif stage == "support-smoke":
        for method, (sign,sites,tight) in itertools.product(METHODS, ((1,2,0),(2,4,0),(2,2,1))):
            yield method, 4, 2, 512, sign, 8, sites, tight, 0
    elif stage == "coarse-history":
        for method, sign in itertools.product(METHODS, (2,-2)):
            yield method, 4, 2, 128, sign, 512, 2, 0, 0
    elif stage == "launch-fault":
        for method in METHODS:
            yield method, 1, 2, 128, 2, 1, 2, 0, 1
    elif stage == "sizing":
        for method in METHODS:
            yield method, 4, 8, 512, 2, 8, 2, 0, 0
    elif stage == "calibration":
        for method, sign in itertools.product(METHODS, (2, -2, 1, -1)):
            yield method, 4, 8, 512, sign, 2048, 2, 0, 0
    elif stage == "refinement":
        for method, (blocks, per), sign in itertools.product(
                METHODS, ((2,512),(4,512),(8,256),(8,128)), (2,-2)):
            yield method, 4, blocks, per, sign, 4*per, 2, 0, 0
    elif stage == "sensitivity":
        for method, (ranks, blocks, sites, tight), sign in itertools.product(
                METHODS, ((4,8,4,0), (4,8,2,1), (1,4,2,0)), (2,-2)):
            yield method, ranks, blocks, 512, sign, 2048, sites, tight, 0


def case_name(case):
    method, ranks, blocks, per, sign, steps, sites, tight, fault = case
    return f"{method}-r{ranks}-b{blocks}-p{per}-a{sign:+d}-s{steps}-g{sites}-t{tight}-f{fault}"


def run_case(args, case):
    method, ranks, blocks, per, sign, steps, sites, tight, fault = case
    run = args.output / case_name(case)
    (run / "PT" / "plots").mkdir(parents=True)
    (run / "method.in").write_text(
        f"#begin ecsim_method: full_orbit\n  method = {method}\n#end ecsim_method\n")
    launch = ["/usr/bin/time", "-v", "mpiexec", "-n", str(ranks), str(args.exe),
              "--analytic-fast-wave", "method.in",
              *map(str, (blocks, per, sign, steps, sites, tight, fault))]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    manifest = {"command": launch, "case": case, "binary_sha256": args.sha256,
                "scorer_sha256": args.scorer_sha256, "threads": 1}
    (run / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    try:
        with (run / "run.log").open("w") as stdout, (run / "run.stderr").open("w") as stderr:
            status = subprocess.run(launch, cwd=run, env=env, stdout=stdout, stderr=stderr,
                                    timeout=args.timeout).returncode
    except subprocess.TimeoutExpired:
        status = -1
    note = {"case": run.name, "exit": status, "status": "ERROR"}
    if fault and status > 0:
        result = subprocess.run([sys.executable, "-B", str(args.scorer), "--launch-only", str(run / "run.log")],
                                env=env, capture_output=True, text=True, check=False)
        (run / "score.json").write_text(result.stdout)
        (run / "score.stderr").write_text(result.stderr)
        messages = (run/"run.log").read_text() + (run/"run.stderr").read_text()
        if result.returncode == 0 and "startup Gauss closure exceeds" in messages:
            note["status"] = "PASS"
    elif status == 0:
        result = subprocess.run([sys.executable, "-B", str(args.scorer), str(run / "run.log")],
                                env=env, capture_output=True, text=True, check=False)
        (run / "score.json").write_text(result.stdout)
        (run / "score.stderr").write_text(result.stderr)
        if result.returncode in (0, 1):
            rec = json.loads(result.stdout)
            receipt = rec["run"]
            requested = {"method":method, "ranks":ranks, "h":2/blocks, "per":per, "steps":steps,
                         "sites":sites**3, "amplitude":sign*1.25e-5,
                         "target":4.5e-14 if tight else 4.5e-13, "fault_ex":fault}
            if any(receipt.get(key)!=value for key,value in requested.items()):
                note["detail"] = "effective run receipt differs from request"
                print(json.dumps(note), flush=True)
                return note
            checks = ("startup_fields_pass", "startup_charge_pass", "residual_pass")
            if fault:
                # Require the planted fault to reach the linked reader.
                # Its intended effect is the missing longitudinal field.
                note["status"] = "FAIL"
            else:
                note["status"] = "PASS" if result.returncode == 0 else "FAIL"
                for key in (*checks, "complex_history_error", "max_residual", "max_wave_defect", "max_iterations"):
                    if key in rec:
                        note[key] = rec[key]
    print(json.dumps(note), flush=True)
    return note


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--stage", choices=("smoke","launch-fault","support-smoke","coarse-history","sizing","calibration","refinement","sensitivity"), required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout", type=int, default=7200)
    parser.add_argument("--method", choices=METHODS)
    parser.add_argument("--blocks", type=int, choices=(2,4,8))
    args = parser.parse_args()
    args.exe = args.exe.resolve(strict=True)
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    args.sha256 = hashlib.sha256(args.exe.read_bytes()).hexdigest()
    snapshot = args.output / "oracle"
    snapshot.mkdir()
    for name, expected in ORACLE_HASHES.items():
        source = SCORER.with_name(name)
        if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
            parser.error("reviewed oracle hash changed for "+name)
        shutil.copy2(source, snapshot / name)
    shutil.copy2(SCORER, snapshot / SCORER.name)
    args.scorer = snapshot / SCORER.name
    args.scorer_sha256 = hashlib.sha256(args.scorer.read_bytes()).hexdigest()
    cases = [c for c in case_grid(args.stage)
             if (args.method is None or c[0]==args.method)
             and (args.blocks is None or c[2]==args.blocks)]
    if not cases:
        parser.error("selection has no cases")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(lambda c: run_case(args,c), cases))
    summary = {"stage": args.stage, "cases": results}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return 0 if all(record["status"]=="PASS" for record in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
