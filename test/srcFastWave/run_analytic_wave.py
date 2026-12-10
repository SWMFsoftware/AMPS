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


def case_grid(stage, methods=METHODS):
    if stage == "smoke":
        for method, ranks, blocks, sign in itertools.product(methods, (1, 4), (2, 8), (0, 2, -2)):
            yield method, ranks, blocks, 128, sign, 8, 2, 0, 0
    elif stage == "support-smoke":
        for method, (sign,sites,tight) in itertools.product(methods, ((1,2,0),(2,4,0),(2,2,1))):
            yield method, 4, 2, 512, sign, 8, sites, tight, 0
    elif stage == "coarse-history":
        for method, sign in itertools.product(methods, (2,-2)):
            yield method, 4, 2, 128, sign, 512, 2, 0, 0
    elif stage == "launch-fault":
        for method in methods:
            yield method, 1, 2, 128, 2, 1, 2, 0, 1
    elif stage == "sizing":
        for method in methods:
            yield method, 4, 8, 512, 2, 8, 2, 0, 0
    elif stage == "calibration":
        for method, sign in itertools.product(methods, (2, -2, 1, -1)):
            yield method, 4, 8, 512, sign, 2048, 2, 0, 0
    elif stage == "refinement":
        for method, (blocks, per), sign in itertools.product(
                methods, ((2,512),(4,512),(8,256),(8,128)), (2,-2)):
            yield method, 4, blocks, per, sign, 4*per, 2, 0, 0
    elif stage == "sensitivity":
        for method, (ranks, blocks, sites, tight), sign in itertools.product(
                methods, ((4,8,4,0), (4,8,2,1), (1,4,2,0)), (2,-2)):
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



def run_amr(args, parser):
    """Archive one AMR case with the existing runner's timeout semantics."""
    geometry, mesh = args.amr_geometry,args.amr_mesh
    if not all((mesh,args.method,args.steps,args.per)):
        parser.error("AMR requires --amr-mesh, --method, --steps and --per")
    if args.reference and (args.method!="composite-nodal" or not args.amplitude):
        parser.error("the AMR reference needs a nonzero composite-nodal launch")
    if args.ranks<1 or args.steps<1 or args.solve_budget<1 or args.timeout<1:
        parser.error("ranks, steps, solve budget and timeout must be positive")
    args.output.mkdir(parents=True)
    (args.output/"PT"/"plots").mkdir(parents=True)
    (args.output/"method.in").write_text(
        f"#begin ecsim_method: full_orbit\n  method = {args.method}\n#end ecsim_method\n")
    oracle = args.output/"oracle"
    oracle.mkdir()
    hashes = {}
    for name in ("score_amr_wave.py","amr_nodal.py","amr_packet.py","score_analytic_wave.py","fw_bloch.py"):
        source = SCORER.with_name(name)
        hashes[name] = hashlib.sha256(source.read_bytes()).hexdigest()
        if name in ORACLE_HASHES and hashes[name]!=ORACLE_HASHES[name]:
            parser.error("reviewed oracle hash changed for "+name)
        shutil.copy2(source,oracle/name)
    launch = ["/usr/bin/time","-v","-o","resource.log","mpiexec","-n",str(args.ranks),str(args.exe),
              "--analytic-fast-wave-amr","method.in",geometry,mesh,
              *map(str,(args.per,args.amplitude,args.steps,args.solve_budget))]
    manifest = dict(command=launch,binary_sha256=hashlib.sha256(args.exe.read_bytes()).hexdigest(),
                    oracle_sha256=hashes,threads=1)
    (args.output/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    env = dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    stdout, stderr = args.output/"run.log", args.output/"run.stderr"
    status = dict(status="ERROR",formal_status="SKIPPED")
    try:
        with stdout.open("w") as out, stderr.open("w") as err:
            code = subprocess.run(launch,cwd=args.output,env=env,
                                  stdout=out,stderr=err,timeout=args.timeout).returncode
        status["exit"] = code
        if mesh=="bad-image":
            bad_image = "image and partner are not congruent"
            rejected = code>0 and any(bad_image in path.read_text() for path in (stdout,stderr))
            status["status"] = "PASS" if rejected else "FAIL"
        elif code==0:
            command = [sys.executable,"-B",str(oracle/"score_amr_wave.py"),str(stdout)]
            if args.reference:
                command.append("--reference")
            checked = subprocess.run(command,env=env,capture_output=True,text=True,check=False)
            (args.output/"score.json").write_text(checked.stdout)
            (args.output/"score.stderr").write_text(checked.stderr)
            result = json.loads(checked.stdout)
            receipt = result.get("run",{})
            expected = dict(method=args.method,ranks=args.ranks,per=args.per,
                            steps=args.steps,amplitude=args.amplitude*1.25e-5,
                            vacuum=int(geometry=="vacuum"),packet=int(geometry in ("slab","vacuum")),
                            reverse=int(geometry=="box-reverse"),solve_budget=args.solve_budget)
            if all(receipt.get(key)==value for key,value in expected.items()):
                periods = receipt["periods"]
                h = .5 if mesh in ("fine","mixed-fine") else 1.
                volume = periods[0]*periods[1]*periods[2]
                patch = (256*periods[1]*periods[2] if receipt["packet"] else 32*8*4)
                patch = patch if mesh in ("mixed","mixed-fine") else 0
                if (receipt["h"]==h and receipt["fine_cells"]==8*patch/h**3
                    and receipt["cells"]==(volume+7*patch)/h**3):
                    status["status"] = result["status"]
                else:
                    status["detail"] = "physical leaf count differs from requested mesh"
            else:
                status["detail"] = "run receipt differs from requested case"
    except (ValueError,OSError,subprocess.TimeoutExpired) as error:
        status["detail"] = str(error)
    (args.output/"summary.json").write_text(json.dumps(status,indent=2)+"\n")
    print(json.dumps(status))
    return {"PASS":0,"FAIL":1,"ERROR":2}[status["status"]]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--stage", choices=("smoke","launch-fault","support-smoke","coarse-history","sizing","calibration","refinement","sensitivity"))
    selection.add_argument("--amr-geometry",choices=("box","box-reverse","slab","vacuum"))
    parser.add_argument("--amr-mesh",choices=("coarse","mixed","fine","mixed-fine","bad-image"))
    parser.add_argument("--steps",type=int)
    parser.add_argument("--per",type=int,choices=(128,256,512))
    parser.add_argument("--amplitude",type=int,choices=(-2,-1,0,1,2),default=2)
    parser.add_argument("--ranks",type=int,default=4)
    parser.add_argument("--solve-budget",type=int,default=240)
    parser.add_argument("--reference",action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout", type=int, default=7200)
    parser.add_argument("--method", choices=(*METHODS, "whole-edge-reconstructed"))
    parser.add_argument("--blocks", type=int, choices=(2,4,8))
    args = parser.parse_args()
    args.exe = args.exe.resolve(strict=True)
    args.output = args.output.resolve()
    if args.amr_geometry:
        if args.method == "whole-edge-reconstructed":
            parser.error("use run_amr_decision.py for the reconstructed compact-slab geometry")
        return run_amr(args,parser)
    args.output.mkdir(parents=True)
    args.sha256 = hashlib.sha256(args.exe.read_bytes()).hexdigest()
    snapshot = args.output / "oracle"
    snapshot.mkdir()
    for name, expected in ORACLE_HASHES.items():
        source = SCORER.with_name(name)
        if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
            parser.error("reviewed oracle hash changed for "+name)
        shutil.copy2(source, snapshot / name)
    if args.method == "whole-edge-reconstructed":
        for name in ("whole_edge_modes.py", "whole_edge_reconstruction.py"):
            shutil.copy2(SCORER.with_name(name), snapshot / name)
    shutil.copy2(SCORER, snapshot / SCORER.name)
    args.scorer = snapshot / SCORER.name
    args.scorer_sha256 = hashlib.sha256(args.scorer.read_bytes()).hexdigest()
    cases = [c for c in case_grid(args.stage, (args.method,) if args.method else METHODS)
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
