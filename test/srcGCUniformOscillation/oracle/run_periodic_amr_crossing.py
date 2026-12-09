"""Run and score fixed triply periodic full-orbit ECSIM fixtures.

The physical leaf catalogue and operator are independently assembled. The
topology oracle works with master columns of a bounded trace, then quotients
coincident traces. The production code canonicalizes oriented geometric keys.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path
import subprocess
from types import SimpleNamespace

import fo_amr_coupled_crossing as edge
import fo_amr_nodal_crossing as nodal

METHODS = ("edge-face", "composite-nodal")
REFERENCES = {}


def run(args, case):
    method, mesh, rk, loading, geometry, direction, delta = case
    path = args.output / f"{method}-{mesh}-{rk}-{loading}-{geometry}-{direction}-{delta}"
    path.mkdir()
    (path/"PT/plots").mkdir(parents=True)
    (path/"method.in").write_text(
        f"#begin ecsim_method: full_orbit\n  method = {method}\n#end ecsim_method\n"
        f"#begin amr_crossing: fixture\n  mesh = {mesh}\n  topology = periodic-xyz\n#end amr_crossing\n")
    command = [args.launcher,"-n",str(rk),str(args.executable),"-i","method.in"]
    env = dict(os.environ, AMPS_COUPLED_LOADING=loading, AMPS_COUPLED_GEOMETRY=geometry,
               AMPS_COUPLED_DIRECTION="+" if direction==1 else "-", AMPS_COUPLED_DT=delta)
    if loading == "image-fault":
        env.update(AMPS_PERIODIC_COARSE_IMAGE="1", AMPS_COUPLED_LOADING="vacuum")
    elif loading == "exchange-fault":
        env.update(AMPS_COUPLED_FAULT="drop-wrap", AMPS_COUPLED_LOADING="driven")
    elif loading == "affine":
        env.update(AMPS_NODAL_B_GATHER="affine", AMPS_COUPLED_LOADING="driven")
    receipt = {"command":command,"requested_case":case}
    try:
        with (path/"run.log").open("w") as log:
            proc = subprocess.run(command, cwd=path, env=env, stdout=log,
                                  stderr=subprocess.STDOUT, timeout=360, check=False)
        receipt["exit_code"] = proc.returncode
        if loading in ("image-fault", "exchange-fault"):
            log = (path/"run.log").read_text()
            expected = ("image and partner are not congruent" if loading=="image-fault"
                        else "lost or duplicated marker in global lists")
            receipt["status"] = "PASS" if proc.returncode and expected in log else "FAIL"
        else:
            receipt["status"] = "READY" if proc.returncode == 0 else "ERROR"
    except subprocess.TimeoutExpired:
        receipt.update(status="ERROR", reason="timeout")
    (path/"result.json").write_text(json.dumps(receipt, indent=2))
    return path


def score(path):
    result = json.loads((path/"result.json").read_text())
    if result["status"] != "READY":
        return result
    method, mesh, _, loading, geometry, direction, delta = result["requested_case"]
    reference_cls = edge.Reference if method == "edge-face" else nodal.Reference
    try:
        if (method, mesh) not in REFERENCES:
            REFERENCES[method, mesh] = reference_cls(mesh, periodic=True)
        ref = REFERENCES[method, mesh]
        if method == "edge-face":
            settings = SimpleNamespace(mesh=mesh, loading=loading, geometry=geometry,
                                       direction=direction, dt=.125 if delta=="base" else .0625)
            metrics = edge.score(path, ref, settings)
            result["status"] = "FAIL" if metrics["failures"] else "PASS"
        else:
            metrics = ref.score(path,"driven" if loading=="affine" else loading,geometry,direction,
                                magnetic_gather="affine" if loading=="affine" else "volume")
            result["status"] = "PASS"
        result["metrics"] = metrics
    except nodal.PhysicsMismatch as err:
        result.update(status="FAIL", reason=str(err))
    except (ValueError, ArithmeticError, OSError) as err:
        result.update(status="ERROR", reason=str(err))
    (path/"result.json").write_text(json.dumps(result, indent=2))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--stage", choices=("pilot", "vacuum", "loaded", "affine", "controls", "score"), default="pilot")
    args = parser.parse_args()
    args.executable = args.executable.resolve()
    if args.stage == "score":
        paths = sorted(p.parent for p in args.output.glob("*/result.json"))
    else:
        args.output.mkdir()
        if args.stage=="pilot":
            cases = [(m,g,1,"vacuum","x",1,"base") for m,g in product(METHODS,("coarse","mixed"))]
        elif args.stage=="vacuum":
            cases = [(m,g,r,"vacuum","x",1,d) for m,g,r,d in
                     product(METHODS,("coarse","mixed"),(1,4),("base","half"))]
        elif args.stage=="loaded":
            cases = [(m,"mixed",r,"driven",g,s,d) for m,r,g,s,d in
                     product(METHODS,(1,4),("x","y","z","edge","corner","patch"),(1,-1),("base","half"))]
        elif args.stage=="affine":
            cases = [("composite-nodal","mixed",r,"affine",g,1,"base")
                     for r,g in product((1,4),("x","patch"))]
        else:
            cases = [("composite-nodal","mixed",r,"image-fault","x",1,"base") for r in (1,4)]
            cases += [(m,"coarse",r,"exchange-fault","x",1,"base") for m,r in product(METHODS,(1,4))]
        with ThreadPoolExecutor(max_workers=args.jobs) as workers:
            paths = list(workers.map(lambda case: run(args,case), cases))
    # Independent histories share read-only spatial operators. Build each
    # once before forking scorers so the sparse matrix storage stays shared.
    for path in paths:
        receipt = json.loads((path/"result.json").read_text())
        if receipt["status"]=="READY":
            method,mesh = receipt["requested_case"][:2]
            if (method,mesh) not in REFERENCES:
                model = edge.Reference if method=="edge-face" else nodal.Reference
                REFERENCES[method,mesh] = model(mesh,periodic=True)
    if args.jobs > 1 and REFERENCES:
        with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("fork")) as workers:
            results = [dict(path=path.name, **result) for path,result in zip(paths,workers.map(score,paths))]
    else:
        results = [dict(path=path.name, **score(path)) for path in paths]
    (args.output/"results.json").write_text(json.dumps(results, indent=2))
    for result in results:
        print(result["status"], result["path"], result.get("reason",""))
    return int(not results or any(r["status"]!="PASS" for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
