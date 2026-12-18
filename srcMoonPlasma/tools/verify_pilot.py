#!/usr/bin/env python3
"""Run and score the compact standalone lunar pilot on a configured executable."""

import argparse
import concurrent.futures
from collections import defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from view_snapshot import snapshot


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_records(path, separator=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=separator))


def replace_setting(deck, key, value):
    changed, count = re.subn(rf"(?m)^{re.escape(key)}\s*=.*$", f"{key} = {value}", deck)
    require(count == 1, f"fixture requires exactly one {key}")
    return changed


def add_settings(deck, settings):
    return deck.replace("#end lunar_wind", settings+"\n#end lunar_wind", 1)


def case_deck(base, backend, opened):
    if backend == "nodal":
        base = replace_setting(base, "method", "composite-nodal")
        base = re.sub(r"#begin native_source: ecsim\n.*?#end native_source\n", "", base, flags=re.S)
        # Compare the field paths with the same GMRES basis configuration.
    return add_settings(base, f"field_boundary = {'characteristic' if opened else 'pinned'}\n"
                        "reservoir_faces = all\nsample_planes = on\n"
                        "probe_file = virtual.track\nhistogram_max_km_s = 1000")


def score(directory, ranks, steps, opened, density=200.27698558307638):
    log = (directory/"stdout.log").read_text(errors="replace")
    solves = [line.split()[1:] for line in log.splitlines()
              if line.startswith(("WIND_NATIVE_AMR_SOLVE ", "WIND_NODAL_SOLVE "))]
    require([int(row[0]) for row in solves] == list(range(1, steps+1)), "missing solver steps")
    residual = max(float(row[1]) for row in solves)
    work = max(abs(float(row[j])) for row in solves for j in (3, 4))
    require(0 <= residual <= 1e-10 and work <= 2e-11, "field certification missed")
    require(("ECSIM_BOUNDED_RADIATION_V1" in log) == opened, "wrong field closure")
    outgoing = read_records(directory/"field-boundary-work.tsv", "\t")
    values = [float(row["outgoing_perturbation_work_norm"]) for row in outgoing]
    require(len(values)==steps*6 and all(math.isfinite(value) and value>=0. for value in values),
            "invalid field boundary work")
    require((sum(values)>0.)==opened, "field boundary work did not distinguish the closures")
    initial = snapshot(directory, 0, False)[1]
    final = snapshot(directory, steps, False)[1]
    require(len(initial) == len(final) == 7680, "incorrect mixed-mesh volume count")
    require(all((directory/f"plasma-{steps}-r{rank}.csv").exists() for rank in range(ranks)),
            "missing final rank output")
    require(all(row["by_T"] == initial[0]["by_T"] and
                math.isclose(row["by_T"], 1.5e-9, rel_tol=2e-15) for row in initial),
            "incorrect initial field conversion")
    # Verify exact uniform launch in volume untouched by the absorbing
    # sphere. Use an outer cell that does not overlap the contact store.
    for row in initial:
        if abs(row["x_m"])>4.e6:
            for species in ("e", "i"):
                require(math.isclose(row[f"{species}_density_m3"], density, rel_tol=2e-13),
                        "incorrect density conversion")
    require(all(math.isfinite(row[key]) for row in final for key in
                ("e_density_m3", "i_density_m3", "ex_V_m", "by_T", "gauss_cell_C_m3")),
            "missing finite final density or field")
    hits = [line.split()[1:] for line in log.splitlines() if line.startswith("WIND_SPHERE_STEP ")]
    require(len(hits) == steps+1 and int(hits[-1][0]) == steps, "missing contact ledger")
    require(not any(float(row[1])+float(row[2]) for row in hits[:1]), "startup impacts")
    flux = read_records(directory/"boundary-flux.tsv", "\t")
    require(len(flux) == steps*2*6*2, "incomplete face ledger")
    particle_io = defaultdict(int)
    for row in flux:
        particle_io[row["species"]]+=int(float(row["macro_count"])) * (1 if row["direction"]=="in" else -1)
    totals = {}
    for s,index,label in (("e",1,"electron"),("i",2,"proton")):
        before = sum(row[f"{s}_markers"] for row in initial)
        after = sum(row[f"{s}_markers"] for row in final)
        require(after-before == particle_io[label]-int(hits[-1][index]), f"marker ledger for {label}")
        totals[label] = int(after)
        bins = read_records(directory/f"spectrum-{steps}.csv")
        represented = sum(float(row["represented_particles"]) for row in bins if row["species"]==label)
        represented_cells = sum(row[f"{s}_density_m3"]*row["width_m"]**3 for row in final)
        require(math.isclose(represented, represented_cells, rel_tol=1e-12), f"spectrum weight for {label}")
    surface = read_records(directory/f"surface-{steps}.csv")
    for s,index in (("electron",1),("proton",2)):
        collected = sum(float(row["area_m2"])*float(row["fluence_m2_inverse"])
                        for row in surface if row["species"]==s)
        want = int(hits[-1][index])*density*(424500.**3)/8.
        require(math.isclose(collected,want,rel_tol=2e-13), f"surface fluence for {s}")
    science = read_records(directory/"science-history.csv")
    require([int(row["step"]) for row in science]==[0,steps], "incorrect science cadence")
    require([row["probe_inside"] for row in science]==["yes","yes"], "missing virtual probe")
    require(all(float(row["magnetic_J"])>0 for row in science), "missing energy series")
    return {"max_residual":residual,"max_work_defect":work,"final_markers":totals,
            "gmres_columns":sum(int(row[2]) for row in solves),
            "impacts":[int(value) for value in hits[-1][1:3]],
            "outgoing_field_work_norm":sum(values)}


def run_case(name, args, base, backend, opened=False, invalid=False):
    directory = args.output/name
    directory.mkdir()
    inp = directory/"run.in"
    text = replace_setting(base,"density_cm3","0.00020027698558307638")
    text = replace_setting(text,"sample_every",args.steps)
    text = replace_setting(text,"steps",args.steps)
    text = case_deck(text,backend,opened)
    if invalid:
        text = replace_setting(text,"refined_width_km",6000)
    inp.write_text(text)
    track = directory/"virtual.track"
    track.write_text(f"# t_s x_m y_m z_m\n0 -2500000 0 0\n{2*args.steps} -2000000 0 0\n")
    command = [args.mpi, "-n", str(args.ranks), str(args.executable), "-i", "run.in"]
    manifest = {"command":command,"executable_sha256":args.exe_hash,"input_sha256":digest(inp),
                "track_sha256":digest(track),"ranks":args.ranks,"threads":1,"source_revision":args.revision,
                "seed":8054,"observation_inputs":[]}
    (directory/"run_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    start = time.monotonic()
    try:
        with (directory/"stdout.log").open("w") as out:
            run = subprocess.run(command,cwd=directory,stdout=out,stderr=subprocess.STDOUT,
                                 timeout=args.timeout,env={**os.environ,"OMP_NUM_THREADS":"1"})
        if invalid:
            log=(directory/"stdout.log").read_text(errors="replace")
            if run.returncode==0:
                result = {"status":"FAIL","reason":"invalid geometry reached a successful exit"}
            elif "refined_width_km must span" not in log:
                result = {"status":"ERROR","reason":"run exited before the expected parser diagnostic",
                          "returncode":run.returncode}
            else:
                result = {"status":"PASS","rejection":True}
        elif run.returncode != 0:
            result = {"status":"ERROR","returncode":run.returncode}
        else:
            result = {"status":"PASS",**score(directory,args.ranks,args.steps,opened)}
    except ValueError as error:
        result = {"status":"FAIL","reason":str(error)}
    except (OSError,subprocess.TimeoutExpired) as error:
        result = {"status":"ERROR","reason":str(error)}
    result["seconds"] = time.monotonic()-start
    (directory/"result.json").write_text(json.dumps(result,indent=2)+"\n")
    return name, result


def compare_solvers(directory, tag, step, results):
    left, right = (f"{solver}-{tag}" for solver in ("native","nodal"))
    if results[left]["status"]!="PASS" or results[right]["status"]!="PASS":
        return {"status":"SKIPPED","reason":"both linked runs must pass"}
    keys=("x_m","y_m","z_m","width_m")
    a,b=(sorted(snapshot(directory/case,step,False)[1],
                key=lambda row:tuple(row[key] for key in keys)) for case in (left,right))
    groups=((("bx_T","by_T","bz_T"),1.5e-9),(("ex_V_m","ey_V_m","ez_V_m"),4.5e-4))
    try:
        require(all(row[key]==other[key] for row,other in zip(a,b)
                    for key in (*keys,"e_markers","i_markers")), "cell ownership or population differs")
        differences=[max(abs(row[key]-other[key])/scale for row,other in zip(a,b) for key in group)
                     for group,scale in groups]
        require(max(differences)<1e-8, f"production field paths disagree by {differences}")
        return {"status":"PASS","max_B_diff_over_B0":differences[0],"max_E_diff_over_E0":differences[1]}
    except ValueError as error:
        return {"status":"FAIL","reason":str(error)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("deck",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--revision",required=True)
    parser.add_argument("--ranks",type=int,default=4)
    parser.add_argument("--steps",type=int,default=5)
    parser.add_argument("--jobs",type=int,default=1)
    parser.add_argument("--timeout",type=float,default=1200.)
    parser.add_argument("--mpi",default="mpiexec")
    args=parser.parse_args()
    if min(args.ranks,args.steps,args.jobs)<1:
        parser.error("ranks, steps and jobs must be positive")
    args.executable=args.executable.resolve(strict=True)
    args.exe_hash=digest(args.executable)
    args.output=args.output.resolve()
    args.output.mkdir()
    base=args.deck.read_text()
    cases=[("native-pinned","native",False,False),("nodal-pinned","nodal",False,False),
           ("native-open","native",True,False),("nodal-open","nodal",True,False),
           ("invalid-patch","native",False,True)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs=[pool.submit(run_case,name,args,base,backend,opened,invalid)
              for name,backend,opened,invalid in cases]
        results=dict(job.result() for job in jobs)
    for tag in ("pinned","open"):
        results[f"backend-pair-{tag}"]=compare_solvers(args.output,tag,args.steps,results)
    (args.output/"results.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
    return int(any(row["status"]!="PASS" for row in results.values()))


if __name__=="__main__":
    raise SystemExit(main())
