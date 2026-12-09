"""Run and score the fixed-interface AMPS-only crossing campaign."""
import argparse
import concurrent.futures
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import time
from types import SimpleNamespace

import numpy as np

from fo_amr_coupled_crossing import Reference, score


def trials(stage):
    if stage == "sizing":
        for mesh, dt, krylov in product(("coarse","mixed","fine"),(.125,.0625),(30,60)):
            yield mesh, dt, "x", 1, "driven", 1, "equal", "none", krylov
        yield "mixed", .125, "x", -1, "driven", 4, "equal", "none", 60
        return
    if stage == "extra-faults":
        for fault in ("disable-weight","drop-4pi","reverse-electron","wrong-trace"):
            weight="large-fine" if fault=="disable-weight" else "equal"
            yield "mixed", .125, "x", 1, "driven", 4, weight, fault, 60
        return
    if stage == "controls":
        for mesh, ranks in product(("coarse","mixed","fine"),(1,4)):
            yield mesh, .125, "x", 1, "vacuum", ranks, "equal", "none", 60
        for fault in ("old-electric","drop-k","drop-fold","magnetic-y","duplicate","stale","cap"):
            yield "mixed", .125, "x", 1, "driven", 4, "equal", fault, 60
        return
    for mesh, dt, direction, ranks in product(("coarse","mixed","fine"),(.125,.0625),(-1,1),(1,4)):
        yield mesh, dt, "x", direction, "neutral", ranks, "equal", "none", 60
        for axis in ("x","y","z","edge","corner"):
            yield mesh, dt, axis, direction, "driven", ranks, "equal", "none", 60
            if mesh == "mixed":
                for w in ("large-fine","large-coarse"):
                    yield mesh, dt, axis, direction, "driven", ranks, w, "none", 60


def physical_history(path):
    # Layout, owner rank and solver counters are metadata. Compare the
    # field and particle state on canonical IDs and physical cochains.
    data=np.fromfile(path/"coupled.f64",dtype="<f8")
    version,ne,nb,steps=map(int,data[:4])
    start=8+ne+nb
    probes=data[start:start+4*ne] if version==2 else data[:0]
    frames=data[start+len(probes):].reshape(steps,-1)
    particle=frames[:,-320:].reshape(steps,2,8,20)
    return data[8:start],probes,frames[:,3:-320],np.delete(particle,2,axis=-1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--stage",choices=("sizing","controls","extra-faults","campaign"),required=True)
    parser.add_argument("--jobs",type=int,default=5)
    args=parser.parse_args()
    exe=args.executable.resolve(strict=True)
    args.output.mkdir(parents=True,exist_ok=False)
    root=args.output.resolve()
    cases=list(trials(args.stage))
    binary=hashlib.sha256(exe.read_bytes()).hexdigest()
    env_options=dict(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
                     OMPI_MCA_hwloc_base_binding_policy="none",OMPI_MCA_mpi_yield_when_idle="1")

    def launch(case):
        mesh,dt,axis,direction,loading,ranks,weight,fault,krylov=case
        directory=root/("-".join(map(str,case)))
        (directory/"PT/plots").mkdir(parents=True)
        env=dict(env_options,AMPS_COUPLED_GEOMETRY=axis,AMPS_COUPLED_LOADING=loading,
                 AMPS_COUPLED_WEIGHTS=weight,AMPS_COUPLED_FAULT=fault,AMPS_COUPLED_KRYLOV=str(krylov),
                 AMPS_COUPLED_DIRECTION="+" if direction>0 else "-",
                 AMPS_COUPLED_DT="base" if dt==.125 else "half")
        command=["mpiexec","-n",str(ranks),str(exe),"--linked-coupled-"+mesh]
        start=time.monotonic()
        with (directory/"run.log").open("wb") as f:
            try:
                rc=subprocess.run(command,cwd=directory,env=dict(os.environ,**env),stdout=f,
                                  stderr=subprocess.STDOUT,timeout=200).returncode
            except subprocess.TimeoutExpired:
                rc=124
        row=dict(case=case,command=command,environment=env,binary_sha256=binary,
                 exit=rc,seconds=time.monotonic()-start,path=directory.name)
        (directory/"launch.json").write_text(json.dumps(row,indent=2)+"\n")
        return case,row

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending={pool.submit(launch,c) for c in cases}
        launched={}
        for p in concurrent.futures.as_completed(pending):
            key,row=p.result()
            launched[key]=row
            print(row["path"],row["exit"],round(row["seconds"],2),flush=True)

    previous=None
    for case in sorted(launched):
        mesh,dt,axis,direction,loading,ranks,weight,fault,krylov=case
        row=launched[case]
        directory=root/row["path"]
        if row["exit"]:
            messages="\n".join(p.read_text(errors="replace") for p in
                [directory/"run.log",*directory.glob("PT/*error*")] if p.is_file())
            refusals={"cap":"GMRES exhausted",
                      "disable-weight":"represented population changed",
                      "wrong-trace":"pointwise gather-gradient identity failed"}
            row["status"]="PASS" if fault in refusals and refusals[fault] in messages else "ERROR"
            continue
        try:
            if previous!=mesh:
                ref=Reference(mesh)
                expected={}
                previous=mesh
            key=(dt,axis,direction,loading)
            if key not in expected:
                expected[key]=list(ref.independent(dt,loading,axis,direction))
            row.update(score(directory,ref,SimpleNamespace(mesh=mesh,dt=dt,geometry=axis,
                                                           direction=direction,loading=loading),
                             expected[key]))
            injected={"old-electric":"particle_E","drop-k":"field_residual","drop-fold":"j0",
                      "magnetic-y":"particle_B","duplicate":"electron_current","stale":"old_velocity",
                      "drop-4pi":"field_residual","reverse-electron":"electron_current"}
            row["status"]="PASS" if (injected.get(fault) in row["failures"] if fault!="none"
                                      else not row["failures"]) else "FAIL"
            if fault=="none" and weight!="equal":
                base=case[:6]+("equal",)+case[7:]
                candidate=np.fromfile(directory/"coupled.f64")
                control=np.fromfile(root/launched[base]["path"]/"coupled.f64")
                row["weight_bitwise"]=bool(np.array_equal(candidate.view(np.uint64),control.view(np.uint64)))
                if not row["weight_bitwise"]:
                    row["status"]="FAIL"
        except (ValueError,ArithmeticError,OSError) as err:
            row["status"]="ERROR"
            row["problem"]=str(err)
        (directory/"result.json").write_text(json.dumps(row,indent=2,sort_keys=True)+"\n")
    # Verify actual four-rank versus one-rank physical outputs. Require
    # exposure to a remote level change in both directions over the
    # four-rank mixed schedule, independently of the weight-contrast pairs.
    tested_layouts=[]
    for case,row in launched.items():
        if case[5]!=4 or case[7]!="none" or row["status"]!="PASS":
            continue
        one=case[:5]+(1,)+case[6:]
        if one not in launched or launched[one]["status"]!="PASS":
            continue
        a=physical_history(root/row["path"])
        b=physical_history(root/launched[one]["path"])
        differences=[float(np.max(np.abs(x-y))) if x.size else 0. for x,y in zip(a,b)]
        row["layout_max_error"]=max(differences)
        tested_layouts.append(row["layout_max_error"])
        if any(d>2e-13+2e-11*float(np.max(np.abs(y),initial=0.)) for d,y in zip(differences,b)):
            row["status"]="FAIL"
    exposure={str(sign):sum(row.get("remote_crossings",0) for case,row in launched.items()
              if case[0]=="mixed" and case[3]==sign and case[5]==4 and case[6]=="equal"
              and row["status"]=="PASS") for sign in (-1,1)}
    exposure_pass=args.stage!="campaign" or all(exposure.values())
    for row in launched.values():
        (root/row["path"]/"result.json").write_text(json.dumps(row,indent=2,sort_keys=True)+"\n")
    counts={stat:sum(r["status"]==stat for r in launched.values())
            for stat in ("PASS","FAIL","ERROR","SKIPPED")}
    (root/"results.json").write_text(json.dumps(dict(counts=counts,runs=list(launched.values()),
                 max_layout_error=max(tested_layouts,default=0.), layout_pairs=len(tested_layouts),
                 remote_exposure=exposure, remote_exposure_pass=exposure_pass),
                                                 indent=2,sort_keys=True)+"\n")
    print(counts)
    return bool(counts["FAIL"]+counts["ERROR"]) or not exposure_pass


if __name__=="__main__":
    raise SystemExit(main())
