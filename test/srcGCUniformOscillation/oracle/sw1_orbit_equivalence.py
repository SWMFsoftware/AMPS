"""Check an identical full-orbit SW-1 launch with GC compiled in and out."""
import argparse
import json
import math
from pathlib import Path

from application_screen import load_run, sha, write_json


def records(folder, steps, ranks, cells):
    rows={}
    for line in (folder/"stdout.log").read_text().splitlines():
        fields=line.split()
        if not fields or fields[0]!="SW1_ORBIT_DIGEST":
            continue
        if len(fields)!=6 or len(fields[-1])!=16:
            raise ValueError("invalid digest record")
        step,rank,electrons,ions=map(int,fields[1:5])
        if (step,rank) in rows or min(electrons,ions)<0:
            raise ValueError("duplicate state or invalid particle count")
        rows[step,rank]=(electrons,ions,int(fields[5],16))
    if set(rows)!={(n,r) for n in range(steps+1) for r in range(ranks)}:
        raise ValueError("incomplete state coverage")
    for step in range(steps+1):
        for s in (0,1):
            if sum(rows[step,r][s] for r in range(ranks))!=16*cells:
                raise ValueError("missing particles in orbit control")
    return rows


def components(folder,n,ranks):
    fields,particles,variance={},{},{}
    for line in (folder/"stdout.log").read_text().splitlines():
        v=line.split()
        if not v: continue
        if v[0]=="SW1_ORBIT_COMPONENTS":
            key=int(v[1]),int(v[2])
            if key in fields or len(v)!=5: raise ValueError("invalid component fingerprint")
            fields[key],particles[key]=map(lambda h:int(h,16),v[3:])
        if v[0]=="SW1_ORBIT_VARIANCE":
            step=int(v[1]); values=list(map(float,v[2:]))
            if step in variance or len(values)!=2 or not all(x>0 and math.isfinite(x) for x in values):
                raise ValueError("invalid local-field variance")
            variance[step]=values
    if set(fields)!={(t,r) for t in range(n+1) for r in range(ranks)} or set(variance)!=set(range(n+1)):
        raise ValueError("missing rank, timestep or variance")
    return fields,particles,variance


def compare(hybrid,pure):
    # Physical decks, gyrophase stream, layout and successful completion
    # must agree. Compare physical bits on all ranks at EVERY integer step.
    # This extends the hybrid run's mover/current/work receipts to the
    # uninstrumented binary on this one grid, source, load and time window.
    first,_,cfg,raw=load_run(hybrid)
    second=json.loads((pure/"run_manifest.json").read_text())
    for key in ("case","seed","ranks","threads","params_sha256","prediction_sha256","git_revision","diagnostics"):
        if first[key]!=second[key]:
            raise ValueError(f"mismatched {key}")
    if second["returncode"] or first["executable_sha256"]==second["executable_sha256"]:
        raise ValueError("two distinct successfully executed binaries are required")
    if sha(pure/"application-screen.params")!=first["params_sha256"]:
        raise ValueError("wrong physical input in pure build")
    n=cfg["steps"]
    lines=(pure/"stdout.log").read_text().splitlines()
    if [s for s in lines if s.startswith("SW1_COMPILED_GC ")]!=["SW1_COMPILED_GC 0"]:
        raise ValueError("missing compile-disabled receipt")
    if [s for s in lines if s.startswith("APP_COMPLETE ")]!=[f"APP_COMPLETE {n}"]:
        raise ValueError("incomplete pure control")
    nx,ny,nz=map(int,raw["APP_SETUP"][()][:3])
    a,b=[records(p,n,first["ranks"],nx*ny*nz) for p in (hybrid,pure)]
    mismatches=[(s,r) for s,r in sorted(a) if a[s,r]!=b[s,r]]
    fields,particles,var=components(hybrid,n,first["ranks"])
    fields2,particles2,var2=components(pure,n,first["ranks"])
    def percent(values,i):
        return [100*(values[t][i]/values[0][i]-1) for t in range(n+1)]
    return dict(status="FAIL" if mismatches else "PASS",checked_rank_states=len(a),
                differing_field_rank_states=sum(fields[k]!=fields2[k] for k in fields),
                differing_unordered_particle_rank_states=sum(particles[k]!=particles2[k] for k in particles),
                max_relative_temperature_difference=[max(abs(var[t][i]-var2[t][i])/var[0][i]
                    for t in range(n+1)) for i in (0,1)],
                electron_parallel_temperature_change_percent=percent(var2,0),
                ion_parallel_temperature_change_percent=percent(var2,1),
                first_different_step_rank=next(iter(mismatches),None),different_rank_states=len(mismatches),
                hybrid_binary=first["executable_sha256"],pure_binary=second["executable_sha256"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("hybrid","pure","output"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    try:
        report=compare(args.hybrid,args.pure)
    except (ValueError,KeyError,OSError) as exc:
        report=dict(status="ERROR",reason=str(exc))
    write_json(args.output,report)
    raise SystemExit(int(report["status"]!="PASS"))
