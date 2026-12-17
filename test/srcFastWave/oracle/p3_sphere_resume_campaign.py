#!/usr/bin/env python3
"""Launch isolated B1 scalar preservation and restart experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


from p3_sphere_ab import paths


AUDIT = Path(__file__).resolve().with_name("score_p3_sphere_endurance.py")


def cross_deck(dt):
    """Generate the same first-contact path as the S-B verification driver."""
    markers = paths()["cross"]
    rows = [f"delivery {len(markers)} {round(.25/dt)} lab"]
    for marker in markers:
        xyz = np.asarray(marker["x"]) + 16
        rows.append(" ".join(map(str, (marker["q"], *xyz, *marker["v"], *marker["shift"]))))
    return ("\n".join(rows) + "\n").encode()


def put(file,data):
    target=file.with_suffix(".tmp")
    target.write_text(json.dumps(data,indent=2)+"\n")
    target.replace(file)


def invoke(executable, env, root, name, method, chart, ranks, dt, quiet,
           opts=(), deck=None, expected=None):
    folder=root/name
    folder.mkdir()
    path=folder/"paths.in"
    path.write_bytes(cross_deck(dt) if deck is None else deck)
    steps=quiet+round(.25/dt)
    args=["mpirun","--bind-to","none","-np",str(ranks),str(executable),"--fo-b1-sphere",method,chart,
          str(dt),str(path),str(steps),"none",str(quiet),*opts]
    put(folder/"command.json",args)
    with (folder/"run.log").open("w") as output:
        run=subprocess.run(args,env=env,cwd=folder,stdout=output,stderr=subprocess.STDOUT)
    put(folder/"exit.json",dict(code=run.returncode))
    if expected is not None:
        return dict(name=name,status="PASS" if run.returncode and expected in
                  (folder/"run.log").read_text(errors="replace") else "FAIL",expected=expected)
    if run.returncode:
        raise RuntimeError(f"{folder} exited {run.returncode}")
    return folder


def constraint(case, executable, env, output):
    method,chart,ranks,dt,quiet=case
    name=f"{method}-{chart}-{ranks}-{dt}-{quiet}"
    folder=invoke(executable,env,output/"constraint",name,method,chart,ranks,dt,quiet,("scalar",))
    with (folder/"audit.log").open("w") as errors:
        proc=subprocess.run([sys.executable,"-B",str(AUDIT),str(folder),str(quiet)],
                            env=env,capture_output=False,stdout=subprocess.PIPE,stderr=errors)
    if not proc.stdout:
        raise RuntimeError(f"unscored {folder}")
    result=json.loads(proc.stdout)
    put(folder/"score.json",result)
    return result


def history(folder):
    frames={}
    events=[]
    record={}
    resumed=0
    previous=None
    for line in (folder/"b1-history.tsv").read_text().splitlines():
        key,_,value=line.partition(" ")
        if key=="RESUME":
            resumed=int(value)
        elif key=="HIT":
            events.append(tuple(float(x) for x in value.split()))
        elif key=="STEP":
            previous=int(value.split()[0])
        elif key in ("B","E","LIVE","BODY","I","E0"):
            record[key]=np.fromstring(value,sep=" ")
            if key=="B":
                frames[previous]=record
                record={}
    first=next(iter(frames.values()))
    return frames,events,resumed,first.pop("E0")


def scoped_compare(baseline,writer,resumed,split):
    f,h,_,_=history(baseline)
    w,wh,_,_=history(writer)
    r,rh,epoch,restored=history(resumed)
    if not (r.keys()=={i for i in f if i>split} and
            all(w[i].keys()==f[i].keys() for i in w)):
        raise ValueError("checkpoint lost a field epoch or source row")
    peak=0.
    for i in r:
        for key in ("E","B","LIVE","BODY","I"):
            peak=max(peak,float(np.max(abs(r[i][key]-f[i][key]))))
    writer_delta=max(float(np.max(abs(f[i][key]-w[i][key]))) for i in f for key in f[i])
    saved_e_error=float(np.max(abs(restored-w[split]["E"])))
    full_scale=max(1.,max(np.max(abs(f[i]["E"])) for i in f))
    passed=(wh==h and rh==[hit for hit in wh if hit[1]>split*.125] and epoch==split and
            saved_e_error==0. and peak<=3e-11*full_scale and writer_delta<=3e-11*full_scale)
    return dict(status="PASS" if passed else "FAIL",split=split,event_count=len(h),resumed_events=len(rh),
                restore_e=saved_e_error,peak_difference=peak,writer_delta=writer_delta)


def restart(method, executable, env, output):
    root=output/"restart"
    # A miss gives nonzero evolving E and B without creating body charge.
    # The laboratory trajectory intersects the sphere on step two in the
    # contact arm. Odd and even splits bracket that event.
    decks={"miss":b"delivery 1 2 lab\n-0.5 15.984375 20.2390625 16.25 0.25 -0.25 -0.0625 0.125 -0.125 0.03125\n",
           "contact":None}
    results=[]
    for arm,deck in decks.items():
        base=invoke(executable,env,root,f"{method}-{arm}-baseline",method,"central",1,.125,8,("scalar",),deck=deck)
        for split,writer_ranks in ((1,1),(2,4)):
            prefix=f"{method}-{arm}-{split}-{writer_ranks}"
            target=root/f"{prefix}.checkpoint"
            writer=invoke(executable,env,root,f"{prefix}-writer",method,"central",writer_ranks,.125,8,
                          ("scalar",f"save={split}",f"checkpoint={target}"),deck=deck)
            for reader_ranks in (1,4):
                reader=invoke(executable,env,root,f"{prefix}-reader-{reader_ranks}",method,"central",reader_ranks,.125,8,
                              ("scalar",f"resume={split}",f"checkpoint={target}"),deck=deck)
                result=scoped_compare(base,writer,reader,split)
                result.update(method=method,arm=arm,writer_ranks=writer_ranks,reader_ranks=reader_ranks)
                put(reader/"score.json",result)
                results.append(result)
            if arm=="contact" and split==2:
                broken=root/f"{prefix}.corrupt"
                payload=bytearray(target.read_bytes())
                payload[-9] ^= 1
                broken.write_bytes(payload)
                results.append(invoke(executable,env,root,f"{prefix}-checksum-fault",method,"central",1,.125,8,
                      ("scalar",f"resume={split}",f"checkpoint={broken}"),
                      expected="B1 sphere checkpoint checksum mismatch"))
                results.append(invoke(executable,env,root,f"{prefix}-epoch-fault",method,"central",1,.125,8,
                      ("scalar","resume=1",f"checkpoint={target}"),
                      expected="B1 incompatible sphere checkpoint identity or epoch"))
                results.append(invoke(executable,env,root,f"{prefix}-chart-fault",method,"shifted",1,.125,8,
                      ("scalar",f"resume={split}",f"checkpoint={target}"),
                      expected="B1 incompatible sphere checkpoint identity or epoch"))
    return results


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("group",choices=("smoke","long","restart"))
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    options=parser.parse_args()
    executable=options.executable.resolve(strict=True)
    output=options.output.resolve()
    mpi_temp=output/"mpi-tmp"
    mpi_temp.mkdir(parents=True,exist_ok=True)
    (output/("restart" if options.group=="restart" else "constraint")).mkdir(exist_ok=True)
    env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
         "OMPI_MCA_orte_tmpdir_base":str(mpi_temp)}
    cases=[("native","central",1,.125,8),("composite","shifted",4,.0625,8)]
    if options.group=="long":
        cases=[(method,chart,ranks,dt,quiet) for method in ("native","composite")
               for chart,ranks,dt,quiet in (("central",1,.125,4096),("shifted",4,.0625,8192))]
    with ThreadPoolExecutor(max_workers=4 if options.group=="long" else 2) as pool:
        if options.group=="restart":
            results=[case for group in pool.map(lambda method: restart(method,executable,env,output),("native","composite")) for case in group]
        else:
            results=list(pool.map(lambda case: constraint(case,executable,env,output),cases))
    put(output/f"{options.group}.json",results)
    return int(any(r["status"]!="PASS" for r in results))


if __name__=="__main__":
    sys.exit(main())
