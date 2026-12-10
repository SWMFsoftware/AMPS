"""Owner-approved B9 four-marker native probes and independent trajectory checks."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import itertools
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from b11_benchmark_contract import digest, STORAGE
from b9_reduced_paths import (FIXTURE_SHA, chain, fixture, forecast, link_radius, plasma,
                              rates_and_work, EPS)
from run_b11_legacy_benchmark import records, rank_dir
from run_b9_feedback_qualification import publish


def cases(role):
    f=fixture()
    for i,(model,branch,live) in enumerate(itertools.product(
            ("integrated","resolved"),(1,-1),(True,False))):
        if role=="wall":
            yield model,branch,"growth",live,f["wall_probe_first_key"]+i,1
            continue
        scored=role in ("census","layout")
        seed=f["census_first_key_by_direction" if scored else "pilot_first_key_by_direction"][str(branch)]
        count={"pilot":2,"census":64,"layout":1}[role]
        for sign,key in itertools.product(("growth","damping"),range(seed,seed+count)):
            yield model,branch,sign,live,key,2 if role=="layout" else 1


def name(role,case):
    model,branch,sign,live,key,ranks=case
    return f"{role}-{model}-b{branch}-{sign}-{'live' if live else 'frozen'}-k{key}-n{ranks}"


def check(ok,message):
    if not ok:
        raise ArithmeticError(message)


def near(observed,expected,radius,label):
    check(abs(float(observed)-expected)<=radius,
          f"{label}: {observed} vs {expected} +/- {radius}")


def audit_table(path,case):
    model,_,sign,live,_,_=case
    rows=records(path)
    start=np.array([0,0,0,4] if sign=="growth" else [4,0,0,0])
    seen=set()
    for r in rows:
        counts=tuple(int(r[f"n{i}"]) for i in range(4))
        node=int(r["node"])
        side=int(r["right"])
        identity=counts,node,side
        check(identity not in seen and min(counts)>=0 and sum(counts)==4 and
              node in range(4) and side in (0,1),"invalid exported link identity")
        seen.add(identity)
        dl,dr,work,net=rates_and_work(model,start,np.array(counts),live)
        rate=(dr if side else dl)[node]
        near(r["rate_per_s"],rate,link_radius(rate),"per-link rate")
        link=node if side else node-1
        expected_bin=(40,39,38)[link] if rate else -1
        check(int(r["bin"])==expected_bin,"per-link payment bin")
        payment=(-.5 if side else .5)*work[link] if rate else 0.
        near(r["magnetic_j"],payment,link_radius(payment),"per-link payment")
        near(r["volume_m3"],1e15,16*EPS*1e15,"cell volume")
        owner=0.
        if rate:
            if model=="integrated":
                owner=1-float(sum(net))/2 if live else 1
            else:
                owner=chain()[2][link]-(net[link]/2 if live else 0)
            check(owner>0,"nonpositive reachable owner")
        near(r["owner_j"],owner,link_radius(owner),"link owner")
    check(len(seen)==35*8,"incomplete 35-state link table")


def audit(folder,case,role,pred):
    model,branch,sign,live,key,ranks=case
    root=folder/"report"/"B11N01"/"replicate-0"
    owner=ranks-1
    directory=rank_dir(root,owner)
    n,bins,_,_,_,_,speed=chain()
    cuts,marks=pred["cuts"],pred["events"]
    total_steps=len(cuts)-1
    clocks=records(directory/f"b11-clocks-{owner}.csv")
    phase=records(directory/f"b11-particles-{owner}.csv")
    ids=fixture()["particle_ids"]
    weight=fixture()["weight_by_storage"][model]
    pidx=lambda r:(int(r["cut"]),int(r["id"]))
    expected={(cut,identity) for cut in range(total_steps+1) for identity in ids}
    for table in (clocks,phase):
        check(len(table)==len(expected) and set(map(pidx,table))==expected,"incomplete particle cut")
    va,c,mass=plasma()
    for r in clocks:
        cut,identity=pidx(r)
        j=ids.index(identity)
        x=cuts[cut]
        idx=x["nodes"][j]
        check(int(r["pitch_index"])==5+idx and int(r["cell"])==10 and
              int(r["key_identity"])==pred["identities"][j] and
              int(r["rng_word"])==x["words"][j] and int(r["accepted_intervals"])==cut,
              f"native RNG, node, cell or generation differs at {cut}/{identity}")
        near(r["depth"],x["depths"][j],x["depth_error"][j],"carried depth")
    kinetic=defaultdict(float)
    for r in phase:
        cut,identity=pidx(r)
        j=ids.index(identity)
        idx=cuts[cut]["nodes"][j]
        near(r["pitch"],n[idx],8*EPS,"pitch")
        near(r["weight"],weight,0,"weight")
        near(r["line_coordinate"],10.5+branch*(cuts[cut]["positions"][j]-10.5),
             512*EPS*11,"streamed line coordinate")
        parallel,normal=float(r["v_line_m_per_s"]),float(r["v_normal_m_per_s"])
        fac=1+va*speed*n[idx]/c**2
        near(parallel,branch*(speed*n[idx]+va)/fac,256*EPS*speed,"line speed")
        vn=speed*np.sqrt((1-n[idx])*(1+n[idx]))*np.sqrt(1-(va/c)**2)/fac
        near(normal,vn,256*EPS*speed,"normal speed")
        v2=parallel**2+normal**2
        inv=np.sqrt(1-v2/c**2)
        kinetic[cut]+=weight*mass*v2/(inv*(1+inv))
    actual=records(directory/f"b11-events-{owner}.csv")
    check(len(actual)==len(marks),"event count differs")
    for r,m in zip(actual,marks):
        check((int(r["interval"]),int(r["id"]),int(r["from_node"])-5,int(r["to_node"])-5,int(r["reported_bin"]))==
              (m["cut"],ids[m["marker"]],m["node"],m["to"],m["bin"]),"ordered mark identity")
        for field,ref in (("magnetic_j","payment"),("left_per_s","left"),("right_per_s","right")):
            near(r[field],m[ref],link_radius(m[ref]),field)
        near(r["elapsed_s"],m["t"],m["terr"],"mark time")
    # Keep every bin, including the inactive branch and the off-resonant
    # zeros. Check replicas independently and the plasma-frame work from
    # the committed particle velocities at every host cut.
    from b9_reduced_reference import seed_vector
    seed=seed_vector() if model=="resolved" else np.ones(1)
    ledger=records(directory/f"b9-native-rank-{owner}.csv")
    check(len(ledger)==total_steps,"missing energy receipt")
    for i,r in enumerate(ledger):
        delta=cuts[i+1]["work"]-cuts[i]["work"]
        radius=256*EPS*(kinetic[i]+kinetic[i+1]+1)
        near(kinetic[i+1]-kinetic[i],delta,radius,"decoded particle work")
        near(r["particle_change_total_j"],delta,radius,"work receipt")
        near(r["wave_change_magnetic_j"],-.5*delta if live else 0,radius if live else 0,"wave change")
        near(r["holding_total_j"],0 if live else delta,0 if live else radius,"holding work")
    for rank in range(ranks):
        d=rank_dir(root,rank)
        if rank!=owner:
            check(not records(d/f"b11-clocks-{rank}.csv") and not records(d/f"b11-events-{rank}.csv"),
                  "non-owner has native particles or marks")
        waves=records(d/f"b9-native-bins-rank-{rank}.csv")
        check(len(waves)==total_steps*len(seed),"incomplete owner or replica")
        for k,r in enumerate(waves):
            cut,idx=divmod(k,len(seed))
            check(int(r["interval"])==cut and int(r["bin"])==(idx if model=="resolved" else -1),
                  "misplaced owner readback")
            for t,label in ((cut,"before"),(cut+1,"after")):
                energy=seed[idx]
                if live:
                    net=cuts[t]["net"]
                    if model=="integrated": energy-=sum(net)/2
                    elif idx in bins: energy-=net[list(bins).index(idx)]/2
                near(r[f"magnetic_j_{label}"],energy,link_radius(energy),"active owner")
                near(r[f"inactive_j_{label}"],0,0,"inactive owner")
    if role=="pilot":
        audit_table(directory/f"b9-reduced-links-{owner}.csv",case)
    if role=="wall":
        for j in range(4):
            first=next(m for m in marks if m["marker"]==j)
            check((first["node"],first["to"],first["bin"])==((0,1,40) if j<2 else (3,2,38)),
                  "wrong planted wall departure")
            near(first["t"],50,link_radius(50),"first wall departure")
    return dict(marks=len(marks),endpoint_work_j=kinetic[total_steps]-kinetic[0],
                maximum_work_error_j=max(abs(kinetic[t]-kinetic[0]-cut["work"]) for t,cut in enumerate(cuts)))


def launch(args,out,role,case):
    model,branch,sign,live,key,ranks=case
    start=time.monotonic()
    folder=out/name(role,case)
    folder.mkdir()
    row=dict(check=folder.name,status="ERROR",ranks=ranks,seed=key)
    try:
        pred=forecast(model,sign,live,key,role=="wall")
        publish(folder/"prediction.json",pred)
        request=folder/"request.txt"
        native_model="integrated" if model=="integrated" else "wave-number-resolved"
        request.write_text(f"srcsep-b9-four-marker-v1 feedback-{sign}{'' if live else '-frozen'} "
                           f"{branch} 1 {'census' if role=='layout' else role} {key} {FIXTURE_SHA}\n")
        command=[args.mpiexec,"-n",str(ranks),str(args.amps),"--test","B11N01","--test-input",str(request),
                 "--test-output",str(folder/"report"),"--test-output-dir",str(folder/"artifacts"),
                 "--shock-model","analytical","--turbulence-model",native_model,
                 "--turbulence-source",STORAGE[native_model],"--coupling","off","--cascade","off","--reflection","off"]
        row["command"]=command
        before=time.monotonic()
        with (folder/"native.log").open("x") as log,tempfile.TemporaryDirectory(dir=folder) as cwd:
            proc=subprocess.run(command,cwd=cwd,env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"),
                                stdout=log,stderr=subprocess.STDOUT,timeout=args.timeout_s)
        row["native_wall_s"]=time.monotonic()-before
        result,=json.loads((folder/"report/results.json").read_text())["results"]
        if result["id"]!="B11N01" or result["status"]!="PASS" or proc.returncode:
            row.update(status=result["status"] if result["status"]!="PASS" else "ERROR",reason=result["message"])
        else:
            row.update(audit(folder,case,role,pred),status="PASS")
        row["hashes"]={str(p.relative_to(folder)):digest(p) for p in folder.rglob("*")
                       if p.is_file() and (p.suffix in (".json",".csv") or p==request)}
    except ArithmeticError as exc:
        row.update(status="FAIL",reason=str(exc))
    except (OSError,ValueError,KeyError,subprocess.TimeoutExpired) as exc:
        row.update(status="ERROR",reason=str(exc))
    row["process_wall_s"]=time.monotonic()-start
    publish(folder/"result.json",row)
    return row


def run(args):
    # Full-scoring launches require the frozen hour-two disposition. Bounded
    # wall probes and disjoint pilots never read a scored particle history.
    if args.suite not in ("wall","pilot"):
        raise ValueError("full census requires the separately certified campaign entry")
    args.amps=args.amps.resolve(strict=True)
    out=args.output_dir.resolve()
    out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic()
    rows=[]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures=[pool.submit(launch,args,out,args.suite,c) for c in cases(args.suite)]
        for done in as_completed(futures):
            row=done.result()
            print(row["status"],row["check"],row.get("reason",""),flush=True)
            rows.append(row)
            publish(out/"results.json",dict(results=sorted(rows,key=lambda r:r["check"]),suite=args.suite,
                    fixture_sha256=FIXTURE_SHA,build_revision=args.build_revision,executable_sha256=digest(args.amps),
                    elapsed_s=time.monotonic()-start))
    return int(any(r["status"]!="PASS" for r in rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps",required=True,type=Path)
    parser.add_argument("--build-revision",required=True)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--suite",choices=("wall","pilot"),required=True)
    parser.add_argument("--jobs",type=int,choices=range(1,9),default=1)
    parser.add_argument("--timeout-s",type=int,default=120)
    parser.add_argument("--mpiexec",default="mpiexec")
    raise SystemExit(run(parser.parse_args()))
