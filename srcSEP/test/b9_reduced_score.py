"""Run the frozen four-marker B9 native census, layout check and evidence audit."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from hashlib import sha256
import json
import math
from pathlib import Path
import shutil
import time

from b9_reduced_entry import ROOT, contract_sources
from b9_reduced_paths import FIXTURE_SHA, forecast, EPS, link_radius
from run_b9_reduced import cases, name, launch, check
from run_b9_feedback_qualification import publish
from b11_benchmark_contract import digest


def read(path):
    return json.loads(path.read_text())


def verify_entry(d,exe):
    f=read(d/"freeze.json")
    w=read(d/"witnesses.json")
    check(f["fixture_sha256"]==FIXTURE_SHA and digest(exe)==f["executable_sha256"] and
          f["source_sha256"]=={str(p.relative_to(ROOT)):digest(p) for p in contract_sources()},
          "native or reference identity changed since fixture freeze")
    check(all(digest(d/path)==h for path,h in f["evidence"].items()),"changed entry evidence")
    check(w["status"]=="PASS" and not w["missing"] and len(w["witnesses"])==8 and
          w["freeze_sha256"]==digest(d/"freeze.json"),"incomplete or unbound capability witnesses")
    expected={name("census",c)+".json" for c in cases("census")}
    check(set(w["prediction_sha256"])==expected,"finite-key prediction set differs")
    return f,w


def resource_gate(d,f):
    # Use historical wall-time by suite with layout and overhead already
    # included. Preserve the input receipts. The full native-controls run
    # includes the B7 cap, B9 kernel and layout controls, and B10 variants.
    old=ROOT/"test_output/srcSEP"
    names={"b10-final-regressions":("b6-native-witness","b6-native-guards","b7-native-transport",
                                   "b8-native-rates","b9-native-exchange"),
           "b10-remaining-nightly-final":("b10-native-restart",),
           "b10-remaining-weekly-orchestrated":("legacy-native-controls",)}
    costs={}
    sources={}
    for folder,stages in names.items():
        path=old/folder/"run_all_test.json"
        sources[str(path)]=digest(path)
        steps={s["name"]:s for s in read(path)["steps"]}
        for stage in stages:
            row=steps[stage]
            check(row["status"]=="PASS" and row["seconds"]>0,"missing measured regression time")
            costs[stage]=row["seconds"]
    cv=old/"b9-review.gVD2J3/cv-fixtures"
    # Actual historical file span covers the 7 serial validation cases;
    # add a measured eight-way startup maximum per case conservatively.
    times=[p.stat().st_mtime for p in cv.rglob("*") if p.is_file()]
    costs["cv06-12"]=max(times)-min(times)+7*f["longest_timing_arm_s"]
    costs["two_rank_repeats"]=4*f["longest_timing_arm_s"]*2
    priced=sum(costs.values())*1.75
    mem=[line.split() for line in Path("/proc/meminfo").read_text().splitlines()]
    available=int(next(words[1] for words in mem if words[0]=="MemAvailable:"))*1024
    # The native 240-marker pilot measured 7.66 GiB per rank. Round up
    # to 8 GiB per slot and reserve 16 GiB of disk for temporary meshes.
    needed_memory=8*8*2**30
    space=shutil.disk_usage(d).free
    check(available>needed_memory and space>16*2**30,"insufficient RAM or disk for eight slots")
    check(priced<5400 and f["measured_matrix_s"]<=8*3600,"control or census forecast exceeds its window")
    return dict(control_costs_wall_s=costs,control_forecast_s=priced,cost_source_sha256=sources,
                available_memory_bytes=available,allocated_memory_bytes=needed_memory,
                free_disk_bytes=space,matrix_forecast_s=f["measured_matrix_s"])


def arm(args,d,out,role,case,witness):
    model,branch,sign,live,key,ranks=case
    canonical=name("census",(model,branch,sign,live,key,1))+".json"
    expected_hash=witness["prediction_sha256"][canonical]
    check(digest(d/"predicted"/canonical)==expected_hash,"archived trajectory changed")
    # Rebuild with precisely the same sorted compact contract serialization
    # used at entry. Any difference stops this launch before invoking MPI.
    pred=forecast(model,sign,live,key)
    encoded=(json.dumps(pred,indent=2,sort_keys=True,allow_nan=False)+"\n").encode()
    check(sha256(encoded).hexdigest()==expected_hash,"oracle drift before native launch")
    row=launch(args,out,role,case)
    check(digest(out/row["check"]/"prediction.json")==expected_hash,"wrong prediction under scored key")
    return row


def validated_rows(path,role):
    payload=read(path/"results.json")
    rows=payload["results"]
    required={name(role,c) for c in cases(role)}
    check(len(rows)==len(required) and {r["check"] for r in rows}==required,
          "missing, duplicated or unexpected native key/layout")
    for row in rows:
        case=path/row["check"]
        check(row["status"]=="PASS" and read(case/"result.json")==row,"incomplete native arm")
        check(all(digest(case/file)==h for file,h in row["hashes"].items()),"native artifact hash changed")
    return rows


def execute(args):
    d=args.campaign.resolve()
    args.amps=args.amps.resolve(strict=True)
    f,w=verify_entry(d,args.amps)
    args.build_revision=f["base_revision"]
    role=args.suite
    if role=="layout":
        validated_rows(d/"census","census")
    out=d/role
    out.mkdir()
    gate=resource_gate(d,f)
    publish(out/"resource-gate.json",gate)
    # GNU timeout isolates its managed MPI process group. Its TERM/KILL
    # deadlines precede the outer subprocess timeout and the campaign cut.
    wrapper=out/"bounded-mpiexec"
    wrapper.write_text("#!/bin/sh\nexec timeout --kill-after=3s 112s mpiexec \"$@\"\n")
    wrapper.chmod(0o755)
    args.mpiexec=str(wrapper)
    args.timeout_s=120
    start=time.monotonic()
    # The private build directory was created before configuration. Include
    # that time and every retry in the owner clock, even during development.
    origin=(d/"base-revision").stat().st_mtime
    remaining=origin+12*3600-time.time()
    budget=min(8*3600 if role=="census" else 5400,remaining-(7200 if role=="census" else 1800))
    check(budget>(gate["matrix_forecast_s"] if role=="census" else gate["control_costs_wall_s"]["two_rank_repeats"]),
          "campaign clock leaves insufficient time")
    rows=[]
    all_cases=list(cases(role))
    poolsize=8 if role=="census" else 4
    pending={}
    submitted=0
    disposition="RUNNING"
    reason=""
    def save():
        publish(out/"results.json",dict(scope=f["scope"],suite=role,status=disposition,reason=reason,
                freeze_sha256=digest(d/"freeze.json"),executable_sha256=f["executable_sha256"],
                case_count=len(all_cases),completed=len(rows),elapsed_s=time.monotonic()-start,
                results=sorted(rows,key=lambda r:r["check"])))
    with ThreadPoolExecutor(max_workers=poolsize) as pool:
        while submitted<len(all_cases) or pending:
            while disposition=="RUNNING" and submitted<len(all_cases) and len(pending)<poolsize:
                elapsed=time.monotonic()-start
                predicted=gate["matrix_forecast_s"]/len(all_cases) if role=="census" else f["longest_timing_arm_s"]/poolsize
                if len(rows)>=poolsize:
                    predicted=max(predicted,1.25*elapsed/len(rows))
                if elapsed+predicted*(len(all_cases)-len(rows))+120>budget:
                    disposition,reason="SKIP","dispatch forecast exceeds reserved time"
                    break
                c=all_cases[submitted]
                pending[pool.submit(arm,args,d,out,role,c,w)]=c
                submitted+=1
            if not pending:
                break
            done,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in done:
                c=pending.pop(future)
                try:
                    row=future.result()
                except (OSError,ValueError,ArithmeticError,KeyError) as exc:
                    row=dict(check=name(role,c),status="ERROR",reason=str(exc))
                rows.append(row)
                if row["status"]!="PASS":
                    disposition,reason=row["status"],row.get("reason","native arm failed")
            save()
            if len(rows)%32==0 or disposition!="RUNNING":
                print(role,len(rows),disposition,reason,flush=True)
    if len(rows)==len(all_cases) and all(r["status"]=="PASS" for r in rows):
        disposition="PASS"
    save()
    return int(disposition!="PASS")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign",type=Path,required=True)
    parser.add_argument("--amps",type=Path,required=True)
    parser.add_argument("--suite",choices=("census","layout"),required=True)
    raise SystemExit(execute(parser.parse_args()))
