"""Freeze B9 entry evidence and predicted witnesses before any scored native arm."""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import time

from b11_benchmark_contract import digest
from b9_reduced_paths import FIXTURE, FIXTURE_SHA, PHYSICS, fixture, forecast, plasma, chain
from run_b9_feedback_qualification import publish
from run_b9_reduced import cases, name, check
from b9_reduced_reference import certify

ROOT=PHYSICS.parents[2]


def contract_sources():
    scripts=("b9_reduced_paths.py","b9_reduced_entry.py","run_b9_reduced.py",
             "b9_keyed_replay.py","b11_frozen_shadow.py","b11_benchmark_contract.py")
    references=("b9_reduced_reference.py","b9_reduced_campaign_sizing.py","b9_occupancy_reference.py",
                "b9_reduced_fixture.json","b6_legacy_fixture.json","b6_legacy_slab_fixture.json",
                "B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md","B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md")
    return [*(ROOT/"srcSEP/test"/s for s in scripts),*(PHYSICS/s for s in references)]


def key_inventory(paths,directory):
    # Audit archived B9/B11 native request headers, plus the explicitly
    # retired review/sizing ranges. The search includes all request files
    # under the evidence root and reads no native scoring outcome.
    scored={c[4] for c in cases("census")}
    controls={c[4] for row in ("pilot","wall") for c in cases(row)}
    found={}
    for lo,hi in fixture()["retired_reduced_development_ranges"]:
        check(not any(lo<=k<=hi for k in scored|controls),"retired key overlap")
    check(not scored & controls,"scored/control key overlap")
    for entry in paths.read_text().splitlines():
        p=Path(entry).resolve()
        if directory in p.parents:
            continue
        raw=p.read_bytes()
        if not raw.startswith((b"srcsep-b9-",b"srcsep-b11-")):
            continue
        words=raw.decode().split()
        nums={int(x) for x in words if x.isdecimal()}
        check(not nums & (scored|controls),f"prior B9/B11 request reuses a key: {p}")
        found[str(p)]=digest(p)
    check(bool(found),"missing historical request inventory")
    return found


def predict_witnesses(directory):
    """Natural witnesses use fixed keys only. A paid live/frozen difference
    is a change in a marked transition or its batch, with nonzero work.
    A change only in the floating-point event time cannot pass this gate.
    """
    rows={}
    predicted={}
    for model,branch,sign in itertools.product(("integrated","resolved"),(1,-1),("growth","damping")):
        w={}
        for k in range(fixture()["keys_per_direction"]):
            key=fixture()["census_first_key_by_direction"][str(branch)]+k
            arms={}
            for live in (False,True):
                case=(model,branch,sign,live,key,1)
                pred=forecast(model,sign,live,key)
                arms[live]=pred
                path=directory/(name("census",case)+".json")
                publish(path,pred)
                predicted[path.name]=digest(path)
                for m in pred["events"]:
                    if m["node"]==(3 if sign=="growth" else 0):
                        w.setdefault("starting_wall",(key,live,m))
                    w.setdefault("fired",(key,live,m))
                for t,(old,new) in enumerate(zip(pred["cuts"],pred["cuts"][1:])):
                    for j,d in enumerate(new["depths"]):
                        if d>new["depth_error"][j]:
                            w.setdefault("cutoff",(key,live,t+1,j,d))
                        i=new["nodes"][j]
                        if live and t+1<24 and d>new["depth_error"][j] and abs(
                                old["hazards"][i]-new["hazards"][i])>1e-12*old["hazards"][i]:
                            w.setdefault("changed_hazard",(key,t+1,j,d,old["hazards"][i],new["hazards"][i]))
            a,b=arms[True],arms[False]
            check(a["events"][:sum(m["cut"]==1 for m in a["events"])]==
                  b["events"][:sum(m["cut"]==1 for m in b["events"])],"different first-batch predictions")
            histories=[]
            for pred in (a,b):
                by_batch=defaultdict(list)
                for m in pred["events"]:
                    by_batch[m["cut"],m["marker"]].append((m["node"],m["to"],m["bin"],m["payment"]))
                histories.append(by_batch)
            for t,j in sorted(set(histories[0])|set(histories[1])):
                lm,fm=(hist[t,j] for hist in histories)
                if t>1 and lm!=fm:
                    w.setdefault("feedback",(key,t,j,lm,fm))
        rows[f"{model}/b{branch}/{sign}"]=w
    return predicted,rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign",required=True,type=Path)
    parser.add_argument("--walls",required=True,type=Path)
    parser.add_argument("--pilot",required=True,type=Path)
    parser.add_argument("--amps",required=True,type=Path)
    parser.add_argument("--historical-requests",required=True,type=Path)
    args=parser.parse_args()
    d=args.campaign.resolve()
    freeze=d/"freeze.json"
    if freeze.exists():
        raise FileExistsError("B9 freeze already exists; retain the original decision")
    executable=args.amps.resolve(strict=True)
    suites={}
    for role,path in (("wall",args.walls),("pilot",args.pilot)):
        r=json.loads((path/"results.json").read_text())
        expect={name(role,c) for c in cases(role)}
        check(len(r["results"])==len(expect) and {row["check"] for row in r["results"]}==expect and
              all(row["status"]=="PASS" for row in r["results"]),"incomplete wall or timing probes")
        check(r["executable_sha256"]==digest(executable) and r["fixture_sha256"]==FIXTURE_SHA,
              "entry executable or fixture differs")
        suites[role]=r
    elapsed=suites["pilot"]["elapsed_s"]
    peak=max(r["process_wall_s"] for r in suites["pilot"]["results"])
    matrix=max(1.25*elapsed*32,1.25*peak*(1024/6.24+1))
    check(peak<=120 and matrix<=28800,"measured matrix exceeds budget")
    publish(d/"historical-key-inventory.json",key_inventory(args.historical_requests,d))
    reference=certify(args.pilot)
    publish(d/"ideal-certificate.json",reference)
    margins={n:r["margin_j"] for n,r in reference["contrasts"].items()}
    tree=executable.parent
    # Pin the actual generated translation units, headers, libraries and
    # configuration. Distinguish this private build from the base git SHA.
    files={str(p.relative_to(tree)):digest(p) for p in (tree/"build").rglob("*")
           if p.is_file() and p.suffix in (".h",".hpp",".cpp",".c",".cc",".a")}
    for f in ("Makefile","Makefile.def","Makefile.local","Makefile.conf",
              "share/lib/libSHARE.a","sep_reduced_front__field_line.input"):
        files[f]=digest(tree/f)
    for f in ("util/sep_b9_native_validation.cpp","util/sep_b9_legacy_exchange.cpp",
              "util/sep_b9_legacy_exchange.h"):
        check(digest(ROOT/"srcSEP"/f)==files["build/main/"+f],"compiled B9 input differs")
    publish(d/"build-inputs.json",files)
    incidence={role:[name(role,c) for c in cases(role)] for role in ("wall","pilot","census","layout")}
    publish(d/"case-inventory.json",incidence)
    # This owner decision and fixture precede replay of either declared key
    # domain. Publish all thresholds before producing any witness trajectory.
    scope="stationary-four-marker/finite-native-64-per-direction-and-independent-exponential-law"
    publish(freeze,dict(scope=scope,decision="B9 owner, 9 and 10 December 2026",
                        created_unix=time.time(),margins_j=margins,
                        executable_sha256=digest(executable),base_revision=suites["pilot"]["build_revision"],
                        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in contract_sources()},
                        fixture_sha256=FIXTURE_SHA,platform=platform.platform(),
                        evidence={f:digest(d/f) for f in ("build-inputs.json","case-inventory.json",
                                  "historical-key-inventory.json","ideal-certificate.json")},
                        measured_matrix_s=matrix,longest_timing_arm_s=peak,
                        free_disk_bytes=shutil.disk_usage(d).free))
    predictions=d/"predicted"
    predictions.mkdir()
    hashes,witnesses=predict_witnesses(predictions)
    required={"starting_wall","fired","cutoff","changed_hazard","feedback"}
    missing={p:sorted(required-set(w)) for p,w in witnesses.items() if required-set(w)}
    publish(d/"witnesses.json",dict(freeze_sha256=digest(freeze),witnesses=witnesses,
                                   prediction_sha256=hashes,missing=missing,
                                   status="SKIP" if missing else "PASS"))
    print("coverage", "SKIP" if missing else "PASS",missing,flush=True)
    return int(bool(missing))


if __name__=="__main__":
    raise SystemExit(main())
