#!/usr/bin/env python3
"""Run linked B9 transaction and frozen-snapshot scattering fixtures."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import statistics

from run_b6_native_guards import run_case


MUTANT_ASSERTIONS = {
    "fixed-host-momentum": ("coupled", "message=B9 encoded particle and wave energy disagree"),
    "velocity-only-edge": ("edge", "message=B9 encoded orbit and pitch state disagree"),
    "missing-particle-clock": ("coupled", "B9 native link rate disagrees with independent physical clocks"),
}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--ranks", nargs="+", type=int, default=[1,2])
    parser.add_argument("--workers", nargs="+", type=int, default=[1])
    modes=["growth","damping","coupled","frozen","off","peer-refusal","two-branches","gap","edge"]
    feedback_modes=["feedback-growth","feedback-damping","feedback-growth-frozen","feedback-damping-frozen"]
    parser.add_argument("--modes", nargs="+", default=modes, choices=modes+feedback_modes)
    parser.add_argument("--pilot-replicates",type=int,default=1)
    parser.add_argument("--replicas-per-node",type=int,default=3)
    parser.add_argument("--host-dt",type=int,choices=[100,50,25],default=100)
    parser.add_argument("--density",type=int,choices=[250,600],default=250,
                        help="SEP number density per m³ in the feedback pilot")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout-s", type=int, default=240)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--expect-mutant",choices=MUTANT_ASSERTIONS,
                        help="require the named planted defect to reach its detecting assertion")
    args=parser.parse_args()
    if min(*args.ranks,*args.workers,args.jobs,args.timeout_s,args.pilot_replicates,
           args.replicas_per_node)<=0 or args.replicas_per_node>32:
        parser.error("need positive layout, timeout and replica counts, with at most 32 replicas per node")
    if args.expect_mutant and args.modes!=[MUTANT_ASSERTIONS[args.expect_mutant][0]]:
        parser.error("select only the named mutant's detecting mode")
    output=args.output_dir.resolve()
    exe=args.amps.resolve(strict=True)
    output.mkdir(parents=True)
    tasks=[]
    for ranks in args.ranks:
        for workers in args.workers:
            for model,source in (("integrated","self-consistent-integrated"),
                                 ("wave-number-resolved","self-consistent-spectral")):
                for mode in args.modes:
                    if mode=="edge" and model=="integrated":
                        continue  # Internal spectral owner boundaries exist only in resolved storage.
                    signs=((1,1),(1,-1),(-1,1),(-1,-1)) if mode in ("growth","damping") else ((1,1),)
                    for branch,orientation in signs:
                        base_seed=91701 if args.density==250 else 92701
                        seeds=range(base_seed,base_seed+args.pilot_replicates) if mode in feedback_modes else [0]
                        for seed in seeds:
                            name=f"{model}-{mode}-b{branch}-o{orientation}-n{ranks}-w{workers}-s{seed}"
                            tasks.append((name,model,source,mode,branch,orientation,ranks,workers,seed))

    def run(task):
        name,model,source,mode,branch,orient,ranks,workers,seed=task
        case_dir=output/name
        case_dir.mkdir()
        request=case_dir/"request.txt"
        operands=f" {args.host_dt} {args.replicas_per_node} {seed}" if seed else ""
        protocol="srcsep-b9-native-v1"
        if seed and args.density!=250:
            protocol="srcsep-b9-native-v2"
            operands+=f" {args.density}"
        request.write_text(f"{protocol} {mode} {branch} {orient}{operands}\n")
        report=case_dir/"report"
        command=[args.mpiexec,"-n",str(ranks),str(exe),"--test","B9N01",
                 "--test-input",str(request),"--test-output-dir",str(case_dir/"artifacts"),
                 "--test-output",str(report),"--shock-model","analytical",
                 "--turbulence-model",model,"--turbulence-source",source,
                 "--coupling","off","--reflection","off","--cascade","off"]
        result=[]
        def score(code,text):
            path=report/"results.json"
            if args.expect_mutant:
                _,assertion=MUTANT_ASSERTIONS[args.expect_mutant]
                # A native refusal aborts before a report; a wrong-clock
                # build must reach B9N01's independent rate assertion.
                if path.exists():
                    row,=json.loads(path.read_text())["results"]
                    matching=row["id"]=="B9N01" and row["status"]=="FAIL" and row["message"]==assertion
                else:
                    matching=assertion.startswith("message=") and assertion in text
                if code!=0 and matching:
                    return "PASS",assertion
                return "FAIL","planted defect did not reach the selected assertion"
            if seed and code!=0 and not path.exists() and "message=B9 batch exceeds available wave energy" in text:
                # The host stops on the collective typed refusal before
                # the test callback can write its report. This is a
                # physical sizing outcome, not an MPI startup error.
                return "FAIL","feedback batch refused: finite wave budget"
            row,=json.loads(path.read_text())["results"]
            if row["id"]!="B9N01":
                return "ERROR","unexpected linked registry ID"
            if code==0 and row["status"]=="PASS":
                return "PASS",row["message"]
            return row["status"] if row["status"] in ("FAIL","SKIP") else "ERROR",row["message"]
        env=dict(os.environ, OMP_NUM_THREADS=str(workers))
        env.setdefault("OMPI_MCA_hwloc_base_binding_policy","none")
        run_case(result,case_dir,env,name,command,score,timeout=args.timeout_s)
        row=result[0]
        row.update(model=model,mode=mode,branch=branch,orientation=orient,ranks=ranks,workers=workers,seed=seed)
        row["request_sha256"]=sha256(request.read_bytes()).hexdigest()
        row["log"]=str(Path(name)/row["log"])
        if row["status"]=="PASS" and not args.expect_mutant:
            linked=json.loads((report/"results.json").read_text())["results"][0]
            row["metrics"]={m["name"]:m["value"] for m in linked["metrics"]}
        return row
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows=list(pool.map(run,tasks))
    # Paired pilot contrasts estimate sampling noise. Each arm shares the
    # initial quadrature and hazard keys. A pilot contributes sizing
    # evidence and does not qualify any feedback significance criterion.
    metrics={(row["model"],row["mode"],row["ranks"],row["workers"],row["seed"]):
             row["metrics"] for row in rows if row["seed"] and row["status"]=="PASS"}
    pilot={}
    expected={}
    for row in rows:
        mode=row["mode"]
        if not row["seed"] or mode.endswith("-frozen"):
            continue
        key=f"{row['model']}:{mode}:n{row['ranks']}:w{row['workers']}"
        expected[key]=expected.get(key,0)+1
    for (model,mode,ranks,workers,seed), value in metrics.items():
        other=metrics.get((model,mode+"-frozen",ranks,workers,seed))
        if other:
            key=f"{model}:{mode}:n{ranks}:w{workers}"
            pilot.setdefault(key,[]).append(value["streaming_change_per_m2_s"]-
                                             other["streaming_change_per_m2_s"])
    smoke={}
    for row in rows:
        if row["status"]=="PASS" and not row["seed"] and not args.expect_mutant:
            key=(row["model"],row["mode"],row["branch"],row["orientation"])
            smoke.setdefault(key,[]).append(row)
    layout_mismatch=[{"case":key,"ranks":one["ranks"],"workers":one["workers"]}
                     for key, group in smoke.items() for one in group[1:]
                     if one["metrics"]!=group[0]["metrics"]]
    (output/"results.json").write_text(json.dumps({"schema":1,"revision":args.build_revision,
        "executable":str(exe),"executable_sha256":sha256(exe.read_bytes()).hexdigest(),
        "host_step_s":args.host_dt,"replicas_per_node":args.replicas_per_node,"density_per_m3":args.density,
        "expected_mutant":args.expect_mutant,"layout_mismatches":layout_mismatch,
        "paired_pilot":{k:{"attempted_pairs":n,"accepted_pairs":len(pilot.get(k,[])),
                           "contrasts_per_m2_s":pilot.get(k,[]),
                           "mean":statistics.mean(pilot[k]) if len(pilot.get(k,[]))==n else None,
                           "stdev":statistics.stdev(pilot[k]) if len(pilot.get(k,[]))==n and n>1 else None}
                        for k,n in expected.items()},
        "results":rows},indent=2)+"\n")
    return int(bool(layout_mismatch) or any(row["status"]!="PASS" for row in rows))


if __name__=="__main__":
    raise SystemExit(main())
