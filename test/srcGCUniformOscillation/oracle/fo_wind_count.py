"""Fixed-density full-orbit SW-1 marker-count experiment.

Run the existing physical and numerical gates with an identical cell RNG
stride on every count. See FO_WIND_HEATING_ATTRIBUTION.md for the contract.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from itertools import product
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from application_screen import read_packet, sha, write_json
from fo_warm_comparison import measure, name
from fo_wind_source import score_case
from fo_wind_heating import inspect_run

COUNTS = (16,64,256)
SEEDS = (101,203)
ARMS = ("advective","local-smoothed")
FRAMES = ("moving","rest")
CASES = tuple(product(COUNTS, SEEDS, ARMS, FRAMES))
STEPS = (2,4,8,16,32)
STRIDE = 8192
CARD = Path(__file__).resolve().parents[1]/"FO_WIND_HEATING_ATTRIBUTION.md"


def launch(args):
    """Reuse the authoritative packet bytes; only count, weight and stream prefix vary.

    The 16-marker legacy launcher normally omits a stride in its manifest.
    Pass the frozen stride explicitly, and check APP_LOAD from the running
    driver when scoring. Workers get separate process environments and files.
    """
    out = args.runs.resolve()
    out.mkdir()
    shutil.copyfile(CARD,out/"contract.md")
    archive, binary = args.archive.resolve(), args.binary.resolve(strict=True)
    packets = {}
    for seed in SEEDS:
        dst = out/f"seed{seed}"
        dst.mkdir()
        for frame in FRAMES:
            src = archive/"final-warm"/name((64,seed,"advective",frame))
            packet = src/"predictions.json"
            _, cfg = read_packet(packet,"smoke-"+frame)
            params = src/"application-screen.params"
            if sha(params)!=cfg["params_sha256"] or cfg["steps"]!=32 or cfg["seed"]!=seed:
                raise ValueError("wrong frozen wind parameters")
            if frame==FRAMES[0]:
                shutil.copyfile(packet,dst/"predictions.json")
            elif sha(packet)!=sha(dst/"predictions.json"):
                raise ValueError("moving/rest require the same physical packet")
            shutil.copyfile(params,dst/cfg["params_file"])
        packets[str(seed)] = sha(dst/"predictions.json")
    write_json(out/"plan.json",dict(cases=CASES, binary=sha(binary), revision=args.revision,
                                   packets=packets, contract=sha(CARD), counter_stride=STRIDE))
    def run(case):
        count, seed, arm, frame = case
        env = {k:v for k,v in os.environ.items() if not k.startswith("AMPS_SCREEN_")}
        env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm,AMPS_SCREEN_WIND_SOURCE="1",
                   AMPS_SCREEN_COUNTER_STRIDE=str(STRIDE),AMPS_SCREEN_MARKERS_PER_SPECIES=str(count),
                   OMPI_MCA_hwloc_base_binding_policy="none",OPENBLAS_NUM_THREADS="1")
        command = [sys.executable,"-B",str(Path(__file__).with_name("application_screen.py")),"run",
                   str(binary),str(out/f"seed{seed}"/"predictions.json"),"smoke-"+frame,str(out/name(case)),
                   "--ranks","4","--full-orbit","--ppc",str(count),"--revision",args.revision]
        rc = subprocess.run(command,env=env).returncode
        print(name(case),rc,flush=True)
        return rc
    # Start the costly count first, interleaving one small moving control to
    # catch setup errors early. Do not stop other cases on a single failure.
    ordered = sorted(CASES, key=lambda c:-c[0])
    ordered.insert(1,ordered.pop(ordered.index((16,101,"advective","moving"))))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        return int(any(list(pool.map(run,ordered))))


def slope(low, high):
    """A(N) ~ N^-p over a fourfold count increase; sign changes have no log slope."""
    if low == 0 or high == 0 or np.sign(low) != np.sign(high):
        return None
    return math.log(abs(low/high))/math.log(4.)


def analyze_case(archive, runs, output, case, plan):
    """Retain separate thermal, accounting, and two-step source verdicts."""
    label = name(case)
    directory = runs/label
    result = {}
    errors = {}
    plan_hash = plan["packets"][str(case[1])]
    if sha(directory/"predictions.json")!=plan_hash:
        raise ValueError("wind packet differs from count-scan plan")
    try:
        result["thermal"] = measure(directory,case,plan)
    except (ValueError, OSError, KeyError, IndexError) as exc:
        errors["thermal"] = str(exc)
    try:
        history = inspect_run(directory,case,plan)
        result["history"] = {k:history[k] for k in ("bounds_check","initial_total","max_solve_residual",
                                                    "first_5percent_crossing","manifest_sha256","stdout_sha256")}
        result["history"]["temperatures"] = {
            str(s):dict(local_parallel=history["local_parallel_percent"][s],
                        fixed_axis=history["fixed_temperature_percent"][s]) for s in STEPS}
    except (ValueError, OSError, KeyError, IndexError) as exc:
        errors["history"] = str(exc)
    try:
        result["source"] = score_case(archive,directory,case,output/"spectra",count_scan=True)
        spatial = result["source"]["spatial"]
        for quantity in ("short_charge_rms", "short_current_rms"):
            spatial["N_times_"+quantity+"_squared"] = case[0]*spatial[quantity]**2
    except (ValueError, OSError, KeyError, IndexError) as exc:
        errors["source"] = str(exc)
    result["errors"] = errors
    write_json(output/(label+".json"),result)
    return label, result


def trends(results):
    """Frame subtraction is done at equal N, estimator and seed, before fitting.

    The two runs have different bulk energies but each temperature is a variance
    about its own mean. A moving-minus-rest percentage-point difference compares
    two changes from their own initial temperatures. This is descriptive, since
    two seeds, nested draws and three finite N cannot establish a noise floor.
    """
    summary = {}
    for seed,arm in product(SEEDS,ARMS):
        rows, exponents = {}, {}
        for count in COUNTS:
            moving,rest = [results[name((count,seed,arm,f))] for f in FRAMES]
            if any(v["errors"] or v["thermal"]["startup"]!="PASS" for v in (moving,rest)):
                continue
            rows[count] = {}
            for frame,v in zip(FRAMES,(moving,rest)):
                sp = v["source"]["spatial"]
                rows[count][frame] = {q:sp[q] for q in ("short_charge_rms","short_current_rms",
                        "N_times_short_charge_rms_squared","N_times_short_current_rms_squared")}
            rows[count]["excess_local_parallel"] = {str(step):(
                np.array(moving["history"]["temperatures"][str(step)]["local_parallel"])-
                rest["history"]["temperatures"][str(step)]["local_parallel"]).tolist() for step in STEPS}
        for low,high in zip(COUNTS,COUNTS[1:]):
            if low not in rows or high not in rows:
                continue
            first,second=rows[low],rows[high]
            exponents[f"{low}-{high}"] = {
                frame:{q:slope(first[frame][q],second[frame][q]) for q in ("short_current_rms","short_charge_rms")}
                for frame in FRAMES}
            exponents[f"{low}-{high}"]["step32_excess_temperature"] = [
                slope(a,b) for a,b in zip(first["excess_local_parallel"]["32"],second["excess_local_parallel"]["32"])]
        summary[f"{arm}-{seed}"] = dict(by_count=rows,exponents=exponents)
    return summary


def summarize(archive, runs, output, previous, plan, results):
    issues = []
    # Every arm uses the same particles and fields at launch for its own frame.
    for count,seed,frame in product(COUNTS,SEEDS,FRAMES):
        arms=[results[name((count,seed,arm,frame))].get("thermal",{}) for arm in ARMS]
        if any("initial_bits" not in a for a in arms) or arms[0]["initial_bits"]!=arms[1]["initial_bits"]:
            issues.append(f"unverified matched initial state: {count}/{seed}/{frame}")
    # Bridge 64 to the previous larger campaign. Recompute the old short-band
    # RMS as total RMS times sqrt(band-power fraction); the earlier capture
    # ended at step 2. Temperatures are checked against its 32-step parent.
    prev = json.loads(previous.read_text())
    archived = json.loads((archive/"final-warm-result.json").read_text())["cases"]
    bridge = {}
    for case in (c for c in CASES if c[0]==64):
        k=name(case)
        row=results[k]
        if "source" not in row or "thermal" not in row:
            issues.append("missing 64-marker bridge "+k)
            continue
        old=prev["runs"][k]
        reference=old["work"]["difference"]["rms"]*math.sqrt(old["spatial"]["fraction_power_four_cells_or_shorter"])
        rerr=abs(row["source"]["spatial"]["short_current_rms"]/reference-1)
        terr=float(np.max(abs(np.array(row["thermal"]["local_parallel_percent"])-archived[k]["local_parallel_percent"])))
        bridge[k]=dict(short_current_relative_difference=rerr,temperature_difference_percentage_point=terr)
        if rerr>1e-8 or terr>1e-6:
            issues.append("64-marker replay differs from archived measurement "+k)
    thermal = [v.get("thermal",{}).get("status","ERROR") for v in results.values()]
    errors=sum(bool(v["errors"]) for v in results.values())
    verdict=dict(case_errors=errors,thermal={s:thermal.count(s) for s in ("PASS","FAIL","ERROR")},
                 source_pass=sum("source" in v for v in results.values()),linked_cases=len(results))
    summary=dict(status="ERROR" if issues or errors or "ERROR" in thermal else "COMPLETE",
                 counts=verdict, issues=issues, bridge=bridge, trends=trends(results),
                 current_contract=plan["contract"], previous_source_sha256=sha(previous))
    write_json(output/"summary.json",summary)
    return int(summary["status"]=="ERROR")


def score(args):
    archive,runs,output = (p.resolve() for p in (args.archive,args.runs,args.output))
    plan=json.loads((runs/"plan.json").read_text())
    if plan["contract"]!=sha(runs/"contract.md") or plan["cases"]!=list(map(list,CASES)) or plan["counter_stride"]!=STRIDE:
        raise ValueError("case matrix, stride or frozen card changed")
    output.mkdir()
    (output/"spectra").mkdir()
    results={}
    # Score the highest particle counts first so their more expensive particle
    # re-depositions can run concurrently. No concurrent writes share a case.
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        pending={pool.submit(analyze_case,archive,runs,output,c,plan):c for c in reversed(CASES)}
        for job in as_completed(pending):
            try:
                k,v=job.result()
            except (OSError,ValueError,KeyError,IndexError) as exc:
                k=name(pending[job])
                v=dict(errors={"inputs":str(exc)})
                write_json(output/(k+".json"),v)
            results[k]=v
            print(k,v.get("thermal",{}).get("status","ERROR"),v["errors"],flush=True)
    return summarize(archive,runs,output,args.previous_source,plan,results)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="action",required=True)
    for action in ("launch","score"):
        p=sub.add_parser(action)
        for k in ("archive","runs"):
            p.add_argument(k,type=Path)
        if action=="launch":
            p.add_argument("binary",type=Path)
            p.add_argument("revision")
        else:
            p.add_argument("output",type=Path)
            p.add_argument("--previous-source",type=Path,required=True)
        p.add_argument("--jobs",type=int,default=1)
    args=parser.parse_args()
    return launch(args) if args.action=="launch" else score(args)


if __name__=="__main__":
    sys.exit(main())
