#!/usr/bin/env python3
"""Reproduce three frozen linked V6/V7 controls without changing seeds."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess

import goce_drifting_slab as slab
from goce_slab_round3_runs import native_result


REPLAY_SET = (("V6", "goce-v6-round3-native-20261222", "dria-v6-mix"),
              ("V7", "goce-v7-round3-native-20261222", "diffuse-60-r1"),
              ("V7", "goce-v7-round3-native-20261222", "diffuse-60-r1-native"))


def load(path):
    return json.loads(path.read_text())


def prepare(archive, output, cpus):
    """Copy exact input bytes and keep the archived binary/selectors unchanged."""
    if len(cpus)!=len(REPLAY_SET) or len(set(cpus))!=len(cpus) or not set(cpus).issubset(os.sched_getaffinity(0)):
        raise ValueError("This replay needs three distinct available CPU lanes")
    output.mkdir(parents=True)
    jobs = {}
    for (test, source, name), cpu in zip(REPLAY_SET,cpus):
        plan_path = archive/source/"plan.json"
        original = archive/source/name
        spec = load(plan_path)["jobs"][name]
        destination = output/name
        destination.mkdir()
        for basename,key in (("slab.in","input_sha256"),("goce.bdf","mesh_sha256")):
            if slab.digest(original/basename)!=spec[key]:
                raise ValueError(f"Changed original input: {original/basename}")
            shutil.copyfile(original/basename,destination/basename)
        receipt = original/"result.json"
        if load(receipt)["status"]!="RECORDED" or (original/"run.status").read_text().strip()!="0":
            raise ValueError(f"Archived control did not complete: {original}")
        pin = ["taskset","--cpu-list",str(cpu)]
        # Use the same filename and selector as in the original run to
        # preserve the native receipt and stochastic execution path.
        command = pin+["mpiexec","-n","1","--bind-to","none"]+pin+[spec["executable"],"-i","slab.in","-case",spec["name"]]
        jobs[name] = dict(spec,test=test,cpu=cpu,command=command,original_result=str(receipt),
                          original_result_sha256=slab.digest(receipt),original_plan=str(plan_path),original_plan_sha256=slab.digest(plan_path))
    slab.write_json(output/"plan.json",dict(kind="same-seed-replay",science_weight=0,jobs=jobs,
                    driver_sha256=slab.digest(Path(__file__)),native_audit_sha256=slab.digest(Path(__file__).with_name("goce_slab_round3_runs.py"))))


def run(output):
    plan = load(output/"plan.json")
    if (slab.digest(Path(__file__))!=plan["driver_sha256"]
            or slab.digest(Path(__file__).with_name("goce_slab_round3_runs.py"))!=plan["native_audit_sha256"]):
        raise ValueError("Frozen driver or native audit source changed")
    with (output/"launch.receipt").open("x") as stream:
        stream.write(f"plan_sha256={slab.digest(output/'plan.json')}\n")

    def execute(entry):
        name, spec = entry
        work = output/name
        try:
            for path,key in ((work/"slab.in","input_sha256"),(work/"goce.bdf","mesh_sha256"),
                             (Path(spec["executable"]),"executable_sha256"),(Path(spec["build_receipt"]),"build_receipt_sha256"),
                             (Path(spec["original_result"]),"original_result_sha256"),(Path(spec["original_plan"]),"original_plan_sha256")):
                if slab.digest(path)!=spec[key]:
                    raise ValueError(f"Frozen replay digest changed: {path}")
            with (work/"run.log").open("x") as log:
                process = subprocess.run(spec["command"],cwd=work,env=dict(os.environ,OMP_NUM_THREADS="1"),
                                         stdout=log,stderr=subprocess.STDOUT)
            (work/"run.status").write_text(f"{process.returncode}\n")
            if process.returncode:
                raise ValueError(f"Native solver exited {process.returncode}")
            new = native_result(work,spec,spec["test"])
            old = load(Path(spec["original_result"]))
            checks = ("force_history_sha256","component_history_sha256","global_steps_s")
            if spec.get("variant")=="instrumented":
                checks += ("repeats","previous_repeats","budget")
            equality = {k:new[k]==old[k] for k in checks}
            result = dict(status="PASS" if all(equality.values()) else "FAIL", replay_only=True,
                          equality=equality, native_force_history_sha256=new["force_history_sha256"],
                          native_component_history_sha256=new["component_history_sha256"],
                          native_final_hits=new["total"]["hits"], native_final_drag_N=new["total"]["drag_N"])
        except (OSError,ValueError,KeyError,IndexError) as exc:
            result = dict(status="ERROR",replay_only=True,reason=str(exc))
        slab.write_json(work/"result.json",result)
        print(name,result["status"],flush=True)
        return name,result

    with ThreadPoolExecutor(max_workers=len(plan["jobs"])) as pool:
        results = dict(pool.map(execute,plan["jobs"].items()))
    slab.write_json(output/"report.json",dict(replay_only=True,independent_realizations=0,runs=results))
    return 0 if all(r["status"]=="PASS" for r in results.values()) else 1


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="action",required=True)
    plan = modes.add_parser("plan")
    plan.add_argument("archive",type=Path)
    plan.add_argument("output",type=Path)
    plan.add_argument("--cpus",nargs=3,type=int,default=[10,11,12])
    modes.add_parser("run").add_argument("output",type=Path)
    args = parser.parse_args()
    if args.action=="plan":
        prepare(args.archive.resolve(),args.output.resolve(),args.cpus)
    else:
        raise SystemExit(run(args.output.resolve()))
