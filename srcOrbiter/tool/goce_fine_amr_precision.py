#!/usr/bin/env python3
"""Repeat the GOCE finer-grid comparison at four times its earlier count."""

import argparse
import csv
from datetime import datetime, timezone
import math
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np

from goce_convergence_compile import (
    COMPILED_COUNT, COUNT_CARD, D3_SETTINGS, GENERATED_DATE, WEIGHT_SOURCE,
    copy_source_tree, generated_sources,
)
from goce_convergence_native import audit_native
from goce_expanded_convergence import ITERATIONS, RANKS, WINDOWS, check_hash, mt_reserved_seeds
from goce_numerical_invariance import (
    MESH, MIDPOINT, audit_job, canonical_volume_cells, contrast, evidence,
    physical_cpus, reopen, replace_once, run_case, verify_mpi_group, write_csv,
)
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json

PRIMARY=RUN_ROOT/"goce-convergence-mt-20261221"
ROUND2=RUN_ROOT/"goce-phase3a-round2-20261222"
FINE=RUN_ROOT/"goce-numerical-controls-normal-mt-20261221/replay-fixed/build-fine-cut-cell.json"
REPEATS=6
SEED=2015630000


def pick(path):
    return [job for job in read_json(path)["jobs"] if (job["case"],job["level"])==(MIDPOINT,"125")]


def prepare(root):
    primary=PRIMARY/"plan.json"
    previous=(primary,RUN_ROOT/"goce-phase3a-burn-in-20261222/burn-in-plan.json",
              ROUND2/"plan.json",ROUND2/"fixed-surface-plan.json",
              RUN_ROOT/"goce-phase3a-interior-injection-20261222/plan.json")
    reserved=mt_reserved_seeds() | {seed for file in previous for job in read_json(file)["jobs"]
                                    for seed in job["rank_seeds"]}
    reserved.update(range(2015300000,2015300030))
    reserved.update(range(2015400000,2015400030))
    jobs=[]
    for i in range(REPEATS):
        seed=SEED+i*RANKS
        ranks=list(range(seed,seed+RANKS))
        if reserved.intersection(ranks):
            raise ValueError(f"Overlapping seed identifiers at {seed}")
        reserved.update(ranks)
        jobs.append(dict(replicate=i+1,seed=seed,rank_seeds=ranks))
    template=ROUND2/"fine-cut-cell-rep1/input.json"
    reference=pick(primary)
    if len(reference)!=8:
        raise ValueError("Eight independent N125 baseline trajectories are required")
    root.mkdir()
    write_json(root/"plan.json",{
        "frozen_utc":datetime.now(timezone.utc).isoformat(),"case":MIDPOINT,"reference_count":125,
        "reference_plan_sha256":sha256(primary),"reference_fine_build_sha256":sha256(FINE),
        "compensated_speed_m_s":read_json(template)["characteristic_speed_m_s"],
        "compensated_fine_template_sha256":sha256(template),
        "iterations_requested":ITERATIONS,"windows":WINDOWS,"burn_in_moves":1574,"sample_moves":1000,
        "parent_v9_status_sha256":sha256(ROUND2/"analysis-final/contrasts.csv"),
        "shared_mesh_sha256":sha256(MESH),"reference_baseline":reference,
        "ranks":RANKS,"jobs":jobs,"screen":"Independent-seed pointwise two-standard-error contrast plus Welch interval",
        "motivation":"Check Round 2 finer-volume-grid transverse Y and Z sensitivity at four times the reference injection count.",
    })


def build(root,jobs):
    plan=read_json(root/"plan.json")
    check_hash(FINE,plan["reference_fine_build_sha256"])
    origin=read_json(FINE)
    reference=Path(origin["executable"]).parent
    check_hash(reference/"amps",origin["executable_sha256"])
    source=root/"fine-N125-build"
    copy_source_tree(reference,source)
    for file in D3_SETTINGS:
        path=source/file
        path.write_bytes(replace_once(path.read_bytes(),COUNT_CARD+b"500",COUNT_CARD+b"125"))
    command=["make",f"-j{jobs}","amps","LINK_SWMF_SHARED_LIB=on"]
    with (root/"build.log").open("x") as log:
        subprocess.run(command,cwd=source,stdout=log,stderr=subprocess.STDOUT,check=True)
    files=generated_sources(reference)
    if files!=generated_sources(source):
        raise ValueError("Generated file inventory changed")
    for file in sorted(files):
        original=GENERATED_DATE.sub(b"[DATE]",(reference/file).read_bytes())
        edited=GENERATED_DATE.sub(b"[DATE]",(source/file).read_bytes())
        if file==WEIGHT_SOURCE:
            original=replace_once(original,COMPILED_COUNT+b"500;",COMPILED_COUNT+b"125;")
        if original!=edited:
            raise ValueError(f"Only the particle normalization may change at {file}")
    write_json(root/"build.json",dict(origin,command=command,
                reference_build_sha256=plan["reference_fine_build_sha256"],
                reference_particle_number=125,executable=str(source/"amps"),
                executable_sha256=sha256(source/"amps"),only_generated_setting=str(WEIGHT_SOURCE)))


def run(root,rep):
    plan=read_json(root/"plan.json")
    check_hash(PRIMARY/"plan.json",plan["reference_plan_sha256"])
    check_hash(MESH,plan["shared_mesh_sha256"])
    job,=[item for item in plan["jobs"] if item["replicate"]==rep]
    archived=plan["reference_baseline"][0]
    reference=REPO/archived["directory"]
    deck_source=reference/"flight.in"
    conditions_source=reference/MIDPOINT/"conditions.json"
    check_hash(deck_source,archived["deck_sha256"])
    check_hash(conditions_source,archived["conditions_sha256"])
    receipt=read_json(root/"build.json")
    executable=Path(receipt["executable"])
    check_hash(executable,receipt["executable_sha256"])
    cores=physical_cpus()
    if len(cores)!=RANKS:
        raise ValueError("Six physical cores are required")
    verify_mpi_group(cores)
    path=root/f"rep{rep}"
    point=path/MIDPOINT
    native=point/MIDPOINT
    native.mkdir(parents=True)
    (point/"amps").symlink_to(executable)
    shutil.copyfile(MESH,native/"goce.bdf")
    speed=plan["compensated_speed_m_s"]
    deck=replace_once(deck_source.read_bytes(),f"seed = {archived['seed']}\n".encode(),f"seed = {job['seed']}\n".encode())
    deck=replace_once(deck,b"characteristic_speed_m_s = 11000\n",f"characteristic_speed_m_s = {speed:.17g}\n".encode())
    (path/"flight.in").write_bytes(deck)
    conditions=read_json(conditions_source)
    conditions["cases"]={MIDPOINT:job["seed"]}
    write_json(point/"conditions.json",conditions)
    inputs=dict(job,control="fine-amr-N125",seed=job["seed"],characteristic_speed_m_s=speed,
                deck_sha256=sha256(path/"flight.in"),conditions_sha256=sha256(point/"conditions.json"),
                iterations_requested=ITERATIONS,windows_iterations=WINDOWS,pooled_final_windows=1,
                injection_flux="normal-drift",rng="mersenne-twister")
    write_json(path/"input.json",inputs)
    write_json(path/"run-manifest.json",dict(inputs,executable_sha256=receipt["executable_sha256"],
                build_sha256=sha256(root/"build.json"),plan_sha256=sha256(root/"plan.json"),
                cpu_group=cores,ranks=RANKS,threads_per_rank=1))
    started=time.monotonic()
    if run_case(point,MIDPOINT,RANKS,cores,input_path="../../flight.in"):
        raise ValueError(f"AMPS exited nonzero at {path}")
    result=audit_job(path,read_json(PRIMARY/"plan.json")["wall"])
    evidence(path,result)
    if not result["reflected_escapes_observed"]:
        raise ValueError("No native reflected escapes were observed")
    plots=native/"PT/plots"
    result["volume_mesh_sha256"]=sha256(plots/"VolumeMesh.dat")
    result["wall_s_including_native_audit"]=time.monotonic()-started
    result["force_files_sha256"]={f:sha256(plots/f) for f in ("force.json","force-history.jsonl","force-components.jsonl")}
    write_json(path/"result.json",result)
    (plots/"OrbiterProjectionArea.dat").unlink(missing_ok=True)


def report(root,output):
    from goce_convergence_report import parameters_from_log

    plan=read_json(root/"plan.json")
    check_hash(PRIMARY/"plan.json",plan["reference_plan_sha256"])
    check_hash(ROUND2/"fine-cut-cell-rep1/input.json",plan["compensated_fine_template_sha256"])
    check_hash(ROUND2/"analysis-final/contrasts.csv",plan["parent_v9_status_sha256"])
    wall=read_json(PRIMARY/"plan.json")["wall"]
    reference_receipt=read_json(ROUND2/"baseline-exact-replay/result.json")
    with (PRIMARY/"analysis-final/run-metrics.csv").open(newline="") as stream:
        primary_audit={int(row["seed"]):row for row in csv.DictReader(stream)}
    old=[]
    initial_weights=None
    for archived in plan["reference_baseline"]:
        point=REPO/archived["directory"]/MIDPOINT
        native=point/MIDPOINT
        logs=native/"amps.log"
        conditions_path=point/"conditions.json"
        check_hash(conditions_path,archived["conditions_sha256"])
        conditions=read_json(conditions_path)
        expected={f"{name}_NRLMSIS" for name in conditions["species_number_density_m3"]}
        dt,weights=parameters_from_log(logs,expected)
        if any(not math.isclose(step,reference_receipt["step_s"],rel_tol=2e-7) for step in dt.values()):
            raise ValueError("Baseline time step differs from fixed-state setup")
        if initial_weights is None:
            initial_weights=weights
        if weights!=initial_weights:
            raise ValueError("Baseline settings vary across the assigned seeds")
        receipt=primary_audit[archived["seed"]]
        if receipt["status"]!="AUDITED" or receipt["case"]!=MIDPOINT or receipt["level"]!="125":
            raise ValueError("Expected an audited N125 independent baseline")
        for filename,label in (("force.json","force_sha256"),("force-history.jsonl","history_sha256"),
                               ("force-components.jsonl","components_sha256")):
            check_hash(native/"PT/plots"/filename,receipt[label])
        records=audit_native(point,conditions,wall=wall,deck_path=point.parent/"flight.in",
                             deck_sha256=archived["deck_sha256"],mesh_sha256=plan["shared_mesh_sha256"],
                             characteristic_speed_m_s=11000.0)
        old.append(records[-1]["total"]["force_N"])
    # The recorded grid was unchanged for the native N125 control. Compare
    # every emitted finer topology with the Round 2 physically matched grid.
    ref_native=ROUND2/"fine-cut-cell-rep1"/MIDPOINT/MIDPOINT/"PT/plots/VolumeMesh.dat"
    fine=read_json(ROUND2/"fine-cut-cell-rep1/result.json")
    check_hash(ref_native,fine["volumetric_mesh_sha256"])
    new=[]
    checks=[]
    for job in plan["jobs"]:
        path=root/f"rep{job['replicate']}"
        result=reopen(path,wall)
        volume=path/MIDPOINT/MIDPOINT/"PT/plots/VolumeMesh.dat"
        check_hash(volume,result["volume_mesh_sha256"])
        for name,digest in result["force_files_sha256"].items():
            check_hash(volume.parent/name,digest)
        same_grid=(result["volume_mesh_sha256"]==fine["volumetric_mesh_sha256"] or
                   canonical_volume_cells(volume)==canonical_volume_cells(ref_native))
        same_domain=result["bounds_m"]==reference_receipt["bounds_m"]
        same_projected_area=result["projected_area_m2"]==reference_receipt["projected_area_m2"]
        step=reference_receipt["step_s"]
        step_match=math.isclose(result["step_s"],step,rel_tol=2e-12)
        weights_match=all(math.isclose(initial_weights[name],w,rel_tol=2e-6)
                          for name,w in result["species_weights"].items())
        exposure=math.isclose(result["burn_in_s"],1574*step,rel_tol=2e-12) and math.isclose(
            result["sample_exposure_s"],1000*step,rel_tol=2e-12)
        if not (same_grid and same_domain and same_projected_area and step_match and weights_match and exposure):
            raise ValueError(f"Unmatched finer-grid settings at {path}")
        checks.append(dict(replicate=job["replicate"],seeds=str(job["rank_seeds"]),burn_in_ms=result["burn_in_s"]*1000,
                           exposure_ms=result["sample_exposure_s"]*1000,step_s=result["step_s"],
                           mesh_blocks=result["mesh_blocks"],sample_hits=result["sample_hits"],inventory_status="PASS",
                           wall_s_including_native_audit=result.get("wall_s_including_native_audit")))
        new.append(result["force_N"])
    directions=np.vstack((np.eye(3),-1e6*np.asarray(conditions["along_grf"])/conditions["mass_kg"]))
    outer=np.asarray(old)@directions.T
    finer=np.asarray(new)@directions.T
    output.mkdir()
    quantities=("force_x_N","force_y_N","force_z_N","deceleration_um_s2")
    write_csv(output/"contrasts.csv",[contrast("fine-minus-original-N125",name,outer[:,i],finer[:,i],True)
                                    for i,name in enumerate(quantities)])
    write_csv(output/"matched-repeats.csv",checks)
    write_json(output/"status.json",dict(ancestor_round2_misses_preserved=True,native_force_audits=len(new),
               independent_baseline_realizations=len(old),configuration="fixed GOCE 025, corrected inlet, DRIA, N125",
               plan_sha256=sha256(root/"plan.json"),scope="local finer-volume AMR repeat at original baseline exposure"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="command",required=True)
    for action in ("prepare","build","run","report"):
        mode=modes.add_parser(action)
        mode.add_argument("root",type=Path)
        if action=="build":
            mode.add_argument("--jobs",type=int,default=6)
        if action=="run":
            mode.add_argument("rep",type=int)
        if action=="report":
            mode.add_argument("output",type=Path)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.command=="prepare":
        prepare(root)
    elif args.command=="build":
        build(root,args.jobs)
    elif args.command=="run":
        run(root,args.rep)
    else:
        report(root,args.output.resolve())


if __name__=="__main__":
    main()
