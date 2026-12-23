#!/usr/bin/env python3
"""Exercise fixed-mesh GOCE injection distances on a checked interior box."""

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import subprocess

import numpy as np

from goce_convergence_compile import GENERATED_DATE, copy_source_tree, generated_sources
from goce_numerical_invariance import (
    BURN_IN, CACHE_ROOT, MESH, MIDPOINT, REQUEST, SCHEDULE, RANKS, REPEATS,
    REFERENCE_SPEED_M_S, audit_job, check_hash, contrast, evidence, mt_reserved_seeds,
    physical_cpus, reopen, replace_once, run_case, sha256, verify_mpi_group, write_csv, write_json,
)
from goce_sampling_convergence import REPO, RUN_ROOT, read_json

ROUND2=RUN_ROOT/"goce-phase3a-round2-20261222"
HEADER=REPO/"srcOrbiter/test/GoceInteriorInjection.inc"
SEED=2015620000
SOURCE_MAIN=Path("srcOrbiter/main.cpp")
SOURCE_BOUNDARY=Path("srcOrbiter/BoundaryInjection.cpp")


def main_source(original):
    announce=b"namespace GoceInteriorInjection { void install(); void report(); }\n"
    original=replace_once(original,b"namespace GoceConvergenceInventory {",announce+b"namespace GoceConvergenceInventory {")
    anchor=b"  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::AdjustParticleWeight_ConstantWeightOverTimeStep_KeepMinParticleWeight(s);"
    original=replace_once(original,anchor,anchor+b"\n  GoceInteriorInjection::install();")
    anchor=b"    GoceConvergenceInventory::Write();"
    return replace_once(original,anchor,anchor+b"\n    GoceInteriorInjection::report();")


def boundary_source(original):
    anchor=b"}  // namespace\n"
    original=replace_once(original,anchor,anchor+b'\n#include "GoceInteriorInjection.inc"\n')
    start=b"long int Orbiter::UpstreamBC::BoundingBoxInjection(int spec,"
    stop=b"long int Orbiter::UpstreamBC::BoundingBoxInjection(cTreeNodeAMR"
    first,remainder=original.split(start)
    injector,tail=remainder.split(stop)
    injector=replace_once(injector,
        b"PIC::Mesh::mesh->ExternalBoundaryBlock(startNode,ExternalFaces)==_EXTERNAL_BOUNDARY_BLOCK_",
        b"GoceInteriorInjection::select(startNode,ExternalFaces)")
    anchor=b"         ModelParticlesInjectionRate*=startNode->GetBlockFaceSurfaceArea(nface)/ParticleWeight;"
    injector=replace_once(injector,anchor,anchor+b"\n"
        b"         GoceInteriorInjection::record(startNode,nface,spec,ModelParticlesInjectionRate,LocalTimeStep,ParticleWeight);")
    anchor=b"           nInjectedParticles++;"
    injector=replace_once(injector,anchor,anchor+b"\n           ++GoceInteriorInjection::draws[nface][spec];")
    return first+start+injector+stop+tail


def prepare(root):
    previous=read_json(ROUND2/"plan.json")
    fixed=read_json(ROUND2/"fixed-surface-plan.json")
    burn=read_json(BURN_IN/"burn-in-plan.json")
    reserved=mt_reserved_seeds() | {seed for run in (*previous["jobs"],*fixed["jobs"],*burn["jobs"])
                                   for seed in run["rank_seeds"]}
    jobs=[]
    for index,label in enumerate(("probe",*(f"rep{i}" for i in range(1,REPEATS+1)))):
        seed=SEED+index*RANKS
        ranks=list(range(seed,seed+RANKS))
        if reserved.intersection(ranks):
            raise ValueError(f"Seed collision at {seed}")
        reserved.update(ranks)
        jobs.append(dict(label=label,seed=seed,rank_seeds=ranks))
    root.mkdir()
    write_json(root/"plan.json",{
        "frozen_utc":datetime.now(timezone.utc).isoformat(),"case":MIDPOINT,"domain_inset_fraction":1/8,
        "inner_outer_face_area_ratio":9/16,"reference_count":31.25,"jobs":jobs,
        "round2_plan":str(ROUND2/"plan.json"),"round2_plan_sha256":sha256(ROUND2/"plan.json"),
        "baseline_build_sha256":sha256(ROUND2/"build-baseline.json"),"mesh_sha256":sha256(MESH),
        "burn_in_plan_sha256":sha256(BURN_IN/"burn-in-plan.json"),
        "main_windows":SCHEDULE,"main_iterations":REQUEST,"probe_windows":(25,),
        "ranks":RANKS,"threads_per_rank":1,"compiled_header_sha256":sha256(HEADER),
        "comparison":"Independent-seed conditional force and deceleration two-SE screen",
    })


def build(root,jobs,retry_guard=False,refresh_generated=False):
    plan=read_json(root/"plan.json")
    receipt_path=ROUND2/"build-baseline.json"
    check_hash(receipt_path,plan["baseline_build_sha256"])
    base=read_json(receipt_path)
    reference=Path(base["executable"]).parent
    check_hash(reference/"amps",base["executable_sha256"])
    tree=root/"inner-build"
    examined=((SOURCE_MAIN,Path("build/main/main.cpp"),main_source),
              (SOURCE_BOUNDARY,Path("build/main/BoundaryInjection.cpp"),boundary_source))
    injected=tree/"srcOrbiter"/HEADER.name
    if retry_guard:
        check_hash(injected,plan["compiled_header_sha256"])
        corrected=replace_once(injected.read_bytes(),b"_PIC_BC__OPEN_FLOW_INJECTION__MODE_==_PIC_MODE_OFF_,",
                                b"_PIC_BC__OPEN_FLOW_INJECTION__MODE_==_PIC_BC__OPEN_FLOW_INJECTION__MODE_OFF_,")
        if HEADER.read_bytes()!=corrected or (root/"build.json").exists():
            raise ValueError("Retry is restricted to the unexecuted open-flow OFF enum guard correction")
        attempts=root/"compile-guard-error"
        attempts.mkdir()
        shutil.copyfile(root/"plan.json",attempts/"plan.json")
        shutil.copyfile(injected,attempts/HEADER.name)
        (root/"build.log").rename(attempts/"build.log")
        plan["first_guard_header_sha256"]=plan["compiled_header_sha256"]
        plan["compiled_header_sha256"]=sha256(HEADER)
        write_json(root/"plan.json",plan)
        shutil.copyfile(HEADER,injected)
        # The configuration cache normally keys only on the input deck's
        # timestamp. Force a normal regeneration when this source changes.
        (tree/"build").rename(attempts/"generated")
    elif refresh_generated:
        if "first_guard_header_sha256" not in plan or (root/"build.json").exists():
            raise ValueError("Only an unexecuted source-guard retry may refresh the generated tree")
        check_hash(injected,plan["compiled_header_sha256"])
        check_hash(tree/"build/main"/HEADER.name,plan["first_guard_header_sha256"])
        retry=root/"cached-generation-error"
        retry.mkdir()
        (root/"build.log").rename(retry/"build.log")
        (tree/"build").rename(retry/"generated")
    else:
        check_hash(HEADER,plan["compiled_header_sha256"])
        copy_source_tree(reference,tree)
        shutil.copyfile(HEADER,injected)
        for relative,_,transform in examined:
            source=tree/relative
            source.write_bytes(transform(source.read_bytes()))
    command=["make",f"-j{jobs}","amps","LINK_SWMF_SHARED_LIB=on"]
    with (root/"build.log").open("x") as log:
        subprocess.run(command,cwd=tree,stdout=log,stderr=subprocess.STDOUT,check=True)
    check_hash(tree/"build/main"/HEADER.name,plan["compiled_header_sha256"])
    new_header=Path("build/main")/HEADER.name
    files=generated_sources(reference)
    if generated_sources(tree)!=files | {new_header}:
        raise ValueError("Generated source inventory changed unexpectedly")
    transformations={generated:transform for _,generated,transform in examined}
    hashes={}
    for relative in sorted(files):
        before=GENERATED_DATE.sub(b"[DATE]",(reference/relative).read_bytes())
        after=GENERATED_DATE.sub(b"[DATE]",(tree/relative).read_bytes())
        expected=transformations[relative](before) if relative in transformations else before
        if expected!=after:
            raise ValueError(f"Unexpected generated source difference at {relative}")
        if before!=after:
            hashes[str(relative)]=sha256(tree/relative)
    write_json(root/"build.json",dict(base,command=command,reference_build_sha256=sha256(receipt_path),
                  executable=str(tree/"amps"),executable_sha256=sha256(tree/"amps"),generated_changes=hashes,
                  interior_source_header_sha256=plan["compiled_header_sha256"]))


def record(path,name):
    prefix=name+" "
    line,=[line for line in path.read_text().splitlines() if line.startswith(prefix)]
    return json.loads(line[len(prefix):])


def audit_inlet(path,outcome,windows,count):
    log=path/MIDPOINT/MIDPOINT/"amps.log"
    plan=record(log,"GOCE_INTERIOR_PLAN")
    data=record(log,"GOCE_INTERIOR_COUNTS")
    nsteps=sum(windows)
    rates=data["rates"]
    budgets={item["name"]:item["injected"] for item in outcome["species_inventory"]}
    if plan["blocks"]<=0 or len(plan["tile_counts"])!=6 or min(plan["tile_counts"])<=0 or len(rates)!=6*len(budgets):
        raise ValueError("Incomplete inner-box tile and rate evidence")
    ids={(row["face"],row["species"]) for row in rates}
    if ids!={(face,name) for face in range(6) for name in budgets}:
        raise ValueError("Duplicate or missing face/species records")
    for row in rates:
        k=row["face"]
        # Geometric area scaling is independent of the injector's face loop.
        if not math.isclose(row["inner_flux_s"],row["outer_flux_s"]*9/16,rel_tol=2e-13):
            raise ValueError("Inner source rate violates the fixed-box area ratio")
        if not math.isclose(row["lambda_sum"],row["models_per_step"]*nsteps,rel_tol=2e-11):
            raise ValueError(f"Integrated inner injection rate disagrees at face {k}")
        expected=nsteps*plan["tile_counts"][k] if row["models_per_step"]>0 else 0
        if row["tile_calls"]!=expected:
            raise ValueError(f"A face/species tile was missed or counted twice at face {k}")
    for species,native_draws in budgets.items():
        rows=[row for row in rates if row["species"]==species]
        mean=math.fsum(row["models_per_step"] for row in rows)
        if not math.isclose(mean,count*9/16,rel_tol=2e-12):
            raise ValueError("Baseline species weights do not scale correctly with the inset")
        if sum(row["draws"] for row in rows)!=native_draws:
            raise ValueError("Inner draw ledger disagrees with native species particle inventory")
        # This stochastic check is descriptive. The exact accounting gates
        # use the rate integral, tile count and particle count identities.
        for row in rows:
            lam=row["lambda_sum"]
            row["poisson_residual_in_sigma"]=(row["draws"]-lam)/math.sqrt(lam) if lam>0 else None
    if nsteps==sum(SCHEDULE) and data["owner_change_tile_visits"]<=0:
        raise ValueError("A long run did not exercise an injection tile after MPI redistribution")
    return dict(plan=plan,steps=nsteps,**data)


def run(root,label):
    plan=read_json(root/"plan.json")
    choice,=[job for job in plan["jobs"] if job["label"]==label]
    check_hash(Path(plan["round2_plan"]),plan["round2_plan_sha256"])
    old=read_json(Path(plan["round2_plan"]))
    original=ROUND2/"baseline-exact-replay"
    base=read_json(original/"result.json")
    if not base["same_seed_replay_exact"]:
        raise ValueError("Outer source control did not reproduce archived force outputs")
    check_hash(MESH,plan["mesh_sha256"])
    build_path=root/"build.json"
    build_receipt=read_json(build_path)
    executable=Path(build_receipt["executable"])
    check_hash(executable,build_receipt["executable_sha256"])
    cores=physical_cpus()
    if len(cores)!=RANKS:
        raise ValueError("Use six physical cores")
    verify_mpi_group(cores)
    run=root/label
    point=run/MIDPOINT
    native=point/MIDPOINT
    native.mkdir(parents=True)
    (point/"amps").symlink_to(executable)
    shutil.copyfile(MESH,native/"goce.bdf")
    caches=read_json(original/"run-manifest.json")["cache_sha256"]
    for name,digest in caches.items():
        source=CACHE_ROOT/"dria-1"/name
        check_hash(source,digest)
        shutil.copyfile(source,native/name)
    source=original/"flight.in"
    inputs0=read_json(original/"input.json")
    check_hash(source,inputs0["deck_sha256"])
    deck=replace_once(source.read_bytes(),f"seed = {inputs0['seed']}\n".encode(),f"seed = {choice['seed']}\n".encode())
    iterations=1 if label=="probe" else plan["main_iterations"]
    deck=replace_once(deck,b"iterations = 1575\n",f"iterations = {iterations}\n".encode())
    (run/"flight.in").write_bytes(deck)
    conditions=read_json(original/MIDPOINT/"conditions.json")
    conditions["cases"]={MIDPOINT:choice["seed"]}
    write_json(point/"conditions.json",conditions)
    windows=plan["probe_windows"] if label=="probe" else plan["main_windows"]
    inputs=dict(choice,control="interior-injection",characteristic_speed_m_s=REFERENCE_SPEED_M_S,
                iterations_requested=iterations,windows_iterations=windows,pooled_final_windows=1 if label=="probe" else 3,
                deck_sha256=sha256(run/"flight.in"),conditions_sha256=sha256(point/"conditions.json"),
                rng="mersenne-twister",injection_flux="normal-drift")
    write_json(run/"input.json",inputs)
    write_json(run/"run-manifest.json",dict(inputs,cpu_group=cores,rank_count=RANKS,threads_per_rank=1,
               executable_sha256=build_receipt["executable_sha256"],build_receipt_sha256=sha256(build_path),
               plan_sha256=sha256(root/"plan.json"),source_geometry_sha256=plan["mesh_sha256"],cache_sha256=caches))
    if run_case(point,MIDPOINT,RANKS,cores,input_path="../../flight.in"):
        raise ValueError(f"AMPS failed in {run}")
    audit=audit_job(run,old["wall"])
    evidence(run,audit)
    volume=native/"PT/plots/VolumeMesh.dat"
    check_hash(volume,base["volumetric_mesh_sha256"])
    if base["species_weights"]!=audit["species_weights"] or base["step_s"]!=audit["step_s"] or base["bounds_m"]!=audit["bounds_m"]:
        raise ValueError("Same-mesh ambient step or species weights changed")
    if base["projected_area_m2"]!=audit["projected_area_m2"]:
        raise ValueError("The fixed-body projected area changed")
    audit["inlet"]=audit_inlet(run,audit,windows,plan["reference_count"])
    audit["volumetric_mesh_sha256"]=sha256(volume)
    write_json(run/"result.json",audit)
    (native/"PT/plots/OrbiterProjectionArea.dat").unlink(missing_ok=True)


def report(root,output):
    plan=read_json(root/"plan.json")
    archive=BURN_IN/"burn-in-plan.json"
    check_hash(archive,plan["burn_in_plan_sha256"])
    wall=read_json(ROUND2/"plan.json")["wall"]
    results=[]
    for selection in plan["jobs"]:
        if selection["label"]=="probe":
            continue
        path=root/selection["label"]
        result=reopen(path,wall)
        inlet=audit_inlet(path,result,plan["main_windows"],plan["reference_count"])
        if inlet!=result["inlet"] or not result["reflected_escapes_observed"]:
            raise ValueError("Boundary source or reflected escape evidence changed")
        results.append(result)
    baseline=[]
    baseline_windows=[]
    for job in read_json(archive)["jobs"]:
        if (job["case"],job["level"])!=(MIDPOINT,"31.25"):
            continue
        path=REPO/job["directory"]
        outcome=read_json(path/"burn-in-result.json")
        history=path/MIDPOINT/MIDPOINT/"PT/plots/force-history.jsonl"
        check_hash(history,outcome["force_files_sha256"]["force-history.jsonl"])
        if outcome["status"]!="AUDITED":
            raise ValueError("Expected an audited independent baseline")
        windows=[json.loads(line) for line in history.read_text().splitlines()]
        if [row["sample_length_iterations"] for row in windows]!=plan["main_windows"]:
            raise ValueError("The archived outer sampling periods differ from the inner design")
        baseline.append(np.mean([row["total"]["force_N"] for row in windows[-3:]],axis=0))
        baseline_windows.append(outcome["windows"])
    if len(baseline)!=8 or len(results)!=REPEATS:
        raise ValueError("Full reference and control samples are required")
    step=results[0]["step_s"]
    for result in results:
        if not math.isclose(result["burn_in_s"],2574*step,rel_tol=2e-12) or not math.isclose(
                result["sample_exposure_s"],3000*step,rel_tol=2e-12):
            raise ValueError("Matched long-window force exposure is missing")
    conditions=read_json(root/"rep1"/MIDPOINT/"conditions.json")
    directions=np.vstack((np.eye(3),-1e6*np.asarray(conditions["along_grf"])/conditions["mass_kg"]))
    base=np.asarray(baseline)@directions.T
    data=np.asarray([row["force_N"] for row in results])@directions.T
    v=("force_x_N","force_y_N","force_z_N","deceleration_um_s2")
    output.mkdir()
    write_csv(output/"contrasts.csv",[contrast("interior-minus-outer",name,base[:,i],data[:,i],True)
                                     for i,name in enumerate(v)])
    write_csv(output/"inlet.csv",[dict(rep=i+1,**row) for i,result in enumerate(results) for row in result["inlet"]["rates"]])
    # Equal native windows reveal startup changes separately from the
    # prescribed pooled late comparison. These means are descriptive.
    timeline=[]
    for index,width in enumerate(plan["main_windows"]):
        row=dict(window=index,sampling_slots=width)
        for source,samples in (("outer",baseline_windows),("inner",[result["windows"] for result in results])):
            for field in ("hits","deceleration_um_s2"):
                row[f"{source}_mean_{field}"]=float(np.mean([windows[index][field] for windows in samples]))
        timeline.append(row)
    write_csv(output/"matched-window-history.csv",timeline)
    write_json(output/"status.json",{
        "independent_outer_realizations":len(base),"interior_realizations":len(results),
        "tile_counts":results[0]["inlet"]["plan"]["tile_counts"],
        "owner_change_tile_visits":[result["inlet"]["owner_change_tile_visits"] for result in results],
        "burn_in_s":results[0]["burn_in_s"],"sample_exposure_s":results[0]["sample_exposure_s"],
        "native_volume_mesh_sha256":results[0]["volumetric_mesh_sha256"],
    })


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="command",required=True)
    for name in ("prepare","build","run","report"):
        command=modes.add_parser(name)
        command.add_argument("root",type=Path)
        if name=="build":
            command.add_argument("--jobs",type=int,default=6)
            command.add_argument("--retry-guard",action="store_true")
            command.add_argument("--refresh-generated",action="store_true")
        elif name=="run":
            command.add_argument("label")
        elif name=="report":
            command.add_argument("output",type=Path)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.command=="prepare":
        prepare(root)
    elif args.command=="build":
        build(root,args.jobs,args.retry_guard,args.refresh_generated)
    elif args.command=="run":
        run(root,args.label)
    else:
        report(root,args.output.resolve())


if __name__=="__main__":
    main()
