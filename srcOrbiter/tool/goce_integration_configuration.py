#!/usr/bin/env python3
"""Verify an opt-in GOCE candidate through the normal uninstrumented build."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

import numpy as np

from goce_burn_in import REQUEST, SCHEDULE
from goce_convergence_compile import (
    COMPILED_COUNT, GLOBAL_CONFIG, RNG_HEADER, WEIGHT_SOURCE, build_settings,
)
from goce_control_convergence import replace_once
from goce_convergence_native import audit_native
from goce_convergence_report import MESH, parameters_from_log
from goce_expanded_convergence import RANKS, WINDOWS, check_hash, mt_reserved_seeds, required_injection_flux
from goce_sampling_convergence import MIDPOINT, REPO, RUN_ROOT, read_json, read_rows, sha256, write_json
from run_goce_interval import PILOT as CACHE_ROOT, verify_mpi_group
from run_gracefo_sample import mpi_prefix, physical_cpus, run_case

APP="goce-integration-n500"
PRIMARY=RUN_ROOT/"goce-convergence-mt-20261221"
ROUND2=RUN_ROOT/"goce-phase3a-round2-20261222"
FINE=RUN_ROOT/"goce-phase3a-round3-amr-N125-20261222"
INDEPENDENT_SEED=2015640000
REFERENCE_SPEED_M_S=11000.0  # Archived GOCE time-step control, verified against the native echo.
SOURCE_FILES=("srcOrbiter/BoundaryInjection.cpp","srcOrbiter/NormalFlux.h","srcOrbiter/main.cpp",
              "srcOrbiter/OrbiterRuntimeInput.cpp","srcOrbiter/Orbiter.cpp","srcOrbiter/ForceRecord.cpp",
              "src/pic/pic_mover_force_free_cut_surface.cpp","input/species.input","input/goce-flight.conf")
JOB_KEYS=("independent","historical-prefix")


def revision(path):
    return subprocess.check_output(["git","-C",str(path),"rev-parse","HEAD"],text=True).strip()


def prepare(root):
    # Receipt paths are relative to this checkout so that the integration
    # index can verify them without depending on a private build pathname.
    if REPO not in root.parents:
        raise ValueError("Select an output directory under the AMPS checkout")
    reference=read_json(PRIMARY/"plan.json")
    historical,=[job for job in reference["jobs"]
                if (job["case"],job["level"],job["replicate"])==(MIDPOINT,"500",1)]
    metric,=[row for row in read_rows(PRIMARY/"analysis-final/run-metrics.csv")
             if row["status"]=="AUDITED" and row["case"]==MIDPOINT and
             row["level"]=="500" and int(row["seed"])==historical["seed"]]
    previous=(PRIMARY/"plan.json",RUN_ROOT/"goce-phase3a-burn-in-20261222/burn-in-plan.json",
              ROUND2/"plan.json",ROUND2/"fixed-surface-plan.json",
              RUN_ROOT/"goce-phase3a-interior-injection-20261222/plan.json",FINE/"plan.json")
    reserved=mt_reserved_seeds() | {seed for file in previous for job in read_json(file)["jobs"]
                                    for seed in job["rank_seeds"]}
    reserved.update(range(2015300000,2015300030))
    reserved.update(range(2015400000,2015400030))
    independent=list(range(INDEPENDENT_SEED,INDEPENDENT_SEED+RANKS))
    if reserved.intersection(independent):
        raise ValueError("Previously used rank seed identifier in the independent integration control")
    if reference["rng"]!="mersenne-twister" or required_injection_flux(reference)!="normal-drift":
        raise ValueError("The historical prefix requires the corrected normal-flux MT archive")
    root.mkdir()
    private_tree=root/"production"
    jobs={
        "independent":dict(seed=INDEPENDENT_SEED,rank_seeds=independent,iterations=REQUEST,windows=SCHEDULE,
                           pool=3,cache_policy="fresh volume/normal initialization"),
        "historical-prefix":dict(seed=historical["seed"],rank_seeds=historical["rank_seeds"],iterations=375,
                                 windows=WINDOWS[:5],pool=1,cache_policy="exact archived initialization inputs"),
    }
    caches={path.name:sha256(path) for path in sorted((CACHE_ROOT/"dria-1").glob("amr.sig=*.bin"))}
    if len(caches)!=3:
        raise ValueError("The archive's three AMR initialization inputs are required for an exact prefix attempt")
    write_json(root/"plan.json",{
        "frozen_utc":datetime.now(timezone.utc).isoformat(), "case":MIDPOINT,
        "source_revisions":{name:revision(path) for name,path in (("amps",REPO),("share",REPO/"share"),("util",REPO/"util"))},
        "source_files_sha256":{name:sha256(REPO/name) for name in SOURCE_FILES},
        "archive_plan_sha256":sha256(PRIMARY/"plan.json"),"historical_job":historical,
        "historical_force_files_sha256":{"force-history.jsonl":metric["history_sha256"],
            "force-components.jsonl":metric["components_sha256"],"force.json":metric["force_sha256"]},
        "wall":reference["wall"],"mesh_sha256":sha256(MESH),"archive_cache_sha256":caches,
        "candidate_sha256":sha256(FINE/"candidate-final/candidate.json"),
        "private_build_root":str(private_tree),"reference_particle_normalization":500,
        "mpi_ranks":RANKS,"threads_per_rank":1,"characteristic_speed_m_s":REFERENCE_SPEED_M_S,
        "jobs":jobs,"qualification":"OPEN","production_configuration_frozen":False,
    })


def extract_archive(repo,rev,where):
    """Use pinned tracked sources. The normal build does not touch the parent checkout."""
    where.mkdir(parents=True,exist_ok=False)
    with subprocess.Popen(["git","-C",str(repo),"archive","--format=tar",rev],stdout=subprocess.PIPE) as archive:
        try:
            subprocess.run(["tar","-xf","-","-C",str(where)],stdin=archive.stdout,check=True)
        finally:
            archive.stdout.close()
        if archive.wait():
            raise ValueError(f"Could not export source revision {rev} in {repo}")


def effective_macro(source,name):
    values=re.findall(rf"(?m)^\s*#\s*define\s+{re.escape(name)}[ \t]+([^\n]+)",source)
    if not values:
        raise ValueError(f"Generated macro {name} was not defined")
    return values[-1].strip()


def build(root,jobs,resume_install=False):
    plan=read_json(root/"plan.json")
    tree=Path(plan["private_build_root"])
    revisions=plan["source_revisions"]
    if resume_install:
        if (root/"build.json").exists() or (tree/"Makefile.def").exists() or not (root/"build-step-2.log").exists():
            raise ValueError("Resume is restricted to the failed fresh-tree installation preflight")
        failed=root/"installation-preflight-error"
        failed.mkdir()
        for previous in root.glob("build-step-*.log"):
            previous.rename(failed/previous.name)
    else:
        extract_archive(REPO,revisions["amps"],tree)
        extract_archive(REPO/"share",revisions["share"],tree/"share")
        extract_archive(REPO/"util",revisions["util"],tree/"util")
    for name,digest in plan["source_files_sha256"].items():
        check_hash(tree/name,digest)
    parent=(tree/"input/goce-flight.conf").read_bytes()
    (tree/f"input/{APP}.conf").write_bytes(build_settings(parent,"500","mersenne-twister",True))
    commands=[
        ["./Config.pl","-install=s","-compiler=gfortran,gcc_mpicc",f"-application={APP}","-spice-path=nospice","-spice-kernels=nospice",
         "-model-data-path=.","-amps-test=on","-openmp=off"],
        ["make",f"-j{jobs}","share_lib"],["make",f"-j{jobs}","amps","LINK_SWMF_SHARED_LIB=on"],
    ]
    for i,command in enumerate(commands):
        with (root/f"build-step-{i+1}.log").open("x") as log:
            subprocess.run(command,cwd=tree,stdout=log,stderr=subprocess.STDOUT,check=True)
    # The requested switches must appear in generated sources and the
    # normal stock BoundaryInjection implementation. No tracer overlays.
    global_config=(tree/GLOBAL_CONFIG).read_text()
    rng=(tree/RNG_HEADER).read_text()
    definitions={
        "normal_flux":effective_macro(global_config,"AMPS_ORBITER_NORMAL_FLUX"),
        "mover":effective_macro(global_config,"_PIC_PARTICLE_MOVER__COMPILED_INTEGRATOR_"),
        "collisions":effective_macro(global_config,"_PIC__PARTICLE_COLLISION_MODEL__MODE_"),
        "rng":effective_macro(rng,"_RND_MODE_"),
    }
    if definitions!={"normal_flux":"_PIC_MODE_ON_","mover":"PIC::Mover::ForceFreeCutSurface",
                    "collisions":"_PIC_MODE_OFF_","rng":"_RND_MODE_MERSENNE_TWISTER_"}:
        raise ValueError(f"Generated production settings mismatch: {definitions}")
    if (COMPILED_COUNT+b"500;") not in (tree/WEIGHT_SOURCE).read_bytes():
        raise ValueError("Generated particle normalization is not N500")
    generated=("build/main/BoundaryInjection.cpp","build/main/main.cpp",
               "build/pic/pic_mover_force_free_cut_surface.cpp")
    if any(re.search(rb"GoceConvergenceInventory|GOCE_TRANSPORT_OBSERVER|GOCE_INTERIOR_PLAN|GOCE_SUBDIVISION",
                     (tree/path).read_bytes()) for path in generated):
        raise ValueError("The mainline integration must be uninstrumented")
    for name,digest in plan["source_files_sha256"].items():
        check_hash(tree/name,digest)
    formats={"gfortran":["gfortran","--version"],"mpi":["mpiexec","--version"]}
    write_json(root/"build.json",{
        "status":"PASS","commands":commands,"source_revisions":revisions,"compiled_switches":definitions,
        "compiler_versions":{key:subprocess.check_output(args,text=True).splitlines()[0] for key,args in formats.items()},
        "executable":str(tree/"amps"),"executable_sha256":sha256(tree/"amps"),
        "generated_sha256":{str(path):sha256(tree/path) for path in (*generated,GLOBAL_CONFIG,RNG_HEADER,WEIGHT_SOURCE)},
        "source_sha256":plan["source_files_sha256"],"swmf_share_library_sha256":sha256(tree/"share/lib/libSHARE.a"),
        "build_deck_sha256":sha256(tree/f"input/{APP}.conf"),"plan_sha256":sha256(root/"plan.json"),
    })


def preflight_and_run(root,label):
    plan=read_json(root/"plan.json")
    check_hash(PRIMARY/"plan.json",plan["archive_plan_sha256"])
    check_hash(FINE/"candidate-final/candidate.json",plan["candidate_sha256"])
    job=plan["jobs"][label]
    historical=plan["historical_job"]
    point=REPO/historical["directory"]
    source=point/"flight.in"
    condition_source=point/MIDPOINT/"conditions.json"
    check_hash(source,historical["deck_sha256"])
    check_hash(condition_source,historical["conditions_sha256"])
    check_hash(MESH,plan["mesh_sha256"])
    binary_receipt=read_json(root/"build.json")
    check_hash(root/"plan.json",binary_receipt["plan_sha256"])
    executable=Path(binary_receipt["executable"])
    check_hash(executable,binary_receipt["executable_sha256"])
    cores=physical_cpus()
    if len(cores)!=RANKS:
        raise ValueError("Use exactly six physical cores")
    verify_mpi_group(cores)
    path=root/label
    local=path/MIDPOINT
    native=local/MIDPOINT
    native.mkdir(parents=True)
    (local/"amps").symlink_to(executable)
    shutil.copyfile(MESH,native/"goce.bdf")
    if label=="historical-prefix":
        for name,digest in plan["archive_cache_sha256"].items():
            origin=CACHE_ROOT/"dria-1"/name
            check_hash(origin,digest)
            shutil.copyfile(origin,native/name)
    deck=replace_once(source.read_bytes(),f"seed = {historical['seed']}\n".encode(),
                      f"seed = {job['seed']}\n".encode())
    deck=replace_once(deck,b"iterations = 1575\n",f"iterations = {job['iterations']}\n".encode())
    deck_path=path/"flight.in"
    deck_path.write_bytes(deck)
    conditions=read_json(condition_source)
    conditions["cases"]={MIDPOINT:job["seed"]}
    write_json(local/"conditions.json",conditions)
    command=mpi_prefix(RANKS,cores)+["../amps","-i","../../flight.in","-case",MIDPOINT,"--check-input"]
    resolved=native/"preflight.log"
    settings=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    with resolved.open("x") as log:
        subprocess.run(command,cwd=native,stdout=log,stderr=subprocess.STDOUT,env=settings,check=True)
    canonical=resolved.read_text()
    if (f"! case={MIDPOINT}" not in canonical or not re.search(
            rf"(?m)^\s*seed\s*=\s*{job['seed']}\s*$",canonical) or not re.search(
            rf"(?m)^\s*iterations\s*=\s*{job['iterations']}\s*$",canonical)):
        raise ValueError("The native input preflight did not resolve the planned GOCE inputs")
    if (native/"PT/plots/force-history.jsonl").exists():
        raise ValueError("The source preflight must finish before producing model particles")
    write_json(path/"run-manifest.json",dict(job,case=MIDPOINT,cores=cores,
               build_sha256=sha256(root/"build.json"),deck_sha256=sha256(deck_path),sha256_conditions=sha256(local/"conditions.json"),
               executable_sha256=binary_receipt["executable_sha256"],mesh_sha256=plan["mesh_sha256"],preflight_sha256=sha256(resolved),
               preflight_command=command,mpi_ranks=RANKS,threads_per_rank=1))
    started=time.monotonic()
    if run_case(local,MIDPOINT,RANKS,cores,input_path="../../flight.in"):
        raise ValueError(f"AMPS failed at {path}")
    log=(native/"amps.log").read_text()
    if "GOCE normal-flux injection enabled" not in log:
        raise ValueError("No runtime evidence that the corrected flux was enabled")
    unexpected=("GOCE_CONVERGENCE_INVENTORY","GOCE_TRANSPORT_OBSERVER","GOCE_INTERIOR_PLAN")
    if any(label in log for label in unexpected):
        raise ValueError("Unexpected experimental observer output from the normal solver")
    known_species={f"{name}_NRLMSIS" for name in conditions["species_number_density_m3"]}
    steps,weights=parameters_from_log(native/"amps.log",known_species)
    arch_steps,arch_weights=parameters_from_log(point/MIDPOINT/MIDPOINT/"amps.log",known_species)
    if steps!=arch_steps or weights!=arch_weights:
        raise ValueError("Native time step or weight differs from the archived fixed GOCE state")
    history=audit_native(local,conditions,wall=plan["wall"],deck_path=deck_path,deck_sha256=sha256(deck_path),
                         mesh_sha256=plan["mesh_sha256"],characteristic_speed_m_s=REFERENCE_SPEED_M_S,
                         iterations_requested=job["iterations"],sample_windows=tuple(job["windows"]))
    plots=native/"PT/plots"
    archive_plots=point/MIDPOINT/MIDPOINT/"PT/plots"
    check_hash(plots/"VolumeMesh.dat",sha256(archive_plots/"VolumeMesh.dat"))
    chosen=history[-job["pool"]:]
    # Pool equal exposure intervals. Native hit covariance is conditional
    # on this run. Independent replicates supply the between-run variance.
    if len({record["sample_length_iterations"] for record in chosen}) != 1:
        raise ValueError("Cannot average native force windows of unequal exposure")
    force=np.mean([record["total"]["force_N"] for record in chosen],axis=0)
    cov=np.sum([record["total"]["force_covariance_N2"] for record in chosen],axis=0)/job["pool"]**2
    direction=-1e6*np.array(conditions["along_grf"])/conditions["mass_kg"]
    projected=float(force@direction)
    result={
        "status":"PASS","seed_purpose":"INDEPENDENT_CONTROL" if label=="independent" else "SAME_SEED_HISTORICAL_PREFIX",
        "native_force_body_N":force.tolist(),"native_along_track_deceleration_um_s2":projected,
        "conditional_hit_sigma_um_s2":math.sqrt(float(direction@cov@direction)),
        "species_step_s":steps,"species_weights":weights,
        "pooled_window_iterations":[record["sample_length_iterations"] for record in chosen],
        "sample_hits":sum(record["total"]["hits"] for record in chosen),
        "projection_area_m2":history[-1]["projected_area_m2"],"rank_seeds":job["rank_seeds"],
        "native_volume_mesh_sha256":sha256(plots/"VolumeMesh.dat"),"observed_wall_s_with_audit":time.monotonic()-started,
        "result_files_sha256":{name:sha256(plots/name) for name in (
            "force.json","force-history.jsonl","force-components.jsonl","drag-coefficient-test.dat")},
    }
    if label=="historical-prefix":
        comparison={}
        for name,digest in plan["historical_force_files_sha256"].items():
            check_hash(archive_plots/name,digest)
            if name=="force.json":
                continue
            previous=(archive_plots/name).read_bytes().splitlines()
            new=(plots/name).read_bytes().splitlines()
            prefix=previous[:len(new)]
            mismatches=[]
            for i,(before,after) in enumerate(zip(prefix,new)):
                if before!=after:
                    a,b=json.loads(before),json.loads(after)
                    changed=sorted(k for k in a.keys() | b.keys() if a.get(k)!=b.get(k))
                    mismatches.append({"index":i,"different_fields":changed})
            comparison[name]={"prefix_bytes_equal":prefix==new,"differences":mismatches}
        result["historical_prefix_files"]=comparison
        result["historical_prefix_status"]="EXACT" if all(x["prefix_bytes_equal"] for x in comparison.values()) else "DIFFERENT"
    write_json(path/"result.json",result)


def finalize(root):
    plan=read_json(root/"plan.json")
    build_receipt=root/"build.json"
    build=read_json(build_receipt)
    independent=read_json(root/"independent/result.json")
    prefix=read_json(root/"historical-prefix/result.json")
    if (build["status"],independent["status"],prefix["status"])!=("PASS","PASS","PASS"):
        raise ValueError("The clean linked checks did not all execute and pass native audit")
    check_hash(Path(build["executable"]),build["executable_sha256"])
    check_hash(root/"plan.json",build["plan_sha256"])
    for label,data in (("independent",independent),("historical-prefix",prefix)):
        manifest=read_json(root/label/"run-manifest.json")
        native=root/label/MIDPOINT/MIDPOINT
        check_hash(build_receipt,manifest["build_sha256"])
        check_hash(root/label/"flight.in",manifest["deck_sha256"])
        for file,digest in data["result_files_sha256"].items():
            check_hash(native/"PT/plots"/file,digest)
        # At startup Orbiter generates the volume topology under its
        # provisional signature and renames it. The normals and center-node
        # measures are the two archived inputs that affect exact replay.
        log=(native/"amps.log").read_text()
        if label=="historical-prefix":
            for name,digest in plan["archive_cache_sha256"].items():
                if name.endswith(".mesh.bin"):
                    continue
                check_hash(native/name,digest)
                if f"{name} is found: loading" not in log and f"({name}) is found: loading" not in log:
                    raise ValueError(f"Historical runtime did not load {name}")
        elif ("Binary file with the external normals is not found: generating" not in log
              or "the calculated volume data file is not found: generating" not in log):
            raise ValueError("The independent runtime did not regenerate the initialization caches")
    def bound(path):
        return {"path":str(path.relative_to(REPO)),"sha256":sha256(path)}
    write_json(root/"integration-receipt.json",{
        "status":"PASS","case":MIDPOINT,
        "normal_production_build":dict(status=build["status"],evidence=bound(build_receipt),
                                       source_revision=build["source_revisions"]["amps"],
                                       compiled_switches=build["compiled_switches"],
                                       executable_sha256=build["executable_sha256"]),
        "independent_native_control":dict(status=independent["status"],evidence=bound(root/"independent/result.json"),
                                          deceleration_um_s2=independent["native_along_track_deceleration_um_s2"],
                                          native_hit_sigma_um_s2=independent["conditional_hit_sigma_um_s2"],
                                          initialization="regenerated surface normals and center-node measures",
                                          independent_realizations=1),
        "historical_prefix_replay":dict(status=prefix["historical_prefix_status"],
                                        evidence=bound(root/"historical-prefix/result.json"),
                                        initialization="loaded archived surface normals and center-node measures",
                                        adds_independent_realization=False),
        "qualification":{"status":"OPEN","target_precision_percent":0.2,"production_configuration_frozen":False,
                         "retained_limits":["The 0.2% precision target remains open","Earlier V8/V9 and startup flags remain recorded",
                                            "This is one GOCE state and does not score observations"]},
        "qualification_archive":{"path":str((FINE/"candidate-final/candidate.json").relative_to(REPO)),
                                 "sha256":plan["candidate_sha256"]},
    })


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="command",required=True)
    for command in ("prepare","build","run","finalize"):
        sub=modes.add_parser(command)
        sub.add_argument("root",type=Path)
        if command=="build":
            sub.add_argument("--jobs",type=int,default=6)
            sub.add_argument("--resume-install",action="store_true")
        if command=="run":
            sub.add_argument("label",choices=JOB_KEYS)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.command=="prepare":
        prepare(root)
    elif args.command=="build":
        build(root,args.jobs,args.resume_install)
    elif args.command=="run":
        preflight_and_run(root,args.label)
    else:
        finalize(root)


if __name__=="__main__":
    main()
