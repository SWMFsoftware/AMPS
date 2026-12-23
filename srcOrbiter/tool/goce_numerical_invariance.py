#!/usr/bin/env python3
"""Run matched GOCE numerical controls at the fixed 025 development state."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from scipy.stats import t

from goce_burn_in import REQUEST, SCHEDULE
from goce_control_convergence import (
    CACHE_ROOT, MIDPOINT, REFERENCE_SPEED_M_S, add_diagnostics, audit_job, replace_once,
)
from goce_convergence_compile import (
    COMPILED_COUNT, COUNT_CARD, D3_SETTINGS, GENERATED_DATE, GLOBAL_CONFIG,
    RNG_HEADER, WEIGHT_SOURCE, copy_source_tree, generated_sources,
)
from goce_convergence_inventory import (
    GENERATED_PATHS, instrument_boundary, instrument_buffer, instrument_main,
    instrument_mover, instrument_sampling, instrument_sources,
)
from goce_convergence_report import write_csv
from goce_expanded_convergence import RANKS, check_hash, mt_reserved_seeds, state_identity
from goce_planar_subdivision import subdivide
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import physical_cpus, run_case

CONTROL_BUILD = RUN_ROOT / "goce-convergence-normal-mt-builds-20261221/build-N31.25.json"
CONVERGENCE = RUN_ROOT / "goce-convergence-mt-20261221"
BURN_IN = RUN_ROOT / "goce-phase3a-burn-in-20261222"
MESH = REPO / "input/goce-flight/goce.bdf"
CONTROLS = ("half-step", "fine-cut-cell", "subdivided")
FIXED_CONTROL = "subdivided-fixed-amr"
REPEATS = 4
SEED_BASE = 2015600000
# Sampling slots include the zero-move first slot. Doubling move exposure
# therefore requires 49 rather than 50 slots in the first half-step sample.
HALF_SCHEDULE = (2*SCHEDULE[0]-1, *(2*x for x in SCHEDULE[1:]))
HALF_REQUEST = sum(HALF_SCHEDULE[:-1])


def prepare(root):
    original = read_json(CONVERGENCE/"plan.json")
    burn = read_json(BURN_IN/"burn-in-plan.json")
    reference, = [job for job in original["jobs"] if (job["case"],job["level"],job["replicate"])==(MIDPOINT,"31.25",1)]
    previous = mt_reserved_seeds() | {seed for job in (*original["jobs"],*burn["jobs"]) for seed in job["rank_seeds"]}
    previous.update(range(2015300000,2015300030))
    previous.update(range(2015400000,2015400030))
    root.mkdir(exist_ok=True)
    refined=root/"goce-subdivided.bdf"
    mesh_check=subdivide(MESH,refined)
    variants=[("fine-cut-cell","probe"),("subdivided","probe")]
    variants.extend((control,f"rep{replicate}") for replicate in range(1,REPEATS+1) for control in CONTROLS)
    jobs=[dict(control="baseline",label="exact-replay",seed=reference["seed"],rank_seeds=reference["rank_seeds"])]
    for index,(control,label) in enumerate(variants):
        seed=SEED_BASE+index*RANKS
        ranks=list(range(seed,seed+RANKS))
        if previous.intersection(ranks):
            raise ValueError(f"Previously used MPI seed block {ranks}")
        previous.update(ranks)
        jobs.append(dict(control=control,label=label,seed=seed,rank_seeds=ranks))
    write_json(root/"plan.json", {
        "frozen_utc":datetime.now(timezone.utc).isoformat(),"case":MIDPOINT,"reference":reference,
        "independent_baseline_campaign_sha256":sha256(BURN_IN/"burn-in-plan.json"),
        "wall":original["wall"],"mesh_sha256":sha256(MESH),"subdivision_sha256":sha256(refined),
        "subdivision":mesh_check,"jobs":jobs,"independent_repeats":REPEATS,"ranks":RANKS,
        "native_window_schedules":{"baseline":SCHEDULE,"half-step":HALF_SCHEDULE},
        "physical_exposure_in_reference_moves":3000,"burn_in_reference_moves":2574,
        "statistical_screen":"Independent-seed deceleration and force means, pointwise absolute difference within two combined SE",
        "flight_single_run_precision_percent":0.2,"distance_only":"SKIPPED: boundary positions are tied to the external mesh and mover removal",
    })


def prepare_fixed(root):
    """Prespecify the isolated variant after detecting a coupled AMR startup."""
    plan=read_json(root/"plan.json")
    baseline=root/"baseline-exact-replay/result.json"
    coupled=root/"subdivided-probe/result.json"
    if read_json(baseline)["volumetric_mesh_sha256"]==read_json(coupled)["volumetric_mesh_sha256"]:
        raise ValueError("The first tessellation probe already retains the reference volume mesh")
    cache,=(CACHE_ROOT/"dria-1").glob("amr.sig=*.mesh.bin")
    regs=[]
    for index,label in enumerate(("probe",*(f"rep{i}" for i in range(1,REPEATS+1)))):
        seed=2015610000+RANKS*index
        ranks=list(range(seed,seed+RANKS))
        earlier={item for job in plan["jobs"] for item in job["rank_seeds"]} | mt_reserved_seeds()
        if earlier.intersection(ranks):
            raise ValueError(f"Rank seeds overlap at {seed}")
        regs.append(dict(control=FIXED_CONTROL,label=label,seed=seed,rank_seeds=ranks))
    output=root/"fixed-surface-plan.json"
    if output.exists():
        raise ValueError("A fixed-surface design already exists")
    write_json(output,dict(plan_sha256=sha256(root/"plan.json"),baseline_result_sha256=sha256(baseline),
                            natural_probe_sha256=sha256(coupled),topology_input=str(cache),
                            topology_sha256=sha256(cache),frozen_utc=datetime.now(timezone.utc).isoformat(),jobs=regs))


def job_details(root, job):
    control,label=job["control"],job["label"]
    if label=="exact-replay":
        return 1575,SCHEDULE[:-3],1,REFERENCE_SPEED_M_S,None
    if label=="probe":
        return 1,(25,),1,REFERENCE_SPEED_M_S,None
    if control=="half-step":
        return HALF_REQUEST,HALF_SCHEDULE,3,2*REFERENCE_SPEED_M_S,None
    probe=root/f"{control}-probe/result.json"
    baseline=read_json(root/"baseline-exact-replay/result.json")
    observed=read_json(probe)
    speed=REFERENCE_SPEED_M_S*observed["step_s"]/baseline["step_s"]
    return REQUEST,SCHEDULE,3,speed,sha256(probe)


def evidence(path, outcome):
    expected=("particle_inventory_closes","reflected_inventory_closes","species_particle_budgets_close",
              "window_interactions_match_native_hits","mover_active")
    if outcome["mover_errors"] or outcome["mover_counters"]["absorbed"] or any(not outcome[key] for key in expected):
        raise ValueError(f"Native transport/force closure failed at {path}")


def reopen(path,wall):
    """Require the saved primary numbers to agree with a fresh native audit."""
    saved=read_json(path/"result.json")
    current=audit_job(path,wall)
    evidence(path,current)
    readback=("force_N","step_s","species_weights","bounds_m","burn_in_s","sample_exposure_s",
              "sample_hits","mover_counters","reflected_inventory_closes")
    if any(saved[key]!=current[key] for key in readback):
        raise ValueError(f"Native readback disagrees with the saved result at {path}")
    return saved


def stale_cut_face_topology(source,target):
    """Remove exactly the V2 format marker so the reader discards cut IDs."""
    original=source.read_bytes()
    field_size=200  # AMPS STRING_LENGTH for this archived binary layout.
    version=b"AMR-MESH-FILE-MARKER:CUT-FACES-V2".ljust(field_size,b"\0")
    terminator=b"AMR-MESH-FILE-MARKER:END"
    body=original[:-field_size]
    if not original.endswith(version) or not body[-field_size:].startswith(terminator+b"\0"):
        raise ValueError("The topology file does not end with the expected AMPS mesh markers")
    # The older input format ends at the normal end marker. The stored tree
    # and old descriptor lists remain byte-identical, but the reader will
    # consume the latter without binding and regenerate from current faces.
    with target.open("xb") as stream:
        stream.write(body)


def canonical_volume_cells(path):
    """Identify the printed Cartesian cells by their corners, independent of order."""
    with path.open() as stream:
        if stream.readline().strip()!='VARIABLES="X", "Y", "Z"':
            raise ValueError(f"Unexpected volume coordinate variables in {path}")
        zone=stream.readline().strip()
        header=re.fullmatch(r"ZONE N=(\d+), E=(\d+), DATAPACKING=POINT, ZONETYPE=FEBRICK",zone)
        if not header:
            raise ValueError(f"Unexpected volume topology in {path}")
        npoints,ncells=map(int,header.groups())
        coordinates=np.loadtxt(stream,max_rows=npoints,ndmin=2)
        connectivity=np.loadtxt(stream,dtype=int,ndmin=2)-1
    if coordinates.shape!=(npoints,3) or connectivity.shape!=(ncells,8) or connectivity.min()<0 or connectivity.max()>=npoints:
        raise ValueError(f"Incomplete volume mesh in {path}")
    corners=coordinates[connectivity]
    low,high=corners.min(axis=1),corners.max(axis=1)
    if np.any(high<=low) or not np.all((corners==low[:,None,:])|(corners==high[:,None,:])):
        raise ValueError(f"Expected positive axis-aligned AMR cells in {path}")
    orientations=((corners==high[:,None,:])*np.array([1,2,4])).sum(axis=2)
    if not np.all(np.sort(orientations,axis=1)==np.arange(8)):
        raise ValueError(f"Repeated or absent cell vertices in {path}")
    cells=np.concatenate([low,high],axis=1)
    cells[cells==0.0]=0.0
    ordered=cells[np.lexsort(cells.T)]
    return hashlib.sha256(ordered.astype("<f8",copy=False).tobytes()).hexdigest()


def run(root, control, label):
    cores=physical_cpus()
    if len(cores)!=RANKS:
        raise ValueError("Allocate exactly six physical cores")
    verify_mpi_group(cores)
    plan=read_json(root/"plan.json")
    chosen_file=root/("fixed-surface-plan.json" if control==FIXED_CONTROL else "plan.json")
    selection=read_json(chosen_file)
    if control==FIXED_CONTROL:
        check_hash(root/"plan.json",selection["plan_sha256"])
        check_hash(root/"baseline-exact-replay/result.json",selection["baseline_result_sha256"])
        check_hash(root/"subdivided-probe/result.json",selection["natural_probe_sha256"])
    job,=[item for item in selection["jobs"] if (item["control"],item["label"])==(control,label)]
    path=root/f"{control}-{label}"
    reference=plan["reference"]
    source=REPO/reference["directory"]
    archived=source/MIDPOINT/"conditions.json"
    check_hash(source/"flight.in",reference["deck_sha256"])
    check_hash(archived,reference["conditions_sha256"])
    iterations,windows,pooled,speed,probe_hash=job_details(root,job)
    if control!="baseline" and label!="probe":
        baseline = read_json(root/"baseline-exact-replay/result.json")
        if not baseline["same_seed_replay_exact"] or not baseline["native_record_stride_unchanged"]:
            raise ValueError("The instrumented baseline replay must match the original")
    build_name="baseline" if control=="subdivided" else control
    build_path=root/f"build-{build_name}.json"
    build_receipt=read_json(build_path)
    executable=Path(build_receipt["executable"])
    check_hash(executable,build_receipt["executable_sha256"])
    tessellated=control in ("subdivided",FIXED_CONTROL)
    mesh=root/"goce-subdivided.bdf" if tessellated else MESH
    mesh_digest=plan["subdivision_sha256"] if tessellated else plan["mesh_sha256"]
    check_hash(mesh,mesh_digest)
    point=path/MIDPOINT
    native=point/MIDPOINT
    native.mkdir(parents=True)
    (point/"amps").symlink_to(executable)
    shutil.copyfile(mesh,native/"goce.bdf")
    cache_digests={}
    if control in ("baseline","half-step"):
        caches=sorted((CACHE_ROOT/"dria-1").glob("amr.sig=*.bin"))
        if len(caches)!=3:
            raise ValueError("Expected exact archived initializer cache file set")
        for cached in caches:
            target=native/cached.name
            shutil.copyfile(cached,target)
            cache_digests[target.name]=sha256(target)
    if control==FIXED_CONTROL:
        # Only topology is reused. Let the production reader discard stale
        # face IDs and regenerate its descriptors from the subdivided mesh.
        # Surface-normal and center-volume cache files are left absent.
        cached=Path(selection["topology_input"])
        check_hash(cached,selection["topology_sha256"])
        target=native/"baseline-volume.mesh.bin"
        stale_cut_face_topology(cached,target)
        cache_digests[target.name]=sha256(target)
    source_deck=(source/"flight.in").read_bytes()
    deck=replace_once(source_deck,f"seed = {reference['seed']}\n".encode(),f"seed = {job['seed']}\n".encode())
    deck=replace_once(deck,b"iterations = 1575\n",f"iterations = {iterations}\n".encode())
    deck=replace_once(deck,b"characteristic_speed_m_s = 11000\n",f"characteristic_speed_m_s = {speed:.17g}\n".encode())
    (path/"flight.in").write_bytes(deck)
    conditions=dict(state_identity(read_json(archived)),cases={MIDPOINT:job["seed"]},mesh_sha256=mesh_digest)
    write_json(point/"conditions.json",conditions)
    inputs=dict(job,characteristic_speed_m_s=speed,iterations_requested=iterations,windows_iterations=windows,
                pooled_final_windows=pooled,case=MIDPOINT,deck_sha256=sha256(path/"flight.in"),
                conditions_sha256=sha256(point/"conditions.json"),probe_result_sha256=probe_hash,
                rng="mersenne-twister",injection_flux="normal-drift",replay_reference=reference["directory"])
    write_json(path/"input.json",inputs)
    write_json(path/"run-manifest.json",dict(inputs,plan_sha256=sha256(root/"plan.json"),cpu_group=cores,
               executable_sha256=build_receipt["executable_sha256"],build_receipt_sha256=sha256(build_path),
               selector_sha256=sha256(chosen_file),cache_sha256=cache_digests,ranks=RANKS,threads_per_rank=1))
    if run_case(point,MIDPOINT,RANKS,cores,input_path="../../flight.in"):
        raise ValueError(f"Simulation exited nonzero at {path}")
    audit=audit_job(path,plan["wall"])
    evidence(path,audit)
    if control==FIXED_CONTROL:
        log=(native/"amps.log").read_text()
        if "GOCE_SUBDIVISION_REBUILD_CUT_FACE_LISTS" not in log or "GOCE_SUBDIVISION_BOUND_CURRENT_FACES=1200" not in log:
            raise ValueError("The reused topology did not bind all 1,200 current cut faces")
    if label!="probe" and not audit["reflected_escapes_observed"]:
        raise ValueError(f"No reflected escapes were recorded at {path}")
    if label=="exact-replay" and not audit["same_seed_replay_exact"]:
        raise ValueError("The instrumented build did not reproduce the same-seed native force records")
    plots=native/"PT/plots"
    projection=plots/"OrbiterProjectionArea.dat"
    audit.update(volumetric_mesh_sha256=sha256(plots/"VolumeMesh.dat"),
                 carrier_plot_sha256=sha256(projection) if projection.is_file() else None)
    write_json(path/"result.json",audit)
    projection.unlink(missing_ok=True)


def half_step_sampling(text):
    """Keep each native sample boundary at the same physical time."""
    original, testing = text.split(b"namespace DragCoefficientTest {",1)
    testing = replace_once(testing, b"    PIC::DataOutputFileNumber=0;",
                          b"    PIC::DataOutputFileNumber=0;\n"
                          b"    // Match physical sampling windows in the isolated half-step control.\n"
                          b"    constexpr long int lengths[]={"
                          + b",".join(str(n).encode() for n in HALF_SCHEDULE) + b"};\n"
                          b"    size_t sampleIndex=0;\n"
                          b"    PIC::RequiredSampleLength=lengths[sampleIndex];")
    old = b"        PIC::RequiredSampleLength*=2;\n        if (PIC::RequiredSampleLength>1000) PIC::RequiredSampleLength=1000;"
    # The general application later in this file also has a sampling loop
    # with a different indentation. Transform only the coefficient test.
    testing = replace_once(testing, old, b"        PIC::RequiredSampleLength=lengths[++sampleIndex];")
    return original + b"namespace DragCoefficientTest {" + testing


def modify_main(text, variant):
    result = instrument_main(add_diagnostics(text))
    if variant=="half-step":
        return half_step_sampling(result)
    if variant==FIXED_CONTROL:
        return fixed_tessellation_topology(result)
    return result


def fixed_tessellation_topology(text):
    """Use the existing mesh reader's stale-face redistribution branch."""
    definition=b'const std::string mesh=std::string(PIC::UserModelInputDataPath)+"/amr.sig="+Orbiter::Mesh::sign+".mesh.bin";'
    text=replace_once(text,definition,
                      b'const std::string mesh=std::string(PIC::UserModelInputDataPath)+"/baseline-volume.mesh.bin";')
    gate=b"  if (fmesh!=NULL) {\n    useCachedMesh=PIC::Mesh::mesh->HasCurrentMeshCutFaces(fmesh);\n    fclose(fmesh);\n  }"
    code=br'''  // Retain only the reference octree, and require the reader to attach
  // descriptors to the actual new triangle set. readMeshFile performs
  // the redistribution when the current cut-list version marker is absent.
  if (fmesh==NULL) exit(__LINE__,__FILE__,"Missing frozen volume topology for subdivided GOCE test");
  if (PIC::Mesh::mesh->HasCurrentMeshCutFaces(fmesh))
    exit(__LINE__,__FILE__,"Unexpected current surface fingerprint in frozen volume topology");
  fclose(fmesh);
  useCachedMesh=true;
  if (PIC::Mesh::mesh->ThisThread==0) printf("GOCE_SUBDIVISION_REBUILD_CUT_FACE_LISTS\n");'''
    text=replace_once(text,gate,code)
    read=b"    PIC::Mesh::mesh->readMeshFile(mesh.c_str());"
    observed=br'''
    // Audit the topology and current cut-face mapping without changing any
    // cell. A cached mesh does not emit the usual AMR-build width diagnostics.
    if (PIC::Mesh::mesh->ThisThread==0) {
      double widths[3]={HUGE_VAL,HUGE_VAL,HUGE_VAL};
      const double cells[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
      std::vector<bool> bound(CutCell::nBoundaryTriangleFaces,false);
      const auto inspect=[&](auto&& self,auto* node)->void {
        if (node->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) {
          for (auto* child:node->downNode) if (child!=nullptr) self(self,child);
          return;
        }
        for (int axis=0;axis<3;++axis)
          widths[axis]=std::min(widths[axis],(node->xmax[axis]-node->xmin[axis])/cells[axis]);
        for (auto* item=node->FirstTriangleCutFace;item!=nullptr;item=item->next) {
          const auto id=item->TriangleFace-CutCell::BoundaryTriangleFaces;
          if (id<0||id>=CutCell::nBoundaryTriangleFaces)
            exit(__LINE__,__FILE__,"Invalid current triangle descriptor in retained volume topology");
          bound[id]=true;
        }
      };
      inspect(inspect,PIC::Mesh::mesh->rootTree);
      printf("GOCE_SUBDIVISION_BOUND_CURRENT_FACES=%zu\n",static_cast<size_t>(std::count(bound.begin(),bound.end(),true)));
      printf("GOCE retained topology minimum cell size:%e,%e,%e\n",widths[0],widths[1],widths[2]);
    }'''
    return replace_once(text,read,read+observed)


def build(root, variant, jobs):
    reference = read_json(CONTROL_BUILD)
    original = Path(reference["executable"]).parent
    check_hash(original / "amps", reference["executable_sha256"])
    tree = root / f"build-{variant}"
    copy_source_tree(original, tree)
    for relative in D3_SETTINGS:
        path=tree / relative
        body=path.read_bytes()
        if variant=="half-step":
            body=replace_once(body, COUNT_CARD+b"31.25", COUNT_CARD+b"15.625")
        if variant=="fine-cut-cell":
            body=replace_once(body, b"_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_ 0.2",
                              b"_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_ 0.1")
        path.write_bytes(body)
    main=tree/"srcOrbiter/main.cpp"
    content=add_diagnostics(main.read_bytes())
    if variant=="half-step":
        content=half_step_sampling(content)
    if variant==FIXED_CONTROL:
        content=fixed_tessellation_topology(content)
    main.write_bytes(content)
    instrument_sources(tree)
    command=["make",f"-j{jobs}","amps","LINK_SWMF_SHARED_LIB=on"]
    log=root/f"build-{variant}.log"
    with log.open("x") as stream:
        subprocess.run(command, cwd=tree, stdout=stream, stderr=subprocess.STDOUT, check=True)
    changes={}
    files=generated_sources(original)
    if files!=generated_sources(tree):
        raise ValueError("The generated source inventory differs")
    transforms = {Path("build/main/main.cpp"): lambda data: modify_main(data,variant)}
    names={instrument_boundary: "BoundaryInjection.cpp", instrument_sampling: "Orbiter.cpp",
           instrument_mover: "pic_mover_force_free_cut_surface.cpp", instrument_buffer: "pic_pbuffer.cpp"}
    for transform,name in names.items():
        (relative,)= [path for path in GENERATED_PATHS.values() if path.name==name]
        transforms[relative]=transform
    for relative in sorted(files):
        before=GENERATED_DATE.sub(b"[DATE]",(original/relative).read_bytes())
        after=GENERATED_DATE.sub(b"[DATE]",(tree/relative).read_bytes())
        expected=transforms[relative](before) if relative in transforms else before
        if variant=="half-step" and relative==WEIGHT_SOURCE:
            expected=replace_once(expected, COMPILED_COUNT+b"31.25;", COMPILED_COUNT+b"15.625;")
        if variant=="fine-cut-cell" and relative==GLOBAL_CONFIG:
            expected=replace_once(expected, b"_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_ 0.2",
                                  b"_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_ 0.1")
        if expected!=after:
            raise ValueError(f"Unexpected generated change in {relative}")
        if before!=after:
            changes[str(relative)]=sha256(tree/relative)
    check_hash(tree/RNG_HEADER, reference["generated_rng_header_sha256"])
    executable=tree/"amps"
    write_json(root/f"build-{variant}.json", dict(
        reference, reference_build_sha256=sha256(CONTROL_BUILD), command=command,
        executable=str(executable), executable_sha256=sha256(executable), generated_changes=changes,
        count=15.625 if variant=="half-step" else 31.25,
    ))


def contrast(label, observable, old, new, matched):
    """Pointwise Welch interval for two sets of independent realizations."""
    change=float(new.mean()-old.mean())
    prior_var=float(old.var(ddof=1))/len(old)
    control_var=float(new.var(ddof=1))/len(new)
    se=math.sqrt(prior_var+control_var)
    dof=se**4/(prior_var**2/(len(old)-1)+control_var**2/(len(new)-1))
    half=float(t.ppf(0.975,dof)*se)
    return dict(control=label,observable=observable,old_mean=float(old.mean()),new_mean=float(new.mean()),
                difference=change,combined_se=se,welch95_low=change-half,welch95_high=change+half,
                within_two_se=abs(change)<=2*se,matched_design=matched,
                control_single_realization_sd=float(new.std(ddof=1)),
                uncertainty_halfwidth_percent=100*half/abs(float(old.mean())))


def report(root,output,primary_only=False):
    plan=read_json(root/"plan.json")
    source=BURN_IN/"burn-in-plan.json"
    check_hash(source,plan["independent_baseline_campaign_sha256"])
    archive=read_json(source)
    baseline=reopen(root/"baseline-exact-replay",plan["wall"])
    if not baseline["same_seed_replay_exact"] or not baseline["native_record_stride_unchanged"]:
        raise ValueError("A passing exact replay is required")
    baseline_force=[]
    for job in archive["jobs"]:
        if (job["case"],job["level"])!=(MIDPOINT,"31.25"):
            continue
        directory=REPO/job["directory"]
        outcome=read_json(directory/"burn-in-result.json")
        if outcome["status"]!="AUDITED":
            raise ValueError("The prior low-count baseline must pass native audit")
        plots=directory/MIDPOINT/MIDPOINT/"PT/plots"
        check_hash(plots/"force-history.jsonl",outcome["force_files_sha256"]["force-history.jsonl"])
        records=[json.loads(line) for line in (plots/"force-history.jsonl").read_text().splitlines()]
        if [row["sample_length_iterations"] for row in records]!=list(SCHEDULE):
            raise ValueError("Baseline exposure does not agree with Round 2 design")
        baseline_force.append(np.mean([row["total"]["force_N"] for row in records[-3:]],axis=0))
    if len(baseline_force)!=8:
        raise ValueError("Eight audited independent baseline realizations are needed")
    reference=read_json(root/"baseline-exact-replay"/MIDPOINT/"conditions.json")
    projections=np.vstack((np.eye(3),-1e6*np.asarray(reference["along_grf"])/reference["mass_kg"]))
    quantities=("force_x_N","force_y_N","force_z_N","deceleration_um_s2")
    old=np.asarray(baseline_force)@projections.T
    summaries,results=[],[]
    sampled={}
    sample_expected=3000*baseline["step_s"]
    burn_expected=2574*baseline["step_s"]
    baseline_volume=root/"baseline-exact-replay"/MIDPOINT/MIDPOINT/"PT/plots/VolumeMesh.dat"
    check_hash(baseline_volume,baseline["volumetric_mesh_sha256"])
    canonical_base=None
    scopes=list(CONTROLS)
    if not primary_only and (root/"fixed-surface-plan.json").exists():
        scopes.append(FIXED_CONTROL)
    for control in scopes:
        values=[]
        for replicate in range(1,REPEATS+1):
            outcome=reopen(root/f"{control}-rep{replicate}",plan["wall"])
            step_ratio=outcome["step_s"]/baseline["step_s"]
            expected=0.5 if control=="half-step" else 1.0
            relative_weight=max(abs(outcome["species_weights"][key]/value-1.0)
                                for key,value in baseline["species_weights"].items())
            geometry_raw_same=outcome["volumetric_mesh_sha256"]==baseline["volumetric_mesh_sha256"]
            geometry_same=geometry_raw_same
            if not geometry_raw_same:
                volume=root/f"{control}-rep{replicate}"/MIDPOINT/MIDPOINT/"PT/plots/VolumeMesh.dat"
                check_hash(volume,outcome["volumetric_mesh_sha256"])
                if canonical_base is None:
                    canonical_base=canonical_volume_cells(baseline_volume)
                geometry_same=canonical_volume_cells(volume)==canonical_base
            bounds_same=np.allclose(outcome["bounds_m"],baseline["bounds_m"],rtol=0,atol=2e-12)
            finer=np.all(np.asarray(outcome["minimum_cell_sizes_m"])<0.99*np.asarray(baseline["minimum_cell_sizes_m"]))
            signatures_match=geometry_same if control!="fine-cut-cell" else not geometry_same and finer
            exposure=math.isclose(outcome["burn_in_s"],burn_expected,rel_tol=2e-12) and math.isclose(
                outcome["sample_exposure_s"],sample_expected,rel_tol=2e-12)
            status="PASS" if signatures_match and bounds_same and exposure and relative_weight<=2e-6 and math.isclose(
                step_ratio,expected,rel_tol=2e-12) else "COUPLED_OR_UNMATCHED"
            results.append(dict(control=control,replicate=replicate,step_ratio=step_ratio,
                                relative_max_weight_change=relative_weight,volume_mesh_matches=geometry_same,
                                volume_mesh_file_identical=geometry_raw_same,
                                domain_matches=bool(bounds_same),fine_cut_cell_observed=bool(finer),
                                exposure_matches=exposure,projected_area_m2=outcome["projected_area_m2"],
                                inventory_matches=True,design=status))
            values.append(outcome["force_N"])
        new=np.asarray(values)@projections.T
        sampled[control]=new
        screens=all(row["design"]=="PASS" for row in results if row["control"]==control)
        for j,observable in enumerate(quantities):
            summaries.append(contrast(control,observable,old[:,j],new[:,j],screens))
    output.mkdir()
    write_csv(output/"design.csv",results)
    write_csv(output/"contrasts.csv",summaries)
    if FIXED_CONTROL in sampled:
        # This comparison was motivated by the naturally coupled probe.
        # Both groups use the same subdivided surface. Use their independent
        # seeds directly, so shared-baseline noise enters neither mean.
        checked=all(row["domain_matches"] and row["exposure_matches"] and row["step_ratio"]>0 and
                    abs(row["step_ratio"]-1)<2e-12 and row["relative_max_weight_change"]<=2e-6
                    for row in results if row["control"] in (FIXED_CONTROL,"subdivided"))
        write_csv(output/"same-tessellation-volume-contrast.csv",[
            dict(contrast("natural-minus-fixed-amr",observable,sampled[FIXED_CONTROL][:,j],sampled["subdivided"][:,j],checked),
                 analysis="exploratory") for j,observable in enumerate(quantities)])
    write_json(output/"status.json",{"plan_sha256":sha256(root/"plan.json"),"native_runs":len(results),
               "baseline_exact_replay":True,"fixed_baseline_realizations":len(old),"distance_only":plan["distance_only"],
               "scope":"Local sensitivity and transport at fixed GOCE 025"})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="command",required=True)
    compiler=modes.add_parser("build")
    compiler.add_argument("root", type=Path)
    compiler.add_argument("variant", choices=("baseline", *CONTROLS[:2],FIXED_CONTROL))
    compiler.add_argument("--jobs", type=int, default=6)
    planner=modes.add_parser("prepare")
    planner.add_argument("root",type=Path)
    fixed=modes.add_parser("prepare-fixed")
    fixed.add_argument("root",type=Path)
    trial=modes.add_parser("run")
    trial.add_argument("root",type=Path)
    trial.add_argument("control",choices=("baseline",*CONTROLS,FIXED_CONTROL))
    trial.add_argument("label")
    analysis=modes.add_parser("report")
    analysis.add_argument("root",type=Path)
    analysis.add_argument("output",type=Path)
    analysis.add_argument("--primary-only",action="store_true")
    args=parser.parse_args()
    if args.command=="build":
        build(args.root.resolve(),args.variant,args.jobs)
    elif args.command=="prepare":
        prepare(args.root.resolve())
    elif args.command=="prepare-fixed":
        prepare_fixed(args.root.resolve())
    elif args.command=="run":
        run(args.root.resolve(),args.control,args.label)
    else:
        report(args.root.resolve(),args.output.resolve(),args.primary_only)


if __name__=="__main__":
    main()
