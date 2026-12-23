#!/usr/bin/env python3
"""Build and run one-species GOCE slab tests against the V5 mixture controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

import goce_drifting_slab as slab
from goce_slab_advanced import LAW, MATCHED, panel_force


# Build independently on physical cores outside the running mixture queue.
CPU_GROUPS = ("0-3", "4-7", "8-11")
COLLISIONS_OFF = "_PIC__PARTICLE_COLLISION_MODEL__MODE_ _PIC_MODE_OFF_"
SOURCE_SETTINGS = ("goce-flight.conf", "input/goce-flight.conf")
RUN_CPUS = (0, 1, 2, 3, 4, 5)
GRID_CPUS = (0, 1, 2, 3, 4, 5, 16, 17)
SEED_BASE = 1733400000
GRID_SEED_BASE = 1733500000


def copy_source(original, tree):
    """Clone authored sources and installed libraries, discarding AMPS objects."""
    def ignore(directory, names):
        return [name for name in names if Path(directory) == original and name in ("build", "amps")]

    shutil.copytree(original, tree, symlinks=True, ignore=ignore)
    for path in ("Makefile.def", "Makefile.conf", "Makefile.local"):
        current = tree / path
        current.write_text(current.read_text().replace(str(original), str(tree)))


def select_species(contents, species):
    """Replace the active species list and disabled collision-card names only."""
    cards = re.compile(r"(?m)^SpeciesList=([^\n]+)$")
    selected, n = cards.subn("SpeciesList=" + species, contents)
    if n != 1 or not re.search(r"(?m)^  model = off\b", selected):
        raise ValueError("Expected one species list and collisions already off")
    placeholder = "const (N2_NRLMSIS,N2_NRLMSIS)= 3.4E-19"
    if contents.count(placeholder) != 1:
        raise ValueError("The disabled collision cross-section card changed")
    # The generated parser can still resolve this card even with collisions
    # disabled. Retain its numeric value, but refer only to the compiled gas.
    return selected.replace(placeholder, f"const ({species},{species})= 3.4E-19")


def check_generated(tree, original, species):
    """Reject stale generated sources or a change to the verified runtime path."""
    build = tree / "build"
    source_map = ("main/BoundaryInjection.cpp", "main/NormalFlux.h", "main/main.cpp",
                  "main/Orbiter.cpp", "main/ForceRecord.cpp", "main/OrbiterRuntimeInput.cpp",
                  "models/surface/Surface_particle_interaction.cpp", "models/surface/Surface_runtime_input.cpp",
                  "pic/pic_mover_force_free_cut_surface.cpp")
    matched = {}
    for name in source_map:
        digest = slab.digest(build / name)
        if digest != slab.digest(original / "build" / name):
            raise ValueError(f"Generated solver source differs from the reviewed baseline: {name}")
        matched[name] = digest
    global_def = (build / "pic/picGlobal.dfn").read_text()
    rng = build / "general/rnd.h"
    if "AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_" not in global_def or COLLISIONS_OFF not in global_def:
        raise ValueError("Expected normal flux with collisional transport disabled")
    if slab.digest(rng) != slab.digest(original / "build/general/rnd.h") or "_RND_MODE_ _RND_MODE_MERSENNE_TWISTER_" not in rng.read_text():
        raise ValueError("Expected the archived Mersenne Twister configuration")
    weight = (build / "pic/pic_weight_time.cpp").read_text()
    if "maxReferenceInjectedParticleNumber=500;" not in weight:
        raise ValueError("Expected the archived N500 particle-weight setting")
    # The assembled species card is generated from the immutable species input.
    species_file = tree / "goce-flight.conf.Assembled.Species"
    if species not in species_file.read_text() or any(other != species and other in species_file.read_text() for other in slab.MASS):
        raise ValueError("Compiled species list does not match the requested gas")
    return matched


def build_all(output, baseline):
    reference = json.loads(baseline.read_text())
    original = Path(reference["executable"]).parent
    if (slab.digest(original / "amps") != reference["executable_sha256"]
            or slab.digest(original / "input/species.input") != reference["species_sha256"]
            or slab.digest(slab.SPECIES) != reference["species_sha256"]):
        raise ValueError("Archived build or shared species input changed")
    output.mkdir(parents=True)
    shutil.copyfile(baseline, output / "source-build.json")
    source_receipts = {}
    for spec, cpus in zip(MATCHED, CPU_GROUPS):
        tree = output / spec
        copy_source(original, tree)
        for setting in SOURCE_SETTINGS:
            current = tree / setting
            current.write_text(select_species(current.read_text(), spec))
        cmd = ["taskset", "--cpu-list", cpus, "make", "-j4", "amps", "LINK_SWMF_SHARED_LIB=on"]
        source_receipts[spec] = dict(tree=str(tree), config_sha256=slab.digest(tree / SOURCE_SETTINGS[0]), command=cmd)
    slab.write_json(output / "build-plan.json", source_receipts)

    def compile_one(spec):
        partial = source_receipts[spec]
        tree = Path(partial["tree"])
        log = output / f"build-{spec}.log"
        try:
            with log.open("x") as stream:
                subprocess.run(partial["command"], cwd=tree, stdout=stream, stderr=subprocess.STDOUT, check=True)
            matched = check_generated(tree, original, spec)
            exe = tree / "amps"
            receipt = dict(partial, status="READY", species=spec, mass_kg=slab.MASS[spec],
                           compiled_model="collisionless normal-flux AMPS cut-surface with Mersenne Twister",
                           generated_source_sha256=matched, executable=str(exe), executable_sha256=slab.digest(exe),
                           species_input_sha256=slab.digest(tree / "input/species.input"),
                           generated_assembled_species_sha256=slab.digest(tree / "goce-flight.conf.Assembled.Species"),
                           compiler=reference["compiler"], mpi=reference["mpi"], source_revision=reference["source_revision"])
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            receipt = dict(partial, status="ERROR", reason=str(exc))
        slab.write_json(output / f"build-{spec}.json", receipt)
        print(spec, receipt["status"], flush=True)

    with ThreadPoolExecutor(max_workers=len(MATCHED)) as pool:
        list(pool.map(compile_one, MATCHED))


def single_species_blocks(contents, species):
    """Retain the original upstream and wall parameters for just one gas."""
    pattern = re.compile(r"(?m)^    #begin species: (\w+)\n(?:^      .+\n)+^    #end species\n")
    labels = [match.group(1) for match in pattern.finditer(contents)]
    if sorted(labels) != sorted(list(slab.MASS) * 2):
        raise ValueError("Mixture deck must have one upstream and one wall block per gas")
    return pattern.sub(lambda match: match.group(0) if match.group(1) == species else "", contents)


def prepare(builds, mixture, output, controls=None):
    original = json.loads((mixture / "plan.json").read_text())
    _, areas, normals, _ = slab.read_slab()
    output.mkdir(parents=True)
    jobs = {}
    control_records = {}
    if controls is None:
        criterion, cpus, first_seed = "V5-pure", RUN_CPUS, SEED_BASE
        matched = [(name, spec) for name, spec in original["cases"].items() if spec["v5"]]
        if len(matched) != 6:
            raise ValueError("Expected two laws and three independent speed-scaled states")
    else:
        criterion, cpus, first_seed = "V4-pure-O", GRID_CPUS, GRID_SEED_BASE
        # The two reusable controls were selected by the V5 geometry and
        # flow settings before their forces were available. Preserve their
        # original oracle disposition regardless of which gate they met.
        source_controls = json.loads((controls / "plan.json").read_text())
        if source_controls["matched_mixture_plan_sha256"] != slab.digest(mixture / "plan.json"):
            raise ValueError("Pure V5 controls belong to a different V4 grid")
        for state in ("dria-s5-a45-o", "cll-s5-a45-o"):
            key = state + "-pure"
            spec = source_controls["jobs"][key]
            ref = original["cases"][state]
            if (spec["source_case"] != state or spec["species"] != MATCHED[0] or spec["windows"] != ref["windows"]
                    or spec["reference_force_N"] != ref["reference_force_N"][MATCHED[0]]):
                raise ValueError("Pure V5 geometry or reference differs from the V4 state")
            result = controls / key / "result.json"
            stored = json.loads(result.read_text())
            if stored["status"] != "RECORDED":
                raise ValueError("The selected oxygen control has no native force audit")
            control_records[key] = dict(path=str(result), sha256=slab.digest(result))
        matched = [(name, spec) for name, spec in original["cases"].items() if spec["v4"] and name + "-pure" not in control_records]
        if len(matched) != 22 or any(spec["target_species"] != MATCHED[0] for _, spec in matched):
            raise ValueError("The frozen V4 grid should need exactly 22 more oxygen states")
    if not set(cpus).issubset(os.sched_getaffinity(0)):
        raise ValueError(f"Required CPU lanes are outside current affinity: {cpus}")
    for index, (case, spec) in enumerate(matched):
        species = spec["target_species"]
        build_path = builds / f"build-{species}.json"
        build = json.loads(build_path.read_text())
        if build["status"] != "READY" or build["species"] != species:
            raise ValueError(f"Pure {species} build has not qualified")
        exe = Path(build["executable"])
        if slab.digest(exe) != build["executable_sha256"] or build["species_input_sha256"] != slab.digest(slab.SPECIES):
            raise ValueError("Single-species build or mass inputs changed")
        src = mixture / case / "slab.in"
        if slab.digest(src) != spec["input_sha256"]:
            raise ValueError("The frozen mixture deck changed")
        coeff = LAW[spec["wall"]]
        reference = np.array(spec["reference_force_N"][species])
        reevaluated = panel_force(np.array(spec["velocity_m_s"]), areas, normals, slab.MASS[species], spec["wall"], coeff, 80)
        delta = float(np.linalg.norm(reevaluated - reference) / np.linalg.norm(reference))
        if delta > 5e-9:
            raise ValueError("The independently integrated force changed after V5 froze")
        norm = float(np.linalg.norm(spec["velocity_m_s"]))
        ratio = norm / math.sqrt(2 * slab.KB * slab.GAS_K / slab.MASS[species])
        if not math.isclose(ratio, spec["relative_reference_speed"], rel_tol=1e-14):
            raise ValueError("Matched case has the wrong molecular speed ratio")
        seed = first_seed + index * 100
        name = case + "-pure"
        dest = output / name
        dest.mkdir()
        shutil.copyfile(mixture / case / "goce.bdf", dest / "goce.bdf")
        if slab.digest(dest / "goce.bdf") != original["mesh_sha256"]:
            raise ValueError("The original common slab changed")
        text = single_species_blocks(src.read_text(), species)
        text = text.replace(f"#begin case: {case}\n", f"#begin case: {name}\n").replace(f"seed = {spec['seed']}\n", f"seed = {seed}\n")
        (dest / "slab.in").write_text(text)
        cpu = cpus[index % len(cpus)]
        pin = ["taskset", "--cpu-list", str(cpu)]
        command = pin + ["mpiexec", "-n", "1", "--bind-to", "none"] + pin + [str(exe), "-i", "slab.in", "-case", name]
        jobs[name] = dict(source_case=case, effective_mass_kg=slab.MASS[species], species=species, wall=spec["wall"],
                          projected_area_m2=spec["projected_area_m2"], characteristic_speed_m_s=spec["characteristic_speed_m_s"],
                          velocity_m_s=spec["velocity_m_s"], seed=seed, cpu=cpu, command=command, windows=spec["windows"],
                          reference_force_N=reference.tolist(), reference_check_fraction=delta, coefficient=coeff,
                          executable_sha256=build["executable_sha256"], executable=str(exe),
                          native_grid_sha256=spec["native_grid_sha256"], input_sha256=slab.digest(dest / "slab.in"),
                          build_receipt=str(build_path), build_receipt_sha256=slab.digest(build_path))
    slab.write_json(output / "plan.json", dict(jobs=jobs, driver_sha256=slab.digest(Path(__file__)),
                    controls=control_records, cpus=cpus, criterion=criterion,
                    matched_mixture_plan=str(mixture / "plan.json"), matched_mixture_plan_sha256=slab.digest(mixture / "plan.json"),
                    mesh_sha256=original["mesh_sha256"], build_source_plan_sha256=slab.digest(builds / "build-plan.json"),
                    component_sigma_limit=original["component_sigma_limit"], drag_sigma_limit=original["drag_sigma_limit"]))


def audit(work, name, spec, plan):
    """Verify one native pure-species result and the printed time-step exposure."""
    plots = work / "PT/plots"
    final = json.loads((plots / "force.json").read_text())
    history = [json.loads(row) for row in (plots / "force-history.jsonl").read_text().splitlines()]
    echo = dict(row.split("=", 1) for row in (plots / "drag-coefficient-test.dat").read_text().splitlines() if "=" in row)
    if ([r["sample_length_iterations"] for r in history] != spec["windows"] or final != history[-1]
            or [r["output_number"] for r in history] != list(range(len(spec["windows"])))
            or int(echo["iterations"]) != sum(spec["windows"]) - 2 or int(echo["sample_length"]) != spec["windows"][-1]):
        raise ValueError("Native sample schedule differs from the frozen window plan")
    if final["runtime_input"]["case"] != name or final["random_seed"]["run_seed"] != spec["seed"] or final["mpi_processes"] != 1 or final["openmp_threads_per_process"] != 1:
        raise ValueError("Case, random stream or process layout changed")
    if slab.digest(plots / "VolumeMesh.dat") != spec["native_grid_sha256"]:
        raise ValueError("Native AMR geometry differs from the mixture control")
    if not math.isclose(float(echo["characteristic_speed_m_s"]), spec["characteristic_speed_m_s"], rel_tol=5.01e-10):
        raise ValueError("Native characteristic speed differs from the plan")
    inf = final["inflow"]
    velocity = np.array(spec["velocity_m_s"])
    if not np.allclose(inf["velocity_m_s"], velocity, rtol=1e-13, atol=0) or inf["temperature_k"] != slab.GAS_K:
        raise ValueError("Flow velocity or gas temperature differs from the plan")
    (gas,) = inf["species"]
    (force,) = final["species"]
    species = spec["species"]
    mass = spec["effective_mass_kg"]
    wall = final["gas_surface_interaction"]
    if (gas["name"] != species or force["name"] != species or gas["number_density_m-3"] != slab.DENSITY
            or not math.isclose(gas["mass_kg"], mass, rel_tol=1e-13) or wall["wall_temperature_k"] != slab.WALL_K
            or wall["model"] != {species: spec["wall"]}):
        raise ValueError("The native species identity, molecular mass or wall differs from the plan")
    for key, val in spec["coefficient"].items():
        if not math.isclose(float(echo[f"species.{species}.{key}"]), val, rel_tol=5.01e-10):
            raise ValueError(f"Native wall coefficient differs: {key}")
    total = final["total"]
    if (not np.allclose(total["force_N"], force["force_N"], rtol=1e-11, atol=1e-15)
            or not math.isclose(total["drag_N"], force["drag_N"], rel_tol=1e-11)
            or total["hits"] != force["hits"] or total["hit_counter"] != force["hits"]):
        raise ValueError("Pure-species force and hit accounting does not close")
    log = (work / "run.log").read_text()
    markers = re.findall(r"AMPS: Global Time Step \(([^)]+)\) = ([0-9.eE+-]+)", log)
    if len(markers) != 1 or markers[0][0] != species or "GOCE normal-flux injection enabled" not in log:
        raise ValueError("Missing pure-species time step or corrected injection receipt")
    # The native diagnostic uses %e, giving rounded digits of the actual dt.
    # Store the rounding interval in physical units before comparing U*dt.
    printed = Decimal(markers[0][1])
    half_unit = Decimal(5).scaleb(printed.as_tuple().exponent - 1)
    speed = float(np.linalg.norm(velocity))
    exposure = [float(printed - half_unit) * speed, float(printed + half_unit) * speed]
    q_area = 0.5 * slab.DENSITY * mass * speed**2 * spec["projected_area_m2"]
    reference = np.array(spec["reference_force_N"])
    data = np.array(force["force_N"])
    sig = np.array(force["sigma_force_N"])
    drag_sig = force["sigma_drag_N"]
    z_comp = (data - reference) / sig
    z_drag = (force["drag_N"] - float(reference @ velocity / speed)) / drag_sig
    gate = (np.max(np.abs(z_comp)) <= plan["component_sigma_limit"] and abs(z_drag) <= plan["drag_sigma_limit"])
    return dict(status="RECORDED", oracle_force_status="PASS" if gate else "FAIL", force_component_z=z_comp.tolist(),
                oracle_drag_z=z_drag, native_dt_text=str(printed), native_dt_s=float(printed), metric_U_dt_m=speed*float(printed),
                U_dt_rounding_interval_m=exposure, native_velocity_m_s=velocity.tolist(), mass_kg=gas["mass_kg"], hits=force["hits"],
                c_cartesian=(data / q_area).tolist(), sigma_c_cartesian=(sig / q_area).tolist(),
                c_drag=force["drag_N"] / q_area, sigma_c_drag=drag_sig / q_area)


def run(output):
    plan = json.loads((output / "plan.json").read_text())
    if slab.digest(Path(__file__)) != plan["driver_sha256"]:
        raise ValueError("Driver changed after plan freeze")

    def execute(entry):
        name, spec = entry
        work = output / name
        try:
            if (slab.digest(work / "slab.in") != spec["input_sha256"] or slab.digest(work / "goce.bdf") != plan["mesh_sha256"]
                    or slab.digest(Path(spec["executable"])) != spec["executable_sha256"]
                    or slab.digest(Path(spec["build_receipt"])) != spec["build_receipt_sha256"]):
                raise ValueError("Frozen deck, mesh, executable or build receipt changed")
            with (work / "run.log").open("x") as log:
                process = subprocess.run(spec["command"], cwd=work, stdout=log, stderr=subprocess.STDOUT,
                                         env=dict(os.environ, OMP_NUM_THREADS="1"))
            (work / "run.status").write_text(f"{process.returncode}\n")
            if process.returncode:
                raise ValueError(f"Native AMPS exit {process.returncode}")
            result = audit(work, name, spec, plan)
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as exc:
            result = dict(status="ERROR", reason=str(exc))
        slab.write_json(work / "result.json", result)
        print(name, result["status"], flush=True)

    def lane(cpu):
        for entry in plan["jobs"].items():
            if entry[1]["cpu"] == cpu:
                execute(entry)

    cpus = plan.get("cpus", RUN_CPUS)
    with ThreadPoolExecutor(max_workers=len(cpus)) as pool:
        list(pool.map(lane, cpus))
    if plan.get("criterion") == "V4-pure-O":
        report_grid(output)
    else:
        report(output)


def pair_compare(a, b, threshold):
    """Compare independently seeded dimensionless forces at the 4-sigma gate."""
    comp = np.subtract(a["c_cartesian"], b["c_cartesian"]) / np.hypot(a["sigma_c_cartesian"], b["sigma_c_cartesian"])
    drag = (a["c_drag"] - b["c_drag"]) / math.hypot(a["sigma_c_drag"], b["sigma_c_drag"])
    return dict(status="PASS" if max(np.max(np.abs(comp)), abs(drag)) <= threshold else "FAIL",
                cartesian_z=comp.tolist(), drag_z=drag)


def report(output):
    plan = json.loads((output / "plan.json").read_text())
    runs = {}
    pairs = {}
    bridges = {}
    for name, spec in plan["jobs"].items():
        work = output / name
        record = work / "result.json"
        runs[name] = json.loads(record.read_text()) if record.exists() else dict(status="RUNNING" if (work / "run.log").exists() else "QUEUED")
        mixture = Path(plan["matched_mixture_plan"]).parent / spec["source_case"] / "result.json"
        # Use an optional already-audited mixed companion as a numerical
        # consistency bridge. The independently seeded pure-pure pairs are
        # the V5 test. This is separate from later V6 superposition.
        if runs[name]["status"] == "RECORDED" and mixture.is_file():
            mixed = json.loads(mixture.read_text())
            if mixed["status"] in ("PASS", "FAIL"):
                bridges[name] = pair_compare(runs[name], mixed, plan["component_sigma_limit"])
    for wall in LAW:
        by_gas = {spec["species"]: runs[name] for name, spec in plan["jobs"].items() if spec["wall"] == wall}
        for i, a in enumerate(MATCHED):
            for b in MATCHED[i+1:]:
                key = f"{wall}-{a}-{b}"
                if by_gas[a]["status"] == by_gas[b]["status"] == "RECORDED":
                    pairs[key] = pair_compare(by_gas[a], by_gas[b], plan["component_sigma_limit"])
                else:
                    pairs[key] = dict(status="PENDING")
    intervals = [r["U_dt_rounding_interval_m"] for r in runs.values() if r["status"] == "RECORDED"]
    common = [max(span[0] for span in intervals), min(span[1] for span in intervals)] if intervals else None
    timing = dict(records=len(intervals), common_U_dt_rounding_interval_m=common,
                  status=("PASS" if common[0] <= common[1] else "FAIL") if len(intervals) == 6 else "PENDING")
    counts = {s: sum(r["status"] == s for r in runs.values()) for s in ("RECORDED", "ERROR", "RUNNING", "QUEUED")}
    print(counts, flush=True)
    slab.write_json(output / "report.json", dict(counts=counts, V5_pure_pairs=pairs, realized_exposure=timing,
                    runs=runs, mixed_run_bridges=bridges))


def report_grid(output):
    """Summarize oracle statuses for the full O-only grid without combining mixtures."""
    plan = json.loads((output / "plan.json").read_text())
    controls = {}
    for name, spec in plan["controls"].items():
        record = Path(spec["path"])
        if slab.digest(record) != spec["sha256"]:
            raise ValueError("A previously audited control was changed after launch")
        controls[name] = json.loads(record.read_text())
    runs = {}
    for name in plan["jobs"]:
        work = output / name
        record = work / "result.json"
        runs[name] = json.loads(record.read_text()) if record.exists() else dict(status="RUNNING" if (work / "run.log").exists() else "QUEUED")
    states = [v.get("oracle_force_status", v["status"]) for v in [*runs.values(), *controls.values()]]
    counts = {s: states.count(s) for s in ("PASS", "FAIL", "ERROR", "RUNNING", "QUEUED")}
    print(counts, flush=True)
    slab.write_json(output / "report.json", dict(counts=counts, acquired_controls=controls, new_runs=runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    make = commands.add_parser("build")
    make.add_argument("output", type=Path)
    make.add_argument("baseline", type=Path)
    pre = commands.add_parser("plan")
    pre.add_argument("builds", type=Path)
    pre.add_argument("mixture", type=Path)
    pre.add_argument("output", type=Path)
    grid = commands.add_parser("plan-grid")
    grid.add_argument("builds", type=Path)
    grid.add_argument("mixture", type=Path)
    grid.add_argument("controls", type=Path)
    grid.add_argument("output", type=Path)
    for action in ("run", "report", "report-grid"):
        commands.add_parser(action).add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "build":
        build_all(output, args.baseline.resolve())
    elif args.action == "plan":
        prepare(args.builds.resolve(), args.mixture.resolve(), output)
    elif args.action == "plan-grid":
        prepare(args.builds.resolve(), args.mixture.resolve(), output, args.controls.resolve())
    elif args.action == "run":
        run(output)
    elif args.action == "report-grid":
        report_grid(output)
    else:
        report(output)
