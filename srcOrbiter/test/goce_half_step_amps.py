"""Build, run and audit the private AMPS S=10 half-step spacecraft control."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_common_force_report as reader


COARSE = common.ARCHIVE/"goce-publication-r3c-mt-20261224"
COARSE_SHA = "44776bba4dc33da93440e217a9a8b03eaca49840f6ae3f584d92c6eb873bd32d"
COARSE_SLOTS = (25, 50, 100, 200, 400, 800, 1000, 1000, 1000, 1000)
HALF_SLOTS = (49, 100, 200, 400, 800, 1600, 2000, 2000, 2000, 2000)
SEEDS = tuple(2016230100+100*i for i in range(8))
CPUS = tuple(range(8))
SPECIES = "O_NRLMSIS"


def sole_replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected a unique archived source anchor: {old!r}")
    return text.replace(old, new)


def private_source(original):
    """Change only the drag schedule and initialization of particle weights."""
    # A record at iteration zero precedes the first move. Doubling the
    # initial window of 25 output slots would count that empty slot twice.
    # Set the first target to 49 and schedule each later physical boundary.
    text = sole_replace(original, "    PIC::DataOutputFileNumber=0;", """    PIC::DataOutputFileNumber=0;
    static constexpr long halfSlots[]={49,100,200,400,800,1600,2000,2000,2000,2000};
    std::size_t nextHalfSlot=1;
    PIC::RequiredSampleLength=halfSlots[0];""")
    text = sole_replace(text,
        "        PIC::RequiredSampleLength*=2;\n        if (PIC::RequiredSampleLength>1000) PIC::RequiredSampleLength=1000;",
        """        if (nextHalfSlot>=sizeof(halfSlots)/sizeof(halfSlots[0]))
          exit(__LINE__,__FILE__,"GOCE half-step run must stop at its tenth output");
        PIC::RequiredSampleLength=halfSlots[nextHalfSlot++];""")
    # Global statistical weight is full model influx over a time step
    # divided by the reference injection target. Halve the target along
    # with the step to preserve the physical molecules per model particle.
    anchor = "  PIC::ParticleWeightTimeStep::LocalBlockInjectionRate=Orbiter::UpstreamBC::BoundingBoxInjectionRate;"
    text = sole_replace(text, anchor, """  if (PIC::nTotalSpecies!=1 || PIC::nTotalThreads!=1 ||
      Orbiter::CharacteristicSpeed!=16000.0 || Orbiter::RuntimeInput::nTotalIterations!=11147)
    exit(__LINE__,__FILE__,"GOCE half-step diagnostic requires its sealed O-only one-rank deck");
  PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber=250.0;
"""+anchor)
    anchor = "  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::AdjustParticleWeight_ConstantWeightOverTimeStep_KeepMinParticleWeight(s);"
    return sole_replace(text, anchor, anchor+"""
  // This diagnostic records the realized weight after the normal
  // initialization path. Hexadecimal output keeps all double precision.
  double weightOverTimeStep=0.0;
  const double diagnosticWeight=PIC::ParticleWeightTimeStep::GetMinLocalParticleWeightValue(0,weightOverTimeStep);
  if (PIC::ThisThread==0)
    printf("GOCE half-step dt_s=%a weight=%a target=%.17g speed_m_s=%.17g\\n",
      PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0),diagnosticWeight,
      PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber,Orbiter::CharacteristicSpeed);
""")


def capture(log, argv, cwd):
    with log.open("x") as stream:
        subprocess.run(argv, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, check=True)


def compile_private(out, coarse):
    """Recover the archived compiler/link flags and prove a no-op relink."""
    build = out/"build"
    build.mkdir()
    tree = Path(coarse["executable"]["amps"]).parent
    recipe = tree.parent/"build-O_NRLMSIS.log"
    build_receipt = tree.parent/"build-O_NRLMSIS.json"
    receipt = common.load(build_receipt)
    if receipt["executable_sha256"] != coarse["executable_sha256"]["amps"]:
        raise ValueError("Build receipt and successful coarse executable differ")
    common.check(tree/"amps", receipt["executable_sha256"])
    common.check(tree/"goce-flight.conf", receipt["config_sha256"])
    common.check(tree/"species.input", receipt["species_input_sha256"])
    for relative, sha in receipt["generated_source_sha256"].items():
        common.check(tree/"build"/relative, sha)
    check_paths = ("build/main/main.a", "build/main/main.cpp", "build/main/main.o",
                   "build/libAMPS.a", "share/lib/libSHARE.a", "build/pic/pic.cpp",
                   "build/pic/pic_weight_time.cpp", "goce-flight.conf", "species.input", "amps")
    archive_hashes = {str(tree/f): common.digest(tree/f) for f in check_paths}
    archive_hashes[str(recipe)] = common.digest(recipe)
    archive_hashes[str(build_receipt)] = common.digest(build_receipt)
    original = (tree/"build/main/main.cpp").read_text()
    cpp = build/"main.cpp"
    cpp.write_text(private_source(original))
    (build/"original-main.cpp").write_text(original)
    source_lines = recipe.read_text().splitlines()
    compile_line, = [x for x in source_lines if x.startswith("mpicxx ") and x.endswith(" main.cpp -o main.o")]
    start, = [i for i, x in enumerate(source_lines) if x.startswith("mpif90 -o amps build/main/main.a ")]
    linker = shlex.split(source_lines[start].rstrip().removesuffix("\\")+" "+source_lines[start+1]) if hasattr(str, "removesuffix") else shlex.split(source_lines[start].rstrip().rstrip("\\")+" "+source_lines[start+1])
    cc = shlex.split(compile_line)
    main_object = build/"main.o"
    cc[cc.index("main.cpp")] = str(cpp)
    cc[-1] = str(main_object)
    control = linker.copy()
    control[control.index("amps")] = str(build/"coarse-relink")
    capture(build/"coarse-relink.log", control, tree)
    common.check(build/"coarse-relink", receipt["executable_sha256"])

    capture(build/"compile.log", cc, tree/"build/main")
    link = linker.copy()
    link[link.index("amps")] = str(build/"amps")
    link[link.index("build/main/main.a")] = str(main_object)
    capture(build/"link.log", link, tree)
    common.save(build/"receipt.json", dict(
        status="READY", source_revision=receipt["source_revision"],
        archive_sha256=archive_hashes, base_sha256=receipt["executable_sha256"],
        executable_sha256=common.digest(build/"amps"),
        private_main_sha256=common.digest(cpp), compiler={k: subprocess.check_output(
            [k, "--version"], text=True, stderr=subprocess.STDOUT).splitlines()[0]
            for k in (cc[0], link[0])},
        compile_command=cc, compile_directory=str(tree/"build/main"),
        link_command=link, link_directory=str(tree), no_op_link_command=control,
    ))
    return build


def validate_seeds(root):
    names = {"seed", "seeds", "run_seed", "rank_seeds", "base_seed"}
    def named_seeds(item):
        if isinstance(item, dict):
            for key, value in item.items():
                if key in names:
                    vals = value if isinstance(value, list) else [value]
                    yield from (v for v in vals if type(v) is int)
                else:
                    yield from named_seeds(value)
        elif isinstance(item, list):
            for x in item:
                yield from named_seeds(x)
    checked = 0
    for folder in sorted(root.glob("goce-*")):
        for pattern in ("plan.json", "burn-in-plan.json", "*/plan.json", "*/burn-in-plan.json"):
            for path in sorted(folder.glob(pattern)):
                overlap = set(named_seeds(common.load(path))).intersection(SEEDS)
                if overlap:
                    raise ValueError(f"Reuse of AMPS stream identifiers {sorted(overlap)} from {path}")
                checked += 1
    return checked


def edit_deck(deck, seed, source_seed):
    for old, new in (("characteristic_speed_m_s = 8000", "characteristic_speed_m_s = 16000"),
                     ("iterations = 5573", "iterations = 11147"),
                     (f"seed = {source_seed}", f"seed = {seed}")):
        deck = sole_replace(deck, old, new)
    return deck


def exposure():
    coarse = np.cumsum(COARSE_SLOTS)-1
    half = np.cumsum(HALF_SLOTS)-1
    if not np.array_equal(half, 2*coarse):
        raise ValueError("Unmatched physical output intervals")
    return half.tolist()


def prepare(out):
    common.check(COARSE/"plan.json", COARSE_SHA)
    coarse = common.verified_plan(COARSE)
    prior = common.load(COARSE/"report/comparison.json")
    if prior["status"] != "PASS" or prior["plan_sha256"] != COARSE_SHA:
        raise ValueError("Expected completed qualified S=10 comparison")
    states = exposure()
    if (coarse["burn_moves"], coarse["window_moves"], coarse["windows"]) != (2574, 1000, 3):
        raise ValueError("Coarse reference has a different exposure")
    root = out.parent
    earlier_plans = validate_seeds(root)
    out.mkdir(parents=True)
    build = compile_private(out, coarse)
    shutil.copyfile(Path(__file__), out/Path(__file__).name)
    state = coarse["state"].copy()
    state["dt_s"] /= 2
    jobs = {}
    for i, (seed, cpu) in enumerate(zip(SEEDS, CPUS), 1):
        name = f"amps-{i:02d}"
        old, new = COARSE/name, out/name
        prev = coarse["jobs"][name]
        common.verify_job(old, prev, COARSE_SHA)
        new.mkdir()
        for filename in prev["input_sha256"]:
            if filename != "common.in":
                shutil.copyfile(old/filename, new/filename)
        (new/"common.in").write_text(edit_deck((old/"common.in").read_text(), seed, prev["seed"]))
        jobs[name] = dict(engine="amps", seed=seed, ranks=1, cpu=cpu,
                          command=["taskset", "-c", str(cpu), "mpiexec", "-n", "1",
                                   "--bind-to", "none", "taskset", "-c", str(cpu),
                                   str(build/"amps"), "-i", "common.in", "-case", common.CASE],
                          input_sha256={p.name: common.digest(p) for p in sorted(new.iterdir())},
                          coarse_volume_mesh_sha256=common.digest(old/"PT/plots/VolumeMesh.dat"))
    common.save(out/"plan.json", dict(
        scope="Pure O CLL S=10 GOCE AMPS half step at fixed molecular weight and physical exposure.",
        coarse_path=str(COARSE), coarse_plan_sha256=COARSE_SHA,
        created_utc=common.stamp(), source_revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=common.ROOT, text=True).strip(),
        earlier_seed_plans_checked=earlier_plans, jobs=jobs, state=state,
        burn_moves=states[6], window_moves=HALF_SLOTS[-1], windows=3,
        sampling_slots=list(HALF_SLOTS), completed_moves=states, reference_area_m2=1,
        output_threshold=states[-1]-1, reference_injection_target=250,
        exact_dt_weight_rtol=1e-11, driver_sha256=common.digest(Path(__file__)),
        coarse_report_sha256=common.digest(COARSE/"report/comparison.json"),
        build_receipt_sha256=common.digest(build/"receipt.json"),
        executable_sha256=common.digest(build/"amps")))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def verified(out):
    sha = (out/"plan.sha256").read_text().split()[0]
    common.check(out/"plan.json", sha)
    plan = common.load(out/"plan.json")
    common.check(out/Path(__file__).name, plan["driver_sha256"])
    common.check(Path(__file__), plan["driver_sha256"])
    common.check(out/"build/receipt.json", plan["build_receipt_sha256"])
    common.check(out/"build/amps", plan["executable_sha256"])
    common.check(COARSE/"plan.json", plan["coarse_plan_sha256"])
    common.check(COARSE/"report/comparison.json", plan["coarse_report_sha256"])
    return plan, sha


def startup(path, plan):
    """Verify production initialization, geometry and exact printed doubles."""
    spec = plan["jobs"][path.name]
    state = plan["state"]
    mesh, _ = reader.geometry.canonical_source((path/"goce.bdf").read_bytes())
    reader.amps_startup(path, state, mesh)
    common.check(path/"PT/plots/VolumeMesh.dat", spec["coarse_volume_mesh_sha256"])
    stdout = (path/"stdout.log").read_text()
    vals, = re.findall(r"GOCE half-step dt_s=(\S+) weight=(\S+) target=(\S+) speed_m_s=(\S+)", stdout)
    dt, weight = map(float.fromhex, vals[:2])
    if tuple(map(float, vals[2:])) != (250, 16000):
        raise ValueError("Changed half-step controls")
    rtol = plan["exact_dt_weight_rtol"]
    if not math.isclose(dt, state["dt_s"], rel_tol=rtol) or not math.isclose(
            weight, state["reservoir"]["weight"], rel_tol=rtol):
        raise ValueError(f"Wrong realized step/weight {vals[:2]}")
    return dict(dt_s=dt, weight=weight, volume_mesh_sha256=spec["coarse_volume_mesh_sha256"])


def record_windows(path, plan):
    """Validate and project native signed forces after the 5,148-move burn."""
    spec, state = plan["jobs"][path.name], plan["state"]
    realized = startup(path, plan)
    directory = path/"PT/plots"
    rows, parts = ([json.loads(s) for s in (directory/name).read_text().splitlines()]
                   for name in ("force-history.jsonl", "force-components.jsonl"))
    if not len(rows) == len(parts) == len(HALF_SLOTS):
        raise ValueError("Incomplete half-step windows")
    gas = dict(name=SPECIES, **{"number_density_m-3": state["number_density_m3"],
                               "mass_kg": state["mass_kg"]})
    q = state["dynamic_pressure_pa"]*plan["reference_area_m2"]
    direction = np.array(state["velocity"])/math.hypot(*state["velocity"])
    output = []
    for i, (r, component, length) in enumerate(zip(rows, parts, HALF_SLOTS)):
        if any(z["output_number"] != i or z["sample_length_iterations"] != length
               for z in (r, component)):
            raise ValueError("Wrong sample window or length")
        if (r["mpi_processes"] != 1 or r["openmp_threads_per_process"] != 1
                or r["random_seed"]["run_seed"] != spec["seed"]
                or r["runtime_input"] != {"case": common.CASE, "path": "common.in"}
                or r["inflow"]["species"] != [gas]
                or r["inflow"]["velocity_m_s"] != state["velocity"]
                or r["inflow"]["temperature_k"] != state["gas_temperature_k"]
                or r["gas_surface_interaction"] != {"model": {SPECIES: "cll"},
                    "wall_temperature_k": state["wall_temperature_k"]}):
            raise ValueError("Incorrect AMPS gas, wall, rank or seed identity")
        total, = r["species"]
        native = r["total"]
        force = np.array(native["force_N"])
        n, t = [np.asarray(component["total"][k+"_force_N"]) for k in ("normal", "tangential")]
        hit = native["hits"]
        drag = float(force @ direction)
        if (force.shape != (3,) or not np.isfinite(force).all()
                or total["name"] != SPECIES or total["force_N"] != native["force_N"]
                or not hit == total["hits"] == native["hit_counter"] or hit < 0
                or (i >= 7 and hit == 0)
                or not np.allclose(force, n+t, rtol=1e-10, atol=1e-17)
                or not np.allclose(force*length, native["momentum_rate_sum_N"], rtol=1e-12, atol=1e-17)
                or not math.isclose(drag, native["drag_N"], rel_tol=1e-10, abs_tol=1e-17)):
            raise ValueError("AMPS native force or hit closure failed")
        if i >= 7:
            vector = (*force, drag)
            output.append(dict(job=path.name, seed=spec["seed"], window=i-6, hits=hit,
                               **{f"F_{k}_N": v for k, v in zip(reader.LABELS, vector)},
                               **{f"C_{k}": v/q for k, v in zip(reader.LABELS, vector)}))
    params = dict(row.split("=", 1) for row in (directory/"drag-coefficient-test.dat").read_text().splitlines()
                  if "=" in row)
    if (float(params["boltzmann_constant"]) != 1.3806503e-23
            or int(params["iterations"]) != plan["output_threshold"]
            or int(params["seed"]) != spec["seed"]
            or int(params["hits"]) != output[-1]["hits"]
            or int(params["sample_length"]) != HALF_SLOTS[-1]
            or rows[-1] != common.load(directory/"force.json")):
        raise ValueError("Final native force or runtime echo differs")
    for key in ("normal_energy_accommodation", "tangential_momentum_accommodation"):
        if not math.isclose(float(params[f"species.{SPECIES}.{key}"]), state["cll_"+key], rel_tol=6e-10):
            raise ValueError("Changed physical CLL coefficients")
    return output, realized


def report(out, dest):
    plan, sha = verified(out)
    blocks, native = [], {}
    for name, spec in plan["jobs"].items():
        path = out/name
        receipt = common.verify_job(path, spec, sha)
        rows, state = record_windows(path, plan)
        blocks.extend(rows)
        native[name] = dict(state, elapsed_s=receipt["elapsed_s"],
                            receipt_sha256=common.digest(path/"receipt.json"))
    dest.mkdir(parents=True)
    with (dest/"windows.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(blocks[0]))
        writer.writeheader()
        writer.writerows(blocks)
    columns = [f"F_{key}_N" for key in reader.LABELS]
    means = np.array([[b[key] for key in columns] for b in blocks]).reshape((8,3,4)).mean(axis=1)
    stats = {key: value.tolist() for key, value in reader.summarize(means).items()}
    common.save(dest/"summary.json", dict(status="NATIVE_AUDIT_PASS", plan_sha256=sha,
        complete_runs=len(native), dt_s=plan["state"]["dt_s"], scored_window_s=plan["state"]["dt_s"]*HALF_SLOTS[-1],
        burn_s=plan["state"]["dt_s"]*plan["burn_moves"], native=native,
        quantities=reader.LABELS, forces_N=stats,
        windows_sha256=common.digest(dest/"windows.csv")))


def run(out):
    plan, sha = verified(out)
    with (out/"supervisor.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        def launch(item):
            name, spec = item
            path = out/name
            common.check(out/"plan.json", sha)
            for filename, expected in spec["input_sha256"].items():
                common.check(path/filename, expected)
            if (path/"receipt.json").exists():
                common.verify_job(path, spec, sha)
                return
            if set(p.name for p in path.iterdir()) != set(spec["input_sha256"]):
                archive = out/(name+".interrupted-"+common.stamp().replace(":", ""))
                path.rename(archive)
                path.mkdir()
                for filename in spec["input_sha256"]:
                    shutil.copyfile(archive/filename, path/filename)
            start = common.stamp()
            print(start, "run", name, "core", spec["cpu"], flush=True)
            import time
            tic = time.monotonic()
            with (path/"stdout.log").open("x") as stdout, (path/"stderr.log").open("x") as stderr:
                proc = subprocess.Popen(spec["command"], cwd=path, stdout=stdout, stderr=stderr,
                                        pass_fds=(lock.fileno(),))
                common.save(path/"launch.json", dict(pid=proc.pid, start_utc=start, plan_sha256=sha))
                rc = proc.wait()
            (path/"run.status").write_text(f"{rc}\n")
            files = common.AMPS_OUTPUTS+("run.status", "stdout.log", "stderr.log", "launch.json")
            files += tuple(p.name for p in path.glob("*.TriangulationExternalNormalVector.bin"))
            common.save(path/"receipt.json", dict(returncode=rc, plan_sha256=sha, start_utc=start,
                end_utc=common.stamp(), elapsed_s=time.monotonic()-tic, output_sha256={
                    f: common.digest(path/f) for f in files if (path/f).is_file()}))
            common.verify_job(path, spec, sha)
            record_windows(path, plan)
            print(common.stamp(), "audited", name, flush=True)
        with ThreadPoolExecutor(max_workers=len(CPUS)) as pool:
            list(pool.map(launch, plan["jobs"].items()))
        report(out, out/"report")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("prepare", "run", "startup", "report"))
    cli.add_argument("archive", type=Path)
    cli.add_argument("--destination", type=Path)
    cli.add_argument("--job", default="amps-01")
    args = cli.parse_args()
    out = args.archive.resolve()
    if args.action == "prepare":
        prepare(out)
    elif args.action == "run":
        run(out)
    elif args.action == "startup":
        print(json.dumps(startup(out/args.job, verified(out)[0]), indent=2))
    else:
        if args.destination is None:
            cli.error("report requires a fresh --destination")
        report(out, args.destination.resolve())
