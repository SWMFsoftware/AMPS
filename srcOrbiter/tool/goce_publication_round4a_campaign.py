#!/usr/bin/env python3
"""Prepare, validate and run the 300-case GOCE numerical development campaign."""

import argparse
import json
from collections import Counter
from datetime import datetime
import math
import os
from pathlib import Path
import re
import shutil
from statistics import mean
import subprocess
import sys
import time
import traceback

import numpy as np

from goce_burn_in import RANKS, REQUEST, SCHEDULE
from goce_convergence_native import audit_native
from goce_convergence_report import MESH, SPECIES, parameters_from_log, read_windows, write_csv
from goce_expanded_convergence import check_hash
from goce_publication_round2a import atomic_json, claim, stamp, utc
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, read_rows, sha256
from goce_snapshot_compare import WALL_KEYS
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix


SOURCE = Path(__file__).resolve()
DECK = REPO / "input/goce-flight/flight-two-orbits-50-six-walls.in"
BUILD = RUN_ROOT / "goce-convergence-normal-mt-builds-20261221/build-N500.json"
ARC = RUN_ROOT / "goce-two-orbits-50-20261216"
WALLS = ("dria", "diffuse", "maxwell", "cll", "folded-e0", "folded-e05")
EPOCHS = tuple(f"two-orbits-{i:03d}" for i in range(1, 51))
FIRST_SEED = 2016400000
LANES = {str(i + 1): tuple(range(i * RANKS, (i + 1) * RANKS)) for i in range(3)}
LANES["transition"] = (14, 15, 16, 17, 32, 33)
PROBE_CPUS = (14, 15, 16, 17, 18, 19)
FIRST_SCORED_MOVE = 2575
LAST_SCORED_MOVE = 5574
FRAME = "GOCE body GRF"
EXPECTED_NATIVE = ("force.json", "force-history.jsonl", "force-components.jsonl",
                   "drag-coefficient-test.dat", "VolumeMesh.dat")


def field(text, name):
    rows = re.findall(rf"(?m)^\s*{re.escape(name)}\s*=\s*([^!\n]+?)\s*$", text)
    if len(rows) != 1:
        raise ValueError(f"Expected one {name} field")
    return rows[0]


def blocks(text, name):
    results = re.findall(
        rf"(?ms)^([ ]*)#begin {name}: ([^\n]+)\n(.*?)^\1#end {name}\s*?$", text)
    if len(results) != len({value for _, value, _ in results}):
        raise ValueError(f"Duplicate {name}")
    return {value: body for _, value, body in results}


def candidate_deck(deck):
    """Replace just the stop request and reserved seed assignments."""
    if tuple(blocks(deck, "case")) != EPOCHS or tuple(blocks(deck, "wall")) != WALLS:
        raise ValueError("Unexpected GOCE deck axes")
    changed, n = re.subn(r"(?m)^(    iterations = )1575$", rf"\g<1>{REQUEST}", deck)
    if n != 1 or int(field(deck, "required_mpi_ranks")) != RANKS:
        raise ValueError("Wrong campaign stop request or MPI rank count")

    def rewrite(text, key, values):
        seeds = iter(values)
        result, count = re.subn(rf"(?m)^([ ]+{key} = )\d+$",
                                lambda m: m.group(1) + str(next(seeds)), text)
        if count != len(values):
            raise ValueError(f"Wrong number of {key} assignments")
        return result

    changed = rewrite(changed, "seed", [FIRST_SEED + RANKS * i for i in range(len(EPOCHS))])
    return rewrite(changed, "seed_offset", [RANKS * len(EPOCHS) * i for i in range(len(WALLS))])


def wall_settings(block, species):
    model = field(block, "model")
    parameters = dict.fromkeys(species, None)
    for name, body in blocks(block, "species").items():
        params = {key: float(field(body, key)) for key in WALL_KEYS[model]}
        if name not in parameters:
            raise ValueError(f"Unexpected wall species {name}")
        parameters[name] = params
    if not WALL_KEYS[model]:
        parameters = {name: {} for name in species}
    if any(v is None for v in parameters.values()):
        raise ValueError("Wall parameter roster is incomplete")
    return dict(model=model, wall_temperature_k=float(field(block, "wall_temperature_k")),
                species_parameters=parameters)


def verify_state(block, state):
    """Cross-check physical inflow from the sealed deck against orbit receipts."""
    velocity = [float(v) for v in field(block, "velocity_m_s").split(",")]
    densities = {name: float(field(body, "number_density_m-3"))
                 for name, body in blocks(block, "species").items()}
    expected = {f"{k}_NRLMSIS": v for k, v in state["species_number_density_m3"].items()}
    if (densities.keys() != expected.keys()
            or any(not math.isclose(densities[k], expected[k], rel_tol=1e-13) for k in expected)
            or not np.allclose(velocity, state["flow_grf_m_s"], rtol=1e-13, atol=1e-14)
            or not math.isclose(float(field(block, "temperature_k")), state["msis_result"]["Tn"], rel_tol=1e-13)):
        raise ValueError("Deck inflow differs from the frozen physical state")
    speed = float(field(block, "characteristic_speed_m_s"))
    if speed <= 0 or not math.isfinite(speed):
        raise ValueError("Invalid time step reference speed")
    return speed


def prior_seed_scan(root):
    """Check the requested block against earlier local plans, manifests and input decks."""
    args = ["rg", "--no-ignore", "--no-filename", "--maxdepth", "4", "-o", "-N",
            rf"\b{str(FIRST_SEED)[:6]}[0-9]{{4}}\b", "-g", "*plan*.json", "-g", "*seed*.csv",
            "-g", "*manifest*.json", "-g", "*.in", str(RUN_ROOT), str(REPO / "input")]
    result = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if result.returncode not in (0, 1):
        raise ValueError(f"Unable to read old seed reservations: {result.stderr}")
    used = set(map(int, result.stdout.split()))
    if used.intersection(range(FIRST_SEED, FIRST_SEED + len(EPOCHS) * len(WALLS) * RANKS)):
        raise ValueError(f"The fixed seed block already appears in the archive. Choose a fresh plan for {root}.")


def prepare(root):
    if root.parent != RUN_ROOT or root.exists():
        raise ValueError("Choose a new campaign directly under test_output/srcOrbiter")
    prior_seed_scan(root)
    grid_file = ARC / "orbit-grid.json"
    grid = read_json(grid_file)
    check_hash(ARC / "flight.in", grid["runtime_input_sha256"])
    check_hash(ARC / "epochs.csv", grid["epoch_manifest_sha256"])
    orbit = read_rows(ARC / "epochs.csv")
    if tuple(row["case"] for row in orbit) != EPOCHS or orbit[0]["utc"] != grid["first_utc"] or orbit[-1]["utc"] != grid["last_utc"]:
        raise ValueError("Archived flight epochs differ from their grid receipt")
    times = [datetime.fromisoformat(r["utc"]) for r in orbit]
    if any(t1 >= t2 for t1, t2 in zip(times, times[1:])):
        raise ValueError("Frozen epoch times must increase strictly")
    build = read_json(BUILD)
    exe = Path(build["executable"])
    check_hash(exe, build["executable_sha256"])
    mesh_sha = sha256(MESH)
    if (build["rng"] != "mersenne-twister" or build["injection_flux"] != "normal-drift"
            or float(build["reference_particle_number"]) != 500 or build["model_data_path"] != "."
            or not build["requires_force_components"] or build["species_sha256"] != sha256(SPECIES)):
        raise ValueError("The archived build does not match the requested development configuration")
    root.mkdir()
    deck = root / "flight.in"
    changed = candidate_deck(DECK.read_text())
    deck.write_text(changed)
    case_blocks, wall_blocks = blocks(changed, "case"), blocks(changed, "wall")
    sources, seeds, jobs, states = {}, set(), [], {}
    for row in orbit:
        case = row["case"]
        state_path = ARC / case / "conditions.json"
        state = read_json(state_path)
        if (state["utc"] != row["utc"] or state["cases"] != {case: int(row["seed"])}
                or state["mesh_sha256"] != mesh_sha):
            raise ValueError(f"Case conditions differ from archive or geometry at {case}")
        speed = verify_state(case_blocks[case], state)
        states[case] = dict(sha256=sha256(state_path), path=str(state_path))
        # Retain provenance of the solver's geophysical state. The EGG
        # observation values are excluded from the solver-side receipt.
        for path, digest in state["sources"].items():
            if Path(path).name.startswith("GO_CONS_EGG"):
                continue
            if sources.setdefault(path, digest) != digest:
                raise ValueError(f"Inconsistent archived source digest for {path}")
        physics_state = {k: v for k, v in state.items() if not k.startswith("egg_")}
        physics_state["sources"] = {k: v for k, v in state["sources"].items()
                                    if not Path(k).name.startswith("GO_CONS_EGG")}
        base_seed = int(field(case_blocks[case], "seed"))
        species = [f"{name}_NRLMSIS" for name in state["species_number_density_m3"]]
        for wall in WALLS:
            parameters = wall_settings(wall_blocks[wall], species)
            seed = base_seed + int(field(wall_blocks[wall], "seed_offset"))
            rank_seeds = list(range(seed, seed + RANKS))
            if seeds.intersection(rank_seeds):
                raise ValueError("The rank-seed intervals overlap")
            seeds.update(rank_seeds)
            directory = root / "jobs" / wall / case
            directory.mkdir(parents=True)
            conditions = directory / "conditions.json"
            atomic_json(conditions, dict(physics_state, cases={case: seed}))
            jobs.append(dict(case=case, wall=wall, utc=row["utc"], level="500", seed=seed,
                             rank_seeds=rank_seeds, conditions_sha256=sha256(conditions),
                             characteristic_speed_m_s=speed, wall_settings=parameters))
    for name, digest in sources.items():
        check_hash(Path(name), digest)
    if seeds != set(range(FIRST_SEED, FIRST_SEED + 1800)):
        raise ValueError("Not exactly 1800 distinct contiguous rank seeds")
    shutil.copyfile(BUILD, root / "build.json")
    manifest = dict(scope="Development wall-law sensitivity on the previously inspected two-orbit arc",
                    frozen_utc=utc(), source_sha256=sha256(SOURCE), official_deck_sha256=sha256(DECK),
                    orbit_grid_sha256=sha256(grid_file), original_state_inputs=states,
                    geophysical_sources_sha256=sources, executable_sha256=build["executable_sha256"],
                    mesh_sha256=mesh_sha, species_sha256=sha256(SPECIES),
                    build_sha256=sha256(root / "build.json"), deck_sha256=sha256(deck),
                    ranks=RANKS, threads_per_rank=1, iterations_requested=REQUEST,
                    native_schedule=list(SCHEDULE), burn_moves=FIRST_SCORED_MOVE - 1, scored_moves=3000,
                    lanes=LANES, jobs=jobs)
    atomic_json(root / "plan.json", manifest)
    (root / "plan.sha256").write_text(sha256(root / "plan.json") + "  plan.json\n")
    write_csv(root / "seed-ledger.csv",
              [dict(case=j["case"], wall=j["wall"], rank=k, seed=s)
               for j in jobs for k, s in enumerate(j["rank_seeds"])])
    print("Prepared 300 selections, 300 condition hashes and 1800 fresh rank seeds", flush=True)


def job_dir(root, job):
    return root / "jobs" / job["wall"] / job["case"]


def verified_plan(root, *, full=False):
    plan_path = root / "plan.json"
    digest = (root / "plan.sha256").read_text().split()[0]
    check_hash(plan_path, digest)
    plan = read_json(plan_path)
    for path, key in ((SOURCE, "source_sha256"), (MESH, "mesh_sha256"), (SPECIES, "species_sha256"),
                      (root / "flight.in", "deck_sha256"), (root / "build.json", "build_sha256")):
        check_hash(path, plan[key])
    executable = Path(read_json(root / "build.json")["executable"])
    check_hash(executable, plan["executable_sha256"])
    if full:
        if [(j["case"], j["wall"]) for j in plan["jobs"]] != [(e, w) for e in EPOCHS for w in WALLS]:
            raise ValueError("Unexpected case roster")
        for job in plan["jobs"]:
            check_hash(job_dir(root, job) / "conditions.json", job["conditions_sha256"])
        for path, sha in plan["geophysical_sources_sha256"].items():
            check_hash(Path(path), sha)
    return plan, digest, executable


def preflight(root, cpus):
    """Run the native parser without invoking the particle mover."""
    plan, digest, executable = verified_plan(root, full=True)
    verify_mpi_group(cpus)
    out = root / ("preflight-" + stamp())
    out.mkdir()
    prefix = mpi_prefix(RANKS, cpus) + [str(executable), "-i", str(root / "flight.in")]
    commands = []
    def checked(args, name):
        command = prefix + args
        commands.append(command)
        result = subprocess.run(command, cwd=out, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
        (out / name).write_text(result.stdout)
        result.check_returncode()
        return result.stdout

    if "checked 300 case-wall selections with 1800 distinct rank seeds" not in checked(
            ["--check-all"], "check-all.log"):
        raise ValueError("Native --check-all did not verify every selected condition")
    for job in [j for j in plan["jobs"] if j["case"] == "two-orbits-025"]:
        text = checked(["-case", job["case"], "-wall", job["wall"], "--check-input"], job["wall"] + ".log")
        rank_seeds = ",".join(map(str, job["rank_seeds"]))
        for expected in ("! case=" + job["case"], "! wall=" + job["wall"],
                         "! rank_seeds=" + rank_seeds, "model = " + job["wall_settings"]["model"],
                         f"iterations = {REQUEST}"):
            if expected not in text:
                raise ValueError(f"Missing expected resolved native input: {expected}")
    atomic_json(root / "preflight.json", dict(status="PASS", plan_sha256=digest,
                                              native_case_wall_selections=300, distinct_rank_seeds=1800,
                                              directory=str(out.relative_to(root)), commands=commands,
                                              logs_sha256={p.name: sha256(p) for p in sorted(out.glob("*.log"))}))
    print("Native preflight passed for all 300 selectors and all six linked 025 input receipts", flush=True)


def require_preflight(root, digest):
    check = read_json(root / "preflight.json")
    if check["status"] != "PASS" or check["plan_sha256"] != digest:
        raise ValueError("Native preflight must pass for this exact plan before launch")
    for name, sha in check["logs_sha256"].items():
        check_hash(root / check["directory"] / name, sha)


def summarized_force(native, history, components, conditions, dt, seed):
    """Pool equal exposure records in the body frame before any orbit projection."""
    along = np.asarray(conditions["along_grf"])
    mass = float(conditions["mass_kg"])
    rows = read_windows(native, along, mass, seed, dt, sample_windows=SCHEDULE)
    scored = [i for i, row in enumerate(rows)
              if FIRST_SCORED_MOVE <= row["first_move_1_based"]
              and row["last_move_1_based"] <= LAST_SCORED_MOVE]
    if (len(scored) != 3 or rows[scored[0]]["first_move_1_based"] != FIRST_SCORED_MOVE
            or rows[scored[-1]]["last_move_1_based"] != LAST_SCORED_MOVE
            or any(rows[i]["window_iterations"] != 1000 or rows[i]["moves_exposed"] != 1000 for i in scored)):
        raise ValueError("The scored pool must contain W1–W3 and 3,000 actual mover advances")
    ledger = []
    for i in scored:
        sample = history[i]
        energy = components[i]["total"]
        ledger.append(dict(rows[i], force_N=sample["total"]["force_N"],
                           force_frame=sample["frame"],
                           species_model_hits={r["name"]: r["hits"] for r in sample["species"]},
                           gas_translational_power_W=energy["gas_translational_power_W"],
                           wall_translational_power_W=energy["wall_translational_power_W"]))
    # The same native dt and equal 1,000-move durations hold within each run.
    # Keeping each native window lets the consumer reproduce this mean.
    total_hits = sum(row["hits"] for row in ledger)
    force = [mean(row["force_N"][axis] for row in ledger) for axis in range(3)]
    power = mean(row["wall_translational_power_W"] for row in ledger)
    return ledger, dict(force_frame=FRAME, force_x_N=force[0], force_y_N=force[1],
                        force_z_N=force[2], mean_wall_translational_power_W=power,
                        mean_gas_translational_power_W=-power,
                        sample_first_move=FIRST_SCORED_MOVE, sample_last_move=LAST_SCORED_MOVE,
                        total_model_hits=total_hits, mean_model_hits_per_move=total_hits / 3000,
                        native_dt_s_rounded=dt, scored_duration_s_rounded=3000 * dt)


def audit_attempt(root, job, plan, digest, attempt, seconds):
    native = attempt / job["case"]
    plots = native / "PT/plots"
    directory = job_dir(root, job)
    conditions = read_json(directory / "conditions.json")
    check_hash(directory / "conditions.json", job["conditions_sha256"])
    common = dict(wall=job["wall_settings"], deck_path=root / "flight.in",
                  deck_sha256=plan["deck_sha256"], mesh_sha256=plan["mesh_sha256"],
                  characteristic_speed_m_s=job["characteristic_speed_m_s"],
                  iterations_requested=REQUEST, sample_windows=SCHEDULE)
    history = audit_native(attempt, conditions, **common)
    components = [json.loads(line) for line in (plots / "force-components.jsonl").read_text().splitlines()]
    species = {f"{name}_NRLMSIS" for name in conditions["species_number_density_m3"]}
    times, weights = parameters_from_log(native / "amps.log", species)
    text = (native / "amps.log").read_text()
    if len(set(times.values())) != 1 or "GOCE normal-flux injection enabled" not in text:
        raise ValueError("Expected global time step and linked normal-flux injection")
    if any(not math.isfinite(w) or w <= 0 for w in weights.values()):
        raise ValueError("Invalid native species particle weights")
    ledger, summary = summarized_force(plots, history, components, conditions,
                                       next(iter(times.values())), job["seed"])
    summary.update(dict(case=job["case"], wall=job["wall"], utc=job["utc"],
                        receipt_path=str((directory / "result.json").relative_to(root))))
    output_paths = [plots / name for name in EXPECTED_NATIVE] + [native / name for name in (
        "amps.log", "command.json", "run.status", "goce.bdf")] + [attempt / "launch.json"]
    return dict(status="AUDITED", job=job, plan_sha256=digest, wall_s=seconds,
                attempt=str(attempt.relative_to(root)), executable_sha256=plan["executable_sha256"],
                conditions_sha256=job["conditions_sha256"], deck_sha256=plan["deck_sha256"],
                native_species_weights_rounded=weights, scored_windows=ledger, summary=summary,
                native_sha256={str(p.relative_to(root)): sha256(p) for p in output_paths})



def run_job(root, job, plan, digest, executable, cpus, retry_errors):
    directory = job_dir(root, job)
    result = directory / "result.json"
    with claim(directory / "job.lock") as lock:
        if lock is None:
            return False
        if result.exists() and read_json(result)["status"] == "AUDITED":
            return False
        if not retry_errors and (result.exists() or any(directory.glob("attempt-*"))):
            return False
        check_hash(directory / "conditions.json", job["conditions_sha256"])
        attempt = directory / ("attempt-" + stamp())
        native = attempt / job["case"]
        native.mkdir(parents=True)
        (attempt / "amps").symlink_to(executable)
        shutil.copyfile(MESH, native / "goce.bdf")
        command = mpi_prefix(RANKS, cpus) + ["../amps", "-i", str(root / "flight.in"),
                                              "-case", job["case"], "-wall", job["wall"]]
        atomic_json(native / "command.json", command)
        atomic_json(attempt / "launch.json", dict(command=command, physical_cpus=list(cpus),
                                                  rank_seeds=job["rank_seeds"], plan_sha256=digest,
                                                  executable_sha256=plan["executable_sha256"], started_utc=utc()))
        start_time = time.monotonic()
        try:
            with (native / "amps.log").open("x") as log:
                child = subprocess.Popen(command, cwd=native, stdout=log, stderr=subprocess.STDOUT,
                                         env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                                         pass_fds=(lock.fileno(),))
                atomic_json(attempt / "process.json", dict(pid=child.pid, launched_utc=utc()))
                code = child.wait()
            (native / "run.status").write_text(f"{code}\n")
            if code:
                raise ValueError(f"AMPS MPI exit {code}")
            receipt = audit_attempt(root, job, plan, digest, attempt, time.monotonic() - start_time)
        except Exception as error:
            traceback.print_exc()
            receipt = dict(status="ERROR", case=job["case"], wall=job["wall"], plan_sha256=digest,
                           attempt=str(attempt.relative_to(root)), error=str(error), utc=utc())
        atomic_json(attempt / "receipt.json", receipt)
        atomic_json(result, receipt)
        print(f"{utc()} {job['case']} {job['wall']} {receipt['status']}", flush=True)
        return True


def work(root, lane, retry_errors):
    plan, digest, executable = verified_plan(root)
    require_preflight(root, digest)
    cpus = LANES[lane]
    with claim(root / f"lane-{lane}.lock") as lock:
        if lock is None:
            raise ValueError(f"Another worker already owns physical lane {lane}")
        verify_mpi_group(cpus)
        for job in plan["jobs"]:
            if run_job(root, job, plan, digest, executable, cpus, retry_errors) and lane == "transition":
                # This deliberately temporary overlap of hardware threads
                # permits one smoke selection during the finite pilot.
                # Its runtime is excluded from physical-lane projections.
                break


def start(root, lane, retry_errors):
    _, digest, _ = verified_plan(root)
    require_preflight(root, digest)
    workers = root / "workers"
    workers.mkdir(exist_ok=True)
    name = f"lane-{lane}-{stamp()}"
    launch = [sys.executable, "-B", str(SOURCE), "work", str(root), "--lane", lane]
    if retry_errors:
        launch += ["--retry-errors"]
    with (workers / f"{name}.log").open("x") as log:
        process = subprocess.Popen(launch, cwd=REPO, start_new_session=True, stdin=subprocess.DEVNULL,
                                   stdout=log, stderr=log)
    atomic_json(workers / f"{name}.json", dict(pid=process.pid, command=launch, plan_sha256=digest,
                                               physical_cpus=list(LANES[lane]), started_utc=utc()))
    print(f"Started worker {process.pid} on physical cores {LANES[lane]}", flush=True)


def status(root, output=None):
    plan, digest, _ = verified_plan(root)
    counts, rows = Counter(), []
    clocks = []
    for job in plan["jobs"]:
        directory = job_dir(root, job)
        receipt = directory / "result.json"
        if receipt.exists():
            state = read_json(receipt)
            counts[state["status"]] += 1
            if output and state["status"] == "AUDITED":
                if state["plan_sha256"] != digest or state["job"] != job:
                    raise ValueError("Audited job identity disagrees with the sealed plan")
                for path, sha in state["native_sha256"].items():
                    check_hash(root / path, sha)
                rows.append(state["summary"])
        else:
            starts = sorted(directory.glob("attempt-*/process.json"))
            counts["STARTED" if starts else "QUEUED"] += 1
            if starts:
                clocks.append((job["case"], job["wall"], str(starts[-1].parent.relative_to(root))))
    print(dict(counts), "Latest attempts without a terminal receipt", clocks)
    if output:
        if counts != {"AUDITED": 300}:
            raise ValueError("Complete 300 audited trajectories before exporting the force table")
        if output.exists():
            raise ValueError("Export requires a fresh force table path")
        write_csv(output, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "preflight", "start", "work", "status", "export"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--lane", choices=LANES)
    parser.add_argument("--retry-errors", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    root = args.archive.resolve()
    if args.operation in ("start", "work"):
        if args.lane is None:
            parser.error("Select an unoccupied physical lane")
        (start if args.operation == "start" else work)(root, args.lane, args.retry_errors)
    elif args.operation == "preflight":
        preflight(root, PROBE_CPUS)
    elif args.operation == "prepare":
        prepare(root)
    else:
        if args.operation == "export" and args.output is None:
            parser.error("Specify the force table output")
        status(root, args.output if args.operation == "export" else None)


if __name__ == "__main__":
    main()
