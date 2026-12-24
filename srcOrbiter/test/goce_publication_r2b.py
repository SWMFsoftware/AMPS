#!/usr/bin/env python3
"""Register, detach, resume and audit the balanced native Round 2 V4 campaign."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import fcntl
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import traceback

import numpy as np

import goce_drifting_slab as slab
import goce_publication_r2b_analysis as analysis
from goce_slab_advanced import do_run
from goce_slab_discrepancies import READBACK, reference
from goce_slab_integration import CAMPAIGNS, OXYGEN, carried_gates, load, verify_digest, verify_limits
import goce_slab_moments as theory


CPUS = (12, 13, 14)
FIRST_SEED = 2016180001
SOURCE_FILES = tuple(Path("srcOrbiter/test") / f"{stem}.py" for stem in (
    "goce_publication_r2b", "goce_publication_r2b_analysis", "goce_drifting_slab", "goce_slab_advanced",
    "goce_slab_discrepancies", "goce_slab_exposure", "goce_slab_figure", "goce_slab_integration",
    "goce_slab_moments", "goce_slab_round3", "goce_slab_round3_runs", "goce_slab_single_species",
    "goce_slab_startup", "goce_v4_replicates",
)) + (
    Path("srcOrbiter/tool/goce_convergence_inventory.py"),
    Path("srcOrbiter/test/flat-plate/plate.mail"),
    Path("srcOrbiter/GOCE_PUBLICATION_ROUND2_SLAB.md"),
)
REPO = Path(__file__).resolve().parents[2]


def now():
    return datetime.now(timezone.utc).isoformat()


def save(path, data):
    """Publish receipts atomically so a concurrent status read sees intact JSON."""
    temporary = path.with_suffix(".json.tmp")
    slab.write_json(temporary, data)
    temporary.replace(path)


def seed_deck(original, previous, fresh):
    """Replace exactly the numeric seed token, preserving newline and spacing bytes."""
    pattern = rb"(?m)^([ \t]*seed[ \t]*=[ \t]*)" + str(previous).encode() + rb"(?=[ \t]*\r?$)"
    edited, count = re.subn(pattern, lambda match: match[1] + str(fresh).encode(), original)
    if count != 1:
        raise ValueError("Expected exactly one archived seed field")
    return edited


def schedule():
    for replicate in range(1, analysis.REPLICATES + 1):
        for stratum, (wall, angle) in enumerate(analysis.STRATA):
            for speed_index, speed in enumerate(analysis.SPEEDS):
                cpu = CPUS[(stratum + speed_index + replicate - 1) % len(CPUS)]
                yield analysis.case_name(wall, angle, speed), replicate, cpu


def seed_ledger(archive):
    """Look only for seed-number tokens in historical ledgers and decks."""
    command = [
        "rg", "-o", "--no-heading", "--with-filename", "--hidden",
        "-g", "*.json", "-g", "*.in", "-g", "*.py", "-g", "*.md",
        "-g", "!**/raw/**", "-g", "!**/node_modules/**", "-g", "!**/.git/**",
        r"\b20161[0-9]{5}\b", str(REPO / "srcOrbiter"), str(REPO / "studies"), str(archive),
    ]
    result = subprocess.run(command, text=True, capture_output=True, check=False)
    if result.returncode not in (0, 1):
        raise RuntimeError(f"Seed ledger scan failed: {result.stderr}")
    sources = []
    seeds = set()
    # This implementation and its registration document contain the
    # proposed new seeds. Exclude these declarations from the old ledger.
    new_sources = {str(REPO / p) for p in SOURCE_FILES if "PUBLICATION_ROUND2" in p.name or "publication_r2b" in p.name}
    for line in result.stdout.splitlines():
        path, seed = line.rsplit(":", 1)
        if path not in new_sources:
            sources.append((path, int(seed)))
            seeds.add(int(seed))
    return dict(command=command, observed_matches=sorted(set(sources)), observed_seeds=sorted(seeds))


def prepare(archive, output):
    original = archive / CAMPAIGNS["v4_mixed"]
    previous = load(archive / READBACK)
    original_files = previous["archive_manifest"]
    prior = load(original / "plan.json")
    build = load(original / "build.json")
    verify_limits(prior)
    for source in ("plan.json", "build.json", "report.json"):
        verify_digest(original / source, original_files[f"{original.name}/{source}"])
    if (prior["ranks"] != 1 or build["reference_particle_number"] != 500
            or build["injection_flux"] != "normal-drift" or build["rng"] != "mersenne-twister"
            or build["executable_sha256"] != prior["executable_sha256"] or build["executable"] != prior["executable"]):
        raise ValueError("The original V4 normal-flux, N500, one-rank MT build is required")
    verify_digest(Path(prior["executable"]), prior["executable_sha256"])
    jobs = list(schedule())
    native_seeds = set(range(FIRST_SEED, FIRST_SEED + len(jobs)))
    historical = seed_ledger(archive)
    repeats = archive / "goce-workstreams-20261223-KMal3kNt/slab-v4/plan.json"
    old_seeds = (set(historical["observed_seeds"]) | {v["seed"] for v in prior["cases"].values()}
                 | {r["spec"]["seed"] for r in load(repeats)["trials"]})
    if old_seeds & (native_seeds | set(analysis.RESAMPLING_SEEDS)):
        raise ValueError("New native or analysis seeds overlap historical ledgers")
    historical.update(native_seed_range=[min(native_seeds), max(native_seeds)],
                      resampling_seeds=analysis.RESAMPLING_SEEDS,
                      previous_repeat_plan_sha256=slab.digest(repeats))
    v4 = {k for k,s in prior["cases"].items() if s["v4"]}
    if v4 != {name for name, _, _ in jobs}:
        raise ValueError("Frozen plan must include all and only the 24 mixed-gas V4 cells")

    output.mkdir(parents=True)
    shutil.copyfile(original / "build.json", output / "build.json")
    slab.write_json(output / "seed-ledger.json", historical)
    copied = {}
    for relative in SOURCE_FILES:
        destination = output / "source" / relative
        destination.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(REPO / relative, destination)
        copied[str(relative)] = slab.digest(destination)

    source_history, normalizers = {}, {}
    for name in sorted(v4):
        case = prior["cases"][name]
        work = original / name
        flags = sorted(work.glob("*.TriangulationExternalNormalVector.bin"))
        if len(flags) != 1:
            raise ValueError(f"Expected one audited mover-normal file at {work}")
        for source in (work / "slab.in", work / "goce.bdf", flags[0], work / "result.json",
                       work / "PT/plots/VolumeMesh.dat"):
            key = str(source.relative_to(archive))
            verify_digest(source, original_files[key])
            source_history[key] = original_files[key]
        grid = work / "PT/plots/VolumeMesh.dat"
        verify_digest(grid, case["native_grid_sha256"])
        box, dt, panels = theory.geometry(grid)
        velocity = np.asarray(case["velocity_m_s"])
        rates = {gas: theory.weight_rate(box, velocity, math.sqrt(slab.KB * slab.GAS_K / mass),
                                         build["reference_particle_number"])
                 for gas, mass in slab.MASS.items()}
        prediction = reference(case, panels, rates)
        slots = case["windows"][-1]
        if slots != 1000:
            raise ValueError("The archived V4 score must use 1,000 slots")
        variances = {gas: data["variance_per_slot_N2"] / slots for gas, data in prediction.items()}
        rest = sum(var for gas, var in variances.items() if gas != OXYGEN)
        normalizers[name] = dict(time_step_s=dt, weight_rates_per_s=rates, independent_oracle=prediction,
                                 shot_sd_N={OXYGEN: math.sqrt(variances[OXYGEN]), "non_O": math.sqrt(rest),
                                            "total": math.sqrt(sum(variances.values()))},
                                 expected_modeled_hits={gas: slots * data["hits_per_slot"] for gas, data in prediction.items()},
                                 mover_normal_file=flags[0].name, mover_normal_sha256=slab.digest(flags[0]))

    trials = []
    for index, (name, replicate, cpu) in enumerate(jobs):
        spec = prior["cases"][name]
        original_run = original / name
        template = original_run / "slab.in"
        verify_digest(template, spec["input_sha256"])
        verify_digest(original_run / "goce.bdf", prior["mesh_sha256"])
        relative = Path(f"replicate-{replicate:02}") / name
        trial = output / relative
        trial.mkdir(parents=True)
        seed = FIRST_SEED + index
        (trial / "slab.in").write_bytes(seed_deck(template.read_bytes(), spec["seed"], seed))
        shutil.copyfile(original_run / "goce.bdf", trial / "goce.bdf")
        pin = ["/usr/bin/taskset", "--cpu-list", str(cpu)]
        command = [*pin, "/usr/bin/mpiexec", "-n", "1", "--bind-to", "none", *pin,
                   prior["executable"], "-i", "slab.in", "-case", name]
        normals = normalizers[name]
        trial_spec = dict(spec, seed=seed, cpu=cpu, command=command,
                          mover_normal_file=normals["mover_normal_file"], mover_normal_sha256=normals["mover_normal_sha256"],
                          input_sha256=slab.digest(trial / "slab.in"))
        trials.append(dict(name=name, replicate=replicate, path=str(relative), spec=trial_spec))

    plan = {key: prior[key] for key in ("executable", "executable_sha256", "ranks", "mesh_sha256",
                                        "component_sigma_limit", "drag_sigma_limit")}
    source_history.update({f"{original.name}/{name}": original_files[f"{original.name}/{name}"]
                           for name in ("plan.json", "report.json", "build.json")})
    plan.update(schema=1, frozen_at_utc=now(), archive=str(archive), original=str(original), cpus=CPUS, threads=1,
                source_sha256=copied, trials=trials, normalizers=normalizers, historical_sha256=source_history,
                host_tool_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
                native_source_revision=build["source_revision"], build_sha256=slab.digest(output / "build.json"),
                seed_ledger_sha256=slab.digest(output / "seed-ledger.json"),
                previous_readback_sha256=slab.digest(archive / READBACK),
                inference=dict(alpha=analysis.ALPHA, methods=analysis.ENDPOINTS, draws=analysis.DRAWS,
                               resampling_seeds=analysis.RESAMPLING_SEEDS, correction="Holm",
                               speeds=analysis.SPEEDS, strata=analysis.STRATA, replicates=analysis.REPLICATES))
    save(output / "plan.json", plan)
    (output / "plan.sha256").write_text(slab.digest(output / "plan.json") + "\n")
    print(f"Registered {len(trials)} jobs in {output}, plan {slab.digest(output / 'plan.json')}", flush=True)


def verify_plan(output, expected=None):
    path = output / "plan.json"
    plan_digest = (output / "plan.sha256").read_text().strip()
    if expected is not None and expected != plan_digest:
        raise ValueError("Plan lock changed after submission")
    verify_digest(path, plan_digest)
    plan = load(path)
    verify_limits(plan)
    for relative, digest in plan["source_sha256"].items():
        verify_digest(output / "source" / relative, digest)
        # Refuse to use an altered wrapper or helper if run from the working
        # checkout. Detached workers run the frozen snapshot directly.
        verify_digest(REPO / relative, digest)
    verify_digest(Path(plan["executable"]), plan["executable_sha256"])
    verify_digest(output / "build.json", plan["build_sha256"])
    verify_digest(output / "seed-ledger.json", plan["seed_ledger_sha256"])
    for relative, digest in plan["historical_sha256"].items():
        verify_digest(Path(plan["archive"]) / relative, digest)
    planned = [(t["name"], t["replicate"], t["spec"]["cpu"]) for t in plan["trials"]]
    if planned != list(schedule()) or tuple(plan["cpus"]) != CPUS or plan["ranks"] != 1 or plan["threads"] != 1:
        raise ValueError("Plan schedule, process count or placement differs from registration")
    for index, trial in enumerate(plan["trials"]):
        spec = trial["spec"]
        verify_digest(output / trial["path"] / "slab.in", spec["input_sha256"])
        verify_digest(output / trial["path"] / "goce.bdf", plan["mesh_sha256"])
        if spec["seed"] != FIRST_SEED + index:
            raise ValueError("Plan seed allocation changed")
    return plan, plan_digest


def owned_processes(output):
    """Refuse recovery while any previous native process still owns a run directory."""
    active = []
    for process in Path("/proc").iterdir():
        if not process.name.isdecimal() or int(process.name) == os.getpid():
            continue
        try:
            cwd = Path(os.readlink(process / "cwd"))
            cwd.relative_to(output)
        except (FileNotFoundError, PermissionError, ProcessLookupError, ValueError):
            continue
        active.append(int(process.name))
    return active


def run_trial(output, trial, plan, plan_digest, retry):
    directory = output / trial["path"]
    receipt = directory / "result.json"
    if receipt.exists():
        old = load(receipt)
        if not retry or old["status"] != "ERROR" or old["error_kind"] != "NATIVE_EXIT":
            return
    attempts = sorted(directory.glob("attempt-*"))
    # If interrupted just after saving an attempt receipt, recover the prior
    # terminal result without starting a fresh copy or superseding a valid FAIL.
    if not receipt.exists() and attempts and (attempts[-1] / "receipt.json").exists():
        last = load(attempts[-1] / "receipt.json")
        save(receipt, last)
        if not retry or last["status"] != "ERROR" or last["error_kind"] != "NATIVE_EXIT":
            return
    if attempts and not (attempts[-1] / "receipt.json").exists():
        abandoned = attempts[-1] / "interrupted.json"
        if not abandoned.exists():
            save(abandoned, dict(detected_at_utc=now(), status="INTERRUPTED", plan_sha256=plan_digest))
    attempt = directory / f"attempt-{len(attempts) + 1:03}"
    work = attempt / trial["name"]
    work.mkdir(parents=True)
    for name in ("goce.bdf", "slab.in"):
        shutil.copyfile(directory / name, work / name)
    spec = trial["spec"]
    start = time.monotonic()
    started = dict(started_at_utc=now(), worker_pid=os.getpid(), plan_sha256=plan_digest,
                   attempt=attempt.name, command=spec["command"], seed=spec["seed"], cpu=spec["cpu"],
                   executable_sha256=plan["executable_sha256"], input_sha256=spec["input_sha256"])
    save(attempt / "started.json", started)
    print(f"START {trial['path']} {attempt.name} core {spec['cpu']}", flush=True)
    try:
        native = do_run(attempt, trial["name"], spec, plan)
        audited, native_hashes = analysis.audit_trial(work, trial, plan)
        carried_gates(audited, native, trial["path"])
        result = dict(native, native_sha256=native_hashes)
    except (OSError, ValueError, KeyError, IndexError, StopIteration) as error:
        status_path = work / "run.status"
        returncode = int(status_path.read_text()) if status_path.exists() else None
        result = dict(status="ERROR", reason=str(error), traceback=traceback.format_exc(),
                      error_kind="NATIVE_EXIT" if returncode else "AUDIT_OR_LAUNCH", returncode=returncode)
    result.update(started, finished_at_utc=now(), elapsed_seconds=time.monotonic() - start)
    save(attempt / "receipt.json", result)
    save(receipt, result)
    print(f"END {trial['path']} {attempt.name} {result['status']} {result['elapsed_seconds']:.1f}s", flush=True)


def worker(output, launch, retry, expected):
    directory = output / "workers" / launch
    result = dict(status="ERROR", started_at_utc=now(), plan_sha256=expected, exit_code=1)
    try:
        with (output / "worker.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            if set(CPUS) != os.sched_getaffinity(0):
                raise ValueError(f"Worker must be restricted to CPUs {CPUS}")
            active = owned_processes(output)
            if active:
                raise ValueError(f"Previous processes still own native directories: {active}")
            plan, plan_digest = verify_plan(output, expected)

            def lane(cpu):
                for trial in plan["trials"]:
                    if trial["spec"]["cpu"] == cpu:
                        run_trial(output, trial, plan, plan_digest, retry)

            with ThreadPoolExecutor(max_workers=len(CPUS)) as pool:
                list(pool.map(lane, CPUS))
            document = analysis.report(output, plan, directory / "audit")
            outcome = document["inference_status"]
            result.update(status=outcome, exit_code=int(outcome != "EVALUATED"),
                          counts=document["native_counts"], report=str((directory / "audit/report.json").relative_to(output)))
            save(output / "report.json", dict(result, report_sha256=slab.digest(directory / "audit/report.json")))
    except (ValueError, OSError, KeyError, RuntimeError) as error:
        result.update(reason=str(error), traceback=traceback.format_exc())
        traceback.print_exc()
    finally:
        save(directory / "exit.json", dict(result, finished_at_utc=now(), worker_pid=os.getpid()))
    return result["exit_code"]


def detach(output, retry):
    _, plan_digest = verify_plan(output)
    launch = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    directory = output / "workers" / launch
    directory.mkdir(parents=True)
    frozen_launcher = output / "source/srcOrbiter/test/goce_publication_r2b.py"
    command = ["/usr/bin/taskset", "--cpu-list", ",".join(map(str, CPUS)), "/usr/bin/python3", "-B",
               str(frozen_launcher), "worker", str(output), launch, "--expected-plan", plan_digest]
    if retry:
        command.append("--retry-runtime-errors")
    save(directory / "launch.json", dict(command=command, requested_at_utc=now(), plan_sha256=plan_digest,
                                         launcher_sha256=slab.digest(frozen_launcher), retry_runtime_errors=retry))
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLBACKEND="Agg")
    env["MPLCONFIGDIR"] = str(directory / "matplotlib")
    with (directory / "worker.log").open("x") as log:
        process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                   start_new_session=True, cwd=REPO, env=env)
    save(directory / "pid.json", dict(pid=process.pid, session_id=process.pid))
    print(f"Detached worker PID {process.pid}, log {directory / 'worker.log'}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    registration = actions.add_parser("plan")
    registration.add_argument("archive", type=Path)
    registration.add_argument("output", type=Path)
    start = actions.add_parser("start")
    start.add_argument("output", type=Path)
    child = actions.add_parser("worker")
    child.add_argument("output", type=Path)
    child.add_argument("launch")
    child.add_argument("--expected-plan", required=True)
    for phase in (start, child):
        phase.add_argument("--retry-runtime-errors", action="store_true")
    audit = actions.add_parser("audit")
    audit.add_argument("output", type=Path)
    audit.add_argument("destination", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "plan":
        prepare(args.archive.resolve(strict=True), output)
    elif args.action == "start":
        detach(output, args.retry_runtime_errors)
    elif args.action == "worker":
        raise SystemExit(worker(output, args.launch, args.retry_runtime_errors, args.expected_plan))
    else:
        plan, _ = verify_plan(output)
        report = analysis.report(output, plan, args.destination.resolve())
        print(json.dumps(dict(counts=report["native_counts"], inference_status=report["inference_status"])), flush=True)


if __name__ == "__main__":
    main()
