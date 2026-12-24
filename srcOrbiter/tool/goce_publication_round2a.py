#!/usr/bin/env python3
"""Prepare and supervise the frozen GOCE Round 2A N500 campaign."""

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
import traceback

from goce_burn_in import (RANKS, REQUEST, SCHEDULE, checked_inputs,
                         record_completed_run, write_csv)
from goce_convergence_report import MESH, SPECIES
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json
from goce_startup_pilot import previous_seeds
from goce_expanded_convergence import check_hash
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix, physical_cpus


COHORTS = {"013": 28, "038": 24, "025": 12}
LANES = {number: list(range(6 * (number - 1), 6 * number)) for number in (1, 2, 3)}
SEED_FIRST = 2016000000
SEED_LIMIT = 2016099999
SCRIPT = Path(__file__).resolve()
SPEC = REPO / "srcOrbiter/GOCE_PUBLICATION_ROUND2A.md"
REPORT = SCRIPT.with_name("goce_publication_round2a_report.py")
ARCHIVES = {
    "long": RUN_ROOT / "goce-phase4a-long-n500-20261223/burn-in-plan.json",
    "midpoint": RUN_ROOT / "goce-phase3a-burn-in-20261222/burn-in-plan.json",
    "pilot": RUN_ROOT / "goce-round1a-startup-pilot-20261223-6ac1bb5/burn-in-plan.json",
}
PRIOR_REPORT = RUN_ROOT / "goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report"
RESULT = "burn-in-result.json"
NATIVE_FORCE_NAMES = {"force.json", "force-history.jsonl", "force-components.jsonl"}


def utc():
    return datetime.now(timezone.utc).isoformat()


def stamp():
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")


def atomic_json(path, value):
    """Publish a complete receipt even while a separate monitor is reading it."""
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    write_json(temporary, value)
    temporary.replace(path)


@contextmanager
def claim(path, *, wait=False):
    """Never unlink a lock inode. A later worker can acquire it after an exit."""
    with path.open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield None
        else:
            # Closing the last inherited descriptor releases ownership.
            yield lock


def schedule(epoch):
    extension = 0 if epoch == "025" else 2
    return REQUEST + extension * 1000, SCHEDULE + (1000,) * extension


def roster():
    """Interleave fixed states so lanes start all three before their tails.

    This deterministic order sets assignment priority, not the replicate
    membership. Any of the three identical six-rank CPU groups may run a job.
    """
    return [(epoch, rep) for rep in range(1, max(COHORTS.values()) + 1)
            for epoch, count in COHORTS.items() if rep <= count]


def job_id(epoch, rep):
    return f"{epoch}-r{rep:02d}"


def replace_deck(deck, original_seed, seed, request):
    """Change only the run seed and, for extended states, the stop request."""
    new, before_count = re.subn(rf"(?m)^(    iterations = ){REQUEST}$", rf"\g<1>{request}", deck)
    new, seed_count = re.subn(rf"(?m)^(      seed = ){original_seed}$", rf"\g<1>{seed}", new)
    if before_count != 1 or seed_count != 1:
        raise ValueError("The archived deck did not expose exactly the two configured fields")
    return new


def archived_sources():
    return {name: read_json(path) for name, path in ARCHIVES.items()}


def source_job(archives, epoch):
    """Choose a completed archive template for the three unchanged fixed states."""
    name = "midpoint" if epoch == "025" else "long"
    plan = archives[name]
    if (plan["iterations_requested"], tuple(plan["windows_iterations"])) != (REQUEST, SCHEDULE):
        raise ValueError(f"Wrong historical sampling schedule in {ARCHIVES[name]}")
    (original,) = [j for j in plan["jobs"] if (j["case"], j["level"], j["replicate"])
                   == (f"two-orbits-{epoch}", "500", 1)]
    return plan, original


def reserved_by_other_ledgers(root, archives):
    """Read earlier seed ledgers and scan nearby explicit references to our block."""
    reserved = previous_seeds(root, Path(archives["long"]["parent_plan"]).parent)
    pattern = r"\b20160[0-9]{5}\b"
    args = ["rg", "--no-ignore", "--maxdepth", "5", "-o", "-N", pattern,
            "--glob", "*plan*.json", "--glob", "*seed*", "--glob", "*manifest*.json",
            str(RUN_ROOT), str(REPO / "studies/spacecraft_drag/flight")]
    result = subprocess.run(args, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode not in (0, 1):
        raise ValueError(f"Unable to read previous seed reservations: {result.stderr}")
    for line in result.stdout.splitlines():
        name, value = line.rsplit(":", maxsplit=1)
        if root not in Path(name).parents:
            reserved.add(int(value))
    return reserved


def prepare(root):
    if root.parent != RUN_ROOT or root.exists():
        raise ValueError(f"Choose a new campaign directory directly under {RUN_ROOT}")
    archives = archived_sources()
    main = archives["long"]
    common_keys = ("parent_plan", "parent_plan_sha256", "injection_flux", "rng",
                   "threads_per_rank", "mpi_ranks", "wall", "mesh_sha256", "species_sha256")
    common = {key: main[key] for key in common_keys}
    by_epoch = {}
    for epoch in COHORTS:
        source, original = source_job(archives, epoch)
        if (any(source[key] != main[key] for key in common_keys)
                or source["builds"]["500"] != main["builds"]["500"]):
            raise ValueError(f"The archived template uses a different N500 configuration at {epoch}")
        path, _, _ = checked_inputs(source, original)
        conditions = read_json(path / original["case"] / "conditions.json")
        if conditions["cases"] != {original["case"]: original["seed"]}:
            raise ValueError(f"Template seed does not agree at {path}")
        by_epoch[epoch] = (original, (path / "flight.in").read_text(), conditions)
    check_hash(Path(main["parent_plan"]), main["parent_plan_sha256"])

    reserved = reserved_by_other_ledgers(root, archives)
    last = SEED_FIRST + RANKS * len(roster()) - 1
    if last > SEED_LIMIT or reserved.intersection(range(SEED_FIRST, last + 1)):
        raise ValueError("The fixed rank-seed block conflicts with a prior reservation")

    root.mkdir()
    (root / "supervisors").mkdir()
    frozen = root / "frozen-source"
    frozen.mkdir()
    for path in (SCRIPT, SPEC, REPORT):
        shutil.copyfile(path, frozen / path.name)

    # Pin the workspace helpers used by the launcher and full native audit.
    # The private N500 executable itself is checked against its build receipt
    # for every trajectory, including when a retired worker resumes.
    dependencies = (SCRIPT, REPORT, *(
        SCRIPT.with_name(name) for name in
        ("goce_burn_in.py", "goce_burn_in_diagnostics.py", "goce_convergence_native.py",
         "goce_convergence_report.py", "goce_expanded_convergence.py",
         "goce_startup_pilot.py", "goce_startup_statistics.py", "goce_sampling_convergence.py")), *(
        REPO / "studies/spacecraft_drag/flight" / name for name in
        ("goce_snapshot_compare.py", "run_goce_interval.py", "run_gracefo_sample.py")))
    jobs = []
    for index, (epoch, rep) in enumerate(roster()):
        original, deck, conditions = by_epoch[epoch]
        case = original["case"]
        seed = SEED_FIRST + index * RANKS
        ranks = list(range(seed, seed + RANKS))
        request, windows = schedule(epoch)
        path = root / case / f"N500-rep{rep:02d}"
        point = path / case
        point.mkdir(parents=True)
        (path / "flight.in").write_text(replace_deck(deck, original["seed"], seed, request))
        write_json(point / "conditions.json", dict(conditions, cases={case: seed}))
        write_csv(path / "epochs.csv", [dict(case=case, utc=original["utc"], seed=seed)])
        jobs.append(dict(original, id=job_id(epoch, rep), epoch=epoch, replicate=rep, seed=seed,
                         directory=str(path.relative_to(REPO)), archived_directory=original["directory"],
                         iterations_requested=request, windows_iterations=list(windows),
                         rank_seeds=ranks, deck_sha256=sha256(path / "flight.in"),
                         conditions_sha256=sha256(point / "conditions.json"),
                         epochs_sha256=sha256(path / "epochs.csv")))
    ledger = root / "seed-ledger.csv"
    write_csv(ledger, [dict(job=job["id"], case=job["case"], rank=rank, seed=seed)
                       for job in jobs for rank, seed in enumerate(job["rank_seeds"])])
    historical = {str(path.relative_to(REPO)): sha256(path)
                  for path in (PRIOR_REPORT / "contrasts.csv", PRIOR_REPORT / "variance.csv")}
    plan = dict(common, builds={"500": main["builds"]["500"]},
                pointwise_t95_goal_percent=main["pointwise_t95_goal_percent"],
                design_frozen_utc=utc(), cohorts=COHORTS,
                source_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
                archive_plans={str(path.relative_to(REPO)): sha256(path) for path in ARCHIVES.values()},
                historical_report_sha256=historical,
                source_sha256={str(path.relative_to(REPO)): sha256(path) for path in dependencies},
                freeze_sha256={path.name: sha256(path) for path in sorted(frozen.iterdir())},
                seed_ledger_sha256=sha256(ledger), first_rank_seed=SEED_FIRST, last_rank_seed=last,
                cpu_lanes={str(number): cpus for number, cpus in LANES.items()},
                executable_sha256=read_json(Path(main["builds"]["500"]["receipt"]))["executable_sha256"],
                jobs=jobs)
    atomic_json(root / "plan.json", plan)
    (root / "plan.sha256").write_text(sha256(root / "plan.json") + "  plan.json\n")
    print(f"Frozen {len(jobs)} jobs and {len(jobs) * RANKS} rank seeds in {root}", flush=True)


def load_plan(root):
    """Verify the sealed plan, source artifacts and exact seed-to-state mapping."""
    path = root / "plan.json"
    digest = (root / "plan.sha256").read_text().split()[0]
    check_hash(path, digest)
    plan = read_json(path)
    if (plan["cohorts"] != COHORTS or len(plan["jobs"]) != len(roster())
            or plan["cpu_lanes"] != {str(number): cpus for number, cpus in LANES.items()}
            or plan["first_rank_seed"] != SEED_FIRST
            or plan["last_rank_seed"] != SEED_FIRST + RANKS * len(roster()) - 1):
        raise ValueError("The frozen campaign shape differs from the prespecification")
    for index, ((epoch, rep), job) in enumerate(zip(roster(), plan["jobs"])):
        case = f"two-orbits-{epoch}"
        path = root / case / f"N500-rep{rep:02d}"
        request, windows = schedule(epoch)
        seed = SEED_FIRST + index * RANKS
        expected = dict(id=job_id(epoch, rep), epoch=epoch, case=case, level="500", replicate=rep,
                        seed=seed, directory=str(path.relative_to(REPO)), iterations_requested=request,
                        windows_iterations=list(windows), rank_seeds=list(range(seed, seed + RANKS)))
        if any(job[key] != value for key, value in expected.items()):
            raise ValueError(f"Unexpected frozen job identity: {job['id']}")
    for group in ("archive_plans", "historical_report_sha256", "source_sha256"):
        for name, expected in plan[group].items():
            check_hash(REPO / name, expected)
    for name, expected in plan["freeze_sha256"].items():
        check_hash(root / "frozen-source" / name, expected)
    check_hash(root / "seed-ledger.csv", plan["seed_ledger_sha256"])
    check_hash(Path(plan["parent_plan"]), plan["parent_plan_sha256"])
    return plan, digest


def for_job(plan, job):
    """Supply the existing native audit with the state-specific stop schedule."""
    return dict(plan, iterations_requested=job["iterations_requested"],
                windows_iterations=job["windows_iterations"])


def check_input_deltas(plan, job, path):
    """Audit exact deck, state and reference inputs against the frozen source."""
    source, original = source_job(archived_sources(), job["epoch"])
    reference, _, _ = checked_inputs(source, original)
    deck = replace_deck((reference / "flight.in").read_text(), original["seed"],
                        job["seed"], job["iterations_requested"])
    conditions = read_json(reference / original["case"] / "conditions.json")
    if (deck != (path / "flight.in").read_text()
            or read_json(path / job["case"] / "conditions.json") != dict(conditions, cases={job["case"]: job["seed"]})
            or job["archived_directory"] != original["directory"]):
        raise ValueError(f"Frozen inputs changed outside the designated fields: {path}")
    # The archived native audit uses the original convergence state as its
    # fixed mesh/weight reference. Verify the exact input lineage as well.
    if (source["parent_plan"] != plan["parent_plan"]
            or original["reference_directory"] != job["reference_directory"]):
        raise ValueError(f"Archived state lineage changed: {path}")


def command_for(job, cpus):
    return mpi_prefix(RANKS, cpus) + ["../amps", "-i", "../../flight.in", "-case", job["case"]]


def process_identity(pid):
    """Capture PID reuse or a zombie without depending on wall-clock time."""
    path = Path(f"/proc/{pid}/stat")
    try:
        suffix = path.read_text().rsplit(")", maxsplit=1)[1].split()
    except FileNotFoundError:
        return None
    if suffix[0] == "Z":
        return None
    return {"pid": pid, "start_ticks": int(suffix[19])}


def native_receipt(path, job):
    marker = path / job["case"] / job["case"] / "run.status"
    return marker.read_text().strip() if marker.is_file() else None


def archive_attempt(path, job, preserve_native=False):
    """Move incomplete work aside under the held job lock before a retry."""
    archived = path / f"attempt-{stamp()}"
    archived.mkdir()
    sources = (path / RESULT, path / "solver-process.json", path / "run-manifest.json",
               path / job["case"] / job["case"])
    for source in sources:
        if not source.exists():
            continue
        if preserve_native:
            if source.name == RESULT:
                shutil.copyfile(source, archived / source.name)
        else:
            source.rename(archived / source.name)


def attempt(plan, digest, job, cpus, lock, lane_lock, retry_errors):
    """One locked solver or audit attempt. A solver inherits the lock descriptor."""
    path = REPO / job["directory"]
    result = path / RESULT
    previous = read_json(result) if result.is_file() else {}
    if previous.get("status") == "AUDITED":
        return "AUDITED"
    point = path / job["case"]
    native = point / job["case"]
    process_path = path / "solver-process.json"
    if process_path.is_file():
        process = read_json(process_path)["process"]
        if process is not None and process == process_identity(process["pid"]):
            return "RUNNING"
    attempted = result.exists() or native.exists() or (path / "run-manifest.json").exists()
    if attempted and not retry_errors and native_receipt(path, job) != "0":
        return "ERROR"

    start = time.monotonic()
    try:
        audit_plan = for_job(plan, job)
        _, receipt, executable = checked_inputs(audit_plan, job)
        check_input_deltas(plan, job, path)
        recover_audit = attempted and native_receipt(path, job) == "0"
        if attempted:
            archive_attempt(path, job, preserve_native=recover_audit)
        if not recover_audit:
            link = point / "amps"
            if not link.is_symlink():
                link.symlink_to(executable)
            if link.resolve(strict=True) != executable.resolve(strict=True):
                raise ValueError(f"Unexpected solver link in {point}")
            native.mkdir()
            shutil.copyfile(MESH, native / MESH.name)
            command = command_for(job, cpus)
            identity = dict(command=command, cpus=cpus, threads_per_rank=1, mpi_ranks=RANKS,
                            rank_seeds=job["rank_seeds"], build=plan["builds"]["500"],
                            executable_sha256=receipt["executable_sha256"],
                            plan_sha256=digest, source_revision=plan["source_revision"],
                            deck_sha256=job["deck_sha256"], conditions_sha256=job["conditions_sha256"],
                            epochs_sha256=job["epochs_sha256"], mesh_sha256=plan["mesh_sha256"],
                            species_sha256=plan["species_sha256"], started_utc=utc())
            atomic_json(path / "run-manifest.json", identity)
            atomic_json(native / "command.json", command)
            print(f"{utc()} start {job['id']} cores={cpus} seeds={job['rank_seeds']}", flush=True)
            with (native / "amps.log").open("x") as log:
                mpi = subprocess.Popen(command, cwd=native, stdout=log, stderr=subprocess.STDOUT,
                                       env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                                       pass_fds=(lock.fileno(), lane_lock.fileno()))
                atomic_json(process_path, dict(process=process_identity(mpi.pid), started_utc=utc()))
                code = mpi.wait()
            (native / "run.status").write_text(f"{code}\n")
            if code != 0:
                raise ValueError(f"MPI exit {code}; see {native / 'amps.log'}")
        recovered_wall = previous.get("wall_s", 0.0) if recover_audit else 0.0
        record_completed_run(audit_plan, job, path, receipt, result, recovered_wall + time.monotonic() - start)
        return "AUDITED"
    except Exception as error:
        atomic_json(result, {"status": "ERROR", "message": str(error), "utc": utc(),
                             "wall_s": time.monotonic() - start})
        traceback.print_exc()
        return "ERROR"


def run_lane(root, lane, receipt_path, retry_errors):
    """A worker owns a CPU lane and competes only for unclaimed job locks."""
    plan, digest = load_plan(root)
    cpus = LANES[lane]
    lane_path = root / "supervisors" / f"lane-{lane}.lock"
    state = dict(lane=lane, process=process_identity(os.getpid()), cpus=cpus, started_utc=utc(),
                 plan_sha256=digest, launcher_sha256=sha256(SCRIPT), retry_errors=retry_errors)
    code = 1
    try:
        with claim(lane_path) as lane_lock:
            if lane_lock is None:
                raise ValueError(f"Lane {lane} is already owned by another supervisor")
            os.sched_setaffinity(0, cpus)
            if sorted(os.sched_getaffinity(0)) != cpus or physical_cpus() != cpus:
                raise ValueError(f"Cannot obtain six distinct physical cores in lane {lane}")
            verify_mpi_group(cpus)
            atomic_json(receipt_path, dict(state, status="RUNNING"))
            code = 0
            completed = []
            for job in plan["jobs"]:
                path = REPO / job["directory"]
                with claim(path / "launch.lock") as lock:
                    if lock is None:
                        continue
                    status = attempt(plan, digest, job, cpus, lock, lane_lock, retry_errors)
                if status == "ERROR":
                    code = 1
                if status == "AUDITED":
                    completed.append(job["id"])
            # The worker finishing the last run takes the analysis lock. The
            # final directory appears only after the full report is written.
            with claim(root / "report.lock", wait=True) as report_lock:
                if report_lock is not None:
                    from goce_publication_round2a_report import report
                    target = root / "complete-report"
                    if not target.exists() and all(
                            (REPO / job["directory"] / RESULT).is_file()
                            and read_json(REPO / job["directory"] / RESULT)["status"] == "AUDITED"
                            for job in plan["jobs"]):
                        draft = root / f"report-attempt-{stamp()}"
                        report(root, draft)
                        draft.rename(target)
            state["audited_jobs_seen"] = completed
    except BaseException as error:
        state["error"] = str(error)
        traceback.print_exc()
        code = error.code if isinstance(error, SystemExit) else 1
    finally:
        atomic_json(receipt_path, dict(state, status="EXITED", exit_code=code, ended_utc=utc()))
    return code


def detached(root, lane, retry_errors):
    """Return once an independently sessioned supervisor has been created."""
    plan, digest = load_plan(root)
    prefix = root / "supervisors" / f"lane-{lane}-{stamp()}"
    worker = [sys.executable, "-B", str(SCRIPT), "worker", str(root), str(lane), str(prefix.with_suffix(".json"))]
    if retry_errors:
        worker.append("--retry-errors")
    with prefix.with_suffix(".log").open("x") as log:
        child = subprocess.Popen(worker, cwd=REPO, stdout=log, stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL, start_new_session=True,
                                 env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    receipt = dict(command=worker, process=process_identity(child.pid), plan_sha256=digest,
                   launcher_sha256=sha256(SCRIPT), started_utc=utc(), lane=lane,
                   cpus=plan["cpu_lanes"][str(lane)], log=str(prefix.with_suffix(".log")),
                   worker_receipt=str(prefix.with_suffix(".json")))
    atomic_json(prefix.with_suffix(".launch.json"), receipt)
    print(f"Lane {lane} PID {child.pid} {prefix.with_suffix('.launch.json')}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    verbs = parser.add_subparsers(dest="verb", required=True)
    verbs.add_parser("prepare").add_argument("root", type=Path)
    for verb in ("start", "worker"):
        launch = verbs.add_parser(verb)
        launch.add_argument("root", type=Path)
        launch.add_argument("lane", type=int, choices=LANES)
        if verb == "worker":
            launch.add_argument("receipt", type=Path)
        launch.add_argument("--retry-errors", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.verb == "prepare":
        prepare(root)
    elif args.verb == "start":
        detached(root, args.lane, args.retry_errors)
    else:
        # SIGTERM should publish an exit receipt if the MPI group is drained
        # externally. SIGKILL is handled by inspecting locks on resumption.
        def terminate(signum, _frame):
            raise SystemExit(128 + signum)
        signal.signal(signal.SIGTERM, terminate)
        return run_lane(root, args.lane, args.receipt, args.retry_errors)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
