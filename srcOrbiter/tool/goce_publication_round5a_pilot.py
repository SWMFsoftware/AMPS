#!/usr/bin/env python3
"""Run the fixed, independent GOCE N500 late-window variance pilot.

The two replicates per state give one degree of freedom for each paired
variance. Their only use is to check feasibility and plan a separate
confirmatory experiment. No practical equivalence margin is assumed.
"""
import argparse
from pathlib import Path
import os
import statistics
import subprocess
import sys

import goce_publication_round2a as native
from goce_burn_in import reserve_previous_seeds
from goce_expanded_convergence import check_hash
from goce_publication_round2a_report import reopen
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256


SCRIPT = Path(__file__).resolve()
ROUND2 = RUN_ROOT / "goce-publication-r2a-20261223"
EPOCHS = ("013", "025", "038")
FIRST = 2016500000
REPLICATES = 2
REQUEST = native.REQUEST + 3000
WINDOWS = list(native.SCHEDULE) + [1000] * 3


def roster():
    """Six independent solver initializations, with distinct IDs on all ranks."""
    for rep in range(1, REPLICATES + 1):
        for index, epoch in enumerate(EPOCHS):
            offset = ((rep - 1) * len(EPOCHS) + index) * native.RANKS
            yield epoch, rep, FIRST + offset


def declared_ids(record):
    """Read numeric seed reservations in both list and mapping plan schemas.

    Some non-MPI studies register string job names instead of objects. Walk
    the complete JSON and conservatively exclude all matching integer IDs,
    including assignments in nested archived recipes and dry runs.
    """
    if isinstance(record, dict):
        record = record.values()
    elif isinstance(record, int):
        if 1 <= record <= 2147483647:
            yield record
        return
    elif not isinstance(record, list):
        return
    for item in record:
        yield from declared_ids(item)


def prepare(root):
    """Reuse the Round 2 N500 physical state. Only seed and stop request vary."""
    if root.exists() or root.parent != RUN_ROOT:
        raise ValueError(f"Choose a fresh pilot directory directly under {RUN_ROOT}")
    original, old_digest = native.load_plan(ROUND2)
    reserved = reserve_previous_seeds(Path(original["parent_plan"]).parent)
    for ledger in RUN_ROOT.glob("goce-*/*plan*.json"):
        reserved.update(declared_ids(read_json(ledger)))
    # Check all local GOCE case plans, including reservations that did not
    # result in solver work. The six selected seeds each consume six IDs.
    all_seeds = {seed + i for _, _, seed in roster() for i in range(native.RANKS)}
    if reserved.intersection(all_seeds) or len(all_seeds) != len(EPOCHS)*REPLICATES*6:
        raise ValueError("Pilot seed reservation overlaps an existing trajectory")
    root.mkdir()
    (root / "supervisors").mkdir()
    archives = native.archived_sources()
    jobs = []
    for epoch, rep, seed in roster():
        source, template = native.source_job(archives, epoch)
        ref, _, exe = native.checked_inputs(source, template)
        if exe != Path(read_json(Path(original["builds"]["500"]["receipt"]))["executable"]):
            raise ValueError("Different N500 binaries at the selected reference states")
        case = template["case"]
        path = root / case / f"N500-rep{rep:02d}"
        point = path / case
        point.mkdir(parents=True)
        (path / "flight.in").write_text(native.replace_deck(
            (ref / "flight.in").read_text(), template["seed"], seed, REQUEST))
        state = read_json(ref / case / "conditions.json")
        native.atomic_json(point / "conditions.json", dict(state, cases={case: seed}))
        native.write_csv(path / "epochs.csv", [dict(case=case, utc=template["utc"], seed=seed)])
        jobs.append(dict(template, id=native.job_id(epoch, rep), epoch=epoch, replicate=rep,
                         seed=seed, rank_seeds=list(range(seed, seed + native.RANKS)),
                         directory=str(path.relative_to(REPO)), archived_directory=template["directory"],
                         iterations_requested=REQUEST, windows_iterations=WINDOWS,
                         deck_sha256=sha256(path / "flight.in"),
                         conditions_sha256=sha256(point / "conditions.json"),
                         epochs_sha256=sha256(path / "epochs.csv")))
    # No observation residual or pilot outcome is used to choose the roster,
    # acceptance rule or allocation. Register the scope before launching MPI.
    common = {k: original[k] for k in ("parent_plan", "parent_plan_sha256", "injection_flux", "rng",
        "threads_per_rank", "mpi_ranks", "wall", "mesh_sha256", "species_sha256", "builds",
        "executable_sha256", "pointwise_t95_goal_percent")}
    plan = dict(common, design_frozen_utc=native.utc(), round2_sha256=old_digest,
                source_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                launcher_sha256=sha256(SCRIPT), source_sha256=original["source_sha256"],
                prior_integer_reservations_checked=len(reserved), cpu_lanes=native.LANES, jobs=jobs,
                statistic="Within each trajectory, W4-W6 minus W1-W3 mean deceleration in um/s2. "
                          "Per epoch, report both signed contrasts, their mean and sample SD.",
                scope="Variance pilot only. No threshold, equivalence test or production qualification.",
                priority="at least nice 10")
    native.atomic_json(root / "plan.json", plan)
    (root / "plan.sha256").write_text(sha256(root / "plan.json") + "  plan.json\n")


def verify(root):
    """Reject altered inputs, CPU assignments, stale builds or changed windows."""
    digest = (root / "plan.sha256").read_text().split()[0]
    check_hash(root / "plan.json", digest)
    plan = read_json(root / "plan.json")
    check_hash(SCRIPT, plan["launcher_sha256"])
    check_hash(ROUND2 / "plan.json", plan["round2_sha256"])
    for path, expected in plan["source_sha256"].items():
        check_hash(REPO / path, expected)
    if (len(plan["jobs"]) != len(EPOCHS)*REPLICATES or plan["mpi_ranks"] != 6
            or plan["cpu_lanes"] != {str(k): v for k, v in native.LANES.items()}):
        raise ValueError("Pilot roster or allocation changed")
    for job, (epoch, rep, seed) in zip(plan["jobs"], roster()):
        case = f"two-orbits-{epoch}"
        expected = root / case / f"N500-rep{rep:02d}"
        if (job["case"] != case or job["replicate"] != rep or job["seed"] != seed
                or job["rank_seeds"] != list(range(seed, seed+6))
                or REPO / job["directory"] != expected or job["windows_iterations"] != WINDOWS
                or job["iterations_requested"] != REQUEST):
            raise ValueError(f"Invalid pilot job {job['id']}")
        native.checked_inputs(plan, job)
        native.check_input_deltas(plan, job, expected)
    return plan, digest


def report(root, output):
    """Reopen all native files and stop before interpreting a partial cohort."""
    plan, digest = verify(root)
    histories, windows, receipts = reopen(plan, digest)
    summary, pairs = [], []
    for epoch in EPOCHS:
        differences = []
        for job, matched, _ in histories[epoch]:
            # Adjacent records share particle histories. The two disjoint
            # exposures are paired within a run. Replication is across runs.
            if len(matched) != 7 or matched[1]["first_move_1_based"] != 2575 or matched[6]["last_move_1_based"] != 8574:
                raise ValueError("Unexpected disjoint sampling windows")
            early = statistics.mean(w["deceleration_um_s2"] for w in matched[1:4])
            late = statistics.mean(w["deceleration_um_s2"] for w in matched[4:7])
            differences.append(late-early)
            pairs.append(dict(epoch=epoch, replicate=job["replicate"], seed=job["seed"],
                              early_um_s2=early, late_um_s2=late, difference_um_s2=late-early))
        summary.append(dict(epoch=epoch, independent_runs=len(differences),
                            mean_difference_um_s2=statistics.mean(differences),
                            sd_difference_um_s2=statistics.stdev(differences)))
    output.mkdir()
    native.write_csv(output / "windows.csv", windows)
    native.write_csv(output / "pairs.csv", pairs)
    native.write_csv(output / "summary.csv", summary)
    native.atomic_json(output / "manifest.json", dict(plan_sha256=digest, scope=plan["scope"],
        receipts=receipts, outputs_sha256={p.name: sha256(p) for p in sorted(output.glob("*.csv"))}))


def worker(root, lane, retry):
    """Borrow Round 2's lock-aware MPI launcher and its native acceptance checks."""
    plan, digest = verify(root)
    cpus = native.LANES[lane]
    with native.claim(root / "supervisors" / f"lane-{lane}.lock") as lane_lock:
        if lane_lock is None:
            raise ValueError("Lane in use")
        os.sched_setaffinity(0, cpus)
        if native.physical_cpus() != cpus or os.nice(0) < 10:
            raise ValueError("Expected six physical cores at reduced priority")
        native.verify_mpi_group(cpus)
        # Give each state a distinct physical lane. The two seeds in a lane
        # execute sequentially, preserving all attempts for later readback.
        for job in plan["jobs"]:
            if job["epoch"] != EPOCHS[lane-1]:
                continue
            with native.claim(REPO / job["directory"] / "launch.lock") as lock:
                if lock is None or native.attempt(plan, digest, job, cpus, lock, lane_lock, retry) != "AUDITED":
                    raise ValueError(f"Check pilot attempt {job['id']}")
            print(native.utc(), job["id"], "AUDITED", flush=True)
        with native.claim(root / "report.lock", wait=True):
            markers = [REPO / job["directory"] / native.RESULT for job in plan["jobs"]]
            if all(p.exists() and read_json(p)["status"] == "AUDITED" for p in markers) and not (root / "report").exists():
                draft = root / ("report-" + native.stamp())
                report(root, draft)
                draft.rename(root / "report")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "verify", "start", "worker", "report"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--lane", type=int, choices=native.LANES)
    parser.add_argument("--retry-errors", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    if args.operation == "prepare":
        prepare(root)
    if args.operation in ("prepare", "verify"):
        _, digest = verify(root)
        print("Validated six pilot inputs and 36 rank seeds", digest)
    elif args.operation == "report":
        if args.output is None:
            parser.error("Use --output with a fresh report directory")
        report(root, args.output)
    elif args.operation == "worker":
        if args.lane is None:
            parser.error("A worker needs --lane")
        worker(root, args.lane, args.retry_errors)
    else:
        _, digest = verify(root)
        for lane in ([args.lane] if args.lane else native.LANES):
            prefix = root / "supervisors" / f"lane-{lane}-{native.stamp()}"
            command = ["nice", "-n", "10", sys.executable, "-B", str(SCRIPT),
                       "worker", str(root), "--lane", str(lane)]
            if args.retry_errors:
                command.append("--retry-errors")
            with prefix.with_suffix(".log").open("x") as log:
                process = subprocess.Popen(command, cwd=REPO, stdout=log, stderr=log,
                    stdin=subprocess.DEVNULL, start_new_session=True,
                    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
            native.atomic_json(prefix.with_suffix(".json"), dict(plan_sha256=digest,
                command=command, started_utc=native.utc(), process=native.process_identity(process.pid)))
            print(lane, process.pid, prefix.with_suffix(".log"))


if __name__ == "__main__":
    main()
