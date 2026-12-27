#!/usr/bin/env python3
"""Replay the first audited GOCE 025 trajectory through the W6 endpoint."""

import argparse
import os
from pathlib import Path
import re
import shutil
from statistics import mean
import subprocess
import sys
import time
import traceback

from goce_burn_in import FIRST_MATCHED_WINDOW, RANKS, audit, checked_inputs
from goce_convergence_report import MESH, write_csv
from goce_expanded_convergence import check_hash
from goce_publication_round2a import RESULT, atomic_json, claim, load_plan, utc
from goce_publication_round2a_report import check_manifest
from goce_publication_round3a import QUANTITY, ROUND2
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256
from goce_startup_pilot import prefix_identity
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix


CASE = "two-orbits-025"
CPUS = tuple(range(8, 14))
HISTORIES = ("force-history.jsonl", "force-components.jsonl")
SOURCE = Path(__file__).resolve()


def original():
    """Resolve the exact earlier experiment and require its successful native receipt."""
    plan, digest = load_plan(ROUND2)
    job = min((j for j in plan["jobs"] if j["case"] == CASE), key=lambda j: j["replicate"])
    path, receipt, executable = checked_inputs(plan, job)
    result = read_json(path / RESULT)
    check_manifest(plan, digest, job, path, executable)
    if result["status"] != "AUDITED" or job["replicate"] != 1:
        raise ValueError("The first original 025 trajectory is required")
    return plan, digest, job, path, receipt, executable, result


def extended_deck(source, earlier_stop, later_stop):
    """Require exactly one anchored stop change, with the historical seed preserved."""
    changed, replaced = re.subn(
        rf"(?m)^(    iterations = ){earlier_stop}$", rf"\g<1>{later_stop}", source)
    if replaced != 1:
        raise ValueError("The original deck has no unique stop request")
    return changed


def prepare(root):
    if root.parent != RUN_ROOT:
        raise ValueError("Choose a new campaign directly under the GOCE archive root")
    plan, digest, original_job, source, _, _, result = original()
    plots = source / CASE / CASE / "PT/plots"
    for name in HISTORIES:
        check_hash(plots / name, result["force_files_sha256"][name])
    later_stop = original_job["iterations_requested"] + 3000
    windows = original_job["windows_iterations"] + [1000] * 3
    if sum(windows) - 1 != 8574:
        raise ValueError("The requested exposure does not end at move 8574")

    root.mkdir()
    point = root / CASE
    point.mkdir()
    target = root / "flight.in"
    target.write_text(extended_deck((source / "flight.in").read_text(),
                                    original_job["iterations_requested"], later_stop))
    shutil.copyfile(source / "epochs.csv", root / "epochs.csv")
    shutil.copyfile(source / CASE / "conditions.json", point / "conditions.json")
    job = dict(original_job, directory=str(root.relative_to(REPO)), deck_sha256=sha256(target),
               iterations_requested=later_stop, windows_iterations=windows)
    common = {k: plan[k] for k in ("parent_plan", "parent_plan_sha256", "injection_flux", "rng",
                                   "mpi_ranks", "threads_per_rank", "wall", "mesh_sha256",
                                   "species_sha256", "builds", "pointwise_t95_goal_percent")}
    frozen = dict(common, source_round2_plan_sha256=digest, source_job=original_job,
                  original_result_sha256=sha256(source / RESULT),
                  original_volume_mesh_sha256=sha256(plots / "VolumeMesh.dat"),
                  source_sha256=sha256(SOURCE), executable_sha256=plan["executable_sha256"],
                  iterations_requested=later_stop, windows_iterations=windows,
                  job=job, physical_cpus=list(CPUS), extra_independent_trajectories=0,
                  scope="Single archived seed replay. Engineering and runtime measurement.")
    atomic_json(root / "replay-plan.json", frozen)
    (root / "replay-plan.sha256").write_text(sha256(root / "replay-plan.json") + "  replay-plan.json\n")
    print(f"Sealed {root.name} with seeds {job['rank_seeds']}", flush=True)


def verify(root):
    manifest = root / "replay-plan.json"
    digest = (root / "replay-plan.sha256").read_text().split()[0]
    check_hash(manifest, digest)
    plan = read_json(manifest)
    _, previous_digest, original_job, original_path, _, original_exe, _ = original()
    job = plan["job"]
    if (plan["source_round2_plan_sha256"] != previous_digest or plan["source_job"] != original_job
            or job["rank_seeds"] != original_job["rank_seeds"] or plan["physical_cpus"] != list(CPUS)):
        raise ValueError("Replay does not match the historical job and allocation")
    check_hash(SOURCE, plan["source_sha256"])
    check_hash(original_path / RESULT, plan["original_result_sha256"])
    path, receipt, executable = checked_inputs(plan, job)
    if path != root or executable != original_exe:
        raise ValueError("Wrong replay directory or executable")
    if (path / "flight.in").read_text() != extended_deck((original_path / "flight.in").read_text(),
                                                       original_job["iterations_requested"],
                                                       job["iterations_requested"]):
        raise ValueError("Replay deck differs outside its stop request")
    for relative in (Path("epochs.csv"), Path(CASE) / "conditions.json"):
        check_hash(path / relative, sha256(original_path / relative))
    return plan, digest, receipt, executable, original_path


def report(root, destination):
    plan, digest, receipt, executable, previous = verify(root)
    job = plan["job"]
    native = root / CASE / CASE
    run = read_json(root / "run-manifest.json")
    identity = dict(plan_sha256=digest, cpus=list(CPUS), rank_seeds=job["rank_seeds"],
                    executable_sha256=receipt["executable_sha256"])
    if ((native / "run.status").read_text().strip() != "0"
            or any(run[key] != v for key, v in identity.items())
            or (root / CASE / "amps").resolve(strict=True) != executable.resolve(strict=True)):
        raise ValueError("The completed replay receipt differs from its sealed allocation")
    plots, windows = audit(plan, job, root, receipt)
    prior = read_json(previous / RESULT)
    original_plots = previous / CASE / CASE / "PT/plots"
    checks = {}
    for name in HISTORIES:
        check_hash(original_plots / name, prior["force_files_sha256"][name])
        checks[name] = prefix_identity((original_plots / name).read_bytes(), (plots / name).read_bytes(),
                                       len(prior["windows"]))
    check_hash(plots / "VolumeMesh.dat", plan["original_volume_mesh_sha256"])
    if (windows[:len(prior["windows"])] != prior["windows"]
            or any(c["first_different_record_1_based"] is not None for c in checks.values())):
        raise ValueError("Replayed force or component histories changed within the historical prefix")
    matched = windows[FIRST_MATCHED_WINDOW:]
    if len(matched) != 7 or matched[-1]["last_move_1_based"] != 8574:
        raise ValueError("W0–W6 exposure differs from the plan")
    early, late = matched[1:4], matched[4:7]
    early_force, late_force = (mean(r[QUANTITY] for r in rows) for rows in (early, late))
    early_hits, late_hits = (sum(r["hits"] for r in rows) for rows in (early, late))
    destination.mkdir()
    write_csv(destination / "windows.csv",
              [dict(window=f"W{i}", **row) for i, row in enumerate(matched)])
    atomic_json(destination / "report.json", dict(
        status="ENGINEERING_REPLAY_AUDITED", plan_sha256=digest, seed=job["seed"], rank_seeds=job["rank_seeds"],
        physical_cpus=list(CPUS), additional_independent_trajectories=0,
        prefix_records=len(prior["windows"]), prefix_identity=checks, final_move=8574,
        candidate_W1_W3_um_s2=early_force, reference_W4_W6_um_s2=late_force,
        difference_um_s2=late_force - early_force, difference_pct=100 * (late_force / early_force - 1),
        candidate_total_model_hits=early_hits, reference_total_model_hits=late_hits,
        measured_solver_wall_s=read_json(root / "solver-timing.json")["elapsed_wall_s"],
        warning="A same-seed replay does not estimate population startup bias.",
        volume_mesh_sha256=sha256(plots / "VolumeMesh.dat"),
        native_sha256={name: sha256(plots / name) for name in HISTORIES},
        windows_sha256=sha256(destination / "windows.csv")))
    print(f"Audited all {len(windows)} windows and both byte-identical historical prefixes", flush=True)


def run(root):
    plan, digest, receipt, executable, _ = verify(root)
    with claim(root / "replay.lock") as lock:
        if lock is None:
            raise ValueError("Replay lock is already held")
        native = root / CASE / CASE
        if native.exists():
            raise ValueError("Preserve the previous execution and prepare a fresh replay archive")
        # A failed local-socket preflight leaves no native solver attempt.
        verify_mpi_group(CPUS)
        native.mkdir()
        (root / CASE / "amps").symlink_to(executable)
        shutil.copyfile(MESH, native / MESH.name)
        command = mpi_prefix(RANKS, CPUS) + ["../amps", "-i", "../../flight.in", "-case", CASE]
        atomic_json(native / "command.json", command)
        atomic_json(root / "run-manifest.json", dict(
            command=command, cpus=list(CPUS), mpi_ranks=RANKS, threads_per_rank=1,
            rank_seeds=plan["job"]["rank_seeds"], executable_sha256=receipt["executable_sha256"],
            plan_sha256=digest, started_utc=utc()))
        start = time.monotonic()
        with (native / "amps.log").open("x") as log:
            child = subprocess.Popen(command, cwd=native, stdout=log, stderr=subprocess.STDOUT,
                                     env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                                     pass_fds=(lock.fileno(),))
            atomic_json(root / "solver-process.json", dict(pid=child.pid, started_utc=utc()))
            code = child.wait()
        atomic_json(root / "solver-timing.json", dict(status=code, elapsed_wall_s=time.monotonic()-start))
        (native / "run.status").write_text(f"{code}\n")
        if code:
            raise ValueError(f"MPI exit {code}. See {native / 'amps.log'}")
        report(root, root / "result")


def start(root):
    launch = [sys.executable, "-B", str(SOURCE), "run", str(root)]
    with (root / "worker.log").open("x") as log:
        worker = subprocess.Popen(launch, cwd=REPO, start_new_session=True, stdin=subprocess.DEVNULL,
                                  stdout=log, stderr=log)
    atomic_json(root / "worker.json", dict(pid=worker.pid, command=launch, started_utc=utc()))
    print(f"Started detached replay worker {worker.pid}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "start", "run", "report"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--report-output", type=Path)
    args = parser.parse_args()
    root = args.archive.resolve()
    if args.operation == "report":
        if args.report_output is None:
            parser.error("Provide a fresh --report-output for this read-only report")
        report(root, args.report_output.resolve())
    elif args.operation == "run":
        try:
            run(root)
        except Exception as error:
            atomic_json(root / "worker-exit.json", dict(status="ERROR", error=str(error), utc=utc()))
            traceback.print_exc()
            raise SystemExit(1)
        atomic_json(root / "worker-exit.json", dict(status="AUDITED", utc=utc()))
    else:
        (prepare if args.operation == "prepare" else start)(root)


if __name__ == "__main__":
    main()
