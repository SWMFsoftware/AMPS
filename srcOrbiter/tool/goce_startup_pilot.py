#!/usr/bin/env python3
"""Freeze and audit two independent, extended GOCE N500 trajectories."""

import argparse
from datetime import datetime, timezone
from pathlib import Path
import re

from goce_burn_in import (REQUEST, SCHEDULE, RANKS, audit, checked_inputs,
                         check_hash, launch, reserve_previous_seeds, write_csv)
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json


ARCHIVE = RUN_ROOT / "goce-phase4a-long-n500-20261223"
SOURCE_PLAN = ARCHIVE / "burn-in-plan.json"
CASES = ("two-orbits-013", "two-orbits-038")
FIRST_SEED = 2015800000
# Retain all archived matched windows and add two disjoint late windows.
# Native sampling observes the previous move and outputs at window boundaries.
PILOT_SCHEDULE = SCHEDULE + (1000, 1000)
PILOT_REQUEST = REQUEST + 2000


def previous_seeds(root, primary):
    """Exclude earlier allocations even if the corresponding run was never launched."""
    reserved = reserve_previous_seeds(primary)
    for pattern in ("goce-*/plan.json", "goce-*/burn-in-plan.json", "goce-*/fixed-surface-plan.json"):
        for ledger in root.parent.glob(pattern):
            jobs = read_json(ledger).get("jobs", [])
            for job in jobs.values() if isinstance(jobs, dict) else jobs:
                reserved.update(job.get("rank_seeds", ()))
    return reserved


def replace_selected(deck, old_seed, new_seed):
    """Keep every deck byte outside the two prespecified substitutions."""
    deck, iterations = re.subn(rf"(?m)^(    iterations = ){REQUEST}$", rf"\g<1>{PILOT_REQUEST}", deck)
    deck, seeds = re.subn(rf"(?m)^(      seed = ){old_seed}$", rf"\g<1>{new_seed}", deck)
    if iterations != 1 or seeds != 1:
        raise ValueError("Expected one archived iteration setting and one selected seed")
    return deck


def prepare(root):
    if root.parent != RUN_ROOT:
        raise ValueError(f"Choose a fresh campaign directory directly under {RUN_ROOT}")
    source = read_json(SOURCE_PLAN)
    primary = Path(source["parent_plan"])
    check_hash(primary, source["parent_plan_sha256"])
    if (source["iterations_requested"], tuple(source["windows_iterations"])) != (REQUEST, SCHEDULE):
        raise ValueError("Expected the sealed 3,000-move N500 archive")
    reserved = previous_seeds(root, primary.parent)
    jobs = []
    for index, case in enumerate(CASES):
        (original,) = [job for job in source["jobs"]
                       if (job["case"], job["level"], job["replicate"]) == (case, "500", 1)]
        seed = FIRST_SEED + index * RANKS
        ranks = list(range(seed, seed + RANKS))
        if reserved.intersection(ranks):
            raise ValueError(f"Rank seed identifiers already reserved: {ranks}")
        reserved.update(ranks)
        path, _, _ = checked_inputs(source, original)
        deck = replace_selected((path / "flight.in").read_text(), original["seed"], seed)
        conditions = read_json(path / case / "conditions.json")
        if conditions["cases"] != {case: original["seed"]}:
            raise ValueError(f"Source conditions do not select {case}")
        jobs.append((original, case, seed, ranks, deck, conditions))
    root.mkdir()
    prepared = []
    for original, case, seed, ranks, deck, conditions in jobs:
        path = root / case / "N500-rep1"
        (path / case).mkdir(parents=True)
        deck_path = path / "flight.in"
        conditions_path = path / case / "conditions.json"
        epochs = path / "epochs.csv"
        deck_path.write_text(deck)
        write_json(conditions_path, dict(conditions, cases={case: seed}))
        write_csv(epochs, [dict(case=case, utc=original["utc"], seed=seed)])
        prepared.append(dict(original, directory=str(path.relative_to(REPO)), seed=seed, rank_seeds=ranks,
                             long_reference_directory=original["directory"], deck_sha256=sha256(deck_path),
                             conditions_sha256=sha256(conditions_path), epochs_sha256=sha256(epochs)))
    inherited = {key: source[key] for key in (
        "parent_plan", "parent_plan_sha256", "injection_flux", "rng", "threads_per_rank", "mpi_ranks",
        "wall", "mesh_sha256", "species_sha256", "builds", "pointwise_t95_goal_percent",
    )}
    write_json(root / "burn-in-plan.json", dict(
        inherited, jobs=prepared, design_frozen_utc=datetime.now(timezone.utc).isoformat(),
        iterations_requested=PILOT_REQUEST, windows_iterations=PILOT_SCHEDULE,
        source_long_plan=str(SOURCE_PLAN), source_long_plan_sha256=sha256(SOURCE_PLAN),
        design_tool_sha256=sha256(Path(__file__)),
        purpose="Evaluate cost and audit feasibility of two additional 1000-move windows at 013 and 038",
        inference="One trajectory per state; no startup, scatter, precision or qualification verdict",
        comparison_windows_moves_1_based=[[2575, 3574], [3575, 4574], [4575, 5574], [5575, 6574], [6575, 7574]],
    ))


def pilot_plan(root):
    plan = read_json(root / "burn-in-plan.json")
    check_hash(Path(plan["source_long_plan"]), plan["source_long_plan_sha256"])
    if (plan["iterations_requested"], tuple(plan["windows_iterations"])) != (PILOT_REQUEST, PILOT_SCHEDULE):
        raise ValueError("The frozen pilot exposure changed")
    return plan


def prefix_identity(original, finished, expected_records):
    """Compare exact published JSONL records, including order and formatting."""
    old = original.splitlines(keepends=True)
    new = finished.splitlines(keepends=True)
    if len(old) != expected_records or not 0 < len(old) < len(new) or not old[-1].endswith(b"\n"):
        raise ValueError("Expected a complete-record prefix shorter than the final history")
    return dict(records_compared=len(old), first_different_record_1_based=next(
        (i for i, (before, after) in enumerate(zip(old, new), start=1) if before != after), None))


def check_interrupted_attempts(path, case, plots, plan_digest, manifest):
    attempts = []
    for archive in sorted(path.glob("attempt-*")):
        error = read_json(archive / "burn-in-result.json")
        if "complete_native_windows" not in error:
            continue
        old_manifest_path = archive / "run-manifest.json"
        old_manifest = read_json(old_manifest_path)
        if old_manifest != manifest or old_manifest["plan_sha256"] != plan_digest:
            raise ValueError(f"Restart uses a different launch identity from {archive}")
        files = {}
        # The original process wrote disjoint windows in two histories. The
        # force.json convenience record contains only the latest window.
        for name in ("force-history.jsonl", "force-components.jsonl"):
            old = archive / case / "PT/plots" / name
            new = plots / name
            files[name] = dict(prefix_identity(old.read_bytes(), new.read_bytes(), error["complete_native_windows"]),
                               interrupted_sha256=sha256(old), restarted_sha256=sha256(new))
        attempts.append(dict(directory=str(archive.relative_to(REPO)), exit_code=error["command_session_exit"],
                             last_printed_pic_iteration=error["last_printed_pic_iteration"],
                             error_receipt_sha256=sha256(archive / "burn-in-result.json"), histories=files,
                             byte_identical=all(row["first_different_record_1_based"] is None for row in files.values())))
    return attempts


def report(root, output):
    """Reopen both trajectories and publish windows and descriptive pilot summaries."""
    plan = pilot_plan(root)
    plan_digest = sha256(root / "burn-in-plan.json")
    originals = {job["directory"]: job for job in read_json(Path(plan["source_long_plan"]))["jobs"]}
    rows, runs = [], []
    for job in plan["jobs"]:
        path, receipt, _ = checked_inputs(plan, job)
        original = originals[job["long_reference_directory"]]
        reference_deck = REPO / original["directory"] / "flight.in"
        check_hash(reference_deck, original["deck_sha256"])
        expected_deck = replace_selected(reference_deck.read_text(), original["seed"], job["seed"])
        manifest = read_json(path / "run-manifest.json")
        if (expected_deck != (path / "flight.in").read_text() or manifest["plan_sha256"] != plan_digest
                or manifest["rank_seeds"] != job["rank_seeds"] or manifest["build"] != plan["builds"]["500"]):
            raise ValueError(f"Extended pilot manifest or input disagrees at {path}")
        result = read_json(path / "burn-in-result.json")
        if result["status"] != "AUDITED":
            raise ValueError(f"The pilot run has no completed audit at {path}")
        plots, windows = audit(plan, job, path, receipt)
        for name, digest in result["force_files_sha256"].items():
            check_hash(plots / name, digest)
        if windows != result["windows"]:
            raise ValueError(f"Reopened pilot windows differ from the native audit at {path}")
        case, seed = job["case"], job["seed"]
        rows.extend(dict(row, case=case, seed=seed) for row in windows)
        old_pool, new_pool = windows[-5:-2], windows[-2:]
        summary = dict(case=case, seed=seed, wall_s=result["wall_s"], status="AUDITED",
                       rank_seeds=job["rank_seeds"], result_sha256=sha256(path / "burn-in-result.json"),
                       run_manifest_sha256=sha256(path / "run-manifest.json"),
                       force_files_sha256=result["force_files_sha256"],
                       interrupted_attempts=check_interrupted_attempts(path, case, plots, plan_digest, manifest))
        for field in ("deceleration_um_s2", "hits_per_move"):
            summary[f"original_3000_mean_{field}"] = sum(row[field] for row in old_pool) / len(old_pool)
            summary[f"extra_2000_mean_{field}"] = sum(row[field] for row in new_pool) / len(new_pool)
        runs.append(summary)
    output.mkdir()
    write_csv(output / "windows.csv", rows)
    write_json(output / "pilot.json", dict(
        runs=runs, plan_sha256=plan_digest, report_tool_sha256=sha256(Path(__file__)), inference=plan["inference"],
        executable_sha256=receipt["executable_sha256"], build_receipt=plan["builds"]["500"],
    ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    verbs = parser.add_subparsers(dest="command", required=True)
    verbs.add_parser("prepare").add_argument("root", type=Path)
    run = verbs.add_parser("launch")
    run.add_argument("root", type=Path)
    run.add_argument("case", choices=CASES)
    run.add_argument("--retry-errors", action="store_true")
    analysis = verbs.add_parser("report")
    analysis.add_argument("root", type=Path)
    analysis.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    if args.command == "prepare":
        prepare(root)
    elif args.command == "launch":
        pilot_plan(root)
        launch(root, ["500"], args.retry_errors, [args.case])
    else:
        report(root, args.output.resolve())


if __name__ == "__main__":
    main()
