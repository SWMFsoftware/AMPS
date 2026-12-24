#!/usr/bin/env python3
"""Inspect the three December 23 GOCE campaigns without scoring partial data.

A solver exit, a native audit and a scientific decision are different
events. Only count terminal job receipts here. Do not expose statistics,
intermediate force data or individual scientific verdicts. The independent
stream reports own the predeclared analyses and the final interpretations.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys
import time


ROOT = Path(__file__).resolve().parents[2]
CAMPAIGNS = {s: f"goce-publication-r2{s.lower()}-20261223" for s in "ABC"}
# Count complete membership of each stratum even if no simulation has
# started. Directory counts alone can include retries and setup probes.
A_SIZES = {"two-orbits-013": 28, "two-orbits-038": 24, "two-orbits-025": 12}
B_STATES = {f"{wall}-s{speed}-a{angle:02d}-o" for wall in ("dria", "cll")
            for speed in (2, 5, 10) for angle in (0, 45, 75, 85)}


@dataclass(frozen=True)
class Job:
    """One scheduled solver trajectory, irrespective of launch attempts."""
    name: str
    folder: Path
    log: Path
    receipt: Path
    seeds: tuple


def scheduled(stream, plan, root, repo=ROOT):
    """Map native job conventions to evidence paths and check exact membership."""
    jobs = []
    if stream == "A":
        members = Counter()
        for spec in plan["jobs"]:
            case = spec["case"]
            members[case, spec["replicate"]] += 1
            folder = repo / spec["directory"]
            seeds = tuple(spec["rank_seeds"])
            if len(seeds) != 6 or seeds != tuple(range(spec["seed"], spec["seed"]+6)):
                raise ValueError("Unexpected six-rank seed mapping in A")
            jobs.append(Job(spec["id"], folder, folder / case / case / "amps.log",
                            folder / "burn-in-result.json", seeds))
        expected = Counter((case, rep) for case, n in A_SIZES.items() for rep in range(1, n+1))
    elif stream == "B":
        members = Counter()
        for spec in plan["trials"]:
            state, rep = spec["name"], spec["replicate"]
            members[state, rep] += 1
            folder = root / spec["path"]
            # Each retry has its own directory. Inspect the highest numbered
            # attempt only, so an interrupted log cannot count as two runs.
            attempts = [p for p in folder.glob("attempt-*") if p.name[8:].isdigit()]
            current = max(attempts, key=lambda p: int(p.name[8:]), default=folder)
            jobs.append(Job(f"{state}-r{rep:02d}", folder, current / state / "run.log",
                            folder / "result.json", (spec["spec"]["seed"],)))
        expected = Counter((state, rep) for state in B_STATES for rep in range(1, 9))
    else:
        members = Counter()
        for name, spec in plan["jobs"].items():
            members[spec["engine"], name] += 1
            if spec["ranks"] != 1:
                raise ValueError("Expected single-process spacecraft controls")
            folder = root / name
            jobs.append(Job(name, folder, folder / "stdout.log",
                            folder / "receipt.json", (spec["seed"],)))
        expected = Counter((engine, f"{engine}-{rep:02d}") for engine in ("amps", "sparta")
                           for rep in range(1, 9))
    if members != expected:
        raise ValueError(f"Unexpected cohort in {stream}, missing {expected-members}, extra {members-expected}")
    if len({j.name for j in jobs}) != len(jobs) or len({j.folder.resolve() for j in jobs}) != len(jobs):
        raise ValueError(f"Duplicate job ID or working directory in {stream}")
    for job in jobs:
        # Never follow an absolute or relative job directory out of the
        # declared campaign. In particular, never count archived attempts.
        job.folder.resolve().relative_to(root.resolve())
    return jobs


def register_seeds(used, stream, jobs):
    """Reject duplicate numeric seed IDs both within and between campaigns.

    This is an allocation check. Distinct numbers alone cannot certify
    statistical independence or equivalence of two RNG implementations.
    """
    for job in jobs:
        for seed in job.seeds:
            if type(seed) is not int or seed <= 0:
                raise ValueError(f"Invalid seed in {job.name}")
            if seed in used:
                raise ValueError(f"Repeated seed {seed} at {used[seed]} and {stream}/{job.name}")
            used[seed] = f"{stream}/{job.name}"


def check_inputs(stream, plan, jobs):
    """Rehash every registered local input, including jobs waiting for a core.

    The A launcher copies its common BDF only when a job starts. Check
    the deck, frozen state and epoch ledger for each A job here. The B
    and C launchers materialize their input meshes during registration.
    Solver outputs and the data used in final comparisons are deliberately
    outside this dry readback.
    """
    expected = []
    if stream == "A":
        for job, spec in zip(jobs, plan["jobs"]):
            expected.extend(((job.folder / "flight.in", spec["deck_sha256"]),
                             (job.folder / spec["case"] / "conditions.json", spec["conditions_sha256"]),
                             (job.folder / "epochs.csv", spec["epochs_sha256"])))
    elif stream == "B":
        for job, trial in zip(jobs, plan["trials"]):
            expected.extend(((job.folder / "slab.in", trial["spec"]["input_sha256"]),
                             (job.folder / "goce.bdf", plan["mesh_sha256"])))
    else:
        for job in jobs:
            inputs = plan["jobs"][job.name]["input_sha256"]
            for name, sha in inputs.items():
                path = job.folder / name
                path.resolve().relative_to(job.folder.resolve())
                expected.append((path, sha))
    for path, expected_digest in expected:
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected_digest:
            raise ValueError(f"Registered input mismatch at {path}")
    return len(expected)


def read_receipt(path):
    """Allow a concurrent writer to finish before treating a record as corrupt."""
    for attempt in range(3):
        try:
            return json.loads(path.read_bytes())
        except json.JSONDecodeError:
            if attempt == 2:
                raise
            time.sleep(0.1)


def progress(stream, job, now, digest=None):
    """Report on-disk evidence, without inferring liveness from a stale log."""
    if job.receipt.is_file():
        receipt = read_receipt(job.receipt)
        # A stores the plan digest with the launch metadata. B and C
        # include it directly in each terminal job receipt.
        if stream == "A":
            ok = receipt["status"] == "AUDITED"
        elif stream == "B":
            # Both sides of the historical pointwise test contribute to
            # the full speed experiment. Hide their split until completion.
            ok = receipt["status"] in ("PASS", "FAIL")
        else:
            ok = receipt["returncode"] == 0 and (job.folder / "run.status").read_text().strip() == "0"
        if ok and digest is not None:
            metadata = read_receipt(job.folder / "run-manifest.json") if stream == "A" else receipt
            ok = metadata["plan_sha256"] == digest
        return ("finished" if ok else "error"), None
    if not job.log.exists():
        return "pending", None
    # A newly created log may be empty while startup caches are being
    # constructed. Read only the tail and retain the last PIC iteration
    # number, never a drag estimate. A printed iteration is a progress
    # indicator and does not certify a completed sampling window.
    with job.log.open("rb") as log:
        stat = job.log.stat()
        log.seek(max(0, stat.st_size - 8192))
        matches = re.findall(rb"Iteration:\s*(\d+)", log.read())
    detail = dict(name=job.name, log_age_s=max(0, int(now-stat.st_mtime)))
    if matches:
        detail["last_printed_iteration"] = int(matches[-1])
    return "started", detail


def snapshot(repo=ROOT, verify_inputs=False):
    """Inventory the fixed campaigns without creating or modifying any files."""
    used, records = {}, {}
    for stream, name in CAMPAIGNS.items():
        root = repo / "test_output/srcOrbiter" / name
        path = root / "plan.json"
        if not path.exists():
            records[stream] = dict(status="no plan")
            continue
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        # The three launchers use either a bare SHA-256 or sha256sum
        # format. Refuse a stale digest rather than tallying a changed plan.
        if (root / "plan.sha256").read_text().split()[:1] != [digest]:
            raise ValueError(f"Plan digest mismatch for {stream}")
        plan = json.loads(raw)
        jobs = scheduled(stream, plan, root, repo)
        register_seeds(used, stream, jobs)
        counts, incomplete, errors = Counter(), [], []
        for job in jobs:
            kind, detail = progress(stream, job, time.time(), digest)
            counts[kind] += 1
            if detail:
                incomplete.append(detail)
            if kind == "error":
                errors.append(job.name)
        # Refuse to report a mixture of two schedule versions during a
        # concurrent plan update. Individual jobs can finish at any time.
        if raw != path.read_bytes():
            raise ValueError(f"Plan changed during readback for {stream}")
        records[stream] = dict(status="read", plan_sha256=digest, jobs=len(jobs),
                               **{k: counts[k] for k in ("finished", "started", "pending", "error")},
                               outstanding_logs=incomplete, errors=errors)
        if verify_inputs:
            records[stream]["verified_input_files"] = check_inputs(stream, plan, jobs)
    return dict(utc=datetime.now(timezone.utc).isoformat(), streams=records, distinct_seed_ids=len(used))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--json", action="store_true", help="Include plan digests and per-job log ages")
    cli.add_argument("--check-inputs", action="store_true", help="Rehash registered input files for all jobs")
    args = cli.parse_args()
    data = snapshot(verify_inputs=args.check_inputs)
    if args.json:
        print(json.dumps(data, indent=2))
    else:
        print(data["utc"], "   Round 2 execution receipts")
        print("Stream     Planned   Finished    Started    Pending     Errors")
        for stream, row in data["streams"].items():
            if row["status"] == "no plan":
                print(stream, "         no plan")
                continue
            print(stream, " " * 5, *(f"{row[k]:10d}" for k in
                                     ("jobs", "finished", "started", "pending", "error")))
            for entry in row["outstanding_logs"]:
                print("   ", entry["name"], " log age (s)", entry["log_age_s"],
                      " last iteration", entry.get("last_printed_iteration", "unavailable"))
            for name in row["errors"]:
                print("    Error receipt", name)
        print("Distinct seed IDs", data["distinct_seed_ids"])
        if args.check_inputs:
            print("Registered files verified", sum(s.get("verified_input_files", 0) for s in data["streams"].values()))
        print("Started means a log exists without a terminal receipt. Check log ages for interruptions.")
        print("Finished counts execution receipts only. Scientific decisions belong to the stream reports.")
    return int(any(row.get("error") or row["status"] == "no plan" for row in data["streams"].values()))


if __name__ == "__main__":
    sys.exit(main())
