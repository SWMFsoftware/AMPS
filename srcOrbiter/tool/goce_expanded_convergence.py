#!/usr/bin/env python3
"""Prepare and launch the fixed-state GOCE DRIA sampling convergence campaign."""

import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import sys
from threading import Lock
import time

from goce_sampling_convergence import (
    REPO, RUN_ROOT, M3, D2, RANKS, read_json, read_rows, sha256, write_json,
)

FLIGHT_TOOLS = REPO / "studies/spacecraft_drag/flight"
sys.path.insert(0, str(FLIGHT_TOOLS))

PILOT = RUN_ROOT / "goce-stage1-n1-9IMfCTD4"
CASE_SUFFIXES = ("001", "013", "025", "038", "050")
CASES = tuple(f"two-orbits-{name}" for name in CASE_SUFFIXES)
LEVELS = ("31.25", "125", "500")
REPLICATES = 8
SEED_START = 2014300000
REPLACEMENT_SEED_START = 2015000000
MT_SEED_START = 2015200000
LEGACY_FLUX_MT_SEED_START = 2015400000
RNG_MODES = ("default", "mersenne-twister")
ITERATIONS = 1575
WINDOWS = (25, 50, 100, 200, 400, 800, 1000)


def check_hash(path, digest):
    if sha256(path) != digest:
        raise ValueError(f"Hash mismatch for {path}")


def reserved_seeds():
    """Read the preceding seed ledgers, including reserved but unused jobs."""
    reserved = set()
    for name in (M3, D2, RUN_ROOT / "goce-gsi-m2-seeds-20261217"):
        for run in read_json(name / "campaign.json")["runs"]:
            reserved.update(int(row["seed"]) + rank
                            for row in read_rows(name / run["path"] / "epochs.csv")
                            for rank in range(RANKS))
    (inflow,) = RUN_ROOT.glob("goce-drag-inflow-pilot-20261217-*/run/pilot.json")
    for row in read_json(inflow)["cases"]:
        reserved.update(range(row["seed"], row["seed"] + RANKS))
    for job in read_json(PILOT / "pilot.json")["jobs"]:
        reserved.update(job["rank_seeds"])
    for pattern in ("goce-f2-controlled-inflow-*/run/design.json", "goce-hwm14-*/run/design.json"):
        for ledger in RUN_ROOT.glob(pattern):
            for job in read_json(ledger)["jobs"]:
                reserved.update(job["rank_seeds"])
    # The material-integration driver uses the first three seeds of this block.
    reserved.update(range(2014500000, 2014500003))
    return reserved


def mt_reserved_seeds():
    """Exclude earlier production arrays and separate numerical-control allocations."""
    reserved = reserved_seeds()
    reserved.update(range(SEED_START, SEED_START + len(CASES) * len(LEVELS) * REPLICATES * RANKS))
    reserved.update(range(REPLACEMENT_SEED_START, REPLACEMENT_SEED_START + REPLICATES * RANKS))
    reserved.update(range(2015100000, 2015100030))
    return reserved


def state_identity(row):
    """Compare controlled simulation inputs without the RNG selector."""
    return {key: value for key, value in row.items() if key != "cases" and not key.startswith("egg_")}


def prepare(root, rng="default", legacy_flux_contrast=False):
    """Freeze identities and seed blocks before any new force records are available."""
    source = read_json(M3 / "campaign.json")
    if tuple(source["pilot_cases"]) != CASES:
        raise ValueError("Prespecified epoch selection changed")
    (reference,) = [run for run in source["runs"] if (run["wall"], run["replicate"]) == ("dria", 1)]
    archive = M3 / reference["path"]
    file_hashes = {
        archive / "flight.in": reference["deck_sha256"],
        archive / "wall.json": reference["wall_sha256"],
        REPO / "input/goce-flight/goce.bdf": source["mesh_sha256"],
        REPO / "input/species.input": source["species_sha256"],
    }
    file_hashes.update({archive / name / "conditions.json": reference["conditions_sha256"][name]
                        for name in CASES})
    for path, digest in file_hashes.items():
        check_hash(path, digest)
    wall = read_json(archive / "wall.json")
    source_text = (archive / "flight.in").read_text()
    header = source_text.split("  ! 2013-", 1)[0]
    if re.findall(r"^    iterations = (\d+)$", header, re.MULTILINE) != [str(ITERATIONS)]:
        raise ValueError("Iteration request changed")
    reserved = mt_reserved_seeds() if rng == "mersenne-twister" else reserved_seeds()
    levels = ("500",) if legacy_flux_contrast else LEVELS
    repeats = 1 if legacy_flux_contrast else REPLICATES
    if legacy_flux_contrast:
        if rng != "mersenne-twister":
            raise ValueError("The boundary-flux contrast uses MT in both runs")
        reserved.update(range(MT_SEED_START, MT_SEED_START + len(CASES) * len(LEVELS) * REPLICATES * RANKS))
    archived = read_json(PILOT / "pilot.json")
    if archived["case"] != CASES[2] or archived["wall"] != wall or tuple(archived["sample_windows_iterations"]) != WINDOWS:
        raise ValueError("Seed pilot differs from the fixed-state design")
    candidates = {(str(job["reference_particle_number"]), job["replicate"]): job
                  for job in archived["jobs"]}
    root.mkdir()
    jobs = []
    for name in CASES:
        source_conditions = read_json(archive / name / "conditions.json")
        (old_seed,) = source_conditions["cases"].values()
        (block,) = re.findall(rf"^  #begin case: {name}\n.*?^  #end case$",
                              source_text, re.MULTILINE | re.DOTALL)
        utc = re.search(rf"^  ! (\S+)\n  #begin case: {name}$", source_text, re.MULTILINE)[1]
        for level in levels:
            for replicate in range(1, repeats + 1):
                candidate = candidates.get((level, replicate)) if rng == "default" and name == archived["case"] else None
                seed_start = MT_SEED_START if rng == "mersenne-twister" else SEED_START
                if legacy_flux_contrast:
                    seed_start = LEGACY_FLUX_MT_SEED_START
                seed = seed_start + len(jobs) * RANKS
                if rng == "default" and name == CASES[0] and level == LEVELS[0]:
                    seed = REPLACEMENT_SEED_START + (replicate - 1) * RANKS
                rank_seeds = list(range(seed, seed + RANKS))
                if set(rank_seeds) & reserved or rank_seeds[-1] > (1 << 31) - 1:
                    raise ValueError(f"Rank seed collision or integer overflow at {seed}")
                reserved.update(rank_seeds)
                path = root / name / f"N{level}-rep{replicate}"
                provenance = "new"
                if candidate:
                    path = PILOT / candidate["directory"]
                    provenance = "N1 pilot"
                    seed = candidate["run_seed"]
                    rank_seeds = candidate["rank_seeds"]
                deck = path / "flight.in"
                conditions = path / name / "conditions.json"
                epoch_table = path / "epochs.csv"
                updated, count = re.subn(rf"^(      seed = ){old_seed}$", rf"\g<1>{seed}",
                                         block, flags=re.MULTILINE)
                if count != 1:
                    raise ValueError(f"Could not isolate the RNG selector for {name}")
                expected_deck = f"{header}  ! {utc}\n{updated}\n#end application\n"
                if candidate:
                    check_hash(deck, candidate["deck_sha256"])
                    check_hash(conditions, candidate["conditions_sha256"])
                    check_hash(epoch_table, candidate["epochs_sha256"])
                    if deck.read_text() != expected_deck or state_identity(read_json(conditions)) != state_identity(source_conditions):
                        raise ValueError(f"Pilot deck or state differs for {path}")
                    if read_json(conditions)["cases"] != {name: seed}:
                        raise ValueError(f"Pilot seed differs for {path}")
                else:
                    (path / name).mkdir(parents=True)
                    deck.write_text(expected_deck)
                    write_json(conditions, dict(state_identity(source_conditions), cases={name: seed}))
                    with epoch_table.open("w", newline="") as stream:
                        writer = csv.DictWriter(stream, fieldnames=("case", "utc", "seed"))
                        writer.writeheader()
                        writer.writerow(dict(case=name, utc=utc, seed=seed))
                jobs.append({
                    "directory": str(path.relative_to(REPO)), "provenance": provenance,
                    "case": name, "utc": utc, "level": level, "replicate": replicate,
                    "seed": seed, "rank_seeds": rank_seeds,
                    "deck_sha256": sha256(deck), "conditions_sha256": sha256(conditions),
                    "epochs_sha256": sha256(epoch_table),
                })
    plan = {
        "cases": CASES, "reference_injection_particle_numbers": levels, "replicates": repeats,
        "iterations_requested": ITERATIONS, "windows_iterations": WINDOWS,
        "mpi_ranks": RANKS, "threads_per_rank": 1, "wall": wall, "jobs": jobs,
        "archive_inputs_sha256": {str(path.relative_to(REPO)): value for path, value in file_hashes.items()},
    }
    if rng == "mersenne-twister":
        plan.update(rng=rng, previous_design_reuse=0)
    if legacy_flux_contrast:
        plan.update(injection_flux="legacy-total-speed", experiment="mt-legacy-flux-contrast")
    write_json(root / "plan.json", plan)


def amend_seed_ledger(root):
    """Replace the unused 001/31.25 block that intersected the F2 seed ledger."""
    plan_path = root / "plan.json"
    plan = read_json(plan_path)
    reserved = reserved_seeds()
    targets = [job for job in plan["jobs"] if job["provenance"] == "new" and set(job["rank_seeds"]) & reserved]
    if len(targets) != REPLICATES or any((job["case"], job["level"]) != (CASES[0], LEVELS[0]) for job in targets):
        raise ValueError("The unused collision does not match the F2 seed reservation")
    for job in plan["jobs"]:
        reserved.update(job["rank_seeds"])
    for job in targets:
        path = REPO / job["directory"]
        if (path / "launch.lock").exists():
            raise ValueError(f"Cannot replace a claimed realization at {path}")
        seed = REPLACEMENT_SEED_START + (job["replicate"] - 1) * RANKS
        ranks = list(range(seed, seed + RANKS))
        if set(ranks) & reserved or ranks[-1] > (1 << 31) - 1:
            raise ValueError("Replacement seed block is not free")
        reserved.update(ranks)
    archive = root / "pre-F2-seed-amendment"
    archive.mkdir()
    shutil.copyfile(plan_path, archive / "plan.json")
    for job in targets:
        path = REPO / job["directory"]
        old = archive / path.name
        old.mkdir()
        seed = REPLACEMENT_SEED_START + (job["replicate"] - 1) * RANKS
        conditions = path / job["case"] / "conditions.json"
        for original, key in ((path / "flight.in", "deck_sha256"), (path / "epochs.csv", "epochs_sha256"),
                              (conditions, "conditions_sha256")):
            check_hash(original, job[key])
            shutil.copyfile(original, old / original.name)
        deck = path / "flight.in"
        updated, count = re.subn(rf"(?m)^(      seed = ){job['seed']}$", rf"\g<1>{seed}", deck.read_text())
        if count != 1:
            raise ValueError(f"Missing original seed in {deck}")
        deck.write_text(updated)
        write_json(conditions, dict(state_identity(read_json(conditions)), cases={job["case"]: seed}))
        table = path / "epochs.csv"
        (epoch,) = read_rows(table)
        with table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(epoch))
            writer.writeheader()
            writer.writerow(dict(epoch, seed=seed))
        job.update(seed=seed, rank_seeds=list(range(seed, seed + RANKS)), deck_sha256=sha256(deck),
                   epochs_sha256=sha256(table), conditions_sha256=sha256(conditions))
    new_plan = root / "plan.json.tmp"
    write_json(new_plan, plan)
    new_plan.replace(plan_path)


def required_injection_flux(plan):
    return plan.get("injection_flux", "normal-drift" if plan.get("rng") == "mersenne-twister" else "legacy-total-speed")


def verify_job(job, build, rng="default", injection_flux="legacy-total-speed"):
    path = REPO / job["directory"]
    for relative, key in (("flight.in", "deck_sha256"), ("epochs.csv", "epochs_sha256"),
                          (f"{job['case']}/conditions.json", "conditions_sha256")):
        check_hash(path / relative, job[key])
    receipt = read_json(build)
    if (float(receipt["reference_particle_number"]) != float(job["level"]) or not receipt["requires_force_components"]
            or receipt.get("rng", "default") != rng or receipt.get("injection_flux", "legacy-total-speed") != injection_flux):
        raise ValueError(f"Unexpected particle level, generator or instrumentation in {build}")
    if rng == "mersenne-twister":
        header = Path(receipt["executable"]).parent / "build/general/rnd.h"
        check_hash(header, receipt["generated_rng_header_sha256"])
        if not re.search(r"(?m)^#define _RND_MODE_ _RND_MODE_MERSENNE_TWISTER_$", header.read_text()):
            raise ValueError(f"The generated header does not select Mersenne Twister in {header}")
    if injection_flux == "normal-drift":
        tree = Path(receipt["executable"]).parent
        for relative, digest in receipt["flux_overlay_sha256"].items():
            check_hash(tree / relative, digest)
        if not re.search(r"(?m)^#define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_$", (tree / "build/pic/picGlobal.dfn").read_text()):
            raise ValueError(f"Normal-flux selection is missing from {tree}")
    return path


def launch(root, level, cases, lanes, build, retry_errors=False):
    """Start new selections only. A per-selection lock separates concurrent queues."""
    from run_goce_interval import run
    from run_gracefo_sample import physical_cpus

    affinity = os.sched_getaffinity(0)
    cpus = physical_cpus()
    if len(cpus) != RANKS * lanes:
        raise ValueError(f"Expected {lanes * RANKS} dedicated allowed physical CPUs, found {cpus}")
    plan = read_json(root / "plan.json")
    for relative, digest in plan["archive_inputs_sha256"].items():
        check_hash(REPO / relative, digest)
    queue = deque(sorted((job for job in plan["jobs"] if job["provenance"] == "new"
                         and job["level"] == level and job["case"] in cases),
                        key=lambda job: (cases.index(job["case"]), job["replicate"])))
    lock = Lock()

    def worker(group):
        os.sched_setaffinity(0, group)
        codes = []
        while True:
            with lock:
                if not queue:
                    return any(codes)
                job = queue.popleft()
            path = verify_job(job, build, plan.get("rng", "default"), required_injection_flux(plan))
            started = path / "launch.lock"
            with lock:
                if started.exists():
                    result = path / "launch-result.json"
                    if not retry_errors or not result.is_file() or not read_json(result)["return_code"]:
                        print(f"Previously claimed {path}", flush=True)
                        continue
                    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
                    attempt = path / f"launch-attempt-{stamp}"
                    attempt.mkdir()
                    for name in ("launch.lock", "launch-error.txt", "launch-result.json", "run-manifest.json"):
                        if (path / name).is_file():
                            (path / name).rename(attempt / name)
                try:
                    started.touch(exist_ok=False)
                except FileExistsError:
                    print(f"Claimed by another launcher {path}", flush=True)
                    continue
            start = time.monotonic()
            print(f"{datetime.now(timezone.utc).isoformat()} {job['directory']} CPUs={group}", flush=True)
            try:
                code = run(path, 1, None, build, True, wall=plan["wall"])
            except (OSError, ValueError) as error:
                (path / "launch-error.txt").write_text(str(error) + "\n")
                print(f"{job['directory']} error={error}", flush=True)
                code = 1
            write_json(path / "launch-result.json", {"return_code": code, "wall_s": time.monotonic() - start})
            codes.append(code)
            if code:
                return True

    try:
        with ThreadPoolExecutor(max_workers=lanes) as pool:
            results = list(pool.map(worker, [cpus[i:i + RANKS] for i in range(0, len(cpus), RANKS)]))
    finally:
        os.sched_setaffinity(0, affinity)
    return int(any(results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    setup = commands.add_parser("prepare")
    setup.add_argument("root", type=Path)
    setup.add_argument("--rng", choices=RNG_MODES, default="default")
    setup.add_argument("--legacy-flux-contrast", action="store_true")
    amendment = commands.add_parser("amend-seed-ledger")
    amendment.add_argument("root", type=Path)
    dispatch = commands.add_parser("launch")
    dispatch.add_argument("root", type=Path)
    dispatch.add_argument("level", choices=LEVELS)
    dispatch.add_argument("build", type=Path)
    dispatch.add_argument("--case", action="append", choices=CASES)
    dispatch.add_argument("--lanes", type=int, default=1)
    dispatch.add_argument("--retry-errors", action="store_true")
    options = parser.parse_args()
    if options.command == "prepare":
        prepare(options.root.resolve(), options.rng, options.legacy_flux_contrast)
    elif options.command == "amend-seed-ledger":
        amend_seed_ledger(options.root.resolve())
    else:
        cases = options.case or (CASES[2],) + CASES[:2] + CASES[3:]
        raise SystemExit(launch(options.root.resolve(), options.level, cases, options.lanes,
                                options.build.resolve(), options.retry_errors))


if __name__ == "__main__":
    main()
