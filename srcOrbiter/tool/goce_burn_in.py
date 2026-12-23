#!/usr/bin/env python3
"""Follow up GOCE startup sensitivity with same-exposure force windows."""

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import math
import os
from pathlib import Path
import re
import shutil
import time

import numpy as np
from scipy.stats import t

from goce_convergence_native import audit_native
from goce_convergence_report import (
    MESH, SPECIES, PRECISION_PERCENT, group_metrics, parameters_from_log,
    read_windows, write_csv,
)
from goce_expanded_convergence import (
    CASES, ITERATIONS, REPLICATES, RANKS, WINDOWS, check_hash, mt_reserved_seeds,
    state_identity, verify_job,
)
from goce_sampling_convergence import REPO, read_json, sha256, write_json
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix, physical_cpus, run_case

# The first two cells had a scatter or a window flag in the previous campaign.
# Include the low-count 025 cell to revisit the flagged refinement contrast.
# Fix the grid, start seeds and number of windows before any follow-up data exist.
CELLS = (("two-orbits-001", "500"), ("two-orbits-025", "500"), ("two-orbits-025", "31.25"))
# Complete the original five-state coverage at the candidate production
# count and duration. Membership follows availability of long-window
# evidence, independently of any acceleration residual.
N500_EXTENSION = tuple((case, "500") for case in CASES if (case, "500") not in CELLS)
FIRST_MATCHED_WINDOW = len(WINDOWS) - 1
SCHEDULE = WINDOWS + (1000,) * 3
REQUEST = ITERATIONS + 3000
START_SEED = 2015500000
EXTENSION_START_SEED = 2015700000


def reserve_previous_seeds(parent):
    """Check past plans, including allocated runs that never reached the solver."""
    reserved = mt_reserved_seeds()
    # Verify disjointness from the archived corrected, legacy-flux and
    # separate auxiliary MT schedules, even when source artifacts are reused.
    for plan in parent.parent.glob("goce-convergence-*/plan.json"):
        for job in read_json(plan)["jobs"]:
            reserved.update(job["rank_seeds"])
    reserved.update(range(2015300000, 2015300030))
    return reserved


def prepare(root, parent, builds, extend_n500=False):
    """Create immutable follow-up decks by changing only request and rank seeds."""
    old = read_json(parent / "plan.json")
    if (old["rng"], old["iterations_requested"], tuple(old["windows_iterations"])) != (
            "mersenne-twister", ITERATIONS, WINDOWS):
        raise ValueError("Expected the original corrected-flux convergence plan")
    reserved = reserve_previous_seeds(parent)
    cells = N500_EXTENSION if extend_n500 else CELLS
    seed_base = EXTENSION_START_SEED if extend_n500 else START_SEED
    if extend_n500:
        # The previous qualification studies used both list and named job
        # plans. Protect all assigned seed identifiers, including unused ones.
        for pattern in ("goce-*/plan.json", "goce-*/burn-in-plan.json",
                        "goce-*/fixed-surface-plan.json"):
            for ledger in parent.parent.glob(pattern):
                jobs = read_json(ledger).get("jobs", [])
                if isinstance(jobs, dict):
                    jobs = jobs.values()
                for job in jobs:
                    reserved.update(job.get("rank_seeds", ()))
    previous = {(job["case"], job["level"], job["replicate"]): job for job in old["jobs"]}
    inputs = {level: builds / f"build-N{level}.json" for _, level in cells}
    mesh_hash = sha256(MESH)
    species_hash = sha256(SPECIES)
    root.mkdir()
    jobs = []
    for replicate in range(1, REPLICATES + 1):
        for case, level in cells:
            seed = seed_base + len(jobs) * RANKS
            ranks = list(range(seed, seed + RANKS))
            if reserved.intersection(ranks):
                raise ValueError(f"Previously allocated rank seeds overlap {ranks}")
            reserved.update(ranks)
            source = previous[case, level, replicate]
            original = verify_job(source, inputs[level], "mersenne-twister", "normal-drift")
            deck = (original / "flight.in").read_text()
            deck, count_iterations = re.subn(
                rf"(?m)^(    iterations = ){ITERATIONS}$", rf"\g<1>{REQUEST}", deck)
            deck, count_seeds = re.subn(
                rf"(?m)^(      seed = ){source['seed']}$", rf"\g<1>{seed}", deck)
            conditions = read_json(original / case / "conditions.json")
            if (count_iterations != 1 or count_seeds != 1
                    or conditions["cases"] != {case: source["seed"]}
                    or conditions["mesh_sha256"] != mesh_hash):
                raise ValueError(f"Original deck or conditions disagree in {original}")
            path = root / case / f"N{level}-rep{replicate}"
            point = path / case
            point.mkdir(parents=True)
            (path / "flight.in").write_text(deck)
            write_csv(path / "epochs.csv", [dict(case=case, utc=source["utc"], seed=seed)])
            write_json(point / "conditions.json", dict(conditions, cases={case: seed}))
            jobs.append(dict(source, directory=str(path.relative_to(REPO)),
                             reference_directory=source["directory"], seed=seed,
                             rank_seeds=ranks, deck_sha256=sha256(path / "flight.in"),
                             conditions_sha256=sha256(point / "conditions.json"),
                             epochs_sha256=sha256(path / "epochs.csv")))
    plan = {
        "design_frozen_utc": datetime.now(timezone.utc).isoformat(),
        "parent_plan": str(parent / "plan.json"),
        "parent_plan_sha256": sha256(parent / "plan.json"),
        "iterations_requested": REQUEST, "windows_iterations": SCHEDULE,
        "injection_flux": "normal-drift", "rng": "mersenne-twister",
        "threads_per_rank": 1, "mpi_ranks": RANKS, "replicates_per_cell": REPLICATES,
        "matched_windows": "Original final window and three subsequent 1000-slot windows",
        "comparison": "Same-seed later minus original window deceleration and hit rate",
        "diagnostic_screen": "absolute mean difference <= 2 paired seed standard errors",
        "primary_window": "4576 through 5575 sampling slots",
        "long_exposure": "Average the three later matched windows within each seed",
        "precision_goal_percent": PRECISION_PERCENT, "wall": old["wall"],
        "mesh_sha256": mesh_hash, "species_sha256": species_hash,
        "builds": {level: {"receipt": str(receipt), "sha256": sha256(receipt)}
                   for level, receipt in inputs.items()},
        "jobs": jobs,
    }
    if extend_n500:
        plan["design"] = "Complete the five-state N500 long-window experiment"
        plan["pointwise_t95_goal_percent"] = PRECISION_PERCENT
    write_json(root / "burn-in-plan.json", plan)


def checked_inputs(plan, job):
    build = plan["builds"][job["level"]]
    receipt_path = Path(build["receipt"])
    check_hash(receipt_path, build["sha256"])
    receipt = read_json(receipt_path)
    executable = Path(receipt["executable"])
    check_hash(executable, receipt["executable_sha256"])
    check_hash(MESH, plan["mesh_sha256"])
    check_hash(SPECIES, plan["species_sha256"])
    path = verify_job(job, receipt_path, plan["rng"], plan["injection_flux"])
    return path, receipt, executable


def audit(plan, job, path, receipt):
    """Read the final record and every disjoint force and component window."""
    point = path / job["case"]
    case = point / job["case"]
    conditions = read_json(point / "conditions.json")
    reference = read_json(REPO / job["reference_directory"] / job["case"] / "conditions.json")
    if conditions["cases"] != {job["case"]: job["seed"]} or state_identity(conditions) != state_identity(reference):
        raise ValueError(f"Inflow conditions changed at {case}")
    recorded = read_json(path / "run-manifest.json")
    if (recorded["executable_sha256"] != receipt["executable_sha256"]
            or len(recorded["cpus"]) != RANKS
            or read_json(case / "command.json") != recorded["command"]):
        raise ValueError(f"Wrong executable or launch allocation at {case}")
    native_log = case / "amps.log"
    species = {f"{name}_NRLMSIS" for name in conditions["species_number_density_m3"]}
    dt, weights = parameters_from_log(native_log, species)
    # Reuse the earlier run's printed time steps and weights as a fixed-state
    # check. Only the integration length and rank seeds change in this campaign.
    reference_root = REPO / job["reference_directory"]
    original_log = reference_root / job["case"] / job["case"] / "amps.log"
    # Earlier follow-ups used only 001 and 025, both at 11000 m/s.
    # The fixed states in the extension inherit potentially different
    # time-step controls. Read the expected speed from the source deck.
    parent_plan_path = Path(plan["parent_plan"])
    check_hash(parent_plan_path, plan["parent_plan_sha256"])
    (reference_job,) = [r for r in read_json(parent_plan_path)["jobs"]
                        if r["directory"] == job["reference_directory"]]
    reference_deck = reference_root / "flight.in"
    check_hash(reference_deck, reference_job["deck_sha256"])
    speeds = re.findall(r"(?m)^\s*characteristic_speed_m_s\s*=\s*([^\s!]+)\s*$",
                        reference_deck.read_text())
    if len(speeds) != 1:
        raise ValueError(f"Expected one characteristic speed in {reference_deck}")
    characteristic_speed = float(speeds[0])
    if not math.isfinite(characteristic_speed) or characteristic_speed <= 0:
        raise ValueError(f"Expected a positive characteristic speed in {reference_deck}")
    reference_dt, reference_weights = parameters_from_log(original_log, species)
    if dt != reference_dt or weights != reference_weights or len(set(dt.values())) != 1:
        raise ValueError(f"Species steps or weights changed at {case}")
    log_text = native_log.read_text()
    if "GOCE normal-flux injection enabled" not in log_text:
        raise ValueError(f"Missing normal-flux runtime diagnostic at {case}")
    # A mesh regenerated with the same geometry can still differ in its
    # realized refinement. Compare the printout from the original build.
    archived_log = original_log.read_text()
    for pattern in (r"minimum cell size:([0-9.eE+,-]+)", r"The total number of blocks: (\d+)"):
        native_values = set(re.findall(pattern, log_text))
        if not native_values or native_values != set(re.findall(pattern, archived_log)):
            raise ValueError(f"Printed AMR diagnostics changed at {case}: {pattern}")
    plots = case / "PT/plots"
    if "pointwise_t95_goal_percent" in plan:
        # This extension isolates sample duration. Keep the exact realized
        # volume mesh as well as the reported cut-cell size and block count.
        check_hash(plots / "VolumeMesh.dat", sha256(original_log.parent / "PT/plots/VolumeMesh.dat"))
    audit_native(point, conditions, wall=plan["wall"],
                 deck_path=path / "flight.in", deck_sha256=job["deck_sha256"],
                 mesh_sha256=plan["mesh_sha256"], characteristic_speed_m_s=characteristic_speed,
                 iterations_requested=plan["iterations_requested"],
                 sample_windows=tuple(plan["windows_iterations"]))
    rows = read_windows(plots, np.asarray(conditions["along_grf"]), conditions["mass_kg"],
                        job["seed"], next(iter(dt.values())), sample_windows=tuple(plan["windows_iterations"]))
    return plots, rows


def record_completed_run(plan, job, path, receipt, result, wall_s):
    """Publish a native audit result before removing the transient area map."""
    plots, rows = audit(plan, job, path, receipt)
    record = {"status": "AUDITED", "wall_s": wall_s, "windows": rows,
              "force_files_sha256": {p.name: sha256(p) for p in (
                  plots / "force.json", plots / "force-history.jsonl", plots / "force-components.jsonl")}}
    projection = plots / "OrbiterProjectionArea.dat"
    if projection.is_file():
        # The scalar area remains in every force record. Retain the digest of
        # the optional ASCII map before removing it.
        record["projection_map_sha256"] = sha256(projection)
    temporary = result.with_suffix(".json.tmp")
    write_json(temporary, record)
    temporary.replace(result)
    projection.unlink(missing_ok=True)


def launch(root, levels, retry_errors, cases=(), replicates=()):
    plan = read_json(root / "burn-in-plan.json")
    check_hash(Path(plan["parent_plan"]), plan["parent_plan_sha256"])
    jobs = [job for job in plan["jobs"] if job["level"] in levels
            and (not cases or job["case"] in cases)
            and (not replicates or job["replicate"] in replicates)]
    if not jobs:
        raise ValueError("The launch selectors matched no jobs in the frozen plan")
    cores = physical_cpus()
    if len(cores) != RANKS:
        raise ValueError(f"Supply exactly six physical cores with taskset, got {cores}")
    verify_mpi_group(cores)
    for job in jobs:
        path, receipt, executable = checked_inputs(plan, job)
        result = path / "burn-in-result.json"
        claim = path / "launch.lock"
        point = path / job["case"]
        case = point / job["case"]
        if claim.exists() and retry_errors and result.is_file() and read_json(result)["status"] == "ERROR":
            archive = path / datetime.now(timezone.utc).strftime("attempt-%Y%m%dT%H%M%S%f")
            archive.mkdir()
            solver_status = case / "run.status"
            if solver_status.is_file() and solver_status.read_text().strip() == "0":
                # A reporting failure can be repaired without rerunning AMPS.
                # Preserve its error receipt and keep the original native run.
                shutil.copyfile(result, archive / result.name)
                record_completed_run(plan, job, path, receipt, result, read_json(result)["wall_s"])
                continue
            for artifact in (case, claim, result, path / "run-manifest.json"):
                if artifact.exists():
                    artifact.rename(archive / artifact.name)
        try:
            claim.touch(exist_ok=False)
        except FileExistsError:
            continue
        started = time.monotonic()
        try:
            link = point / "amps"
            if not link.is_symlink():
                link.symlink_to(executable)
            if link.resolve(strict=True) != executable.resolve(strict=True):
                raise ValueError(f"Wrong executable at {link}")
            case.mkdir()
            shutil.copyfile(MESH, case / MESH.name)
            command = mpi_prefix(RANKS, cores) + ["../amps", "-i", "../../flight.in", "-case", job["case"]]
            write_json(path / "run-manifest.json", {
                "command": command, "cpus": cores, "threads_per_rank": 1,
                "rank_seeds": job["rank_seeds"], "build": plan["builds"][job["level"]],
                "executable_sha256": receipt["executable_sha256"],
                "plan_sha256": sha256(root / "burn-in-plan.json"),
            })
            if run_case(point, job["case"], RANKS, cores, input_path="../../flight.in"):
                raise ValueError(f"Solver error at {case}")
            record_completed_run(plan, job, path, receipt, result, time.monotonic() - started)
        except (KeyError, OSError, ValueError) as error:
            write_json(result, {"status": "ERROR", "message": str(error), "wall_s": time.monotonic() - started})
            raise


def paired_difference(final, early):
    """Preserve within-seed covariance in a late-minus-early window contrast."""
    changes = np.asarray(final) - np.asarray(early)
    mean = float(changes.mean())
    se = float(changes.std(ddof=1) / math.sqrt(len(changes)))
    half_width = float(t.ppf(0.975, len(changes) - 1) * se)
    return {"difference_mean": mean, "paired_se": se,
            "t95_low": mean - half_width, "t95_high": mean + half_width,
            "two_se_screen": "PASS" if abs(mean) <= 2.0 * se else "FAIL"}


def average_late_windows(windows):
    """Pool equal exposure windows before estimating scatter across seeds."""
    exposure = windows[1:]
    # Conditional variance uses squared exposure fractions, provided for
    # comparison with the seed-based scatter. Only replicate statistics can
    # include the effect of correlations across these windows.
    return {"deceleration_um_s2": sum(r["deceleration_um_s2"] for r in exposure) / len(exposure),
            "hit_sigma_um_s2": math.hypot(*(r["hit_sigma_um_s2"] for r in exposure)) / len(exposure),
            "hits": sum(r["hits"] for r in exposure)}


def report(root, output, allow_incomplete):
    """Re-audit every completed run before describing the frozen contrasts."""
    plan_path = root / "burn-in-plan.json"
    plan = read_json(plan_path)
    if tuple(plan["windows_iterations"]) != SCHEDULE or plan["iterations_requested"] != REQUEST:
        raise ValueError("The legacy burn-in report requires the original four matched windows")
    check_hash(Path(plan["parent_plan"]), plan["parent_plan_sha256"])
    output.mkdir()
    states, windows, contrasts, summaries = [], [], [], []
    cells = defaultdict(list)
    for job in plan["jobs"]:
        path = REPO / job["directory"]
        case, level, replicate = (job[key] for key in ("case", "level", "replicate"))
        outcome = path / "burn-in-result.json"
        label = dict(case=case, level=level, replicate=replicate, seed=job["seed"])
        if not outcome.is_file():
            states.append(dict(label, status="RUNNING" if (path / "launch.lock").exists() else "PENDING"))
            continue
        result = read_json(outcome)
        if result["status"] != "AUDITED":
            states.append(dict(label, status="ERROR", error=result["message"]))
            continue
        try:
            path, receipt, _ = checked_inputs(plan, job)
            plots, rows = audit(plan, job, path, receipt)
            for name, digest in result["force_files_sha256"].items():
                check_hash(plots / name, digest)
            if rows != result["windows"]:
                raise ValueError(f"Reopened force windows disagree with {outcome}")
        except (KeyError, OSError, ValueError) as error:
            states.append(dict(label, status="ERROR", error=str(error)))
            continue
        states.append(dict(label, status="AUDITED", wall_s=result["wall_s"]))
        windows.extend(dict(row, **label, window_index=index) for index, row in enumerate(rows))
        cells[(case, level)].append(rows[FIRST_MATCHED_WINDOW:])

    final_cell = {}
    for (case, level), repeats in sorted(cells.items()):
        # Report individual windows for a partial study, but evaluate the
        # prespecified contrasts only once all eight seeds pass native audit.
        if len(repeats) != REPLICATES:
            continue
        for index, batch in enumerate(zip(*repeats)):
            cell = group_metrics(batch)
            summaries.append(dict(cell, case=case, level=level, window=index,
                                  single_run_precision="PASS" if cell["seed_rel_sd_pct"] <= PRECISION_PERCENT else "FAIL",
                                  mean_precision="PASS" if cell["seed_mean_rel_se_pct"] <= PRECISION_PERCENT else "FAIL"))
        pooled = group_metrics([average_late_windows(run) for run in repeats])
        if "pointwise_t95_goal_percent" in plan:
            pooled["pointwise95_precision"] = (
                "PASS" if pooled["seed_mean_rel_t95_halfwidth_pct"] <= PRECISION_PERCENT else "FAIL")
        summaries.append(dict(pooled, case=case, level=level, window="later-three-pooled",
                              single_run_precision="PASS" if pooled["seed_rel_sd_pct"] <= PRECISION_PERCENT else "FAIL",
                              mean_precision="PASS" if pooled["seed_mean_rel_se_pct"] <= PRECISION_PERCENT else "FAIL"))
        for index in range(1, len(repeats[0])):
            for quantity in ("deceleration_um_s2", "hits_per_move"):
                contrasts.append(dict(case=case, level=level, window=index, quantity=quantity,
                                      **paired_difference([r[index][quantity] for r in repeats],
                                                          [r[0][quantity] for r in repeats])))
        final_cell[(case, level)] = cell

    summary = Counter(row["status"] for row in states)
    write_csv(output / "runs.csv", states)
    write_csv(output / "windows.csv", windows)
    write_csv(output / "window-contrasts.csv", contrasts)
    write_csv(output / "cell-statistics.csv", summaries)
    fine = final_cell.get(("two-orbits-025", "500"))
    coarse = final_cell.get(("two-orbits-025", "31.25"))
    if fine and coarse:
        difference = fine["mean_deceleration_um_s2"] - coarse["mean_deceleration_um_s2"]
        # Count levels have disjoint seeds, so their estimated mean variances
        # add. The final-window contrast retains the earlier two-SE screen.
        se = math.hypot(fine["seed_mean_se_um_s2"], coarse["seed_mean_se_um_s2"])
        write_json(output / "refinement.json", {"case": "two-orbits-025",
                   "fine_N": 500, "coarse_N": 31.25,
                   "difference_deceleration_um_s2": difference, "combined_se_um_s2": se,
                   "two_se_screen": "PASS" if abs(difference) <= 2.0 * se else "FAIL"})
    write_json(output / "status.json", {"run_counts": dict(summary), "plan_sha256": sha256(plan_path),
               "complete_cells": len(final_cell), "qualified_primary_campaign": False})
    print(dict(summary), flush=True)
    return int(bool(summary["ERROR"] or (not allow_incomplete and summary["AUDITED"] != len(plan["jobs"]))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    setup = commands.add_parser("prepare")
    setup.add_argument("root", type=Path)
    setup.add_argument("parent", type=Path)
    setup.add_argument("builds", type=Path)
    setup.add_argument("--extend-n500", action="store_true",
                       help="prepare the three N500 cases that lack the long sample")
    run = commands.add_parser("launch")
    run.add_argument("root", type=Path)
    run.add_argument("--level", action="append", choices=("31.25", "500"), required=True)
    run.add_argument("--case", action="append", choices=CASES)
    run.add_argument("--replicate", action="append", type=int, choices=range(1, REPLICATES + 1))
    run.add_argument("--retry-errors", action="store_true")
    analysis = commands.add_parser("report")
    analysis.add_argument("root", type=Path)
    analysis.add_argument("output", type=Path)
    analysis.add_argument("--allow-incomplete", action="store_true")
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.root.resolve(), args.parent.resolve(), args.builds.resolve(), args.extend_n500)
    elif args.command == "launch":
        launch(args.root.resolve(), args.level, args.retry_errors, args.case, args.replicate)
    else:
        raise SystemExit(report(args.root.resolve(), args.output.resolve(), args.allow_incomplete))


if __name__ == "__main__":
    main()
