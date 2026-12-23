#!/usr/bin/env python3
"""Replay six V2 misses with equal-length late force windows and fresh seeds."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess

import numpy as np

import goce_drifting_slab as slab
from goce_slab_startup import RELATIVE_BOUND, transit_geometry


# Order the first wave to cover both laws, the fastest control, and the
# low-speed grazing control with the largest transit bound. The native V2
# result is retained and its six failed cases are frozen before preparing.
CASES = ("specular-s2-a00", "diffuse-s2-a85", "diffuse-s10-a00", "diffuse-s2-a00",
         "diffuse-s2-a45", "diffuse-s2-a75")
WINDOWS = (25, 50, 100, 200, 400, 800, 1000, 1000, 1000)
OUTPUTS = {"early_200": 3, "earlier_1000": 6, "late_1000_a": 7, "late_1000_b": 8}
RANKS_PER_JOB = 1
REPEATS = 3
FIRST_SEED = 1733200000


def bounds(origin, case, spec, moves):
    """Bound missing drag from incident velocities yet to reach the slab."""
    _, areas, _, tri = slab.read_slab()
    grid = origin / case / "PT/plots/VolumeMesh.dat"
    distance, dt = transit_geometry(grid, tri)
    cap = distance / (moves * dt)
    u = np.array(spec["velocity_m_s"])
    speed = float(np.linalg.norm(u))
    upper = {}
    for gas, mass in slab.MASS.items():
        std = math.sqrt(slab.KB * slab.GAS_K / mass)
        fmax = math.exp(-max(speed - cap, 0.0)**2 / (2 * std**2)) / (2 * math.pi * std**2)**1.5
        # The missing force magnitude is bounded by integrating the positive
        # normal flux over the ball of radius cap. For specular momentum the
        # hemisphere integral of 2 v_n^2 is 4 pi cap^5/15. For diffuse use
        # |v-v_out_mean| <= |v|+v_out_mean before integrating |v_n|.
        if spec["wall"] == "specular":
            integral = 4 * math.pi * cap**5 / 15
        else:
            recoil = math.sqrt(math.pi * slab.KB * slab.WALL_K / (2 * mass))
            integral = math.pi * (cap**5 / 5 + recoil * cap**4 / 4)
        upper[gas] = slab.DENSITY * mass * float(sum(areas)) * fmax * integral
    upper["total"] = sum(upper.values())
    relative = {s: upper[s] / float(np.array(spec["reference_force_N"][s]) @ u / speed)
                for s in ("O_NRLMSIS", "total")}
    return dict(backward_path_upper_m=distance, time_step_lower_s=dt, speed_cap_m_s=cap,
                moves=moves, relative_force_upper_bound=relative, native_grid_sha256=slab.digest(grid))


def prepare(origin, output, cpus):
    old = json.loads((origin / "plan.json").read_text())
    observed = json.loads((origin / "result-audited.json").read_text())
    if {k for k, v in observed["cases"].items() if v["status"] != "PASS"} != set(CASES):
        raise ValueError("Expected the six completed V2 misses and 18 passes")
    build = json.loads((origin / "build.json").read_text())
    exe = Path(build["executable"])
    if slab.digest(exe) != build["executable_sha256"]:
        raise ValueError("Original corrected executable failed SHA-256 verification")
    # Sampling occurs before motion. The first slot precedes all moves.
    start_moves = {k: sum(WINDOWS[:i]) - 1 for k, i in OUTPUTS.items()}
    if start_moves != dict(early_200=174, earlier_1000=1574, late_1000_a=2574, late_1000_b=3574):
        raise ValueError("Unexpected force window start indices")
    limits = {c: {k: bounds(origin, c, old["cases"][c], start_moves[k])
                  for k in ("earlier_1000", "late_1000_a", "late_1000_b")} for c in CASES}
    if any(max(v["late_1000_a"]["relative_force_upper_bound"].values()) >= RELATIVE_BOUND for v in limits.values()):
        raise ValueError("The preplanned common late burn-in exceeds the startup deficit design goal")
    output.mkdir(parents=True)
    shutil.copyfile(origin / "build.json", output / "build.json")
    jobs = {}
    for replicate in range(1, REPEATS + 1):
        for case in CASES:
            name = f"{case}-r{replicate}"
            old_case = old["cases"][case]
            work = output / name
            work.mkdir()
            seed = FIRST_SEED + 100 * len(jobs)
            cpu = cpus[len(jobs) % len(cpus)]
            # Execute() finishes only at the first output with move index
            # greater than the request. Sum-2 stops at the planned last slot.
            deck = slab.make_deck(name, seed, old_case["velocity_m_s"], old_case["wall"])
            deck = deck.replace(f"iterations = {sum(slab.WINDOWS) - 2}", f"iterations = {sum(WINDOWS) - 2}")
            (work / "slab.in").write_text(deck)
            shutil.copyfile(origin / case / "goce.bdf", work / "goce.bdf")
            if slab.digest(work / "goce.bdf") != old["mesh_sha256"]:
                raise ValueError(f"Changed specimen geometry in case {case}")
            pin = ["taskset", "--cpu-list", str(cpu)]
            cmd = pin + ["mpiexec", "-n", str(RANKS_PER_JOB), "--bind-to", "none"] + pin + [str(exe), "-i", "slab.in", "-case", name]
            jobs[name] = dict(old_case, case=case, seed=seed, replicate=replicate, cpu=cpu, command=cmd,
                              input_sha256=slab.digest(work / "slab.in"))
    plan = dict(ranks=RANKS_PER_JOB, cpus=cpus, windows=WINDOWS, outputs=OUTPUTS, start_moves=start_moves,
                requested_iterations=sum(WINDOWS) - 2, cases=jobs, transit_limits=limits,
                relative_force_design_goal=RELATIVE_BOUND, original_plan=str(origin / "plan.json"),
                original_plan_sha256=slab.digest(origin / "plan.json"),
                original_results_sha256=slab.digest(origin / "result-audited.json"), mesh_sha256=old["mesh_sha256"],
                executable_sha256=build["executable_sha256"], driver_sha256=slab.digest(Path(__file__)),
                slab_sha256=slab.digest(Path(slab.__file__)),
                component_sigma_limit=old["component_sigma_limit"], drag_sigma_limit=old["drag_sigma_limit"])
    slab.write_json(output / "plan.json", plan)


def read_windows(work, name, spec, plan):
    """Read the frozen samples with the original component and drag criteria."""
    history = [json.loads(line) for line in (work / "PT/plots/force-history.jsonl").read_text().splitlines()]
    if ([row["sample_length_iterations"] for row in history] != plan["windows"]
            or [row["output_number"] for row in history] != list(range(len(plan["windows"])))):
        raise ValueError("Incomplete or incorrectly indexed native force history")
    return {key: slab.audit(work, name, spec, dict(plan, windows=plan["windows"][:idx + 1]))
            for key, idx in plan["outputs"].items()}


def stop_threshold_receipt(work, plan):
    """Inspect the native input echo before judging results."""
    line = next((s for s in (work / "run.log").read_text().splitlines() if s.startswith("iterations=")), "")
    if line != f"iterations={plan['requested_iterations']}":
        raise ValueError("Native run did not echo the frozen iteration threshold")
    return line


def begin(output):
    plan = json.loads((output / "plan.json").read_text())
    build = json.loads((output / "build.json").read_text())
    if (plan["driver_sha256"] != slab.digest(Path(__file__)) or plan["slab_sha256"] != slab.digest(Path(slab.__file__))
            or plan["executable_sha256"] != slab.digest(Path(build["executable"]))):
        raise ValueError("Changes detected after plan freeze")

    def lane(cpu):
        # Serialize each lane explicitly. Concurrent workers cannot start two
        # jobs pinned to the same core even when individual runtimes differ.
        for name, spec in plan["cases"].items():
            if spec["cpu"] != cpu:
                continue
            work = output / name
            try:
                if (slab.digest(work / "slab.in") != spec["input_sha256"]
                        or slab.digest(work / "goce.bdf") != plan["mesh_sha256"]):
                    raise ValueError("Frozen deck or geometry changed")
                with (work / "run.log").open("x") as log:
                    code = subprocess.run(spec["command"], cwd=work, stdout=log, stderr=subprocess.STDOUT,
                                          env=dict(os.environ, OMP_NUM_THREADS="1")).returncode
                (work / "run.status").write_text(f"{code}\n")
                if code:
                    raise ValueError(f"Native launcher exited {code}")
                echo = stop_threshold_receipt(work, plan)
                windows = read_windows(work, name, spec, plan)
                row = dict(status="RECORDED", iteration_echo=echo, case=spec["case"], replicate=spec["replicate"], windows=windows)
            except (OSError, ValueError, KeyError, IndexError, StopIteration) as exc:
                row = dict(status="ERROR", reason=str(exc))
            slab.write_json(work / "result.json", row)
            print(f"{name} {row['status']}", flush=True)

    with ThreadPoolExecutor(max_workers=len(plan["cpus"])) as workers:
        list(workers.map(lane, plan["cpus"]))
    report(output)


def summarize(values):
    n = len(values)
    return dict(n=n, mean_N=statistics.mean(values) if n else None,
                between_seed_se_N=statistics.stdev(values) / math.sqrt(n) if n > 1 else None)


def report(output):
    plan = json.loads((output / "plan.json").read_text())
    records = {}
    for name in plan["cases"]:
        work = output / name
        result = work / "result.json"
        records[name] = json.loads(result.read_text()) if result.exists() else dict(status="RUNNING" if (work / "run.log").exists() else "QUEUED")
    inference = {}
    for case in CASES:
        subset = [run["windows"] for run in records.values() if run["status"] == "RECORDED" and run["case"] == case]
        inference[case] = {}
        for gas in ("total", "O_NRLMSIS"):
            contrasts = {"late_a_minus_early_200": [], "late_a_minus_earlier_equal_1000": [], "late_b_minus_late_a_equal_1000": [],
                         "late_a_residual": [], "late_b_residual": [], "pooled_late_residual": []}
            for windows in subset:
                early, earlier, a, b = [windows[key]["species"][gas] for key in OUTPUTS]
                ref = a["drag_reference_N"]
                contrasts["late_a_minus_early_200"].append(a["drag_N"] - early["drag_N"])
                contrasts["late_a_minus_earlier_equal_1000"].append(a["drag_N"] - earlier["drag_N"])
                contrasts["late_b_minus_late_a_equal_1000"].append(b["drag_N"] - a["drag_N"])
                # Pool the disjoint late windows with equal duration. Keep
                # the actual between-seed precision of each estimate separate
                # from the native conditional uncertainty in each window.
                contrasts["late_a_residual"].append(a["drag_N"] - ref)
                contrasts["late_b_residual"].append(b["drag_N"] - ref)
                contrasts["pooled_late_residual"].append((a["drag_N"] + b["drag_N"]) / 2 - ref)
            inference[case][gas] = {key: summarize(values) for key, values in contrasts.items()}
    counts = {s: sum(v["status"] == s for v in records.values()) for s in ("RECORDED", "ERROR", "RUNNING", "QUEUED")}
    print(counts, flush=True)
    slab.write_json(output / "report.json", dict(counts=counts, runs=records, contrasts=inference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    groups = parser.add_subparsers(dest="action", required=True)
    pre = groups.add_parser("plan")
    pre.add_argument("original", type=Path)
    pre.add_argument("output", type=Path)
    pre.add_argument("--cpus", type=int, nargs="+", default=[12, 13, 14, 15])
    for mode in ("run", "report"):
        groups.add_parser(mode).add_argument("output", type=Path)
    args = parser.parse_args()
    if args.action == "plan":
        if len(args.cpus) != len(set(args.cpus)) or not set(args.cpus).issubset(os.sched_getaffinity(0)):
            parser.error("CPU lanes must be distinct and available")
        prepare(args.original.resolve(), args.output.resolve(), args.cpus)
    elif args.action == "run":
        begin(args.output.resolve())
    else:
        report(args.output.resolve())
