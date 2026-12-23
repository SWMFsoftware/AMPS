#!/usr/bin/env python3
"""Repeat the four archived mixed-gas V4 misses with disjoint new seeds.

The original panel force, geometry, executable, case name and physical
sample schedule remain fixed. Report the original test and the new native
gates separately. Between-seed intervals describe the four selected states.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import mean, stdev

from scipy.stats import t

import goce_drifting_slab as slab
from goce_slab_advanced import do_run


STATES = ("dria-s5-a00-o", "dria-s5-a45-o", "cll-s5-a00-o", "cll-s5-a75-o")
SCORED = ("O_NRLMSIS", "total")
REPLICATES = 8
BASE_SEED = 1747640000


def read_json(path):
    return json.loads(path.read_text())


def verified(path, digest):
    if slab.digest(path) != digest:
        raise ValueError(f"Digest mismatch for {path}")


def prepare(original, output, cpus):
    if not cpus or len(set(cpus)) != len(cpus) or not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("Supply distinct allowed CPUs")
    source_plan = original / "plan.json"
    frozen = read_json(source_plan)
    executable = Path(frozen["executable"])
    verified(executable, frozen["executable_sha256"])
    if frozen["ranks"] != 1:
        raise ValueError("The archived mixed-gas cases require one rank")
    missed = [name for name, spec in frozen["cases"].items()
              if spec["v4"] and read_json(original / name / "result.json")["status"] == "FAIL"]
    if set(missed) != set(STATES):
        raise ValueError("The archived set of V4 misses differs from the planned repeat")
    old_seeds = {case["seed"] for case in frozen["cases"].values()}
    plan = {key: frozen[key] for key in ("executable", "executable_sha256", "ranks",
                                        "mesh_sha256", "component_sigma_limit", "drag_sigma_limit")}
    plan.update(original=str(original), original_plan_sha256=slab.digest(source_plan),
                runner_sha256=slab.digest(Path(__file__)),
                native_driver_sha256=slab.digest(Path(__file__).with_name("goce_slab_advanced.py")),
                cpus=cpus, trials=[], historic={})
    output.mkdir(parents=True)
    for index, name in enumerate(STATES):
        prior = frozen["cases"][name]
        source = original / name
        verified(source / "slab.in", prior["input_sha256"])
        verified(source / "goce.bdf", plan["mesh_sha256"])
        plan["historic"][name] = slab.digest(source / "result.json")
        deck = (source / "slab.in").read_text()
        needle = rf"(?m)^(\s*seed\s*=\s*){prior['seed']}\s*$"
        for replicate in range(1, REPLICATES + 1):
            seed = BASE_SEED + 10*(index*REPLICATES + replicate)
            if seed in old_seeds:
                raise ValueError("Repeat seed overlaps the original plan")
            new_deck, replacements = re.subn(needle, lambda m: m[1] + str(seed), deck)
            if replacements != 1:
                raise ValueError("Expected one archived seed field")
            work = output / f"replicate-{replicate:02}" / name
            work.mkdir(parents=True)
            (work / "slab.in").write_text(new_deck)
            shutil.copyfile(source / "goce.bdf", work / "goce.bdf")
            cpu = cpus[(replicate - 1 + index) % len(cpus)]
            pin = ["taskset", "--cpu-list", str(cpu)]
            spec = dict(prior, seed=seed, cpu=cpu, input_sha256=slab.digest(work / "slab.in"),
                        command=pin + ["mpiexec", "-n", "1", "--bind-to", "none"] + pin +
                        [str(executable), "-i", "slab.in", "-case", name])
            plan["trials"].append(dict(name=name, replicate=replicate, path=str(work.relative_to(output)),
                                      spec=spec))
    slab.write_json(output / "plan.json", plan)


def run(output):
    plan = read_json(output / "plan.json")
    verified(Path(plan["executable"]), plan["executable_sha256"])
    verified(Path(__file__), plan["runner_sha256"])
    verified(Path(__file__).with_name("goce_slab_advanced.py"), plan["native_driver_sha256"])

    def lane(cpu):
        for trial in plan["trials"]:
            if trial["spec"]["cpu"] != cpu:
                continue
            work = output / trial["path"]
            # Keep existing native evidence intact on resume. An exclusive
            # claim prevents two launchers from writing the same case.
            if (work / "result.json").exists() or (work / "run.log").exists():
                continue
            try:
                (work / "launch.lock").touch(exist_ok=False)
            except FileExistsError:
                continue
            try:
                record = do_run(work.parent, trial["name"], trial["spec"], plan)
            except (OSError, ValueError, KeyError, IndexError, StopIteration) as error:
                record = dict(status="ERROR", reason=str(error))
            slab.write_json(work / "result.json", record)
            print(trial["path"], record["status"], flush=True)

    with ThreadPoolExecutor(max_workers=len(plan["cpus"])) as pool:
        list(pool.map(lane, plan["cpus"]))
    return report(output)


def report(output):
    plan = read_json(output / "plan.json")
    counts = dict.fromkeys(("PASS", "FAIL", "ERROR", "PENDING"), 0)
    states = {}
    for name in STATES:
        historical = Path(plan["original"]) / name / "result.json"
        verified(historical, plan["historic"][name])
        original = read_json(historical)
        usable = []
        for trial in (row for row in plan["trials"] if row["name"] == name):
            path = output / trial["path"] / "result.json"
            result = read_json(path) if path.exists() else {"status": "PENDING"}
            counts[result["status"]] += 1
            if result["status"] in ("PASS", "FAIL"):
                usable.append(result)
        stats = {}
        if len(usable) == REPLICATES:
            for species in SCORED:
                rows = [row["species"][species] for row in usable]
                ref = original["species"][species]["drag_reference_N"]
                if any(row["drag_reference_N"] != ref for row in rows):
                    raise ValueError(f"{name} has inconsistent reference drag for {species}")
                offsets = [100*(row["drag_N"] - ref)/ref for row in rows]
                offset = mean(offsets)
                half_width = t.ppf(0.975, REPLICATES - 1)*stdev(offsets)/math.sqrt(REPLICATES)
                stats[species] = dict(mean_relative_residual_pct=offset,
                                      pointwise_95_interval_pct=[offset-half_width, offset+half_width],
                                      native_drag_z=[row["drag_residual_sigma"] for row in rows])
        states[name] = dict(historical_status=original["status"], completed=len(usable),
                            repeat_native_statuses=[row["status"] for row in usable], diagnostics=stats)
    slab.write_json(output / "report.json", dict(plan_sha256=slab.digest(output / "plan.json"),
                    counts=counts, states=states))
    print(counts, flush=True)
    return int(bool(counts["ERROR"] or counts["PENDING"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    plan_cli = actions.add_parser("plan")
    plan_cli.add_argument("original", type=Path)
    plan_cli.add_argument("output", type=Path)
    plan_cli.add_argument("--cpus", nargs="+", type=int, required=True)
    for action in ("run", "report"):
        actions.add_parser(action).add_argument("output", type=Path)
    args = parser.parse_args()
    if args.action == "plan":
        prepare(args.original.resolve(strict=True), args.output.resolve(), args.cpus)
    else:
        raise SystemExit((run if args.action == "run" else report)(args.output.resolve(strict=True)))
