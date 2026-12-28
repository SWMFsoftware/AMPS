#!/usr/bin/env python3
"""Obtain a lower bound on the peak OFF charge prefix from one late push."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess

from phase5_anchors import collect, record, replay
from run_wind_observer import ROOT, deck, digest, replace_setting, run


def window_files(directory, start, ranks):
    expected = set()
    for rank in range(ranks):
        path = directory / f"population_window_v1-r{rank}.tsv"
        with path.open(newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        labels = dict(rank=str(rank), physical_start_state=str(start), physical_final_push=str(start + 1))
        if rows != [labels]:
            raise ValueError(f"{path} does not identify the requested physical push")
        for state in (0, 1):
            for kind, suffix in (("particles", "bin"), ("ids", "bin"), ("cells", "tsv")):
                expected.add(f"population_{kind}_v1-r{rank}-s{state}.{suffix}")
    snapshots = {path.name for path in directory.glob("population_*_v1-r*-s*")}
    if snapshots != expected:
        raise ValueError(f"{directory} does not contain exactly the two requested rebased snapshots on each rank")
    return sum(path.stat().st_size for path in directory.glob("population_*"))


def defect_map(path, offset):
    """Read only the independently measured OFF defect from a replay map."""
    keys = ("D_C", "D_master", "D_abs_C", "D_lo_C", "D_hi_C")
    result = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = tuple(row[name] for name in ("trial", "leaf", "channel"))
            if key in result or int(row["D_step"]) != offset + 1:
                raise ValueError(f"stale or duplicate OFF defect key {key} in {path}")
            result[key] = tuple(row[name] for name in keys)
    if not result:
        raise ValueError(f"missing OFF defects in {path}")
    return result


def anchor(args, out, solver, seed):
    start = args.start_state
    case = out / f"{solver}-{seed}"
    case.mkdir()
    opt = argparse.Namespace(solver=solver, seed=seed, geometry=args.geometry, steps=start + 1,
                             ranks=args.ranks, timeout=args.timeout)
    # Sample only the ordinary cadence and endpoint. The checksummed tape
    # has two snapshots independent of the length of the OFF prefix.
    config = replace_setting(deck(opt), "sample_every", "100")
    if ("particle_population = none" not in config.splitlines()
            or (args.geometry == 'sphere' and 'particle_geometry = trajectory' not in config.splitlines())):
        raise ValueError("late anchors require the ordinary controller-off wind template")
    observe = config.replace("#end lunar_wind", f"population_observer_steps = {start + 1}\n#end lunar_wind")
    scoped = observe.replace("#end lunar_wind", f"population_observer_start_state = {start}\n#end lunar_wind")
    observer = case / "observer"
    trace = run(observer, args.binary, scoped, opt)
    tape_bytes = window_files(observer, start, args.ranks)
    result = replay(args.replay, case)
    result.update(physical_start_state=start, physical_final_push=start + 1, tape_bytes=tape_bytes)
    if result["status"] != "PASS" or args.verify_ordinary is None:
        return result

    # Prove the omitted prefix ran on the ordinary mover, inlet and solve.
    # Select the same physical first-window push in a full development tape.
    verification = case / "verification"
    verification.mkdir()
    ordinary = run(verification / "ordinary", args.verify_ordinary, config, opt)
    full = run(verification / "observer", args.binary, observe, opt)
    if trace != ordinary or trace != full:
        return dict(result, status="FAIL", reason="ordinary solver, RNG or sampled output differs")
    full_replay = replay(args.replay, verification, start + 1)
    if full_replay["status"] != "PASS":
        return dict(result, status=full_replay["status"], reason="full tape reference replay unavailable")
    late_map = defect_map(Path(result["map"]), 0)
    full_map = defect_map(Path(full_replay["map"]), start)
    if late_map != full_map:
        return dict(result, status="FAIL", reason="single-push OFF defect differs from full tape reference")
    record(verification / "parity.json", dict(status="PASS", compared_map_rows=len(late_map),
                                               ordinary_outputs=len(trace[0]), physical_trace_rows=len(trace[1])))
    return dict(result, ordinary_parity="PASS", defect_map_parity="PASS", compared_map_rows=len(late_map))


def campaign(args):
    args.binary = args.binary.resolve(strict=True)
    args.replay = args.replay.resolve(strict=True)
    if args.verify_ordinary:
        args.verify_ordinary = args.verify_ordinary.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir(parents=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    executables = {str(path): digest(path) for path in (args.binary, args.replay, args.verify_ordinary) if path}
    record(out / "run_manifest.json", dict(executable_sha256=executables, source_revision=revision,
                                           solvers=args.solvers, seeds=args.seeds, ranks=args.ranks, threads=1,
                                           geometry=args.geometry, physical_start_state=args.start_state,
                                           physical_final_push=args.start_state + 1, observation_inputs=[]))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(anchor, args, out, solver, seed): f"{solver}-{seed}"
                   for solver in args.solvers for seed in args.seeds}
        completed, errors = collect(futures)
    results = dict(completed, **errors)
    statuses = {value["status"] for value in results.values()}
    status = next((key for key in ("ERROR", "FAIL", "SKIPPED") if key in statuses), "PASS")
    result = dict(status=status, cases=results)
    record(out / "result.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path, help="wind executable with the rebased observer")
    parser.add_argument("--replay", required=True, type=Path, help="charge_replay from run_charge.sh")
    parser.add_argument("--out", required=True, type=Path, help="new campaign directory")
    parser.add_argument("--geometry", choices=('wind','sphere'), default='wind')
    parser.add_argument("--start-state", required=True, type=int, help="physical state before the scored OFF push")
    parser.add_argument("--seeds", type=int, nargs="+", default=list(range(8301, 8305)))
    parser.add_argument("--solvers", choices=("native", "nodal"), nargs="+", default=["native", "nodal"])
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--jobs", type=int, choices=(1, 2), default=2)
    parser.add_argument("--timeout", type=int, default=14400, help="MPI job timeout in seconds")
    parser.add_argument("--verify-ordinary", type=Path,
                        help="compare against an ordinary executable and a full tape in a short test")
    args = parser.parse_args()
    if (min(args.seeds) <= 0 or len(set(args.seeds)) != len(args.seeds) or len(set(args.solvers)) != len(args.solvers)
            or min(args.start_state, args.ranks, args.timeout) <= 0):
        parser.error("expected a positive starting state, ranks, timeout, and unique positive seeds and solvers")
    try:
        result = campaign(args)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        result = dict(status="ERROR", reason=str(error))
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit({"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 3}[result["status"]])
