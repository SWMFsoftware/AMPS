#!/usr/bin/env python3
"""Generate OFF prefix charge anchors from the ordinary wind binary."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess

from run_wind_observer import ROOT, deck, digest, run, replace_setting


def record(path, contents):
    path.write_text(json.dumps(contents, indent=2, sort_keys=True, allow_nan=False) + "\n")


def observe(binary, directory, solver, seed, ranks, timeout, geometry='wind', thermal='warm', pushes=1):
    directory.mkdir()
    options = argparse.Namespace(solver=solver, seed=seed, geometry=geometry, steps=pushes, ranks=ranks, timeout=timeout)
    source = deck(options)
    # At zero injected temperature the paired species can initially
    # deposit identical charges. Use an actual cold OFF prefix. A warm
    # lower bound cannot constrain the signed cold continuity defect.
    if thermal == "cold":
        for species in ("electron", "ion"):
            source = replace_setting(source, species + "_temperature_k", "0")
    text = source.replace("#end lunar_wind", f"population_observer_steps = {pushes}\n#end lunar_wind")
    # Surface impacts contribute to the OFF continuity defect. A wind
    # tape cannot supply this denominator for a trajectory absorber.
    body = 'on' if geometry == 'sphere' else 'off'
    if ("particle_population = none" not in text.splitlines() or text == source
            or f"body = {body}" not in text.splitlines()
            or (body == 'on' and "particle_geometry = trajectory" not in text.splitlines())):
        raise ValueError("expected the controller-off template for the selected geometry")
    run(directory / "observer", binary, text, options)
    return directory


def replay(binary, directory, window=1):
    output = directory / "replay"
    command = [str(binary), str(directory / "observer"), str(output), str(window), "diagonal"]
    record(directory / "replay-command.json", command)
    with (directory / "replay.log").open("xb") as log:
        process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    status = {0: "PASS", 1: "FAIL", 77: "SKIPPED"}.get(process.returncode, "ERROR")
    receipt = dict(status=status, returncode=process.returncode)
    if status == "PASS":
        table = output / f"charge-cells-from-{window}.tsv"
        receipt.update(map=str(table), sha256=digest(table))
        (directory / "charge-map.sha256").write_text(f"{receipt['sha256']}  replay/{table.name}\n")
    record(directory / "replay-exit.json", receipt)
    return receipt


def collect(futures):
    successes, errors = {}, {}
    for future in as_completed(futures):
        case = futures[future]
        try:
            successes[case] = future.result()
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
            errors[case] = dict(status="ERROR", reason=str(error))
    return successes, errors


def campaign(args):
    binary = args.binary.resolve(strict=True)
    binary_hash = digest(binary)
    if args.binary_sha256 and binary_hash != args.binary_sha256:
        raise ValueError("ordinary wind executable hash differs from the requested build")
    out = args.out.resolve()
    out.mkdir(parents=True)
    source_revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    build = out / "charge-build"
    build_args = ["bash", str(ROOT / "test/particle_population/run_charge.sh"), str(build)]
    record(out / "run_manifest.json", dict(ordinary_binary=str(binary), ordinary_binary_sha256=binary_hash,
                                          ordinary_build_revision=args.binary_revision, source_revision=source_revision,
                                          replay_build_command=build_args, solvers=args.solvers, seeds=args.seeds,
                                          geometry=args.geometry, ranks=args.ranks, threads=1, thermal=args.thermal, push=args.pushes, observation_inputs=[]))
    outcomes = {}
    with (out / "charge-build.log").open("xb") as log, ThreadPoolExecutor(max_workers=args.jobs) as pool:
        compiler = subprocess.Popen(build_args, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
        inputs = {}
        for solver in args.solvers:
            for seed in args.seeds:
                case = f"{solver}-{seed}"
                pending = pool.submit(observe, binary, out / case, solver, seed, args.ranks, args.timeout,
                                      args.geometry, args.thermal, args.pushes)
                inputs[pending] = case
        observed, errors = collect(inputs)
        outcomes.update(errors)
        build_exit = compiler.wait()
        if build_exit == 0:
            replays = {pool.submit(replay, build / "charge_replay", path): case for case, path in observed.items()}
            completed, errors = collect(replays)
            outcomes.update(completed)
            outcomes.update(errors)
    statuses = {case["status"] for case in outcomes.values()}
    overall = next((status for status in ("ERROR", "FAIL", "SKIPPED") if status in statuses), "PASS")
    if build_exit:
        overall = "ERROR"
    receipt = dict(status=overall, replay_build_exit=build_exit, cases=outcomes)
    record(out / "result.json", receipt)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True, help="ordinary configured lunar wind executable")
    parser.add_argument("--out", type=Path, required=True, help="new campaign directory")
    parser.add_argument("--geometry", choices=('wind','sphere'), default='wind')
    parser.add_argument("--thermal", choices=("warm", "cold"), default="warm")
    parser.add_argument("--pushes", type=int, choices=(1, 2, 8, 50), default=1)
    parser.add_argument("--binary-sha256", help="require the archived executable checksum")
    parser.add_argument("--binary-revision", help="archived executable source revision")
    parser.add_argument("--seeds", type=int, nargs="+", default=list(range(8301, 8305)))
    parser.add_argument("--solvers", choices=("native", "nodal"), nargs="+", default=["native", "nodal"])
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--jobs", type=int, choices=(1, 2), default=2)
    parser.add_argument("--timeout", type=int, default=360, help="MPI job timeout in seconds")
    args = parser.parse_args()
    if (min(args.seeds) <= 0 or len(set(args.seeds)) != len(args.seeds) or len(set(args.solvers)) != len(args.solvers)
            or args.ranks <= 0 or args.timeout <= 0):
        parser.error("expected unique positive seeds and solvers, positive ranks and a positive timeout")
    try:
        result = campaign(args)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        result = dict(status="ERROR", reason=str(error))
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit({"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 3}[result["status"]])
