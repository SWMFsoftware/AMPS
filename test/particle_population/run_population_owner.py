#!/usr/bin/env python3
"""Run the isolated, live-list owner fixture. Both binaries use the bounded
gc-coupled-amr-norm deck with RequestedParticleBufferLength=17. Configure
one with -openmp=off and the other with -openmp=on. A missing optional
hybrid build leaves those four checks explicitly SKIPPED.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


def run(output, executable, variant, ranks, workers):
    case = output / f"{variant}-r{ranks}-t{workers}"
    (case / "PT" / "plots").mkdir(parents=True)
    result = dict(variant=variant, ranks=ranks, workers=workers, seed=8054)
    if executable is None:
        return dict(result, status="SKIPPED", reason="hybrid executable unavailable")
    command = [os.environ.get("MPIEXEC", "mpiexec"), "-n", str(ranks),
               str(executable), "--population-owner"]
    layout = {"OMP_NUM_THREADS": str(workers), "OMP_DYNAMIC": "false", "OMP_MAX_ACTIVE_LEVELS": "1"}
    result.update(command=command, environment=layout)
    try:
        result["executable_sha256"] = hashlib.sha256(executable.read_bytes()).hexdigest()
        with (case / "run.log").open("xb") as log:
            process = subprocess.run(command, cwd=case, stdout=log, stderr=subprocess.STDOUT,
                                     timeout=120, env={**os.environ, **layout}, check=False)
    except (OSError, subprocess.TimeoutExpired) as error:
        return dict(result, status="ERROR", reason=str(error))
    result["exit_status"] = process.returncode
    log = (case / "run.log").read_text(errors="replace")
    if process.returncode:
        # The fixture prints the first failed assertion. Missing deployment,
        # launcher and solver initialization failures are infrastructure errors.
        status = "FAIL" if "unexpected owner decision" in log else "ERROR"
        return dict(result, status=status, reason="see run.log")
    if variant == "hybrid":
        configured = re.findall(r"BOUNDED_OPENMP rank=(\d+) world=(\d+) workers=(\d+) mode=hybrid", log)
        expected_layout = [(rank, ranks, workers) for rank in range(ranks)]
        if sorted(tuple(map(int, row)) for row in configured) != expected_layout:
            return dict(result, status="ERROR", reason="missing or invalid bounded hybrid configuration")
    receipt = re.findall(r"^POPULATION_OWNER_PASS (.+)$", log, re.MULTILINE)
    if len(receipt) != 1:
        return dict(result, status="ERROR", reason="missing or duplicate owner receipt")
    try:
        payload = dict(item.split("=") for item in receipt[0].split())
        owners = tuple(map(int, payload.pop("owners").split(",")))
        metrics = {key: int(value) for key, value in payload.items()}
    except (ValueError, KeyError) as error:
        return dict(result, status="ERROR", reason=f"invalid receipt: {error}")
    result.update(metrics=metrics, owners=owners)
    expected = dict(ranks=ranks, workers=workers, checks=28, capacity=17,
                    cells=960, added=2, removed=2, arrivals=2, active_weight=5)
    if (metrics != expected or len(owners) != 2 or len(set(owners)) != min(ranks, 2)
            or not all(0 <= rank < ranks for rank in owners)):
        return dict(result, status="FAIL", reason="unexpected layout or numerical receipt")
    return dict(result, status="PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mpi", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--hybrid", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True)
    results = []
    for name, exe, workers in (("mpi", args.mpi, 1), ("hybrid", args.hybrid, 1),
                               ("hybrid", args.hybrid, 2)):
        for ranks in (1, 4):
            result = run(output, exe.resolve() if exe is not None else None, name, ranks, workers)
            results.append(result)
            print(name, ranks, workers, result["status"], result.get("reason", ""), flush=True)
    counts = {key: sum(r["status"] == key for r in results)
              for key in ("PASS", "FAIL", "ERROR", "SKIPPED")}
    data = dict(scope="isolated AMPS body-free owner lists", counts=counts, results=results)
    (output / "result.json").write_text(json.dumps(data, indent=2) + "\n")
    return int(bool(counts["FAIL"] or counts["ERROR"]))


if __name__ == "__main__":
    raise SystemExit(main())
