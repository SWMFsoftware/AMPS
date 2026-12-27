#!/usr/bin/env python3
"""Linked admission controls and post-impulse clock test for the C16 wind.

Launch deliberately invalid inputs against the same executable as the
three-push controls. Rejecting a disabled experiment or unsupported method
must happen before any merge or field step. A random MPI or parser error
cannot count as evidence for a specific guard.
"""
import argparse
import collections
import csv
import json
import os
from pathlib import Path
import subprocess
import time

from phase5_cases import case, digest, replace_setting, ROOT, THREAD_ENV, save
from phase5_response import score

SEED = 8301
RANKS = 4
PUSHES = 3


def inputs(solver):
    # Three pushes are necessary. The first commits a nonempty impulse,
    # the next two each take a fresh read-only census without claiming
    # an additional generation of the owner transaction controller.
    common = case(solver, "impulse", "warm", SEED, PUSHES)
    common = replace_setting(common, "sample_every", "1")
    yield "impulse", common, None
    yield ("ordinary-adaptive", common.split("#begin population_experiment:")[0],
           "ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER")
    yield ("body-on", replace_setting(common, "body", "on"),
           "population_experiment requires MPI-only body-free C16")
    # The uniform arm is only a coordinate control. It must not open a
    # second route to an adaptive policy or accept the wrong mesh.
    for label, original, mode, reason in (
        ("u32-active", common, "uniform-control", "ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER"),
        ("u32-mixed", case(solver,"baseline","warm",SEED,PUSHES), "uniform-control",
         "population_experiment requires MPI-only body-free C16"),
        ("u32-as-mixed", case(solver,"uniform-control","warm",SEED,PUSHES), "baseline",
         "population_experiment requires MPI-only body-free C16"),
        ("unsupported", common, "all", "unknown population_experiment mode")):
        # Another block uses a key called mode for OpenMP. Restrict the
        # replacement to this experiment's own block.
        head, tail = original.split("#begin population_experiment: ecsim")
        yield label, head+"#begin population_experiment: ecsim"+replace_setting(tail,"mode",mode), reason
    yield ("recorder-on", common.replace("#end lunar_wind","population_observer_steps = 1\n#end lunar_wind"),
           "population_experiment requires MPI-only body-free C16")
    for name, key, value in (("electron", "population_species", "electrons"),
                             ("all-cells", "population_scope", "all"),
                             ("fast", "merge_method", "fast"),
                             ("scalar", "merge_method", "charge")):
        yield name, replace_setting(common, key, value), "ECSIM_WIND_EXPERIMENT_UNSUPPORTED_POLICY"


def linked(binary, path, text, solver, expected):
    path.mkdir()
    (path / "run.in").write_text(text)
    command = ["mpiexec", "-n", str(RANKS), str(binary), "-i", "run.in"]
    record = dict(command=command, ranks=RANKS, threads=1, environment=THREAD_ENV,
                  seed=SEED, solver=solver, steps=PUSHES, thermal="warm", geometry="wind",
                  executable_sha256=digest(binary), input_sha256=digest(path / "run.in"),
                  expected_refusal=expected, launcher_sha256=digest(Path(__file__)),
                  observation_inputs=[], start_unix_s=time.time(),
                  source_revision=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                          cwd=ROOT, text=True).strip())
    save(path / "run_manifest.json", record)
    tic = time.monotonic()
    with (path / "stdout.log").open("xb") as log:
        proc = subprocess.run(command, env={**os.environ, **THREAD_ENV}, cwd=path,
                              stdout=log, stderr=subprocess.STDOUT,
                              stdin=subprocess.DEVNULL, timeout=120)
    save(path / "exit.json", dict(returncode=proc.returncode, mpi_processes=RANKS,
                                 elapsed_s=time.monotonic()-tic))
    if expected:
        log = (path / "stdout.log").read_text(errors="replace")
        if proc.returncode == 0 or (path / "population_wind_v1.tsv").exists() or \
                "WIND_NODAL_SOLVE " in log or "WIND_NATIVE_AMR_SOLVE " in log:
            raise ArithmeticError("unsupported settings entered solver or exited successfully")
        if expected not in log:
            raise ValueError("MPI rejected case without the expected guard")
        return dict(status="PASS", expected_refusal=expected)
    result = score(path)
    # Activity is conditional in general. The deterministic warm treatment
    # used here must actually reach its stop condition at the first push.
    if result["edit_pushes"] != [1] or result["prepared_edit_pushes"] != [1]:
        raise ArithmeticError("the first accepted impulse did not reach the next solve exactly once")
    with (path / "population_wind_v1.tsv").open() as stream:
        switches = [int(row["enabled"]) for row in csv.DictReader(stream, delimiter="\t")]
    if switches != [1, 0, 0]:
        raise ArithmeticError("incorrect impulse duration")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    root = args.directory.resolve()
    root.mkdir(parents=True, exist_ok=False)
    results = {}
    for solver in ("native", "nodal"):
        for label, text, expected in inputs(solver):
            key = solver + "-" + label
            path = root / key
            try:
                result = linked(args.binary.resolve(), path, text, solver, expected)
            except ArithmeticError as error:
                result = dict(status="FAIL", reason=str(error))
            except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error,
                    subprocess.SubprocessError) as error:
                result = dict(status="ERROR", reason=str(error))
            results[key] = result
            print(key, result["status"], result.get("reason", ""), flush=True)
            save(path / "result.json", result)
    counts = collections.Counter(v["status"] for v in results.values())
    save(root / "result.json", dict(counts=counts, results=results))
    print(json.dumps(counts))
    return 2 if counts["ERROR"] else 1 if counts["FAIL"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
