#!/usr/bin/env python3
"""Linked admission controls and post-impulse clock test for the C16 wind.

Launch deliberately invalid inputs against the same executable as the
three-push controls. Rejecting a disabled experiment or unsupported method
must happen before any merge or field step. A random MPI or parser error
cannot count as evidence for a specific guard.

Use --sphere to exercise the separate trajectory-absorber admission.
The default still runs the body-free tests with their original decks.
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


def sphere_inputs(solver, common):
    """Check both explicit opt-ins, the model envelope and conflicts.

    Each bad deck varies one condition of an otherwise accepted card.
    Some defaults agree with the benchmark but the experiment requires
    the user to declare both the body and the trajectory contact model.
    """
    guard = "population_experiment requires MPI-only trajectory sphere C16"
    material = "bounded wind sphere requires absorb with relative_permittivity = 1"
    baseline = case(solver, "baseline", "warm", SEED, PUSHES, sphere=True)
    baseline = replace_setting(baseline, "sample_every", "1")
    active = common.replace("mode = sphere-impulse", "mode = sphere-continuous")
    yield "baseline", baseline, None
    yield "continuous", active, None
    for label, key, value in (("body-off", "body", "off"),
                              ("endpoint", "particle_geometry", "endpoint"),
                              ("radius", "radius_km", "1700"),
                              ("mesh", "base_cells", "32"),
                              ("reservoir", "reservoir_faces", "x-max"),
                              ("pinned", "field_boundary", "pinned")):
        yield label, replace_setting(common, key, value), guard
    yield "implicit-body", common.replace("body = on\n", ""), guard
    yield "implicit-geometry", common.replace("particle_geometry = trajectory\n", ""), guard
    before, after = common.split("#begin material: sphere")
    yield "missing-material", before + after.split("#end material")[1], guard
    yield "hybrid", common.replace("mode = reference", "mode = hybrid"), guard
    yield "other-material", replace_setting(common, "relative_permittivity", "2"), material
    yield "reflect", replace_setting(common, "particle_boundary", "reflect"), material
    if solver == "native":
        yield "laboratory", replace_setting(common, "current", "laboratory"), guard
        yield "shadow", replace_setting(common, "compare_reference", "on"), guard
    yield "recorder", common.replace("#end lunar_wind",
        "population_observer_start_state = 1\npopulation_observer_steps = 2\n#end lunar_wind"), guard
    yield ("relocation", common + "\n#begin gauss_relocation: ecsim\nmethod = on\n#end gauss_relocation\n",
           "stock bounded wind requires gauss_relocation method = off")
    yield ("ordinary-mode", active.replace("sphere-continuous", "continuous"),
           "population_experiment requires MPI-only body-free C16")
    yield ("sphere-uniform", baseline.replace("sphere-baseline", "sphere-uniform-control"),
           "unknown population_experiment mode")
    yield ("baseline-adaptive", common.replace("sphere-impulse", "sphere-baseline"),
           "ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER")
    yield ("continuous-none", baseline.replace("sphere-baseline", "sphere-continuous"),
           "bounded wind: inconsistent method, conservative transport or population mode")


def inputs(solver, sphere=False):
    # Three pushes are necessary. The first commits a nonempty impulse,
    # the next two each take a fresh read-only census without claiming
    # an additional generation of the owner transaction controller.
    common = case(solver, "impulse", "warm", SEED, PUSHES, sphere=sphere)
    common = replace_setting(common, "sample_every", "1")
    yield "impulse", common, None
    yield ("ordinary-adaptive", common.split("#begin population_experiment:")[0],
           "ECSIM_ADAPTIVE_REQUIRES_ISOLATED_DEVELOPMENT_DRIVER")
    if sphere:
        yield from sphere_inputs(solver, common)
    else:
        yield from body_free_inputs(solver, common)
    for name, key, value in (("electron", "population_species", "electrons"),
                             ("all-cells", "population_scope", "all"),
                             ("fast", "merge_method", "fast"),
                             ("scalar", "merge_method", "charge")):
        yield name, replace_setting(common, key, value), "ECSIM_WIND_EXPERIMENT_UNSUPPORTED_POLICY"


def body_free_inputs(solver, common):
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


def linked(binary, path, text, solver, expected, sphere=False):
    path.mkdir()
    (path / "run.in").write_text(text)
    command = ["mpiexec", "-n", str(RANKS), str(binary), "-i", "run.in"]
    record = dict(command=command, ranks=RANKS, threads=1, environment=THREAD_ENV,
                  seed=SEED, solver=solver, steps=PUSHES, thermal="warm", geometry="sphere" if sphere else "wind",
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
    result = score(path, sphere=sphere)
    if sphere:
        from phase5_wind_ledger import score as ledger
        receipt = "WIND_POPULATION_SPHERE cells=7680 protected_store_cells=4096 downstream=512 union=1632"
        if (path / "stdout.log").read_text(errors="replace").splitlines().count(receipt) != 1:
            raise ValueError("missing or duplicate sphere stencil check")
        result["ledger"] = ledger(path, sphere=True)
        counts = result["ledger"]["surface_history"][-1]["species"]
        if not all(counts[key]["macro_count"] > 0 for key in ("electron", "proton")):
            raise ArithmeticError("sphere control did not exercise both impact channels")
        if result["mode"] == "baseline":
            return result
        if result["mode"] == "continuous":
            if len(result["edit_pushes"]) < 2 or not result["prepared_edit_pushes"]:
                raise ArithmeticError("missing repeated intervention or response")
            return result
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
    parser.add_argument("--sphere", action="store_true", help="test the C16 trajectory absorber")
    args = parser.parse_args()
    root = args.directory.resolve()
    root.mkdir(parents=True, exist_ok=False)
    results = {}
    for solver in ("native", "nodal"):
        for label, text, expected in inputs(solver, sphere=args.sphere):
            key = solver + "-" + label
            path = root / key
            try:
                result = linked(args.binary.resolve(), path, text, solver, expected, sphere=args.sphere)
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
