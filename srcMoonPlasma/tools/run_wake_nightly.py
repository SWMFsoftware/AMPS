#!/usr/bin/env python3
"""Run and score the 60 s fixed-AMR lunar plasma regression."""

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import statistics
import subprocess
import sys
import time

from analyze_wake_campaign import (
    RESIDUAL_LIMIT, WORK_LIMIT, count, geometry_sample, mesh_keys, moments,
    number, read_flux, select_region, snapshot_budget, tokens, validate_steps,
)
from run_wake_campaign import timestamp, write_json
from verify_pilot import digest, read_records, replace_setting, require


METHODS = {"native": "native-constrained-amr", "nodal": "composite-nodal"}
STEPS = 600
SAMPLE_EVERY = 100
DT_S = 0.1
WINDOW_S = 20
CFG = {
    "box_width_m": 13584000.,
    "refined_width_m": 6792000.,
    "lunar_radius_m": 1737400.,
    "density_m3": 200.27698558307637,
    "wind_speed_m_s": 300000.,
    "ambient_B_T": [0., 1.5e-9, 0.],
}
# These floors preserve sensitivity to a missing wake or a wrong wind while
# admitting small population differences after electric and magnetic feedback
# has separated individual particle trajectories. Score the late-time means
# over three 20 s windows. Retain the individual samples for diagnosis.
# Entries give an absolute floor in the metric's units and a relative screen.
REGRESSION_LIMITS = {
    "e_density_over_inlet": (.003, .05),
    "i_density_over_inlet": (.003, .05),
    "i_speed_km_s": (2., .05),
    "b_perturbation_rms_nT": (.03, .05),
    "e_perturbation_rms_mV_m": (.01, .05),
    "electron_impacts": (0., .01),
    "proton_impacts": (0., .01),
}
GEOMETRY_AXES = ("x_m", "y_m", "z_m")
REGIONS = ("wake", "outer_wake", "upstream", "outlet")
SCHEMA = 2


def settings_digest(text):
    """Keep the raw deck hash and allow comment-only edits in the regression."""
    settings = [line.strip() for line in text.splitlines()
                if line.strip() and not line.lstrip().startswith("!")]
    return hashlib.sha256("\n".join(settings).encode()).hexdigest()


def case_deck(template, solver):
    text = replace_setting(template.read_text(), "method", METHODS[solver])
    if solver == "nodal":
        text, removed = re.subn(
            r"(?ms)^#begin native_source: ecsim\n.*?^#end native_source\n\n?",
            "", text,
        )
        require(removed == 1, "the lunar template needs one native-source block")
    return text


def executed_ranks(log_path):
    """MPI process count that AMPS reports at start-up, or None if absent or inconsistent."""
    text = log_path.read_text(errors="replace") if log_path.exists() else ""
    counts = set(re.findall(r"^AMPS: The total number of the MPI processes=(\d+)", text, re.M))
    return int(counts.pop()) if len(counts) == 1 else None


def run(args):
    # Keep each execution in a fresh directory. A later failure must never
    # leave stale snapshots available to the checker.
    args.output.mkdir(parents=True)
    deck = args.output / "run.in"
    deck.write_text(case_deck(args.template, args.solver))
    executable = args.executable.resolve()
    command = shlex.split(args.launcher) + [str(executable), "-i", "run.in"]
    require(len(command) > 3, "the MPI launcher is empty")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    write_json(args.output / "run_manifest.json", {
        "method": METHODS[args.solver],
        "body": True,
        "markers_per_fine_cell": 8,
        "source_revision": args.revision,
        "build_revision": args.build_revision or args.revision,
        "executable_sha256": digest(executable),
        "input_sha256": digest(deck),
        # Requested rank count, or null when the launcher alone sets it (the
        # nightly passes $(MPIRUN)). exit.json records the executed count.
        "ranks": args.ranks,
        "threads": 1,
        "seed": 8054,
        "command": command,
        "observation_inputs": [],
        "started_at_utc": timestamp(),
    })
    started = time.monotonic()
    with (args.output / "stdout.log").open("w") as log:
        completed = subprocess.run(command, cwd=args.output, env=env, stdout=log,
                                   stderr=subprocess.STDOUT, check=False)
    write_json(args.output / "exit.json", {
        "returncode": completed.returncode,
        "wall_seconds": time.monotonic() - started,
        "finished_at_utc": timestamp(),
        "mpi_processes": executed_ranks(args.output / "stdout.log"),
    })
    return completed.returncode


def solid_cell(row, radius, endpoint):
    # Endpoint absorption tags a whole leaf using its centre. For the
    # sphere intersection model, only a leaf wholly inside the analytic
    # sphere can be required to contain no plasma using cell moments.
    offset = 0. if endpoint else row["width_m"] / 2.
    return sum((abs(row[key]) + offset) ** 2 for key in GEOMETRY_AXES) < radius ** 2


def verify_startup(rows, cfg, ppc, endpoint):
    """Independently reconstruct the initial fine-volume census."""
    fine = cfg["box_width_m"] / 32.
    radius = cfg["lunar_radius_m"]
    for row in rows:
        expected = ppc * round(row["width_m"] / fine) ** 3
        if solid_cell(row, radius, endpoint):
            expected = 0
        nearest = sum(max(abs(row[key]) - row["width_m"] / 2., 0.) ** 2 for key in GEOMETRY_AXES)
        markers = count(row["e_markers"])
        # In a cut cell, the number of launched markers that survive
        # depends on their actual positions. The paired species share
        # those positions. Require the exact count on every other cell.
        if not endpoint and expected and nearest < radius ** 2:
            require(markers <= expected, "too many launch markers in a cut cell")
        else:
            require(markers == expected, "wrong launch census")
        require(row["i_markers"] == markers, "launch is not charge balanced")
        require([row[key] for key in ("bx_T", "by_T", "bz_T")] == [0., rows[0]["by_T"], 0.]
                and math.isclose(row["by_T"], 1.5e-9, rel_tol=2e-15),
                "wrong launch guide field")
        # E = -U x B in SI for the uniform upstream state.
        require(row["ex_V_m"] == row["ey_V_m"] == 0.
                and math.isclose(row["ez_V_m"], .00045, rel_tol=2e-15),
                "wrong launch motional electric field")


def verify_cell_fields(rows, cfg, endpoint):
    for row in rows:
        require(all(math.isfinite(row[key]) for key in ("bx_T", "by_T", "bz_T",
                                                       "ex_V_m", "ey_V_m", "ez_V_m")),
                "nonfinite cell field")
        if solid_cell(row, cfg["lunar_radius_m"], endpoint):
            require(row["e_markers"] == row["i_markers"] == 0, "marker survived in the solid")


def series(directory, solver, ranks, template, steps=STEPS, cadence=SAMPLE_EVERY):
    """Require the production solver, conservation and geometry checks first."""
    deck = directory / "run.in"
    manifest = json.loads((directory / "run_manifest.json").read_text())
    state = json.loads((directory / "exit.json").read_text())
    if state["returncode"] != 0:
        raise RuntimeError(f"MPI application returned {state['returncode']}")
    deck_text = deck.read_text()
    require(settings_digest(deck_text) == settings_digest(case_deck(template, solver))
            and manifest["input_sha256"] == digest(deck), "wrong input deck")
    # A null manifest rank count means that the launcher set it ($(MPIRUN)).
    # The executed layout must then match the rank count being checked.
    require(manifest["method"] == METHODS[solver] and manifest["ranks"] in (None, ranks)
            and manifest["threads"] == 1 and manifest["seed"] == 8054
            and manifest["markers_per_fine_cell"] == 8 and manifest["body"], "wrong run manifest")

    log = (directory / "stdout.log").read_text(errors="replace")
    mpi = re.findall(r"^AMPS: The total number of the MPI processes=(\d+)", log, re.M)
    workers = re.findall(r"^AMPS: The total number of the OpenMP threads per each MPI process=(\d+)", log, re.M)
    require(set(mpi) == {str(ranks)} and set(workers) == {"1"}
            and state.get("mpi_processes", ranks) == ranks, "wrong executed MPI/OpenMP layout")
    numerics = tokens(log, "LUNAR_PILOT_NUMERICS")
    require(len(numerics) == 1 and f"method={METHODS[solver]}" in numerics[0],
            "wrong executed lunar solver")
    sphere = tokens(log, "WIND_SPHERE")
    geometry, = re.findall(r"^particle_geometry = (endpoint|trajectory)$", deck_text, re.M)
    boundary, = re.findall(r"^field_boundary = (pinned|characteristic)$", deck_text, re.M)
    endpoint = geometry == "endpoint"
    characteristic = boundary == "characteristic"
    store = "off" if endpoint else "on"
    require(len(sphere) == 1 and {f"geometry={geometry}", f"contact_store={store}"}.issubset(sphere[0]),
            "wrong sphere absorption rule")
    require(("ECSIM_BOUNDED_RADIATION_V1" in log) == characteristic, "wrong field boundary")
    require(tokens(log, "ECSIM_BOUNDED_PARTICLE_ORDER") == [["sorted=1"]],
            "particle receives were not sorted")
    prefix = {"native": "WIND_NATIVE_AMR_SOLVE", "nodal": "WIND_NODAL_SOLVE"}[solver]
    solves = tokens(log, prefix)
    validate_steps(solves, range(1, steps + 1), "field solves")
    residuals = [number(row[1]) for row in solves]
    work_error = max(abs(number(row[key])) for row in solves for key in (3, 4))
    require(0. <= min(residuals) <= max(residuals) <= RESIDUAL_LIMIT and work_error <= WORK_LIMIT,
            "field residual or work defect exceeded its limit")
    impact = tokens(log, "WIND_SPHERE_STEP")
    validate_steps(impact, range(steps + 1), "absorber receipts")
    for index in (1, 2):
        totals = [count(row[index]) for row in impact]
        require(totals[0] == 0 and totals[-1] > 0
                and all(a <= b for a, b in zip(totals, totals[1:])), "invalid cumulative collection")
    flux, work = read_flux(directory, steps)
    require((sum(work.values()) > 0.) == characteristic, "wrong outgoing field work")
    times = list(range(0, steps + 1, cadence))
    if times[-1] != steps:
        times.append(steps)
    history = read_records(directory / "science-history.csv")
    validate_steps(history, times, "science history", "step")

    cfg = {**CFG, "ranks": ranks}
    mesh = mesh_keys(cfg)
    accumulated = Counter()
    initial = {}
    previous = 0
    samples = []
    for step, record in zip(times, history):
        require(math.isclose(number(record["t_s"]), step * DT_S, rel_tol=0., abs_tol=1e-10),
                "wrong simulated time")
        rows = geometry_sample(directory, step, cfg, mesh)
        verify_cell_fields(rows, cfg, endpoint)
        if step == 0:
            verify_startup(rows, cfg, manifest["markers_per_fine_cell"], endpoint)
        for push in range(previous + 1, step + 1):
            accumulated.update(flux[push])
        hits = impact[step][1:3]
        # Only the trajectory absorber has a geometric impact point and
        # surface-fluence bins. Both absorption modes have a count ledger.
        census = snapshot_budget(directory, step, rows, cfg, manifest, accumulated, hits, initial,
                                 surface_fluence=not endpoint)
        if step == 0:
            initial = census
        previous = step
        regions = {name: [] for name in REGIONS}
        for row in rows:
            region = select_region(row, cfg["lunar_radius_m"])
            if region:
                regions[region].append(row)
            if row["x_m"] < -cfg["box_width_m"] / 2. + 1698000.:
                regions["outlet"].append(row)
        samples.append({
            "step": step,
            "time_s": number(record["t_s"]),
            "regions": {name: moments(cells, cfg) for name, cells in regions.items()},
            "impacts": [count(value) for value in hits],
            "domain_markers": census,
        })
    return {
        "schema": SCHEMA, "solver": solver, "ranks": ranks, "steps": steps, "dt_s": DT_S,
        "field_boundary": boundary, "particle_geometry": geometry,
        "input_sha256": manifest["input_sha256"],
        "settings_sha256": settings_digest(deck_text),
        "source_revision": manifest["source_revision"],
        "build_revision": manifest["build_revision"],
        "executable_sha256": manifest["executable_sha256"],
        "checks": {"max_scaled_residual": max(residuals), "max_work_defect": work_error,
                   "wall_seconds": state["wall_seconds"]},
        "samples": samples,
    }


def features(result):
    """Keep core, edge, inlet and outlet statistics in separate score rows."""
    samples = result["samples"]
    region_keys = tuple(key for key in REGRESSION_LIMITS if not key.endswith("_impacts"))
    values = {}
    for region in REGIONS:
        for key in region_keys:
            values[f"t10/{region}/{key}"] = samples[1]["regions"][region][key]
            for end in range(WINDOW_S, round(STEPS * DT_S) + 1, WINDOW_S):
                window = [s["regions"][region][key] for s in samples
                          if end - WINDOW_S < s["time_s"] <= end and s["regions"][region][key] is not None]
                require(window, f"no samples for {region} {key} in the window ending {end} s")
                values[f"mean{end}/{region}/{key}"] = statistics.mean(window)
    for index, species in enumerate(("electron", "proton")):
        values[f"total/{species}_impacts"] = samples[-1]["impacts"][index]
    return values


def compare(result, reference):
    keys = ("schema", "solver", "ranks", "steps", "dt_s", "field_boundary",
            "particle_geometry", "settings_sha256")
    require(all(result[key] == reference[key] for key in keys), "reference protocol differs")
    require([s["step"] for s in result["samples"]] ==
            [s["step"] for s in reference["samples"]], "reference sample cadence differs")
    failures = []
    measured, expected = features(result), features(reference)
    for name, want in expected.items():
        got = number(measured[name])
        floor, relative = REGRESSION_LIMITS[name.rsplit("/", 1)[-1]]
        limit = max(floor, relative * abs(number(want)))
        if abs(got - want) > limit:
            failures.append(f"{name}: computed {got:.9g}, reference {want:.9g}, limit {limit:.3g}")
    return failures


def assess(args):
    try:
        result = series(args.output, args.solver, args.ranks, args.template)
        write_json(args.output / "verified_series.json", result)
        if args.command == "freeze":
            args.reference.parent.mkdir(parents=True, exist_ok=True)
            # Make re-freezing an explicit operation with a fresh output name.
            with args.reference.open("x") as handle:
                json.dump(result, handle, indent=2, allow_nan=False)
                handle.write("\n")
            failures = []
        else:
            reference = json.loads(args.reference.read_text())
            failures = compare(result, reference)
    except (OSError, KeyError, IndexError, RuntimeError, TypeError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}")
        return 2
    except ValueError as error:
        print(f"FAIL: {error}")
        return 1
    for failure in failures:
        print(f"FAIL: {failure}")
    if failures:
        return 1
    print(f"PASS {args.solver} np{args.ranks}: {STEPS} advances, {len(result['samples'])} samples",
          file=sys.stderr)
    return 0


def positive(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"{text} is not a positive rank count")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    launcher = commands.add_parser("run")
    launcher.add_argument("solver", choices=METHODS)
    launcher.add_argument("executable", type=Path)
    launcher.add_argument("template", type=Path)
    launcher.add_argument("output", type=Path)
    # The launcher sets the rank count, as $(MPIRUN) does for every
    # nightly test. --ranks only records an expected count.
    launcher.add_argument("--launcher", required=True)
    launcher.add_argument("--ranks", type=positive)
    launcher.add_argument("--revision", required=True)
    launcher.add_argument("--build-revision")
    for action in ("check", "freeze"):
        # ranks: the executed MPI process count (the nightly target counts
        # wake/PT/thread=*.log). Its reference holds for this count only.
        assessor = commands.add_parser(action)
        assessor.add_argument("solver", choices=METHODS)
        assessor.add_argument("ranks", type=positive)
        assessor.add_argument("template", type=Path)
        assessor.add_argument("output", type=Path)
        assessor.add_argument("reference", type=Path)
    args = parser.parse_args()
    return run(args) if args.command == "run" else assess(args)


if __name__ == "__main__":
    raise SystemExit(main())
