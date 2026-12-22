#!/usr/bin/env python3
"""Follow the two normal-incidence Jorge Fig. 14 beams through natural escape."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess

import numpy as np

from compare_raw3d_fig14 import (
    ATOMIC_O_MASS_KG, INCIDENT_ENERGY_J, INCIDENT_ENERGY_KJ_MOL, WALL_TEMPERATURE_K,
    energy_diagnostic, read_fits, read_reference, sha256,
)


# Normal incidence removes the unknown specimen azimuth from the scalar
# energy comparison. Both angle arguments to the C++ driver are in degrees.
# Each history runs only once. The shorter horizons measure how many of
# these same histories would still be unresolved at a lower collision cap.
HORIZONS = (65536, 1048576, 16777216, 134217728)
FIRST_SEEDS = {"FEP": 202612190000, "Alodine": 202612190100}
STREAMS = 16
SHOTS = 256


def plan(executable, output, fits):
    """Keep each stream independent of scheduling and save the exact inputs."""
    for material, first in FIRST_SEEDS.items():
        for seed in range(first, first + STREAMS):
            stem = output / f"{material}-{seed}"
            command = [str(executable), "--samples", f"{stem}-samples.csv"]
            command.extend(map(str, (*fits[material], ATOMIC_O_MASS_KG, WALL_TEMPERATURE_K,
                                     INCIDENT_ENERGY_KJ_MOL, 0, 0, SHOTS, seed, *HORIZONS)))
            yield command, Path(f"{stem}-budget.csv")


def run(job):
    command, report = job
    with report.open("x") as stream:
        subprocess.run(command, stdout=stream, check=True)


def read_escapes(output, material):
    """Recount exits from individual trajectories before using any energy."""
    energies, collisions = [], []
    first = FIRST_SEEDS[material]
    for seed in range(first, first + STREAMS):
        stem = output / f"{material}-{seed}"
        with Path(f"{stem}-samples.csv").open(newline="") as stream:
            samples = list(csv.DictReader(stream))
        with Path(f"{stem}-budget.csv").open(newline="") as stream:
            counts = list(csv.DictReader(stream))
        if len(samples) != SHOTS or len(counts) != len(HORIZONS):
            raise ValueError(f"Incomplete output for {stem}")
        for row in samples:
            # An incomplete particle has no exit velocity. Fail the complete
            # comparison instead of dropping such particles from the mean.
            if row["status"] != "escaped":
                raise ValueError(f"Natural escape required in {stem}: {row['status']}")
            n = int(row["collisions"])
            v = np.array([float(row[f"outgoing_{axis}_m_s"]) for axis in "xyz"])
            if not (0 <= int(row["well_reflections"]) < n <= HORIZONS[-1]
                    and np.isfinite(v).all() and v[2] > 0.0):
                raise ValueError(f"Invalid escape record in {stem}")
            collisions.append(n)
            energies.append(0.5 * ATOMIC_O_MASS_KG * np.dot(v, v) / INCIDENT_ENERGY_J)
        for horizon, row in zip(HORIZONS, counts):
            exits = sum(n <= horizon for n in collisions[-SHOTS:])
            fields = ("collision_budget", "incidents", "escaped", "censored", "sampling_failures")
            if tuple(int(row[k]) for k in fields) != (horizon, SHOTS, exits, SHOTS-exits, 0):
                raise ValueError(f"Exit counts disagree for {stem} at {horizon}")

    return np.asarray(energies), np.asarray(collisions)


def summarize(output, material, reference):
    # The same flux-weighted Eq. 15 estimator used in the original sweep
    # now has an exit energy for every incident. The graphical readback
    # error and the Monte Carlo standard error describe different sources.
    energies, collisions = read_escapes(output, material)
    plotted = float(reference["y"])
    complete = energy_diagnostic(energies, collisions <= HORIZONS[-1], plotted)
    estimate = complete["resolved_accommodation"]
    return dict(material=material, incidents=len(energies),
                max_collisions=int(collisions.max()), total_collisions=int(collisions.sum()),
                **{f"unresolved_at_{n}": int(np.sum(collisions > n)) for n in HORIZONS},
                accommodation=estimate, standard_error=complete["resolved_accommodation_se"],
                jorge_accommodation=plotted, readback_bound=float(reference["y_readback_bound"]),
                amps_minus_jorge=estimate-plotted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("figure14", type=Path)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("At least one worker is required")
    figures = read_reference(args.figure14)
    fits = read_fits(args.coefficients)
    output = args.output.resolve()
    output.mkdir(parents=True)
    jobs = list(plan(args.executable.resolve(), output, fits))
    sources = [args.executable, args.figure14, args.figure14.with_name("manifest.json"),
               args.coefficients, Path(__file__), Path(__file__).with_name("compare_raw3d_fig14.py"),
               Path(__file__).with_name("goce_raw3d_thermalization.py")]
    (output / "plan.json").write_text(json.dumps({
        "input_sha256": {str(p.resolve()): sha256(p) for p in sources},
        "commands": [cmd for cmd, _ in jobs],
    }, indent=2) + "\n")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, jobs))
    rows = [summarize(output, m, figures[m, 0, "3D-RAW", "energy_accommodation"])
            for m in FIRST_SEEDS]
    with (output / "normal-escape.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
