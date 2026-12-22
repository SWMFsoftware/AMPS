#!/usr/bin/env python3
"""Audit wall-temperature diffuse replacement for Jorge Figure 14 at normal incidence."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

from check_raw3d_normal import FIRST_SEEDS, SHOTS, STREAMS, plan, read_escapes
from compare_raw3d_fig14 import (
    ATOMIC_O_MASS_KG, INCIDENT_ENERGY_J, INCIDENT_ENERGY_KJ_MOL,
    WALL_FLUX_ENERGY_RATIO, WALL_TEMPERATURE_K, read_fits, read_reference, sha256,
    standard_error,
)


# Fixed controls from the earlier oblique-beam study. These fresh random
# streams cover the actual count-rule implementation at normal incidence.
THRESHOLDS = (10, 20, 40)
CONTROL_SHOTS = 20000
CONTROL_SEEDS = {"FEP": 202612220000, "Alodine": 202612220100}
CAP = 65536
SE_LIMIT = 6


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check_archive(archive, figure, coefficients, fits):
    """Verify the published inputs and the archived command arguments."""
    receipt = json.loads((archive / "plan.json").read_text())
    hashes = receipt["input_sha256"]
    for path in (figure, coefficients):
        matches = [digest for name, digest in hashes.items() if Path(name).name == path.name]
        if matches != [sha256(path)]:
            raise ValueError(f"Source does not match the archived campaign receipt: {path}")
    actual = [tuple(map(float, command[3:])) for command in receipt["commands"]]
    expected = [tuple(map(float, command[3:]))
                for command, _ in plan(Path("audit-raw3d"), archive, fits)]
    if actual != expected:
        raise ValueError("Archived normal-incidence commands disagree with the prescribed beam")


def threshold_sweep(material, energies, collisions):
    """Evaluate every distinct subset that a count threshold could replace."""
    order = np.argsort(collisions, kind="stable")
    # The production diagnostic waits for the next end of an upward
    # sequence. A history with natural exit count N above K must reach
    # that point by its escape, so the replacement set is exactly N > K.
    # Replace the random thermal energy by its exact conditional mean.
    # This keeps the expected mean and removes independent thermal noise.
    values, counts = np.unique(collisions[order], return_counts=True)
    keep = np.r_[0, np.cumsum(counts)]
    prefix_energy = np.r_[0.0, np.cumsum(energies[order])]
    mean = (prefix_energy[keep] + (len(energies) - keep) * WALL_FLUX_ENERGY_RATIO)
    mean /= len(energies)
    return [dict(material=material, threshold=int(k), replaced=len(energies) - int(n),
                 expected_outgoing_kJ_mol=e * INCIDENT_ENERGY_KJ_MOL)
            for k, n, e in zip(np.r_[0, values], keep, mean)]


def sample_bounds(material, energies, reference, sweep):
    scale = INCIDENT_ENERGY_KJ_MOL * (1.0 - WALL_FLUX_ENERGY_RATIO)
    thermal_energy = INCIDENT_ENERGY_KJ_MOL * WALL_FLUX_ENERGY_RATIO
    escaped = energies * INCIDENT_ENERGY_KJ_MOL
    # Even an outcome-dependent replacement subset could gain at most
    # max(thermal_energy - natural_energy, 0) on each path in expectation.
    # This envelope applies to every cutoff on these sampled natural
    # histories. Its SE belongs to the envelope mean across histories.
    upper = np.maximum(escaped, thermal_energy)
    alpha = float(reference["y"])
    readback = float(reference["y_readback_bound"])
    lower_required = INCIDENT_ENERGY_KJ_MOL - scale * (alpha + readback)
    best_threshold = max(sweep, key=lambda row: row["expected_outgoing_kJ_mol"])
    return dict(material=material, histories=len(energies),
                natural_mean_kJ_mol=float(escaped.mean()),
                natural_mean_se_kJ_mol=float(standard_error(escaped)),
                diffuse_mean_kJ_mol=thermal_energy,
                threshold_max_expected_mean_kJ_mol=best_threshold["expected_outgoing_kJ_mol"],
                threshold_at_sample_max=best_threshold["threshold"],
                any_subset_upper_mean_kJ_mol=float(upper.mean()),
                any_subset_upper_mean_se_kJ_mol=float(standard_error(upper)),
                published_mean_kJ_mol=INCIDENT_ENERGY_KJ_MOL - scale * alpha,
                published_readback_lower_mean_kJ_mol=lower_required,
                readback_lower_minus_envelope_kJ_mol=lower_required - float(upper.mean()),
                # This margin compares the drawing to the Monte Carlo
                # envelope. It omits unknown original reference uncertainty.
                margin_over_six_sampling_se_kJ_mol=(
                    lower_required - float(upper.mean()) - SE_LIMIT * standard_error(upper)
                ))


def comparison(direct, predicted):
    mean = float(direct.mean())
    target = float(predicted.mean())
    se = math.hypot(standard_error(direct), standard_error(predicted))
    z = (mean - target) / se
    return mean, target, z


def direct_control(job, output, material, threshold, energies, collisions):
    stem = output / f"{material}-k{threshold}"
    with stem.with_suffix(".out").open("x") as stdout, stem.with_suffix(".err").open("x") as stderr:
        subprocess.run(job, stdout=stdout, stderr=stderr, check=True)
    with stem.with_suffix(".csv").open(newline="") as stream:
        samples = list(csv.DictReader(stream))
    simulated_energy, simulated_replacement = [], []
    for row in samples:
        label = row["status"]
        count = int(row["collisions"])
        v = np.array([float(row[f"outgoing_{axis}_m_s"]) for axis in "xyz"])
        if (label not in {"escaped", "thermalized"} or not 0 <= int(row["well_reflections"]) < count <= CAP
                or not np.isfinite(v).all() or v[2] <= 0.0
                or (label == "thermalized") != (count > threshold)):
            raise ValueError(f"Invalid path or cutoff ordering in {stem}")
        simulated_energy.append(0.5 * ATOMIC_O_MASS_KG * np.dot(v, v) / INCIDENT_ENERGY_J)
        simulated_replacement.append(label == "thermalized")
    if len(samples) != CONTROL_SHOTS:
        raise ValueError(f"Unexpected number of direct histories in {stem}")
    with stem.with_suffix(".out").open(newline="") as stream:
        counts = list(csv.DictReader(stream))
    fields = ("collision_budget", "incidents", "escaped", "censored", "sampling_failures",
              "thermalized_subset")
    expected = (CAP, CONTROL_SHOTS, CONTROL_SHOTS, 0, 0, sum(simulated_replacement))
    if len(counts) != 1 or tuple(int(counts[0][key]) for key in fields) != expected:
        raise ValueError(f"Direct control exit counts disagree in {stem}")
    replacement = collisions > threshold
    predicted = np.where(replacement, WALL_FLUX_ENERGY_RATIO, energies)
    direct_energy, target_energy, z_energy = comparison(np.asarray(simulated_energy), predicted)
    direct_fraction, target_fraction, z_fraction = comparison(np.asarray(simulated_replacement),
                                                               replacement)
    return dict(material=material, threshold=threshold, paths=CONTROL_SHOTS,
                direct_mean_kJ_mol=direct_energy * INCIDENT_ENERGY_KJ_MOL,
                predicted_mean_kJ_mol=target_energy * INCIDENT_ENERGY_KJ_MOL,
                energy_difference_in_combined_se=z_energy,
                direct_replacement_fraction=direct_fraction,
                predicted_replacement_fraction=target_fraction,
                replacement_difference_in_combined_se=z_fraction,
                status="PASS" if max(abs(z_energy), abs(z_fraction)) <= SE_LIMIT else "FAIL")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("figure14", type=Path)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    fits = read_fits(args.coefficients)
    references = read_reference(args.figure14)
    check_archive(args.archive, args.figure14, args.coefficients, fits)
    jobs = {}
    inputs = [args.executable, args.figure14, args.coefficients, args.archive / "plan.json",
              args.figure14.with_name("manifest.json"), Path(__file__),
              *[Path(__file__).with_name(name) for name in (
                  "check_raw3d_normal.py", "compare_raw3d_fig14.py", "goce_raw3d_thermalization.py")]]
    for material, first_seed in FIRST_SEEDS.items():
        for seed in range(first_seed, first_seed + STREAMS):
            inputs.extend(args.archive / f"{material}-{seed}-{kind}.csv" for kind in ("samples", "budget"))
        for offset, threshold in enumerate(THRESHOLDS):
            samples = output / f"{material}-k{threshold}.csv"
            jobs[material, threshold] = [str(args.executable.resolve()), "--pantera-threshold",
                str(threshold), "--samples", str(samples),
                *map(str, (*fits[material], ATOMIC_O_MASS_KG, WALL_TEMPERATURE_K,
                           INCIDENT_ENERGY_KJ_MOL, 0, 0, CONTROL_SHOTS,
                           CONTROL_SEEDS[material] + offset, CAP))]
    output.mkdir(parents=True)
    (output / "plan.json").write_text(json.dumps({
        "input_sha256": {str(path.resolve()): sha256(path) for path in inputs},
        "comparison_sigma_limit": SE_LIMIT,
        "commands": list(jobs.values()),
    }, indent=2) + "\n")
    sweep, summaries, tests = [], [], []
    for material in FIRST_SEEDS:
        energies, collisions = read_escapes(args.archive, material)
        if len(energies) != STREAMS * SHOTS:
            raise ValueError("Incomplete natural-escape sample")
        rows = threshold_sweep(material, energies, collisions)
        sweep.extend(rows)
        reference = references[material, 0, "3D-RAW", "energy_accommodation"]
        summaries.append(sample_bounds(material, energies, reference, rows))
        for threshold in THRESHOLDS:
            tests.append(direct_control(jobs[material, threshold], output, material, threshold,
                                        energies, collisions))
    write_csv(output / "cutoff-sweep.csv", sweep)
    write_csv(output / "replacement-envelope.csv", summaries)
    write_csv(output / "direct-controls.csv", tests)
    return 1 if any(row["status"] == "FAIL" for row in tests) else 0


if __name__ == "__main__":
    raise SystemExit(main())
