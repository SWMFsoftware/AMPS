#!/usr/bin/env python3
"""Compare the explicit 3D-RAW sampler with Jorge et al. Figure 14."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from goce_raw3d_thermalization import (
    ATOMIC_O_MASS_KG, COLLISION_BUDGET, INCIDENT_ENERGY_KJ_MOL, WALL_TEMPERATURE_K,
)


MATERIALS = {"FEP": "FEP", "Alodine-coated aluminium": "Alodine"}
INCIDENCES = (0, 15, 30, 45, 60)
AZIMUTHS = (0, 45, 90)
BUDGETS = (4096, 16384, COLLISION_BUDGET)
FIRST_SEED = 201612194299
AVOGADRO_PER_MOL = 6.02214076e23
BOLTZMANN_J_K = 1.380649e-23
INCIDENT_ENERGY_J = INCIDENT_ENERGY_KJ_MOL * 1000 / AVOGADRO_PER_MOL
WALL_FLUX_ENERGY_RATIO = 2 * BOLTZMANN_J_K * WALL_TEMPERATURE_K / INCIDENT_ENERGY_J


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_fits(path):
    fits = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            material = MATERIALS[row["surface"]]
            if row["incident_species"] != "O" or material in fits:
                raise ValueError("Expected a single fixed atomic-oxygen fit per specimen")
            fits[material] = tuple(float(row[field]) for field in
                                   ("A", "B", "alpha_normal_energy", "well_depth_kJ_mol"))
    if set(fits) != set(MATERIALS.values()):
        raise ValueError("The coefficient archive must cover both specimens")
    return fits


def read_reference(path):
    manifest = json.loads(path.with_name("manifest.json").read_text())
    if sha256(path) != manifest["sha256"][path.name]:
        raise ValueError("Figure 14 readback does not match its digitization receipt")
    references = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["source"], row["figure"], row["x_quantity"]) != (
                "jorge", "14", "incident_angle_deg"
            ):
                raise ValueError("Expected the quantitative Figure 14 table")
            key = row["material"], float(row["x"]), row["series"], row["y_quantity"]
            if key in references:
                raise ValueError(f"Duplicate Figure 14 reference {key}")
            references[key] = row
    expected = {(m, a, s, q) for m in MATERIALS.values() for a in INCIDENCES
                for s in ("3D-RAW", "beam_derived_estimate")
                for q in ("energy_accommodation", "trapping_probability")}
    if set(references) != expected:
        raise ValueError("A material, angle or observable is missing from Figure 14")
    return references


def standard_error(values):
    return np.std(values, ddof=1) / np.sqrt(len(values))


def energy_diagnostic(energies, resolved, reference):
    """Use only energy nonnegativity to bound the missing histories.

    Energies are E_out / E_in for resolved paths, with zero placeholders
    elsewhere. The conditional estimate uses the resolved subset. In the
    all-incident upper bound the zero explicitly means the least possible
    energy per unresolved path. No outgoing velocity is assigned.
    """
    count = np.count_nonzero(resolved)
    if count < 2:
        raise ValueError("Too few resolved histories for a conditional estimate")
    scale = 1.0 - WALL_FLUX_ENERGY_RATIO
    unresolved = ~resolved
    unresolved_fraction = np.mean(unresolved)
    known_energy = np.where(resolved, energies, 0.0)
    record = dict(
        incidents=len(known_energy), resolved=count, unresolved=len(known_energy) - count,
        unresolved_fraction=unresolved_fraction,
        resolved_accommodation=(1.0 - np.mean(known_energy[resolved])) / scale,
        resolved_accommodation_se=standard_error(known_energy[resolved]) / scale,
        all_incident_accommodation_upper=(1.0 - np.mean(known_energy)) / scale,
        all_incident_accommodation_upper_se=standard_error(known_energy) / scale,
        implied_unresolved_mean_Eout_over_Ein=None,
        implied_unresolved_mean_Eout_over_Ein_se=None,
    )
    if unresolved_fraction:
        required_total = 1.0 - reference * scale
        needed = (required_total - np.mean(known_energy)) / unresolved_fraction
        # The delta method accounts for covariance between escaped energy
        # and the number of unresolved trajectories in the denominator.
        record.update(
            implied_unresolved_mean_Eout_over_Ein=needed,
            implied_unresolved_mean_Eout_over_Ein_se=standard_error(
                known_energy + needed * unresolved) / unresolved_fraction,
        )
    return record


def run_case(executable, output, material, incidence, azimuth, fit, shots, seed):
    label = f"{material}-{incidence:02d}-az{azimuth:02d}"
    sample_path = output / f"{label}-samples.csv"
    command = [str(executable), "--samples", str(sample_path)]
    command.extend(map(str, (*fit, ATOMIC_O_MASS_KG, WALL_TEMPERATURE_K, INCIDENT_ENERGY_KJ_MOL,
                            incidence, azimuth, shots, seed, *BUDGETS)))
    (output / f"{label}-command.json").write_text(json.dumps(command, indent=2) + "\n")
    with (output / f"{label}-budget.csv").open("w") as stream:
        subprocess.run(command, stdout=stream, check=True)
    with (output / f"{label}-budget.csv").open(newline="") as stream:
        budgets = list(csv.DictReader(stream))
    samples = np.genfromtxt(sample_path, delimiter=",", names=True, dtype=None, encoding="ascii")
    if (len(samples) != shots or not np.isin(samples["status"], ("escaped", "censored")).all()
            or len(budgets) != len(BUDGETS)):
        raise ValueError(f"Incomplete sampler output in {label}")
    escaped = samples["status"] == "escaped"
    directions = np.column_stack([samples[f"outgoing_{axis}_m_s"][escaped] for axis in "xyz"])
    if not np.isfinite(directions).all() or not (directions[:, 2] > 0.0).all():
        raise ValueError(f"Invalid outward velocity in {label}")
    energies = np.zeros(shots)
    energies[escaped] = (0.5 * ATOMIC_O_MASS_KG / INCIDENT_ENERGY_J) * (
        np.einsum("ij,ij->i", directions, directions))
    return escaped, samples["collisions"], energies, budgets


def make_rows(material, incidence, azimuth, seed, figures, result):
    escaped, collisions, energies, budgets = result
    reference = figures[material, incidence, "3D-RAW", "energy_accommodation"]
    beam = figures[material, incidence, "beam_derived_estimate", "energy_accommodation"]
    plotted = float(reference["y"])
    for budget, independently_aggregated in zip(BUDGETS, budgets):
        resolved = escaped & (collisions <= budget)
        row = energy_diagnostic(energies, resolved, plotted)
        if (int(independently_aggregated["collision_budget"]) != budget
                or int(independently_aggregated["escaped"]) != row["resolved"]
                or int(independently_aggregated["censored"]) != row["unresolved"]):
            raise ValueError("Reconstructed trajectory statuses disagree with the budget report")
        yield dict(
            material=material, incidence_deg=incidence, sample_azimuth_deg=azimuth, seed=seed,
            budget=budget, jorge_accommodation=plotted,
            jorge_accommodation_readback_bound=float(reference["y_readback_bound"]),
            beam_derived_accommodation=float(beam["y"]),
            beam_derived_accommodation_low=beam["plotted_low"],
            beam_derived_accommodation_high=beam["plotted_high"],
            jorge_modeled_thermal_desorption_fraction=float(
                figures[material, incidence, "3D-RAW", "trapping_probability"]["y"]),
            beam_derived_thermal_desorption_fraction=float(
                figures[material, incidence, "beam_derived_estimate", "trapping_probability"]["y"]),
            **row,
            jorge_minus_resolved=plotted - row["resolved_accommodation"],
            jorge_minus_all_incident_upper=plotted - row["all_incident_accommodation_upper"],
        )


def compare_plot(rows, output):
    final_rows = [row for row in rows if row["budget"] == BUDGETS[-1]]
    fig, panels = plt.subplots(2, 2, figsize=(9, 6), constrained_layout=True)
    for column, material in enumerate(MATERIALS.values()):
        top, bottom = panels[:, column]
        primary = [r for r in final_rows if r["material"] == material and r["sample_azimuth_deg"] == 0]
        top.errorbar(INCIDENCES, [r["jorge_accommodation"] for r in primary],
                     yerr=[r["jorge_accommodation_readback_bound"] for r in primary],
                     fmt="ks-", markersize=4, label="Jorge 3D-RAW")
        top.plot(INCIDENCES, [r["beam_derived_accommodation"] for r in primary],
                 marker="o", linestyle=":", color="0.50", label="Jorge beam-derived")
        for azimuth, color in zip(AZIMUTHS, ("tab:blue", "tab:orange", "tab:green")):
            points = [r for r in final_rows if r["material"] == material
                      and (r["sample_azimuth_deg"] == azimuth or r["incidence_deg"] == 0)]
            top.errorbar(INCIDENCES, [r["resolved_accommodation"] for r in points],
                         yerr=[r["resolved_accommodation_se"] for r in points],
                         fmt=".-", color=color, label=f"AMPS resolved, {azimuth}° azimuth")
            bottom.errorbar(INCIDENCES, [r["jorge_minus_all_incident_upper"] for r in points],
                            yerr=[r["all_incident_accommodation_upper_se"] +
                                  r["jorge_accommodation_readback_bound"] for r in points],
                            fmt=".-", color=color, label=f"{azimuth}° azimuth")
        top.set(title=material, ylabel="Energy accommodation")
        top.legend(fontsize=7, framealpha=1.0)
        bottom.axhline(0.0, linestyle="--", color="0.35", lw=1)
        bottom.set(xlabel="Incidence from the normal (°)",
                   ylabel="Jorge 3D-RAW − AMPS upper bound")
    fig.savefig(output / "figure14-energy-comparison.pdf")
    fig.savefig(output / "figure14-energy-comparison.eps")
    fig.savefig(output / "figure14-energy-comparison.png", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("figure14", type=Path)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--shots", type=int, default=10000)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    if args.shots < 2 or args.jobs < 1:
        parser.error("Use at least two shots and one worker")
    figures = read_reference(args.figure14)
    fits = read_fits(args.coefficients)
    args.output.mkdir(parents=True)
    cases = [(m, i, a) for m in MATERIALS.values() for i in INCIDENCES
             for a in (AZIMUTHS if i else (0,))]
    rows = []
    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        futures = []
        for index, (material, incidence, azimuth) in enumerate(cases):
            future = workers.submit(run_case, args.executable.resolve(), args.output.resolve(),
                                    material, incidence, azimuth, fits[material],
                                    args.shots, FIRST_SEED + index)
            futures.append(future)
        for index, (case, future) in enumerate(zip(cases, futures)):
            rows.extend(make_rows(*case, FIRST_SEED + index, figures, future.result()))
    table = args.output / "figure14-comparison.csv"
    with table.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    compare_plot(rows, args.output)
    inventory = [args.figure14, args.figure14.with_name("manifest.json"),
                 args.coefficients, args.executable, Path(__file__)]
    (args.output / "comparison-manifest.json").write_text(json.dumps({
        "input_sha256": {str(p.resolve()): sha256(p) for p in inventory},
        "collision_budgets": BUDGETS, "shots_per_case": args.shots,
        "cases": len(cases), "reference_quantities": "Jorge Figure 14, Eqs. 12 and 15",
        "comparison_sha256": sha256(table),
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
