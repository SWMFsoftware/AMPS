#!/usr/bin/env python3
"""Run monoenergetic FEP and Alodine threshold controls and plot the beam outputs."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Jorge et al. (2025), Table 2 and the fixed per-material fits used for
# Figure 14. Use the two incidence angles displayed in Figure 13.
FITS = (
    ("table2-fep", 0.60, 0.60, 0.75, 40.0, 60.0),
    ("table2-alodine", 1.10, 1.10, 0.82, 35.0, 45.0),
    ("fig14-fep", 0.65, 0.60, 0.78, 45.0, 60.0),
    ("fig14-alodine", 1.15, 1.20, 0.82, 32.5, 45.0),
)
AZIMUTHS = (0, 90)  # Controlled scenarios for the unresolved specimen direction.
THRESHOLDS = (None, 10, 20, 40)  # Explicit chain and three experimental closures.
ATOMIC_O_MASS_KG = 2.65669645265334e-26
WALL_TEMPERATURE_K = 373.15
INCIDENT_ENERGY_KJ_MOL = 451.9
COLLISION_BUDGET = 65536
FIRST_SEED = 201612184299


def run_beam(executable, output, label, fit, azimuth, threshold, shots, seed):
    case = label.split("-azimuth-")[0]
    sample_path = output / f"{label}-samples.csv"
    command = [str(executable), "--samples", str(sample_path)]
    if threshold is not None:
        command.extend(["--pantera-threshold", str(threshold)])
    a, b, alpha_n, well_depth, incidence = fit
    command.extend(map(str, (a, b, alpha_n, well_depth, ATOMIC_O_MASS_KG,
                            WALL_TEMPERATURE_K, INCIDENT_ENERGY_KJ_MOL, incidence,
                            azimuth, shots, seed, COLLISION_BUDGET)))
    (output / f"{label}-command.json").write_text(json.dumps(command, indent=2) + "\n")
    with (output / f"{label}-budget.csv").open("w") as log:
        subprocess.run(command, stdout=log, check=True)

    counts = dict(escaped=0, thermalized=0, censored=0, failure=0)
    energies = []
    angles = []
    collisions = []
    incident_speed_squared = 2.0 * INCIDENT_ENERGY_KJ_MOL * 1000.0 / (
        6.02214076e23 * ATOMIC_O_MASS_KG)
    with sample_path.open(newline="") as source:
        for row in csv.DictReader(source):
            status = row["status"]
            counts[status] += 1
            collisions.append(int(row["collisions"]))
            if status in ("escaped", "thermalized"):
                vx, vy, vz = (float(row[f"outgoing_{axis}_m_s"]) for axis in "xyz")
                if not np.isfinite([vx, vy, vz]).all() or vz <= 0.0:
                    raise ValueError(f"Invalid outgoing velocity in {label}")
                energies.append((vx * vx + vy * vy + vz * vz) / incident_speed_squared)
                angles.append(np.degrees(np.arctan2(np.hypot(vx, vy), vz)))
    if sum(counts.values()) != shots or counts["failure"] or len(energies) < 2:
        raise ValueError(f"Incomplete diagnostic in {label}: {counts}")
    energy_mean = np.mean(energies)
    thermal_flux_energy_ratio = 2.0 * 1.380649e-23 * WALL_TEMPERATURE_K * 6.02214076e23 / (
        INCIDENT_ENERGY_KJ_MOL * 1000.0)
    summary = dict(case=case, incidence_deg=incidence, azimuth_deg=azimuth,
                   threshold="explicit" if threshold is None else threshold,
                   seed=seed, incidents=shots, collision_budget=COLLISION_BUDGET,
                   max_collisions_sampled=max(collisions), **counts,
                   thermalized_fraction=counts["thermalized"] / shots,
                   censored_fraction=counts["censored"] / shots,
                   resolved_mean_Eout_over_Ein=energy_mean,
                   resolved_energy_standard_error=np.std(energies, ddof=1) / np.sqrt(len(energies)),
                   resolved_energy_accommodation=(1.0 - energy_mean) / (1.0 - thermal_flux_energy_ratio))
    return summary, np.asarray(angles), np.asarray(energies)


def plot_beams(output, results):
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.6), constrained_layout=True)
    angle_edges = np.linspace(0, 90, 19)
    energy_edges = np.linspace(0, 1.25, 51)
    solid_angles = -2 * np.pi * np.diff(np.cos(np.deg2rad(angle_edges)))
    for column, (case, name) in enumerate((("table2-fep", "FEP, 60° incidence"),
                                          ("table2-alodine", "Alodine, 45° incidence"))):
        axes[0, column].set_title(name)
        for summary, angles, energies in results:
            if summary["case"] != case or summary["azimuth_deg"] != 0:
                continue
            threshold = summary["threshold"]
            label = "Explicit chain" if threshold == "explicit" else f"Threshold {threshold}"
            if summary["censored"]:
                label += f" ({summary['censored_fraction']:.1%} unresolved)"
            shots = summary["incidents"]
            flux = np.histogram(angles, angle_edges)[0] / (shots * solid_angles)
            energy_pdf = np.histogram(energies, energy_edges)[0] / (shots * np.diff(energy_edges))
            axes[0, column].step(angle_edges, np.r_[flux, flux[-1]], where="post", label=label)
            axes[1, column].step(energy_edges, np.r_[energy_pdf, energy_pdf[-1]], where="post")
        axes[0, column].set_xlabel("Outgoing polar angle (°)")
        axes[0, column].set_ylabel("Angular flux per incident (sr⁻¹)")
        axes[0, column].legend(fontsize=7)
        axes[1, column].set_xlabel("Outgoing energy / incident energy")
        axes[1, column].set_ylabel("Energy density per incident")
    fig.savefig(output / "3d-raw-threshold-sensitivity.pdf")
    fig.savefig(output / "3d-raw-threshold-sensitivity.png", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path, help="Fresh directory for beam samples and summaries")
    parser.add_argument("--shots", type=int, default=10000)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.shots < 2 or args.jobs < 1:
        parser.error("Use at least two shots and one worker")
    args.output.mkdir(parents=True)
    jobs = [(case, fit, azimuth, threshold) for case, *fit in FITS
            for azimuth in AZIMUTHS for threshold in THRESHOLDS]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_beam, args.executable.resolve(), args.output.resolve(),
                               f"{case}-azimuth-{azimuth}-{threshold if threshold is not None else 'explicit'}",
                               fit, azimuth, threshold, args.shots, FIRST_SEED + i)
                   for i, (case, fit, azimuth, threshold) in enumerate(jobs)]
        results = [future.result() for future in futures]
    rows = [result[0] for result in results]
    with (args.output / "beam-summary.csv").open("w", newline="") as sink:
        writer = csv.DictWriter(sink, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plot_beams(args.output, results)


if __name__ == "__main__":
    main()
