#!/usr/bin/env python3
"""Compare the two matched HWM14 height experiments and their shared corotation run."""

import argparse
import csv
import math
from pathlib import Path

from goce_controlled_inflow import digest, observable, read_json, write_json
from goce_hwm14_winds import ALTITUDES, ANCHORS, RANKS, load_design


COROTATION = "corotation"
CONTRASTS = ((ALTITUDES[0], COROTATION), (ALTITUDES[1], COROTATION),
             (ALTITUDES[1], ALTITUDES[0]))
METRICS = (("drag_area_m2", "drag_area_sigma_m2", "Effective drag area change (m²)"),
           ("deceleration_um_s2", "deceleration_sigma_um_s2", "Along-track deceleration change (µm/s²)"))


def force_receipt(force_path, conditions):
    """Read the final native force record and require a successful six-rank run."""
    case = force_path.parents[2]
    force = read_json(force_path)
    if ((case / "run.status").read_text().strip() != "0"
            or (force["mpi_processes"], force["openmp_threads_per_process"],
                force["sample_length_iterations"]) != (RANKS, 1, 1000)):
        raise ValueError(f"Expected a successful final sampling window: {case}")
    seed = force["random_seed"]["run_seed"]
    return force, observable(force, conditions), set(range(seed, seed + RANKS))


def read_runs(roots):
    """Require the same solver, nonwind setup, HWM14 inputs and matched epochs."""
    designs = [load_design(root) for root in roots]
    manifests = [read_json(root / "run-manifest.json") for root in roots]
    track_path = roots[0] / "wind-track.json"
    if (tuple(d["altitude_convention"] for d in designs) != ALTITUDES
            or digest(track_path) != digest(roots[1] / "wind-track.json")):
        raise ValueError("Expected the WGS84 and geopotential controls with identical wind tracks")
    for key in ("executable_sha256", "mesh_sha256", "species_sha256", "wall",
                "ranks_per_case", "threads_per_rank"):
        if manifests[0][key] != manifests[1][key]:
            raise ValueError(f"Wind runs disagree on {key}")
    tracks = {(row["case"], row["altitude_convention"]): row for row in read_json(track_path)}
    job_maps = [{job["anchor"]: job for job in d["jobs"]} for d in designs]
    if any(set(jobs) != set(ANCHORS) for jobs in job_maps):
        raise ValueError("Both wind experiments must cover the two reference epochs")

    rows = []
    sources = {}
    used_seeds = set()
    for anchor in ANCHORS:
        pair = [jobs[anchor] for jobs in job_maps]
        baseline_force, baseline_conditions = (
            Path(pair[0][name]) for name in ("baseline_force", "baseline_conditions"))
        if (baseline_force != Path(pair[1]["baseline_force"])
                or baseline_conditions != Path(pair[1]["baseline_conditions"])):
            raise ValueError(f"Wind cases lack a common corotation reference at {anchor}")
        conditions = read_json(baseline_conditions)
        cases = [(COROTATION, baseline_force, baseline_conditions, None)]
        for root, job in zip(roots, pair):
            case = root / job["case"]
            cases.append((job["variant"], case / job["case"] / "PT/plots/force.json",
                          case / "conditions.json", set(job["rank_seeds"])))

        for name, force_path, settings_path, expected_seeds in cases:
            settings = read_json(settings_path)
            for key in ("simulated_density_kg_m3", "species_number_density_m3", "along_grf",
                        "mass_kg", "wall_K", "alpha", "mesh_sha256", "msis_result"):
                if settings[key] != conditions[key]:
                    raise ValueError(f"Unmatched {key} for {name} at {anchor}")
            force, metrics, seeds = force_receipt(force_path, settings)
            if used_seeds.intersection(seeds) or (expected_seeds is not None and seeds != expected_seeds):
                raise ValueError(f"Unexpected or shared MPI random seed at {anchor} for {name}")
            used_seeds.update(seeds)
            if name == COROTATION:
                native_reference = force
                track = {"speed_change_m_s": 0.0, "angle_change_deg": 0.0}
            else:
                track = tracks[anchor, name]
                if settings["flow_grf_m_s"] != track["flow_grf_m_s"]:
                    raise ValueError(f"Wrong selected HWM14 inflow at {anchor}")
            for key in ("mass_density_kg_m-3", "temperature_k", "species"):
                if force["inflow"][key] != native_reference["inflow"][key]:
                    raise ValueError(f"Native force aggregates differ on {key} at {anchor}")
            if force["gas_surface_interaction"] != native_reference["gas_surface_interaction"]:
                raise ValueError(f"Native force records have a different wall at {anchor}")
            rows.append({"epoch": anchor, "convention": name, "run_seed": min(seeds),
                         "speed_m_s": force["inflow"]["speed_m_s"],
                         "speed_change_m_s": track["speed_change_m_s"],
                         "angle_change_deg": track["angle_change_deg"], **metrics})
            for source in (force_path, settings_path):
                sources[str(source)] = digest(source)
    for root in roots:
        for file in ("design.json", "run-manifest.json", "wind-track.json"):
            source = root / file
            sources[str(source)] = digest(source)
    return rows, sources


def differences(rows):
    """Use each run's own covariance, including for the direct height contrast."""
    values = {(row["epoch"], row["convention"]): row for row in rows}
    result = []
    for epoch in ANCHORS:
        for name, reference in CONTRASTS:
            left, right = (values[epoch, label] for label in (name, reference))
            row = {"epoch": epoch, "convention": name, "reference": reference}
            for field, sigma, _ in METRICS:
                row[field] = left[field] - right[field]
                row[sigma] = math.hypot(left[sigma], right[sigma])
            result.append(row)
    return result


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_contrasts(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    series = (
        ("WGS84 − corotation", "o", "#0072b2"),
        ("Geopotential − corotation", "s", "#d55e00"),
        ("Geopotential − WGS84", "D", "#00866a"),
    )
    fig, panels = plt.subplots(1, 2, figsize=(9.8, 4.1), sharey=True)
    fig.suptitle("GOCE drag sensitivity to the HWM14 height convention",
                 fontsize=15, fontweight="semibold", y=0.98)
    for panel, (field, sigma, ylabel) in zip(panels, METRICS):
        panel.axvline(0, color="#595f62", lw=1.0, zorder=1)
        panel.grid(axis="x", alpha=0.2)
        for i, ((name, reference), (label, marker, color)) in enumerate(zip(CONTRASTS, series)):
            pairs = [row for row in rows if (row["convention"], row["reference"]) == (name, reference)]
            panel.errorbar([row[field] for row in pairs],
                           [1-j + (1-i)*0.19 for j in range(len(pairs))],
                           xerr=[row[sigma] for row in pairs], fmt=marker, color=color,
                           ms=6, capsize=3, lw=1.2, label=label, zorder=3)
        panel.set_xlabel(ylabel, labelpad=7)
        panel.set_yticks((1, 0))
        panel.set_yticklabels([f"Epoch {name[-3:]}" for name in ANCHORS])
        panel.set_ylim(-0.43, 1.43)
        panel.spines["top"].set_visible(False)
        panel.spines["right"].set_visible(False)
    handles, labels = panels[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.90), frameon=False, ncol=3)
    fig.text(0.5, 0.035, "Bars show one standard deviation conditional on independent impacts and seeds.",
             ha="center", fontsize=9, color="#42494d")
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.19, top=0.76, wspace=0.19)
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wgs84", type=Path, help="directory of the WGS84 run")
    parser.add_argument("geopotential", type=Path, help="directory of the geopotential run")
    parser.add_argument("output", type=Path, help="new directory for the matched comparison")
    args = parser.parse_args()
    rows, sources = read_runs([args.wgs84.resolve(), args.geopotential.resolve()])
    contrasts = differences(rows)
    args.output.mkdir()
    write_table(args.output / "matched-forces.csv", rows)
    write_table(args.output / "height-contrasts.csv", contrasts)
    plot_contrasts(args.output / "height-contrasts", contrasts)
    write_json(args.output / "comparison-manifest.json", {
        "inputs_sha256": sources,
        "report_source_sha256": digest(Path(__file__)),
        "uncertainty": "One standard deviation conditional on independent impacts and distinct seeds. "
                       "The two corotation differences share one baseline. The direct height difference "
                       "uses only the two wind runs.",
    })


if __name__ == "__main__":
    main()
