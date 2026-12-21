#!/usr/bin/env python3
"""Compare the two matched HWM14 height experiments and their shared corotation run."""

import argparse
import csv
from datetime import datetime, timezone
import math
from pathlib import Path
import sys

from goce_controlled_inflow import STUDY, digest, observable, read_json, write_json
from goce_hwm14_winds import ALTITUDES, ANCHORS, RANKS, load_design


COROTATION = "corotation"
CONTRASTS = ((ALTITUDES[0], COROTATION), (ALTITUDES[1], COROTATION),
             (ALTITUDES[1], ALTITUDES[0]))
METRICS = (("drag_area_m2", "drag_area_sigma_m2", "Effective drag area change (m²)"),
           ("deceleration_um_s2", "deceleration_sigma_um_s2", "Along-track deceleration change (µm/s²)"))


def force_receipt(force_path, conditions):
    """Replay the native AMPS audit before using a case in a contrast."""
    # The same study helper is used when the HWM14 cases are launched. Load it
    # here so CLI help remains available without the local study workspace.
    if str(STUDY) not in sys.path:
        sys.path.insert(0, str(STUDY))
    from goce_snapshot_compare import evaluate

    case = force_path.parents[2]
    archive = case.parents[1]
    manifest_path = archive / "run-manifest.json"
    manifest = read_json(manifest_path)
    if (manifest["ranks_per_case"], manifest["threads_per_rank"]) != (RANKS, 1):
        raise ValueError(f"Unexpected parallel runtime in {manifest_path}")
    deck = archive / "flight.in"
    native_conditions = dict(conditions, species_number_density_m3={
        f"{name}_NRLMSIS": number for name, number in conditions["species_number_density_m3"].items()
    })
    # Recheck all windows, including the velocity selected by each height
    # convention, even when plotting a previously audited AMPS archive.
    (audit,) = evaluate(case.parent, native_conditions, mpi_ranks=RANKS,
                        wall=manifest["wall"], deck_path=deck,
                        deck_sha256=manifest["flight_input_sha256"],
                        mesh_sha256=manifest["mesh_sha256"], require_components=True)
    force = read_json(force_path)
    seed = audit["seed"]
    sources = (force_path, manifest_path, deck, case / "goce.bdf", case / "run.status",
               *(force_path.with_name(name) for name in
                 ("force-history.jsonl", "force-components.jsonl", "drag-coefficient-test.dat")))
    return force, observable(force, conditions), set(range(seed, seed + RANKS)), sources


def read_runs(roots, arc=None, partial=False):
    """Audit both height branches at each matched anchor or two-orbit epoch."""
    designs = [load_design(root) for root in roots]
    manifests = [read_json(root / "run-manifest.json") for root in roots]
    track_path = roots[0] / "wind-track.json"
    if (tuple(d["altitude_convention"] for d in designs) != ALTITUDES
            or digest(track_path) != digest(roots[1] / "wind-track.json")):
        raise ValueError("Expected the WGS84 and geopotential controls with identical wind tracks")
    tracks = {(row["case"], row["altitude_convention"]): row for row in read_json(track_path)}
    job_maps = [{job["anchor"]: (root, job) for job in design["jobs"]}
                for root, design in zip(roots, designs)]
    if any(set(jobs) != set(ANCHORS) for jobs in job_maps):
        raise ValueError("Both wind experiments must cover the two reference epochs")
    epochs = ANCHORS
    input_roots = list(roots)
    if arc is not None:
        from goce_hwm14_arc import EPOCHS

        setup = load_design(arc)
        if (tuple(setup["epoch_grid"]) != EPOCHS or tuple(setup["altitude_conventions"]) != ALTITUDES
                or setup["historical_runs"] != [str(root) for root in roots]
                or digest(arc / "wind-track.json") != digest(track_path)):
            raise ValueError("The new arc and historical runs refer to different designs")
        for job in setup["jobs"]:
            jobs = job_maps[ALTITUDES.index(job["variant"])]
            if job["anchor"] in jobs:
                raise ValueError(f"Duplicate force case at {job['anchor']}")
            jobs[job["anchor"]] = (arc, job)
        if any(set(jobs) != set(EPOCHS) for jobs in job_maps):
            raise ValueError("The force design must cover all 50 epochs in both branches")
        epochs = EPOCHS
        input_roots.append(arc)
        manifests.append(read_json(arc / "run-manifest.json"))
    for key in ("executable_sha256", "mesh_sha256", "species_sha256", "wall",
                "ranks_per_case", "threads_per_rank"):
        if any(manifest[key] != manifests[0][key] for manifest in manifests[1:]):
            raise ValueError(f"Wind runs disagree on {key}")

    rows = []
    sources = {}
    used_seeds = set()
    for anchor in epochs:
        entries = [jobs[anchor] for jobs in job_maps]
        if partial and any(not (root / job["case"] / job["case"] / "metrics.json").is_file()
                           for root, job in entries):
            # A transient run.status can predate the durable force audit.
            # Partial reporting includes only matched, fully audited triplets.
            continue
        pair = [job for _, job in entries]
        baseline_force, baseline_conditions = (
            Path(pair[0][name]) for name in ("baseline_force", "baseline_conditions"))
        if (baseline_force != Path(pair[1]["baseline_force"])
                or baseline_conditions != Path(pair[1]["baseline_conditions"])):
            raise ValueError(f"Wind cases lack a common corotation reference at {anchor}")
        conditions = read_json(baseline_conditions)
        cases = [(COROTATION, baseline_force, baseline_conditions, None)]
        for root, job in entries:
            case = root / job["case"]
            cases.append((job["variant"], case / job["case"] / "PT/plots/force.json",
                          case / "conditions.json", set(job["rank_seeds"])))

        for name, force_path, settings_path, expected_seeds in cases:
            settings = read_json(settings_path)
            for key in ("simulated_density_kg_m3", "species_number_density_m3", "along_grf",
                        "mass_kg", "wall_K", "alpha", "mesh_sha256", "msis_result"):
                if settings[key] != conditions[key]:
                    raise ValueError(f"Unmatched {key} for {name} at {anchor}")
            force, metrics, seeds, audited_sources = force_receipt(force_path, settings)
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
            for key in ("mass_density_kg_m-3", "species"):
                if force["inflow"][key] != native_reference["inflow"][key]:
                    raise ValueError(f"Native force aggregates differ on {key} at {anchor}")
            # Rendering the archived MSIS float can change the last few bits
            # of the original deck literal. The matched conditions were
            # compared exactly above. Allow only the independently audited
            # serialization difference (at most 4.55e-13 K) in the force.
            if not math.isclose(force["inflow"]["temperature_k"], native_reference["inflow"]["temperature_k"],
                                rel_tol=0.0, abs_tol=5e-13):
                raise ValueError(f"Native force aggregates differ on temperature_k at {anchor}")
            if force["gas_surface_interaction"] != native_reference["gas_surface_interaction"]:
                raise ValueError(f"Native force records have a different wall at {anchor}")
            row = {"epoch": anchor, "convention": name, "run_seed": min(seeds),
                   "speed_m_s": force["inflow"]["speed_m_s"],
                   "speed_change_m_s": track["speed_change_m_s"],
                   "angle_change_deg": track["angle_change_deg"], **metrics}
            if arc is not None:
                row["utc"] = conditions["utc"]
            rows.append(row)
            for source in (*audited_sources, settings_path):
                sources[str(source)] = digest(source)
    for root in input_roots:
        for file in ("design.json", "run-manifest.json", "wind-track.json"):
            source = root / file
            sources[str(source)] = digest(source)
    return rows, sources


def differences(rows):
    """Use each run's own covariance, including for the direct height contrast."""
    values = {(row["epoch"], row["convention"]): row for row in rows}
    result = []
    for epoch in sorted({row["epoch"] for row in rows}):
        for name, reference in CONTRASTS:
            left, right = (values[epoch, label] for label in (name, reference))
            row = {"epoch": epoch, "convention": name, "reference": reference}
            if "utc" in left:
                row["utc"] = left["utc"]
            for field, sigma, _ in METRICS:
                row[field] = left[field] - right[field]
                row[sigma] = math.hypot(left[sigma], right[sigma])
            result.append(row)
    return result


def arc_summary(rows):
    """Time-average each contrast with covariance-aware independent-epoch errors."""
    result = []
    for name, reference in CONTRASTS:
        pairs = [row for row in rows if (row["convention"], row["reference"]) == (name, reference)]
        times = [datetime.fromisoformat(row["utc"]) for row in pairs]
        gaps = [(end - start).total_seconds() for start, end in zip(times, times[1:])]
        if not gaps or any(gap <= 0 for gap in gaps):
            raise ValueError("Time averaging requires increasing UTC times")
        duration = (times[-1] - times[0]).total_seconds()
        # Trapezoidal weights on the observed UTC grid are valid for averages
        # over the complete simulated interval only. No estimate bridges gaps.
        weights = [(left + right) / (2 * duration) for left, right in zip([0, *gaps], [*gaps, 0])]
        for field, sigma, _ in METRICS:
            values = [row[field] for row in pairs]
            peak = max(pairs, key=lambda row: abs(row[field]))
            result.append({
                "convention": name, "reference": reference, "quantity": field, "epochs": len(pairs),
                "start_utc": pairs[0]["utc"], "end_utc": pairs[-1]["utc"],
                "duration_s": duration, "min": min(values), "max": max(values),
                "peak_abs_epoch": peak["epoch"], "peak_signed": peak[field],
                "time_average": math.fsum(w * v for w, v in zip(weights, values)),
                "time_average_conditional_sigma": math.sqrt(math.fsum(
                    (w * row[sigma])**2 for w, row in zip(weights, pairs))),
            })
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
        panel.grid(axis="x", color="#dddddd")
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
    fig.savefig(path.with_suffix(".eps"))
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)


def plot_arc(path, rows, contrasts, partial):
    """Plot absolute forces and their paired changes against UTC time."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import dates, pyplot as plt

    colors = ("#0072b2", "#d55e00", "#00866a")
    absolute_names = ("WGS84", "Geopotential", "Corotation")
    absolute_series = tuple((convention, None) for convention in (*ALTITUDES, COROTATION))
    contrasts_names = ("WGS84 − corotation", "Geopotential − corotation", "Geopotential − WGS84")
    absolute_labels = ("Effective drag area (m²)", "Along-track\ndeceleration (µm/s²)")
    contrast_labels = ("Effective drag area change (m²)", "Along-track\ndeceleration change (µm/s²)")
    titles = ("GOCE drag with both HWM14 height conventions", "GOCE wind and height sensitivity")
    utc = [datetime.fromisoformat(row["utc"]) for row in rows]
    start, end = min(utc), max(utc)
    margin = (end - start) * 0.04
    for index, data in enumerate((rows, contrasts)):
        fig, panels = plt.subplots(2, figsize=(10.4, 6.2), sharex=True)
        panel_labels = absolute_labels if index == 0 else contrast_labels
        for (field, sigma, _), ylabel, panel in zip(METRICS, panel_labels, panels):
            labels, series_keys = (absolute_names, absolute_series) if index == 0 else (contrasts_names, CONTRASTS)
            for label, color, (name, reference) in zip(labels, colors, series_keys):
                series = [row for row in data if (row["convention"], row.get("reference")) == (name, reference)]
                times = [datetime.fromisoformat(row["utc"]) for row in series]
                # Leave incomplete runs as individual timestamps. Joining them
                # would imply interpolation across epochs with no matched result.
                panel.errorbar(times, [row[field] for row in series], yerr=[row[sigma] for row in series],
                               ls="none" if partial else "-", lw=0.9, marker="o", ms=2.5,
                               capsize=1.6, elinewidth=0.7, color=color, label=label)
            if index == 1:
                panel.axhline(0, color="#595f62", lw=0.8)
            panel.set_ylabel(ylabel)
            panel.grid(axis="y", color="#e3e5e7", lw=0.7)
            panel.spines["top"].set_visible(False)
            panel.spines["right"].set_visible(False)
        panels[0].legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.20), frameon=False)
        panels[-1].set_xlabel("28–29 October 2013 (UTC)")
        panels[-1].set_xlim(start - margin, end + margin)
        panels[-1].xaxis.set_major_locator(dates.MinuteLocator(byminute=(0, 30), tz=timezone.utc))
        panels[-1].xaxis.set_major_formatter(dates.DateFormatter("%d %H:%M", tz=timezone.utc))
        title = titles[index] + (" (partial audit)" if partial else "")
        fig.suptitle(title, y=0.985, fontsize=15, fontweight="semibold")
        fig.text(0.5, 0.025, "Error bars show one standard deviation conditional on independent impacts and seeds.",
                 ha="center", fontsize=9, color="#42494d")
        fig.subplots_adjust(left=0.13, bottom=0.15, right=0.98, top=0.86, hspace=0.14)
        target = path / ("force-timeseries" if index == 0 else "height-contrasts")
        fig.savefig(target.with_suffix(".pdf"))
        fig.savefig(target.with_suffix(".png"), dpi=300)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wgs84", type=Path, help="directory of the WGS84 run")
    parser.add_argument("geopotential", type=Path, help="directory of the geopotential run")
    parser.add_argument("output", type=Path, help="new directory for the matched comparison")
    parser.add_argument("--arc", type=Path, help="the new two-orbit run with both altitude conventions")
    parser.add_argument("--partial", action="store_true", help="report only the audited complete-epoch matches")
    args = parser.parse_args()
    if args.partial and args.arc is None:
        parser.error("--partial requires --arc")
    arc = args.arc.resolve() if args.arc is not None else None
    rows, sources = read_runs([args.wgs84.resolve(), args.geopotential.resolve()], arc, args.partial)
    contrasts = differences(rows)
    args.output.mkdir()
    write_table(args.output / "matched-forces.csv", rows)
    write_table(args.output / "height-contrasts.csv", contrasts)
    manifest = {
        "inputs_sha256": sources,
        "report_source_sha256": digest(Path(__file__)),
        "force_audit_source_sha256": digest(STUDY / "goce_snapshot_compare.py"),
        "uncertainty": "One standard deviation conditional on independent impacts and distinct seeds. "
                       "The two corotation differences share one baseline. The direct height difference "
                       "uses only the two wind runs.",
    }
    if arc is None:
        plot_contrasts(args.output / "height-contrasts", contrasts)
    else:
        if not args.partial:
            write_table(args.output / "time-average.csv", arc_summary(contrasts))
        plot_arc(args.output, rows, contrasts, args.partial)
        manifest.update(partial=args.partial, complete_epochs=len(rows) // 3,
                        utc_grid=[row["utc"] for row in rows if row["convention"] == COROTATION],
                        native_height_convention="unresolved")
    write_json(args.output / "comparison-manifest.json", manifest)


if __name__ == "__main__":
    main()
