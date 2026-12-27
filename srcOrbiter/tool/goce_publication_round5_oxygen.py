#!/usr/bin/env python3
"""Prepare and replay the two supplementary atomic-oxygen beam figures.

Use --prepare to collect the three portable CSVs and oxygen-receipts.json
from a checked AMPS archive. Calling render(tables_path, figures_path)
afterwards requires only the portable data, NumPy, Matplotlib and pdftops.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


RAW = "raw3d-comparison.csv"
HIST = "dcll-histograms.csv"
TRACE = "figure8-readback.csv"
RECEIPTS = "oxygen-receipts.json"
# These pins are for the four-rank linked beam runs. The independent
# equation-interpretation study uses different draws and sample counts.
TABLE_HASHES = {
    RAW: "67345a03cae3b241c40869fe7752a3d6dce8875dff573534d3d590c6148dd48c",
    HIST: "c313f0992eccb5b4bb8a15806899db9b030271b80c8d1534bd8cea8ef256928d",
    TRACE: "e521227c4a4b43febf3ca6d5367bd6bf611b85ef588cdc4a2e93964417e82c95",
}
RESULTS_HASH = "06c4602d7a3581aca43d3335ac03b6a406931c40f689200af629fcf3b8e22552"
# This file also carries the seven legible beam error bars. Pin the
# endpoints with the same care as the points and the histogram counts.
RECEIPTS_HASH = "4e2a507e7609306f8c192e83821853b72e25e207b169161815f17036de4c1cdc"
PANELS = {
    "normal": ("Normal velocity, km/s", (-5, 9), [-4, 0, 4, 8]),
    "in_plane": ("In-plane velocity, km/s", (-4, 17), [-4, 0, 4, 8, 12, 16]),
    "transverse": ("Transverse velocity, km/s", (-5.7, 5.7), [-4, -2, 0, 2, 4]),
    "energy_ratio": (r"Energy ratio, $E_f/E_i$", (-0.07, 1.5), [0, 0.5, 1, 1.5]),
}
BLUE = "#115783"
ORANGE = "#AA4612"
INK = "#1F2B32"
GRID = "#D9DFE3"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "legend.frameon": False,
    "legend.handletextpad": 0.5, "legend.columnspacing": 1.3,
    "figure.facecolor": "white", "savefig.facecolor": "white",
    "savefig.transparent": False, "pdf.fonttype": 42,
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Source digest mismatch for {path}")


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def column(records, key):
    return np.array([float(row[key]) for row in records])


def prepare(tables):
    """Capture the source lineage and all native output digests before export."""
    outputs = Path(__file__).resolve().parents[2] / "test_output/srcOrbiter"
    archive = outputs / "goce-experimental-walls-9Sw5nwct"
    replay = outputs / "goce-lab-paper-20261223-osx3sHrQ/oxygen-replay"
    sources = Path("/data/vtenishe/goce/processed/gas-surface-interaction")
    silica = sources / "benchmarks/dcll-appar-figure8"
    rough = sources / "benchmarks/oxygen-beam-xu-jorge"
    for report in (archive / "report", replay):
        verify(report / "results.json", RESULTS_HASH)
        for name in (RAW, HIST):
            verify(report / name, TABLE_HASHES[name])
    results = json.loads((archive / "report/results.json").read_text())
    for name, expected in results["reference_sha256"].items():
        verify(sources / name, expected)

    # Legacy results identify the native executable and the exact plate
    # input, then each individual receipt covers the wall-event history.
    # Include the smooth finite-well control in this provenance record even
    # though neither published figure contains this numerical control.
    beams = archive / "beams"
    verify(archive / "tree/amps", results["executable_sha256"])
    verify(beams / "plan.json", results["plan_sha256"])
    plan = json.loads((beams / "plan.json").read_text())
    verify(beams / "beam-oxygen.in", plan["deck_sha256"])
    histories = {}
    for case, model, angle, seed, n in plan["matrix"]:
        directory = beams / case
        receipt = json.loads((directory / "run.json").read_text())
        if (receipt["exit_status"], receipt["seed"], receipt["samples"]) != (0, seed, n):
            raise ValueError(f"Unexpected beam run {case}")
        for filename, expected in receipt["sha256"].items():
            verify(directory / filename, expected)
        histories[case] = dict(seed=seed, model=model, angle_deg=angle, samples=n,
                               receipt_sha256=digest(directory / "run.json"),
                               output_sha256=receipt["sha256"])

    # The paired AMPS table records the published accommodation estimates.
    # Preserve the source endpoints separately. An unreadable bar is absent
    # from the drawing, never an assumed zero-width experimental interval.
    reference = rows(rough / "jorge-figure-14.csv")
    alpha = [r for r in reference if r["y_quantity"] == "energy_accommodation"]
    model = {(r["material"], int(r["x"]), r["series"]): r for r in alpha}
    endpoints = {}
    for row in rows(archive / "report" / RAW):
        material = "FEP" if row["case"].startswith("raw-fep-") else "Alodine"
        angle = int(row["incidence_deg"])
        calculated = model[material, angle, "3D-RAW"]
        measured = model[material, angle, "beam_derived_estimate"]
        if (row["jorge_model"], row["beam_derived"]) != (calculated["y"], measured["y"]):
            raise ValueError(f"Figure 14 marker mismatch for {material} at {angle} degrees")
        if measured["plotted_low"] and measured["plotted_high"]:
            endpoints[row["case"]] = [float(measured[k]) for k in ("plotted_low", "plotted_high")]
    jorge = json.loads((rough / "manifest.json").read_text())["source"]
    appar = json.loads((silica / "figure8-summary.json").read_text())
    # The full-sample energy-tail fraction is independent of Figure 8's
    # axis limits. Check it from native velocities before writing it down.
    directory = beams / "dcll-silica"
    meta = json.loads((directory / "wall-summary.json").read_text())
    v = np.fromfile(directory / "wall-events.f64", dtype="=f8").reshape(meta["samples"], 3)
    ratio = np.einsum("ij,ij->i", v, v) * meta["mass_kg"] / (2 * 5 * 1.602176634e-19)
    derived = dict(archive=archive.name, replay=str(replay.relative_to(outputs)),
                   tables_sha256=TABLE_HASHES, results_sha256=RESULTS_HASH, results=results,
                   deck_sha256=plan["deck_sha256"], geometry_sha256=plan["geometry_sha256"],
                   histories=histories, mpi_ranks=plan["mpi_ranks"], threads=plan["threads"],
                   fig14_sources=jorge, fig14_readable_beam_endpoints=endpoints,
                   fig14_readback_bounds={r["series"]: float(r["y_readback_bound"]) for r in alpha},
                   fig8_source={k: appar[k] for k in ("doi", "figure", "pdf_page", "publisher_pdf_sha256")},
                   dcll_fraction_above_incident=float(np.mean(ratio > 1)))
    tables.mkdir(parents=True, exist_ok=True)
    for name in TABLE_HASHES:
        origin = (silica if name == TRACE else archive / "report") / name
        verify(origin, TABLE_HASHES[name])
        shutil.copyfile(origin, tables / name)
    (tables / RECEIPTS).write_text(json.dumps(derived, indent=2, sort_keys=True, allow_nan=False) + "\n")


def save(fig, output, name):
    # The PDF retains the complete TrueType font map. Conversion with
    # Poppler avoids lost minus signs in the local Matplotlib EPS backend.
    pdf = output / f"{name}.pdf"
    fig.savefig(pdf, metadata={"CreationDate": None})
    fig.savefig(output / f"{name}.png", dpi=600)
    plt.close(fig)
    subprocess.run(["pdftops", "-eps", "-level3", str(pdf), str(output / f"{name}.eps")], check=True)


def rough_surface(table, receipt, output):
    """Compare all escaped atoms with the two distinct Figure 14 series."""
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 4.4), sharex=True, sharey="row",
                             gridspec_kw={"height_ratios": [1.9, 1]})
    fig.subplots_adjust(left=0.13, right=0.98, bottom=0.14, top=0.815, hspace=0.12, wspace=0.10)
    for j, (key, label) in enumerate((("fep", "FEP"), ("alodine", "Alodine-coated aluminum"))):
        top, bottom = axes[:, j]
        series = [r for r in table if r["case"].startswith("raw-" + key)]
        angles = column(series, "incidence_deg")
        np.testing.assert_array_equal(angles, [0, 15, 30, 45, 60])
        alpha = column(series, "energy_accommodation")
        se = column(series, "mc_se")
        fitted = column(series, "jorge_model")
        beam = column(series, "beam_derived")
        np.testing.assert_allclose(alpha - fitted, column(series, "amps_minus_model"), atol=1e-15)
        for row, angle in zip(series, angles):
            bounds = receipt["fig14_readable_beam_endpoints"].get(row["case"])
            if bounds:
                top.vlines(angle, *bounds, lw=1.1, color="#63717B")
                top.hlines(bounds, angle - 0.9, angle + 0.9, lw=1.1, color="#63717B")
        # Open squares and the smaller filled marks remain separately
        # visible where two digitized series almost coincide.
        top.plot(angles, beam, "s", ms=6.5, color=INK, markerfacecolor="none", mew=0.9)
        top.plot(angles, fitted, "D--", ms=3.5, color=ORANGE, lw=1.1)
        top.errorbar(angles, alpha, yerr=se, fmt="o-", color=BLUE, ms=3.8, lw=1.15, capsize=2.5)
        top.set_title(label, weight="bold", fontsize=10)
        top.set_ylim(0.59, 0.86)
        top.set_yticks(np.arange(0.6, 0.86, 0.05))
        top.set_xlim(-4, 64)
        bottom.errorbar(angles, alpha - fitted, yerr=se, fmt="o", ms=4, color=BLUE,
                        lw=1.15, capsize=2.5)
        bottom.set_xticks(angles)
        bottom.set_ylim(-0.003, 0.031)
        bottom.set_yticks([0, 0.01, 0.02, 0.03])
        for ax in (top, bottom):
            ax.grid(axis="y", color=GRID, lw=0.6)
        bottom.axhline(0, color=INK, lw=0.7)
    axes[0, 0].set_ylabel(r"Energy accommodation, $\alpha_E$")
    axes[1, 0].set_ylabel("AMPS minus\npublished model")
    fig.text(0.555, 0.025, "Incidence from normal, deg", ha="center", fontsize=9.5)
    fig.legend(handles=[Line2D([], [], color=BLUE, marker="o", ms=4, label="AMPS, ±1 MC SE"),
                        Line2D([], [], color=ORANGE, marker="D", ms=4, ls="--", label="Published 3D-RAW"),
                        Line2D([], [], color=INK, marker="s", markerfacecolor="none", ls="",
                               label="Beam-derived estimate")], loc="upper center", ncol=3)
    save(fig, output, "raw3d-accommodation")


def silica(histograms, source, receipt, output):
    """Plot finite-range shape comparisons and retain recorded tail losses."""
    fig, axes = plt.subplots(2, 2, sharey=True, figsize=(6.5, 4.5))
    fig.subplots_adjust(left=0.11, right=0.972, bottom=0.12, top=0.888, wspace=0.12, hspace=0.40)
    samples = receipt["histories"]["dcll-silica"]["samples"]
    for ax, (key, (label, limits, ticks)) in zip(axes.flat, PANELS.items()):
        bins = [r for r in histograms if r["component"] == key]
        left, right = column(bins, "left"), column(bins, "right")
        centers = 0.5 * (left + right)
        counts = column(bins, "count")
        # Full count normalization leaves the omitted tails intact. Only
        # divide by the maximum for this descriptive comparison of shape.
        density = counts / (samples * (right - left))
        scaled = density / density.max()
        audit = receipt["results"]["dcll_shapes"][key]
        if samples - counts.sum() != audit["samples_outside_histogram"]:
            raise ValueError(f"Changed histogram exposure for {key}")
        np.testing.assert_allclose(density, column(bins, "density"), rtol=1e-12)
        np.testing.assert_allclose(scaled, column(bins, "peak_scaled"), rtol=1e-12)
        trace = [r for r in source if r["component"] == key and r["series"] == "published_DCLL"]
        md = [r for r in source if r["component"] == key and r["series"] == "published_MD_readable_subset"]
        x = column(trace, "x_km_s_or_energy_ratio")
        y = column(trace, "peak_scaled_density")
        dy = column(trace, "y_raster_half_width")
        # Recheck the historical equal-column RMS on the interior trace.
        # Interpolate only the model over the readback abscissas. The MD
        # overlay retains all legible markers, including baseline readbacks.
        dx = float(trace[0]["x_raster_half_width"])
        inside = (x >= x[0] + 3 * dx) & (x <= x[-1] - 3 * dx)
        residual = np.interp(x[inside], centers, scaled) - y[inside]
        np.testing.assert_allclose(np.sqrt(np.mean(residual**2)), audit["shape_rms"], rtol=1e-10)
        ax.fill_between(x, y - dy, y + dy, color="#F6D9C2", linewidth=0)
        ax.plot(centers, scaled, color=BLUE, lw=1.35, label="AMPS")
        ax.plot(x, y, "--", color=ORANGE, lw=1.35, label="Published diffuse–CLL")
        ax.plot(column(md, "x_km_s_or_energy_ratio"), column(md, "peak_scaled_density"), "s",
                markerfacecolor="none", color=INK, ms=4.2, mew=0.8, label="Published MD subset")
        if key == "energy_ratio":
            ax.axvline(1, ls=":", color=INK, lw=1)
        ax.set(xlim=limits, ylim=(-0.045, 1.06), xlabel=label, xticks=ticks)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.grid(axis="y", color=GRID, lw=0.6)
    fig.text(0.016, 0.5, "Peak-scaled density", rotation=90, va="center", fontsize=9.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="upper center")
    save(fig, output, "dcll-figure8")


def render(tables_path, figures_path):
    """Public figure-only entry point, independent of a local AMPS installation."""
    tables, figures = Path(tables_path), Path(figures_path)
    verify(tables / RECEIPTS, RECEIPTS_HASH)
    receipt = json.loads((tables / RECEIPTS).read_text())
    if receipt["tables_sha256"] != TABLE_HASHES or receipt["results_sha256"] != RESULTS_HASH:
        raise ValueError("The supplied receipts identify a different oxygen campaign")
    for name, expected in TABLE_HASHES.items():
        verify(tables / name, expected)
    figures.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        rough_surface(rows(tables / RAW), receipt, figures)
        silica(rows(tables / HIST), rows(tables / TRACE), receipt, figures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path)
    parser.add_argument("figures", type=Path)
    parser.add_argument("--prepare", action="store_true", help="extract tables from archived linked runs first")
    args = parser.parse_args()
    if args.prepare:
        prepare(args.tables)
    render(args.tables, args.figures)
