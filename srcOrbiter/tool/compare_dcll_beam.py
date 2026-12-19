#!/usr/bin/env python3
"""Compare the four audited diffuse–CLL samplers with Appar Fig. 8."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, __version__ as pillow_version
from scipy import ndimage, special, __version__ as scipy_version

import audit_dcll


PUBLISHER_PDF = "1-s2.0-S1270963825016141-main.pdf"
PDF_SHA256 = "e794627e5ac77c4618280f0a89de22e4231e28ce3129eb315a296a370af5b79e"
FIGURE_PAGE = 11
RASTER_SIZE = (1750, 1550)
LABELS = ("Table 2", "Folded normal, independent phases",
          "Signed normal, shared phase", "Signed normal, independent phases")


@dataclass(frozen=True)
class Panel:
    key: str
    xlabel: str
    crop: tuple
    x_pixels: tuple
    x_values: tuple
    y_pixels: tuple
    marker_width: int
    marker_legend_left: int
    bin_range: tuple
    figure_range: tuple


# Pixel centers of major labeled ticks in the publisher's embedded raster.
# In panel (d) the labeled x ticks 0 and 1 determine the affine map.
PANELS = (
    Panel("normal", "Normal velocity (km/s)", (100, 0, 797, 599),
          (100, 273.5, 447.5, 621.5, 796), (-5, 0, 5, 10, 15),
          (598, 487, 376.5, 266, 156, 45.5), 21, 575, (-8, 16, 240), (-5, 9)),
    Panel("in_plane", "In-plane velocity (km/s)", (1034, 0, 1732, 599),
          (1034.5, 1173.5, 1313.5, 1452.5, 1591.5, 1731), (-5, 0, 5, 10, 15, 20),
          (575.5, 465, 354.5, 243.5, 133.5, 23.5), 21, 1550, (-15, 24, 390), (-4, 17)),
    Panel("transverse", "Transverse velocity (km/s)", (100, 789, 797, 1387),
          (100, 273.5, 447.5, 621.5, 796), (-10, -5, 0, 5, 10),
          (1385.5, 1274.5, 1163.5, 1053.5, 943.5, 832.5), 21, 610, (-12, 12, 240), (-5.7, 5.7)),
    Panel("energy_ratio", "Reflected to incident energy ratio", (1023, 795, 1725, 1396),
          (1198.5, 1548.5), (0, 1), (1394.5, 1283.5, 1172.5, 1061.5, 950.5, 839.5),
          18, 1490, (0, 4, 400), (-0.07, 1.5)),
)


def publisher_image(source):
    """Extract the actual figure object without rendering or resampling the page."""
    if source.suffix.lower() == ".zip":
        with ZipFile(source) as archive:
            pdf = archive.read(PUBLISHER_PDF)
    else:
        pdf = source.read_bytes()
    digest = hashlib.sha256(pdf).hexdigest()
    if digest != PDF_SHA256:
        raise ValueError(f"The pixel calibration requires the archived publisher PDF, got {digest}")
    with tempfile.TemporaryDirectory(prefix="dcll-figure8-") as directory:
        directory = Path(directory)
        pdf_path = directory / PUBLISHER_PDF
        pdf_path.write_bytes(pdf)
        page = str(FIGURE_PAGE)
        subprocess.run(["pdfimages", "-f", page, "-l", page, "-png", str(pdf_path),
                        str(directory / "figure8")], check=True)
        images = list(directory.glob("figure8-*.png"))
        if len(images) != 1:
            raise ValueError("Expected one embedded image on the Figure 8 page")
        with Image.open(images[0]) as image:
            if image.size != RASTER_SIZE:
                raise ValueError(f"Figure 8 raster must have dimensions {RASTER_SIZE}")
            return np.array(image.convert("RGB"))


def digitize(rgb, panel):
    """Extract the blue fit and a conservative set of readable red MD squares."""
    left, top, right, bottom = panel.crop
    red, green, blue = rgb[top:bottom, left:right].transpose(2, 0, 1)
    x_fit = np.polyfit(panel.x_pixels, panel.x_values, 1)
    y_values = np.linspace(0, 1, len(panel.y_pixels))
    y_fit = np.polyfit(panel.y_pixels, y_values, 1)
    # Half-pixel sampling plus one pixel for locating the ticks and axes.
    dx = 1.5*abs(x_fit[0]) + np.max(abs(np.polyval(x_fit, panel.x_pixels) - panel.x_values))
    dy = 1.5*abs(y_fit[0]) + np.max(abs(np.polyval(y_fit, panel.y_pixels) - y_values))
    footprint = np.ones((3, 3), dtype=bool)
    blue_pixels = (blue > 220) & (red < 88) & (green < 88)
    labels, _ = ndimage.label(blue_pixels, structure=footprint)
    blue_sizes = np.bincount(labels.ravel())[1:]
    if blue_sizes.size < 2 or max(blue_sizes) < 3000:
        raise ValueError(f"Could not separate the blue Figure 8 fit from the legend in {panel.key}")
    trace = labels == (blue_sizes.argmax() + 1)
    blue_points = []
    for column in np.flatnonzero(trace.any(axis=0)):
        ys = np.flatnonzero(trace[:, column]) + top
        x = float(np.polyval(x_fit, column + left))
        y = np.polyval(y_fit, ys)
        y_center = (y.min() + y.max()) / 2
        blue_points.append((x, y_center, dx, (y.max() - y.min()) / 2 + dy))
    curve = np.asarray(blue_points)
    if len(curve) < 200 or not 0.97 <= curve[:, 1].max() <= 1.03:
        raise ValueError(f"Unexpected blue fit extent or peak for {panel.key}")

    red_pixels = (red > 150) & (green < 90) & (blue < 90)
    labels, _ = ndimage.label(red_pixels, structure=footprint)
    md_points = []
    for count, (rows, columns) in zip(np.bincount(labels.ravel())[1:], ndimage.find_objects(labels)):
        width = columns.stop - columns.start
        height = rows.stop - rows.start
        center_x = left + (columns.start + columns.stop - 1) / 2
        center_y = top + (rows.start + rows.stop - 1) / 2
        if abs(width - panel.marker_width) > 1 or abs(height - panel.marker_width) > 1:
            continue
        if count < 0.75*width*height or center_y >= bottom - height / 2:
            continue
        if center_x > panel.marker_legend_left and center_y < top + 75:
            continue
        md_points.append((np.polyval(x_fit, center_x), np.polyval(y_fit, center_y),
                          dx + 2*abs(x_fit[0]), dy + 2*abs(y_fit[0])))
    if len(md_points) < 5:
        raise ValueError(f"Too few readable MD markers in {panel.key}")
    return curve, np.asarray(sorted(md_points))


def compute_histograms(beam, sample_count, seed):
    """Accumulate two independent samples, each paired across sampler variants."""
    grids = [np.linspace(lo, hi, nb + 1) for lo, hi, nb in (p.bin_range for p in PANELS)]
    count_shape = (2, len(audit_dcll.VARIANTS))
    counts = [np.zeros(count_shape + (len(edges) - 1,), dtype=np.int64) for edges in grids]
    outside = np.zeros(count_shape, dtype=np.int64)
    high_energy = outside.copy()
    inc = beam.incident / beam.thermal_speed
    inc_squared = np.dot(inc, inc)
    for replicate, child_seed in enumerate(np.random.SeedSequence(seed).spawn(2)):
        random = np.random.Generator(np.random.PCG64(child_seed))
        for start in range(0, sample_count, 100_000):
            block = min(100_000, sample_count - start)
            uniforms = ((random.bit_generator.random_raw((block, 12)) >> 12) + 0.5) * 2.0**-52
            for variant, (_, folded, shared) in enumerate(audit_dcll.VARIANTS):
                outgoing = audit_dcll.reflect(beam, inc, uniforms, folded, shared)
                energy_ratio = np.einsum("ij,ij->i", outgoing, outgoing) / inc_squared
                outside[replicate, variant] += np.count_nonzero(outgoing[:, 0] <= 0)
                high_energy[replicate, variant] += np.count_nonzero(energy_ratio > 1)
                velocity = outgoing * (beam.thermal_speed / 1000)
                for index, values in enumerate((*velocity.T, energy_ratio)):
                    counts[index][replicate, variant] += np.histogram(values, bins=grids[index])[0]
    return grids, counts, outside, high_energy


def gaussian_checks(beam, grids, counts, sample_count):
    """Check integrated tangent bin probabilities using independent Gaussian marginals."""
    alpha = beam.alpha_t
    thermal = beam.thermal_speed / 1000
    incident = beam.incident / 1000
    results = {}
    for axis, key in ((1, "in_plane"), (2, "transverse")):
        # Each projected radial draw is a centered normal. The out-of-plane
        # Gaussian reduction applies only when its two phases are independent.
        a = alpha * beam.diffuse[axis] * thermal
        b = (1 - alpha) * beam.impulsive[axis] * np.sqrt(alpha) * thermal
        mean = (1 - alpha) * beam.impulsive[axis] * np.sqrt(1 - alpha) * incident[axis]
        sigma = np.hypot(a, b) / np.sqrt(2)
        cdf = special.ndtr((grids[axis] - mean) / sigma)
        probability = np.diff(cdf)
        # A normal approximation to the binomial counting error is used
        # only for bins with at least 25 expected hits per replicate.
        selected = probability * sample_count >= 25
        variance = sample_count * probability[selected] * (1 - probability[selected])
        discrepancies = {}
        for i, (name, _, shared) in enumerate(audit_dcll.VARIANTS):
            if axis == 2 and shared:
                continue
            z = ((counts[axis][:, i, selected] - sample_count*probability[selected])
                 / np.sqrt(variance))
            discrepancies[name] = float(np.max(abs(z)))
        results[key] = {
            "analytic_mean_km_s": float(mean), "analytic_sigma_km_s": float(sigma),
            "checked_bins_per_replicate": int(selected.sum()),
            "max_absolute_standardized_bin_error": discrepancies,
        }
    return results


def shape_error(x, y, dx, dy, centers, curve):
    """Bracket the shape RMS using the calibrated raster and stroke widths."""
    central = np.interp(x, centers, curve)
    minmax = []
    for xx, width in zip(x, dx):
        inside = curve[(centers > xx - width) & (centers < xx + width)]
        endpoints = np.interp([xx - width, xx + width], centers, curve)
        values = np.concatenate((inside, endpoints))
        minmax.append((values.min(), values.max()))
    low, high = np.array(minmax).T
    lower = np.maximum.reduce((low - (y + dy), y - dy - high, np.zeros_like(y)))
    upper = np.maximum(abs(low - (y + dy)), abs(high - (y - dy)))
    return {
        "shape_rms": float(np.sqrt(np.mean((central - y)**2))),
        "raster_shape_rms_bounds": [float(np.sqrt(np.mean(value**2))) for value in (lower, upper)],
    }


def compare(output, grids, counts, digitized, total):
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), sharey=True)
    plt.rcParams["pdf.fonttype"] = 42
    lines = (("#007663", "-"), ("#a03da2", "--"), ("#a85c00", "-."), ("#52525b", ":"))
    results = {}
    with (output / "figure8-readback.csv").open("x", newline="") as reference_file, \
            (output / "sampled-densities.csv").open("x", newline="") as histogram_file:
        reference = csv.writer(reference_file)
        reference.writerow(("component", "series", "x_km_s_or_energy_ratio", "peak_scaled_density",
                            "x_raster_half_width", "y_raster_half_width"))
        hist = csv.writer(histogram_file)
        hist.writerow(("component", "variant", "bin_left_km_s_or_energy_ratio",
                       "bin_right_km_s_or_energy_ratio", "probability_density", "peak_scaled_density",
                       "replicate_1_count", "replicate_2_count"))
        for panel, ax, edges, rows, (curve, md) in zip(PANELS, axes.flat, grids, counts, digitized):
            x, y, dx, dy = curve.T
            for name, points in (("published_DCLL", curve), ("published_MD_readable_subset", md)):
                reference.writerows((panel.key, name, *point) for point in points)
            # Skip the antialiased stroke tips. Keep internal gaps out of the score.
            compare_mask = (x >= x[0] + 3*dx[0]) & (x <= x[-1] - 3*dx[0])
            xx, yy = x[compare_mask], y[compare_mask]
            ax.fill_between(x, y - dy, y + dy, color="#2760be", alpha=0.20, lw=0)
            ax.plot(x, y, color="#2760be", lw=1.6, label="Published DCLL (raster)")
            ax.scatter(md[:, 0], md[:, 1], color="#b33428", facecolors="none",
                       marker="s", s=15, lw=0.8, label="Published MD (readable markers)")
            centers = (edges[1:] + edges[:-1]) / 2
            density = rows.sum(axis=0) / (total*np.diff(edges))
            diagnostics = {}
            for index, (name, _, _) in enumerate(audit_dcll.VARIANTS):
                full = density[index] / density[index].max()
                rep = rows[:, index] / rows[:, index].max(axis=1, keepdims=True)
                resamples = [np.interp(xx, centers, subset) for subset in rep]
                diagnostics[name] = {
                    **shape_error(xx, yy, dx[compare_mask], dy[compare_mask], centers, full),
                    "shape_rms_in_each_replicate":
                        [float(np.sqrt(np.mean((result - yy)**2))) for result in resamples],
                    "probability_inside_histogram_grid": float(rows[:, index].sum() / total),
                }
                for i, (left, right, mass, relative) in enumerate(zip(edges[:-1], edges[1:], density[index], full)):
                    hist.writerow((panel.key, name, left, right, mass, relative, *rows[:, index, i]))
                color, style = lines[index]
                ax.plot(centers, full, style, color=color, lw=1.25, label=LABELS[index])
            results[panel.key] = {
                "source_x_extent": [float(x[0]), float(x[-1])],
                "blue_columns": len(curve), "readable_md_markers": len(md),
                "number_of_compared_columns": int(compare_mask.sum()),
                "maximum_raster_y_half_width": float(max(dy)),
                "x_raster_half_width": float(max(dx)),
                "variants": diagnostics,
            }
            ax.set(xlabel=panel.xlabel, xlim=panel.figure_range, ylim=(-0.023, 1.055))
            ax.grid(alpha=0.18)
            if panel.key == "energy_ratio":
                ax.axvline(1, color="0.5", lw=0.7)
    axes[0, 0].set_ylabel("Peak-scaled density")
    axes[1, 0].set_ylabel("Peak-scaled density")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 0.025), fontsize=9)
    fig.suptitle(r"Atomic O on silica at 5 eV, 60° from the normal, and 675 K", fontsize=14)
    fig.tight_layout(rect=(0, 0.13, 1, 0.95))
    fig.savefig(output / "dcll-figure8-comparison.pdf")
    fig.savefig(output / "dcll-figure8-comparison.png", dpi=190)
    plt.close(fig)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Archive21.zip or its published Appar PDF")
    parser.add_argument("coefficient_table", type=Path, help="archived Table 3 CSV")
    parser.add_argument("output", type=Path, help="new directory for plots and numerical records")
    parser.add_argument("--samples", type=int, default=2_000_000, help="draws per independent replicate")
    parser.add_argument("--seed", type=int, default=2026121821)
    args = parser.parse_args()
    if args.samples < 10_000 or args.seed < 0:
        parser.error("Use at least 10,000 samples per replicate and a nonnegative seed")
    beam, table_hash = audit_dcll.load_beam(args.coefficient_table)
    image = publisher_image(args.source)
    readback = [digitize(image, panel) for panel in PANELS]
    args.output.mkdir()
    grids, counts, inward, energy = compute_histograms(beam, args.samples, args.seed)
    total = 2 * args.samples
    results = compare(args.output, grids, counts, readback, total)
    marginal_checks = gaussian_checks(beam, grids, counts, args.samples)
    gaussian_passed = all(
        value <= 6
        for component in marginal_checks.values()
        for value in component["max_absolute_standardized_bin_error"].values()
    )
    with (args.output / "figure8-summary.json").open("x") as report:
        json.dump({
            "doi": audit_dcll.DOI, "figure": 8, "pdf_page": FIGURE_PAGE,
            "publisher_pdf_sha256": PDF_SHA256,
            "figure_rgb_sha256": hashlib.sha256(image.tobytes()).hexdigest(),
            "table_sha256": table_hash,
            "analysis_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "sampler_sha256": hashlib.sha256(Path(audit_dcll.__file__).read_bytes()).hexdigest(),
            "packages": {"numpy": np.__version__, "scipy": scipy_version,
                         "matplotlib": matplotlib.__version__, "pillow": pillow_version},
            "seed": args.seed, "rng": "PCG64 with SeedSequence children",
            "sample_count_per_variant": total, "beam": vars(beam),
            "figure_comparison": results,
            "gaussian_marginal_bin_checks": marginal_checks,
            "gaussian_marginal_bin_checks_status": "PASS" if gaussian_passed else "FAIL",
            "physical_diagnostics": {
                name: {
                    "nonoutward_fraction": float(inward[:, i].sum() / total),
                    "energy_above_incident_fraction": float(energy[:, i].sum() / total),
                    "equilibrium_tangential_energy_ratio": audit_dcll.analytic(
                        beam, beam.incident / beam.thermal_speed, fold, share
                    )["equilibrium_tangential_energy_ratio"],
                } for i, (name, fold, share) in enumerate(audit_dcll.VARIANTS)
            },
        }, report, indent=2, allow_nan=False)
        report.write("\n")
    raise SystemExit(0 if gaussian_passed else 1)


if __name__ == "__main__":
    main()
