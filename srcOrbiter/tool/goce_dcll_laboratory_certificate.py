#!/usr/bin/env python3
"""Bound a wall-temperature diffuse/CLL mixture against Appar Figure 8."""

import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import k as KB_J_K

from audit_dcll import OXYGEN_MASS_KG, load_beam
from goce_nasa_laboratory import digest, write_csv, write_json

GSI = Path("/data/vtenishe/goce/processed/gas-surface-interaction")
DEFAULT_FIGURE = GSI / "benchmarks/dcll-appar-figure8/figure8-readback.csv"
DEFAULT_TABLE = GSI / "coefficients/dcll-table-3.csv"
FIGURE_SHA256 = "e521227c4a4b43febf3ca6d5367bd6bf611b85ef588cdc4a2e93964417e82c95"
TABLE_SHA256 = "ca3959b120fa165f592d8292a48463673d530f46de00b0cb1f765addf45cd3bd"
PUBLISHER_PDF_SHA256 = "e794627e5ac77c4618280f0a89de22e4231e28ce3129eb315a296a370af5b79e"
CURVES = {"published_DCLL": "Published DCLL trace", "published_MD_readable_subset": "Readable MD markers"}
MIN_TAIL_SPEED_KM_S = 2.0


@dataclass(frozen=True)
class Point:
    velocity: float
    velocity_radius: float
    ordinate: float
    ordinate_radius: float

    @property
    def absolute_velocity_range(self):
        return max(0., abs(self.velocity) - self.velocity_radius), abs(self.velocity) + self.velocity_radius


def load_points(path):
    if digest(path) != FIGURE_SHA256:
        raise ValueError("Appar Figure 8 readback hash differs from the pinned source")
    groups = {key: [] for key in CURVES}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            if row["component"] != "transverse":
                continue
            groups[row["series"]].append(Point(*(float(row[key]) for key in (
                "x_km_s_or_energy_ratio", "x_raster_half_width", "peak_scaled_density", "y_raster_half_width"))))
    if any(len(points) < 2 or len({p.velocity for p in points}) != len(points) for points in groups.values()):
        raise ValueError("Missing or duplicate Figure 8 transverse points")
    return groups


def log_ratio_bound(far_min, near_max, thermal_sigma, extra_half_width=0.0):
    """Upper log density ratio for a centered Gaussian probability mixture.

    All speeds are absolute and in a common unit. Extra width can describe
    arbitrary positive normalized averaging over each interval, including
    unequal bins, or a common bound on magnitude of component drifts when
    combined with binning via the triangle inequality. The far support
    must lie outside the near support, including that extra allowance.
    """
    far_min -= extra_half_width
    near_max += extra_half_width
    if not (thermal_sigma > 0 and extra_half_width >= 0 and far_min > near_max >= 0):
        raise ValueError("The Gaussian-mixture bound requires separated support and positive temperature")
    return -(far_min - near_max) * (far_min + near_max) / (2 * thermal_sigma**2)


def point_bounds(group, series, thermal_sigma):
    # A within-series ratio cancels one constant ordinate scale, even if
    # different series used different peak normalizations. Fix the center
    # anchor by the x coordinate alone. Each eligible tail point is scored.
    anchor = min(group, key=lambda point: abs(point.velocity))
    if anchor.ordinate - anchor.ordinate_radius <= 0:
        raise ValueError("The near-peak readback uncertainty includes zero")
    near_max = anchor.absolute_velocity_range[1]
    for point in group:
        if abs(point.velocity) < MIN_TAIL_SPEED_KM_S or point.ordinate <= point.ordinate_radius:
            continue
        far_min = point.absolute_velocity_range[0]
        lower_ratio = (point.ordinate - point.ordinate_radius) / (anchor.ordinate + anchor.ordinate_radius)
        upper_ratio = (point.ordinate + point.ordinate_radius) / (anchor.ordinate - anchor.ordinate_radius)
        bound = log_ratio_bound(far_min, near_max, thermal_sigma)
        # Include the unknown common upper bound on extra half-width only as
        # a sensitivity scale. No point is treated as a proven bin average.
        # A finite-width explanation at this tail would need at least this
        # additional range to escape the conservative point-support bound.
        gap = math.log(lower_ratio) - bound
        extra_width = max(0., thermal_sigma**2 * gap / (far_min + near_max))
        yield dict(series=series, transverse_km_s=point.velocity, tail_min_abs_km_s=far_min,
                   anchor_km_s=anchor.velocity, anchor_max_abs_km_s=near_max,
                   digitized_ordinate_ratio=point.ordinate / anchor.ordinate,
                   digitized_ratio_lower=lower_ratio, digitized_ratio_upper=upper_ratio,
                   mixture_point_ratio_upper=math.exp(bound), lower_to_upper_ratio=math.exp(gap),
                   minimum_extra_halfwidth_km_s=extra_width,
                   violates_point_density_envelope=(gap > 0))


def plot_certificate(output, rows, thermal_sigma):
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.9), sharey=True)
    for ax, (series, name) in zip(axes, CURVES.items()):
        data = sorted((r for r in rows if r["series"] == series), key=lambda row: abs(row["transverse_km_s"]))
        x = np.asarray([abs(r["transverse_km_s"]) for r in data])
        y = np.asarray([r["digitized_ordinate_ratio"] for r in data])
        err_lo = y - np.asarray([r["digitized_ratio_lower"] for r in data])
        err_hi = np.asarray([r["digitized_ratio_upper"] for r in data]) - y
        ax.errorbar(x, y, yerr=[err_lo, err_hi], fmt=".", ms=4, color="#147488", elinewidth=.6,
                    label="Figure 8 readback")
        ax.scatter(x, [r["mixture_point_ratio_upper"] for r in data], s=9, marker="_", color="#9b4b27",
                   label="Thermal mixture upper bound")
        ax.set_yscale("log")
        ax.set_xlabel("Absolute transverse speed (km/s)")
        ax.set_title(name)
        ax.grid(axis="y", color="#e7e5e3", linewidth=.6)
        ax.legend(loc="lower left", frameon=False, fontsize=8)
    axes[0].set_ylabel("Density relative to the near-zero marker")
    fig.tight_layout()
    for suffix in ("png", "eps", "pdf"):
        fig.savefig(output / f"dcll-transverse-mixture-bound.{suffix}", dpi=360)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--figure", type=Path, default=DEFAULT_FIGURE)
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    args = parser.parse_args()
    beam, table_hash = load_beam(args.table)
    if table_hash != TABLE_SHA256:
        raise ValueError("The Appar Table 3 hash differs from the pinned readback")
    groups = load_points(args.figure)
    thermal_sigma = math.sqrt(KB_J_K * beam.temperature_k / OXYGEN_MASS_KG) / 1000
    rows = [r for series, group in groups.items() for r in point_bounds(group, series, thermal_sigma)]
    args.output.mkdir(parents=True, exist_ok=False)
    write_csv(args.output / "dcll-transverse-mixture-bound.csv", rows)
    summary = dict(figure_readback_sha256=FIGURE_SHA256, table3_sha256=TABLE_SHA256,
                   source_doi="10.1016/j.ast.2025.111550", source_publisher_pdf_sha256=PUBLISHER_PDF_SHA256,
                   temperature_k=beam.temperature_k, gas_mass_kg=OXYGEN_MASS_KG,
                   wall_thermal_sigma_km_s=thermal_sigma, incident_transverse_velocity_km_s=0.0,
                   selection_min_abs_tail_km_s=MIN_TAIL_SPEED_KM_S, script_sha256=digest(Path(__file__)),
                   comparisons={})
    for series in CURVES:
        data = [r for r in rows if r["series"] == series]
        if not data:
            raise ValueError(f"No readable far-tail values for {series}")
        summary["comparisons"][series] = dict(
            scored_points=len(data), above_point_bound=sum(r["violates_point_density_envelope"] for r in data),
            strongest_lower_to_upper_ratio=max(r["lower_to_upper_ratio"] for r in data),
            strongest_required_extra_halfwidth_km_s=max(r["minimum_extra_halfwidth_km_s"] for r in data))
    summary["scope"] = ("Necessary single-marginal bound for stationary-wall flat-frame CLL/diffuse mixtures. "
                        "The plot's bin widths, full MD sample and reference normalization are unavailable.")
    write_json(args.output / "provenance.json", summary)
    plot_certificate(args.output, rows, thermal_sigma)
    print(json.dumps(summary["comparisons"], indent=2))


if __name__ == "__main__":
    main()
