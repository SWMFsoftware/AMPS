#!/usr/bin/env python3
"""Test candidate outward mappings of the signed Appar Figure 8 normal law."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import i0e, ndtr, roots_legendre

from audit_dcll import load_beam
from compare_dcll_beam import shape_error
from goce_dcll_laboratory_certificate import (
    DEFAULT_FIGURE, DEFAULT_TABLE, FIGURE_SHA256, TABLE_SHA256,
)
from goce_nasa_laboratory import digest


def normal_density(beam, velocity_km_s, order):
    """Integrate over the unchanged Rice radius after each outward mapping.

    The signed total is bR + G, with R Rice distributed and G an
    independent centered normal. The alternative fold before addition
    is bR + |G|. Rejection conditions bR + G on positive support. Folding
    the total maps both signs to their magnitude. These define three
    different laws with no fitted parameters.
    """
    alpha = beam.alpha_n
    c = beam.thermal_speed / 1000
    noise = c * alpha * beam.diffuse[0] / math.sqrt(2)
    rise = c * (1-alpha) * beam.impulsive[0]
    sigma = math.sqrt(alpha / 2)
    drift = math.sqrt(1-alpha) * abs(beam.incident[0]) / beam.thermal_speed
    cap = drift + 12*sigma
    nodes, weights = roots_legendre(order)

    def rice_quadrature(upper):
        # Stable exp(-r²/2s² - d²/2s²) I0(rd/s²) using exp(-x) I0(x).
        half = 0.5 * np.asarray(upper)
        radius = half[..., None] * (nodes + 1)
        pdf = (radius / sigma**2 * np.exp(-0.5*((radius-drift) / sigma)**2)
               * i0e(radius * drift / sigma**2))
        return radius, pdf * half[..., None] * weights

    def normal_pdf(value):
        return np.exp(-0.5 * (value / noise)**2) / (noise * math.sqrt(2 * math.pi))

    radius, mass = rice_quadrature(cap)
    outward_mass = float(ndtr(radius*rise/noise) @ mass)
    if abs(float(np.sum(mass))-1) > 2e-11 or not 0 < outward_mass < 1:
        raise ValueError("Rice quadrature failed probability accounting")
    z = velocity_km_s[:, None]
    signed_positive = normal_pdf(z-rise*radius) @ mass
    signed_negative = normal_pdf(-z-rise*radius) @ mass
    # The diffuse term folded before addition has support z >= bR.
    # Move the upper integration endpoint rather than applying a jump
    # to a fixed Rice grid so refinement can check the boundary accurately.
    r_limit, mass_limit = rice_quadrature(np.minimum(velocity_km_s/rise, cap))
    folded_diffuse = 2 * np.sum(normal_pdf(z-rise*r_limit)*mass_limit, axis=1)
    return {
        "fold_diffuse_term": folded_diffuse,
        "condition_signed_total_positive": signed_positive/outward_mass,
        "fold_signed_total": signed_positive+signed_negative,
    }, 1-outward_mass


def run(figure, table, output):
    beam, table_hash = load_beam(table)
    if digest(figure) != FIGURE_SHA256 or table_hash != TABLE_SHA256:
        raise ValueError("Require the pinned Figure 8 and Table 3 readbacks")
    with figure.open(newline="") as stream:
        reference = np.array([tuple(float(r[k]) for k in
            ("x_km_s_or_energy_ratio", "peak_scaled_density", "x_raster_half_width", "y_raster_half_width"))
            for r in csv.DictReader(stream) if (r["component"], r["series"]) == ("normal", "published_DCLL")])
    x, y, dx, dy = reference.T
    # Reuse the original comparison's three-raster-width exclusion of
    # the trace tips. All three candidates use the same visible columns.
    keep = (x >= x[0] + 3*dx[0]) & (x <= x[-1] - 3*dx[0])
    grid = np.linspace(0, 25, 5001)
    densities, rejected = normal_density(beam, grid, 160)
    checked, rejected_check = normal_density(beam, grid, 320)
    if abs(rejected-rejected_check) > 2e-11:
        raise ValueError("Normal support quadrature did not converge")
    results = {}
    quadrature_threshold = 2e-10  # absolute probability density (km/s)^-1
    for key, values in densities.items():
        error = float(np.max(np.abs(checked[key]-values)))
        if error > quadrature_threshold:
            raise ValueError(f"Normal density quadrature did not converge for {key}: {error}")
        area = float(np.trapz(values, grid))
        if abs(area-1) > 1e-6:
            raise ValueError(f"Normal density mass check failed for {key}: {area}")
        scaled = values / values.max()
        results[key] = dict(
            **shape_error(x[keep], y[keep], dx[keep], dy[keep], grid, scaled),
            density_at_zero_per_km_s=float(values[0]), finite_grid_integral=area,
            quadrature_max_abs_delta_per_km_s=error,
        )
    output.mkdir(parents=True)
    with (output / "conditional-normal-densities.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["normal_km_s", *densities])
        writer.writerows(zip(grid, *densities.values()))
    summary = {
        "scope": "Printed marginal shape sensitivity. Figure 8 original bins and samples were unavailable.",
        "figure_sha256": FIGURE_SHA256, "table_sha256": TABLE_SHA256,
        "analysis_sha256": digest(Path(__file__)),
        "figure_columns_scored": int(keep.sum()),
        "signed_total_nonoutward_mass": rejected,
        "results": results,
    }
    (output / "normal-mapping.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--figure", type=Path, default=DEFAULT_FIGURE)
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    args = parser.parse_args()
    run(args.figure, args.table, args.output)
