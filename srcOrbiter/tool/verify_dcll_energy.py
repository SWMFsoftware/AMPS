#!/usr/bin/env python3
"""Enclose the offline diffuse–CLL beam energy tail with deterministic binning."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import signal, special

from audit_dcll import VARIANTS, analytic, load_beam


def cdf_average(edges, radius_edges, masses, conditional, radius_bin_width=1):
    """Bound a symmetric-window CDF that decreases with effective radius."""
    lower = np.empty_like(edges)
    upper = np.empty_like(edges)
    missing = max(0.0, 1.0 - float(masses.sum()))
    if missing > 5e-12 or masses.sum() > 1.0 + 5e-12 or (masses < 0).any():
        raise ValueError("Radius quadrature lost probability mass")
    for start in range(0, len(edges), 128):
        part = slice(start, start + 128)
        # These radii bracket all histories within each bin. A sum of two
        # independent radii can extend by twice the original radius step.
        f = conditional(edges[part, None], radius_edges[None, :])
        lower[part] = f[:, radius_bin_width:] @ masses
        upper[part] = f[:, :-radius_bin_width] @ masses + missing
    return lower, upper


def normal_cdfs(beam, radius_bins, limits, speed):
    alpha = beam.alpha_n
    drift = abs(beam.incident[0]) * np.sqrt(1.0 - alpha) / beam.thermal_speed
    rice_sigma = np.sqrt(alpha / 2)
    radius = np.linspace(0, drift + 12*rice_sigma, radius_bins + 1)
    cdf = special.chndtr((radius/rice_sigma)**2, 2, (drift/rice_sigma)**2)
    # The discarded centered Gaussian-radius tail is at most exp(-72).
    # The final tail allowance dominates this and CDF roundoff.
    cdf = np.clip(np.maximum.accumulate(cdf), 0.0, 1.0)
    masses = np.diff(cdf)
    shifts = radius * (1-alpha) * beam.impulsive[0] / speed
    diffuse_scale = alpha * beam.diffuse[0] / speed

    def folded(limit, shift):
        return special.erf(np.maximum(0.0, (limit - shift) / diffuse_scale))

    def signed(limit, shift):
        z = np.sqrt(2.0) / diffuse_scale
        return special.ndtr(z * (limit - shift)) - special.ndtr(z * (-limit - shift))

    return {True: cdf_average(limits, shifts, masses, folded),
            False: cdf_average(limits, shifts, masses, signed)}


def transverse_shared_cdfs(a, b, radius_bins, limits):
    # The shifted radius here is a sum of independent Rayleigh draws.
    # Form the distribution of the sum of their integer radius bin indices.
    edge = np.linspace(0, np.sqrt(72.0)*max(a, b), radius_bins + 1)
    first = np.diff(-np.expm1(-(edge / a)**2))
    second = np.diff(-np.expm1(-(edge / b)**2))
    masses = np.maximum(0.0, signal.fftconvolve(first, second))
    radius = np.arange(len(masses) + 2) * edge[1]

    def conditional(limit, r):
        quotient = np.ones((len(limit), r.shape[1]))
        np.divide(limit, r, out=quotient, where=r > 0)
        return (2.0 / np.pi) * np.arcsin(np.minimum(1.0, quotient))

    # Each ray can extend by one bin, so the sum can extend by two bins.
    return cdf_average(limits, radius, masses, conditional, radius_bin_width=2)


def tail_from_cdfs(lower_cdfs, upper_cdfs):
    """Return the integer-bin enclosure on P(sum of the squared velocities > 1)."""
    count = len(lower_cdfs[0])

    def tail(cdfs, threshold):
        masses = []
        for cdf in cdfs:
            if np.min(np.diff(cdf)) < -5e-12 or cdf.min() < -5e-12 or cdf.max() > 1.0 + 5e-12:
                raise ValueError("Invalid component energy CDF")
            cdf = np.maximum.accumulate(np.clip(cdf, 0.0, 1.0))
            masses.append(np.diff(cdf, prepend=0.0, append=1.0))
        total = signal.fftconvolve(signal.fftconvolve(masses[0], masses[1]), masses[2])
        if abs(float(total.sum()) - 1.0) > 5e-12 or total.min() < -5e-12:
            raise ValueError("Integer-bin convolution lost probability mass")
        return float(total[threshold:].sum())

    # If the floored sum is at least count then the actual sum is at least
    # one. If the floored sum is at most count - 3 then it is less than one.
    # Continuous normal and in-plane components give zero equality mass in
    # the beam. A larger CDF puts more probability at smaller energies.
    rounding = 5e-12
    return [max(0.0, tail(upper_cdfs, count) - rounding),
            min(1.0, tail(lower_cdfs, count-2) + rounding)]


def tail_enclosures(beam, bins, threshold):
    speed = np.linalg.norm(beam.incident) / beam.thermal_speed * np.sqrt(threshold)
    limits = np.sqrt(np.arange(1, bins+1) / bins)
    normal = normal_cdfs(beam, bins // 2, limits, speed)
    alpha = beam.alpha_t
    a = alpha * np.asarray(beam.diffuse[1:]) / speed
    b = (1-alpha) * np.asarray(beam.impulsive[1:]) * np.sqrt(alpha) / speed
    sigma = np.hypot(a, b) / np.sqrt(2.0)
    mean_v = ((1-alpha)**1.5 * beam.impulsive[1] * beam.incident[1]
              / (beam.thermal_speed * speed))
    inplane = special.ndtr((limits-mean_v)/sigma[0]) - special.ndtr((-limits-mean_v)/sigma[0])
    independent = special.erf(limits / (np.sqrt(2.0)*sigma[1]))
    transverse = {True: transverse_shared_cdfs(a[1], b[1], bins//2, limits),
                  False: (independent, independent)}
    return {
        name: tail_from_cdfs((normal[fold][0], inplane, transverse[shared][0]),
                             (normal[fold][1], inplane, transverse[shared][1]))
        for name, fold, shared in VARIANTS
    }


def visible_tail(readback):
    with readback.open(newline="") as src:
        points = np.array([
            tuple(float(row[key]) for key in ("x_km_s_or_energy_ratio", "peak_scaled_density",
                                              "x_raster_half_width", "y_raster_half_width"))
            for row in csv.DictReader(src)
            if row["component"] == "energy_ratio" and row["series"] == "published_DCLL"
        ])
    if points.ndim != 2 or len(points) < 200 or not np.isfinite(points).all():
        raise ValueError("Expected the digitized DCLL energy trace")
    x, y, dx, dy = points.T
    if (np.diff(x) <= 0).any() or (dx <= 0).any() or (dy <= 0).any() or not x[0] < 1 < x[-1]:
        raise ValueError("Expected ordered energy ratio points with raster half-widths and E=1 in range")
    if not np.allclose(np.diff(x), np.diff(x)[0], rtol=1e-9, atol=0.0):
        raise ValueError("Expected the energy curve to occupy consecutive raster columns")
    low, high = np.maximum(0.0, y - dy), y + dy

    def integrate_split(yy, split):
        first = x < split
        second = x > split
        yy_at_split = np.interp(split, x, yy)
        below = np.trapz(np.r_[yy[first], yy_at_split], np.r_[x[first], split])
        above = np.trapz(np.r_[yy_at_split, yy[second]], np.r_[split, x[second]])
        return below, above

    below, above = integrate_split(y, 1.0)
    # An affine horizontal calibration multiplies both areas by the same
    # Jacobian. Only the shifted location of the E=1 split affects the ratio.
    lo_split, hi_split = 1.0 - max(dx), 1.0 + max(dx)
    low_tail, high_tail = integrate_split(low, hi_split)[1], integrate_split(high, lo_split)[1]
    low_body, high_body = integrate_split(low, lo_split)[0], integrate_split(high, hi_split)[0]
    bounds = [low_tail / (high_body + low_tail), high_tail / (low_body + high_tail)]
    return {
        "displayed_energy_ratio_interval": [float(x[0]), float(x[-1])],
        "energy_ratio_end_raster_half_width": float(dx[-1]),
        "displayed_end_density_peak_scaled": float(y[-1]),
        "conditional_fraction_above_1_on_visible_interval": float(above / (below+above)),
        "conditional_fraction_raster_bounds": [float(bound) for bound in bounds],
        # For P(E>1)=p, q=P(E>1 | displayed), h=P(E>xmax) and l=P(E<xmin),
        # p=q(1-h-l)+h. The minimum h allowed by the band occurs at l=0
        # and its largest q. The published fraction is approximate.
        "minimum_unplotted_upper_tail_if_total_fraction_is_0_18":
            float(max(0.0, (0.18-bounds[1])/(1.0-bounds[1]))),
    }


def physical_gates(beam):
    unscaled_incident = beam.incident / beam.thermal_speed
    a = beam.alpha_n * beam.diffuse[0]
    b = (1-beam.alpha_n) * beam.impulsive[0]
    checks = {}
    for name, fold, shared in VARIANTS:
        # At equilibrium the initial well-independent normal radius is
        # Rayleigh. Adding the Rice drift with complementary variance
        # preserves that radius law. Its mean is sqrt(pi)/2 and E[R²]=1.
        normal_energy_ratio = a*a/2 + b*b + (a*b if fold else 0.0)
        expectation = analytic(beam, unscaled_incident, fold, shared)
        tangential_energy_ratio = expectation["equilibrium_tangential_energy_ratio"]
        checks[name] = {
            "beam_inward_probability": expectation["nonoutward_fraction"],
            "equilibrium_normal_energy_ratio": normal_energy_ratio,
            "equilibrium_tangential_energy_ratio": tangential_energy_ratio,
            "beam_outward_support": "PASS" if fold else "FAIL",
            "stationary_equilibrium_flux_necessary_moments": "FAIL" if (
                abs(normal_energy_ratio - 1) > 1e-12 or abs(tangential_energy_ratio - 1) > 1e-12
            ) else "PASS",
        }
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coefficient_table", type=Path)
    parser.add_argument("figure8_readback", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--bins", type=int, default=8192)
    args = parser.parse_args()
    if args.bins < 1024 or args.bins % 4:
        parser.error("Use a grid of at least 1024 bins and divisible by four")
    beam, table_hash = load_beam(args.coefficient_table)
    visible = visible_tail(args.figure8_readback)
    cutoff = visible["displayed_energy_ratio_interval"][1]
    results = {}
    for label, threshold in (("total_energy_above_incident", 1.0), ("beyond_visible_trace", cutoff)):
        coarse = tail_enclosures(beam, args.bins // 2, threshold)
        fine = tail_enclosures(beam, args.bins, threshold)
        results[label] = {"threshold": threshold, "coarse": coarse, "fine": fine}
        for name, fine_bounds in fine.items():
            coarse_bounds = coarse[name]
            if max(fine_bounds[0], coarse_bounds[0]) > min(fine_bounds[1], coarse_bounds[1]):
                raise ValueError(f"Disjoint grid bounds for {name} at energy ratio {threshold}")
            if np.diff(fine_bounds)[0] > np.diff(coarse_bounds)[0] + 5e-12:
                raise ValueError(f"Grid refinement widened the bounds for {name} at {threshold}")
    with args.output.open("x") as out:
        json.dump({
            "table_sha256": table_hash,
            "figure8_readback_sha256": hashlib.sha256(args.figure8_readback.read_bytes()).hexdigest(),
            "analysis_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "fine_energy_grid_bins": args.bins,
            "fine_radius_grid_bins": args.bins // 2,
            "figure8_visible_energy": visible,
            "independent_component_binning": results,
            "necessary_physical_gates": physical_gates(beam),
        }, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
