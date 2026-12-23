#!/usr/bin/env python3
"""Check the linked silica velocity CDFs and coarse joint probabilities."""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import integrate, optimize, stats

from compare_experimental_beams import DATA, KB, MASS, PINNED, read_case, runs, write_table
from audit_dcll import load_beam
from plot_plate_scattering import QUANTILES, metric


def marginal_oracles(beam, incoming):
    """CDFs in units of the wall most probable speed.

    Normal speed is a weighted sum of an independent half-normal and
    Rice draw. The signed tangential projections are Gaussian. Computing
    these probabilities avoids sampling a second copy of the AMPS law.
    """
    an, at = beam.alpha_n, beam.alpha_t
    folded = stats.halfnorm(scale=an * beam.diffuse[0] / math.sqrt(2))
    rice_sigma = math.sqrt(an / 2)
    drift = abs(incoming[0]) * math.sqrt(1 - an)
    rice = stats.rice(drift / rice_sigma, scale=(1 - an) * beam.impulsive[0] * rice_sigma)

    def normal_cdf(speed):
        if speed <= 0:
            return 0.0
        value, error = integrate.quad(
            lambda x: folded.pdf(x) * rice.cdf(speed - x),
            0, speed, epsabs=1e-11, epsrel=1e-11,
        )
        if error > 1e-10:
            raise ValueError("Normal velocity quadrature did not converge")
        return value

    def normal_quantile(p):
        high = 1.0
        while normal_cdf(high) < p:
            high *= 2
        return optimize.brentq(lambda x: normal_cdf(x) - p, 0, high)

    quantiles = [normal_quantile]
    for axis in (1, 2):
        scale = math.hypot(at * beam.diffuse[axis],
                           (1 - at) * beam.impulsive[axis] * math.sqrt(at)) / math.sqrt(2)
        drift = (1 - at)**1.5 * beam.impulsive[axis] * incoming[axis]
        quantiles.append(stats.norm(loc=drift, scale=scale).ppf)
    return quantiles


def verify(campaign, data, output):
    plan = json.loads((campaign / "plan.json").read_text())
    if (plan["deck_sha256"] != runs.sha(campaign / runs.DECK.name)
            or plan["deck_sha256"] != runs.sha(runs.DECK)
            or plan["matrix"] != list(map(list, runs.matrix()))):
        raise ValueError("Expected the original oxygen-beam case matrix and runtime input")
    coeff_path = "coefficients/dcll-table-3.csv"
    beam, coeff_digest = load_beam(data / coeff_path)
    if coeff_digest != PINNED[coeff_path]:
        raise ValueError("Table 3 calibration has changed")
    row = next(case for case in runs.matrix() if case[0] == "dcll-silica")
    source = campaign / row[0]
    native = []
    _, events, _ = read_case(source, row, None, beam, native)
    if not all(x["pass"] for x in native):
        raise ValueError("Original native silica checks failed")
    summary = json.loads((source / "wall-summary.json").read_text())
    thermal_speed = math.sqrt(2 * KB * beam.temperature_k / MASS)
    incoming = np.asarray(summary["incoming_m_s"]) / thermal_speed
    # The independent tangential distributions are defined in the incident
    # plane. The plate records velocity in that plane for the silica case.
    if incoming[1] <= 0 or abs(incoming[2]) > 1e-12:
        raise ValueError("Silica velocity record does not align with the incident plane")
    # The transverse incoming velocity vanishes by this frame definition.
    # The tolerance above admits only roundoff in the output projection.
    incoming[2] = 0.0
    oracles = marginal_oracles(beam, incoming)
    sample = events / thermal_speed
    medians = [quantile(0.5) for quantile in oracles]
    meta = dict(model="dcll-silica", angle_deg=beam.incidence_deg)
    checks = []

    def count_check(name, count, probability):
        # Reuse the plate's probability screen and binomial standard error.
        # The joint screens test only these eight predeclared regions.
        se = math.sqrt(probability * (1 - probability) / len(sample))
        metric(checks, meta, name, count / len(sample), probability, se)

    for axis, name in enumerate(("normal", "in_plane", "transverse")):
        for p in QUANTILES:
            count_check(f"cdf_{name}_{p:g}", np.count_nonzero(sample[:, axis] <= oracles[axis](p)), p)
    side = sample > medians
    octants = np.bincount(side @ [4, 2, 1], minlength=8)
    for category, count in zip(itertools.product("01", repeat=3), octants):
        count_check("joint_median_" + "".join(category), count, 0.125)
    output.mkdir(parents=True, exist_ok=False)
    write_table(output / "velocity-probabilities.csv", checks)
    passed = sum(x["pass"] for x in checks)
    report = dict(
        impacts=len(sample), original_silica_checks=len(native),
        passed=passed, total=len(checks), maximum_absolute_standardized_error=max(
            abs(x["standardized_error"]) for x in checks
        ),
        median_speed_m_s=(np.asarray(medians) * thermal_speed).tolist(),
        median_axis_order=["normal", "in_plane", "transverse"],
        joint_cell_counts=octants.tolist(),
        scope="Numerical check of the stated folded-normal independent-phase sampler",
        campaign_plan_sha256=runs.sha(campaign / "plan.json"),
        run_receipt_sha256=runs.sha(source / "run.json"),
        coefficient_table_sha256=coeff_digest,
    )
    (output / "results.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{passed}/{len(checks)} velocity-probability checks passed")
    return passed == len(checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    raise SystemExit(0 if verify(args.campaign, args.data, args.output) else 1)
