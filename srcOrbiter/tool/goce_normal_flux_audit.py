#!/usr/bin/env python3
"""Check the production Orbiter face kernel against independent quadrature."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np

BOLTZMANN = 1.3806503e-23  # AMPS constants.h, J/K.
ROOT = Path(__file__).resolve().parents[2]
# An archived 28 October development state. Read only the input inflow table.
GOCE_RECEIPT = (ROOT / "test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/N500-rep1"
                / "two-orbits-025/two-orbits-025/PT/plots/force.json")


def integrate(drift, order, nodes):
    """Integrate the positive-speed moment directly, independent of erf/series."""
    lower, upper = max(0, drift - 10), drift + 10
    if upper <= lower:
        return 0.0
    x, quadrature_weights = nodes
    speed = lower + (upper - lower) * (x + 1) / 2
    integrand = speed**order * np.exp(-(speed - drift)**2) / np.sqrt(np.pi)
    return float((upper - lower) / 2 * (quadrature_weights @ integrand))


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sampler", type=Path, help="optional linked native velocity sampler")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    inflow = json.loads(GOCE_RECEIPT.read_text())["inflow"]
    temperature = inflow["temperature_k"]
    mass = inflow["species"][0]["mass_kg"]
    thermal_speed = 1 / np.sqrt(mass / (2 * BOLTZMANN * temperature))
    axis = np.array([1.0, 0, 0])
    tests = []
    drifts = (-20, -10, -9.9999999, -9.9999, -9.99, -9.951, -9.95, -9.949, -9, -8,
              -4, -1.0, -0.01, 0, 0.01, 1, 4, 9, 9.99, 10, 10.01, 20)
    for drift in drifts:
        for tangent in (0.0, 9.98, 10.02, 20.0):
            tests.append((f"drift={drift}:tangent={tangent}", 1.0, temperature, mass,
                          thermal_speed * np.array([-drift, tangent, 0]), axis, 1.0))
    for density, temp, species_mass, normal in (
            (-1.0, temperature, mass, axis), (1.0, 0.0, mass, axis),
            (1.0, temperature, 0.0, axis), (1.0, temperature, mass, 2 * axis)):
        tests.append(("invalid", density, temp, species_mass, np.zeros(3), normal, 0.0))
    for species in inflow["species"]:
        for side, normal in enumerate(np.vstack([np.eye(3), -np.eye(3)])):
            # A rectangular test box with sides 2, 3 and 5 metres.
            tests.append((species["name"], species["number_density_m-3"], temperature,
                          species["mass_kg"], inflow["velocity_m_s"], normal, [15, 10, 6][side % 3]))
    tests.append(("zero_last_species", 0.0, temperature, mass, [0, 0, 0], axis, 15.0))
    prompts = "".join(" ".join(format(v, ".17g") for v in (n, t, m, *u, *normal)) + "\n"
                      for _, n, t, m, u, normal, _ in tests)
    process = subprocess.run([str(args.probe.resolve())], input=prompts, text=True, check=True,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    values = list(csv.reader(io.StringIO(process.stdout)))
    if len(values) != len(tests):
        raise RuntimeError("Unexpected probe result length")
    nodes = np.polynomial.legendre.leggauss(160)
    rows = []
    for (label, density, temp, species_mass, velocity, normal, area), (valid, rate) in zip(tests, values):
        rate = float(rate)
        if label == "invalid":
            if valid != "0" or rate != 0:
                raise RuntimeError("Invalid input was not rejected")
            continue
        if valid != "1":
            raise RuntimeError(f"Valid input rejected for {label}")
        beta = np.sqrt(species_mass / (2 * BOLTZMANN * temp))
        drift = -beta * float(np.dot(velocity, normal))
        reference = density / beta * integrate(drift, 1, nodes)
        error = abs(rate / reference - 1) if reference else (float("inf") if rate else 0.0)
        if error > 2e-8:
            raise RuntimeError(f"Face rate disagreement for {label}: {rate}, {reference}, {error}")
        rows.append(dict(case=label, nx=normal[0], ny=normal[1], nz=normal[2],
                         normal_inward_drift_thermal_units=drift,
                         flux_m2_s=rate, quadrature_m2_s=reference, relative_error=error,
                         area_m2=area, rate_s=rate*area, quadrature_rate_s=reference*area))
    write_csv(args.output / "face-flux.csv", rows)
    species_rows = []
    for species in inflow["species"]:
        face = [row for row in rows if row["case"] == species["name"]]
        rate = sum(row["rate_s"] for row in face)
        expected = sum(row["quadrature_rate_s"] for row in face)
        species_rows.append(dict(species=species["name"], rate_s=rate, quadrature_rate_s=expected,
                                 relative_error=abs(rate/expected - 1)))
    write_csv(args.output / "goce-species-aggregate.csv", species_rows)

    sampler_rows = []
    if args.sampler:
        sampler_drifts = (-4.0, -1.0, 0.0, 1.0, 4.0, -0.01121134, 0.30678313, 10.0)
        seeds = [1234771 + 19*i for i in range(len(sampler_drifts))]
        sample_input = "".join(f"{seed} {temperature:.17g} {mass:.17g} {drift:.17g}\n"
                               for seed, drift in zip(seeds, sampler_drifts))
        sampled = subprocess.run([str(args.sampler.resolve())], input=sample_input, text=True,
                                 check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
        readback = list(csv.reader(io.StringIO(sampled.stdout)))
        if len(readback) != len(seeds):
            raise RuntimeError("Unexpected sampler result count")
        for drift, seed, read in zip(sampler_drifts, seeds, readback):
            if int(read[0]) != seed:
                raise RuntimeError("Sampler seed receipt differs")
            count = int(read[1])
            flux = integrate(drift, 1, nodes)
            for moment, sample in enumerate(map(float, read[2:4]), start=1):
                reference = integrate(drift, moment + 1, nodes)/flux
                variance = integrate(drift, 2*moment + 1, nodes)/flux - reference**2
                error = (sample - reference)/np.sqrt(variance/count)
                if abs(error) > 5:
                    raise RuntimeError(f"Sampler moment differs by {error} standard errors")
                sampler_rows.append(dict(drift=drift, seed=seed, samples=count, moment=moment,
                                         value=sample, quadrature=reference, standard_errors=error))
        write_csv(args.output / "sampler-moments.csv", sampler_rows)
    paths = [GOCE_RECEIPT, args.probe, ROOT/"srcOrbiter/NormalFlux.h",
             ROOT/"srcOrbiter/BoundaryInjection.cpp", Path(__file__)]
    if args.sampler:
        paths.append(args.sampler)
    (args.output / "receipt.json").write_text(json.dumps({
        "face_cases": len(rows), "invalid_cases": len(tests) - len(rows),
        "max_face_relative_error": max(row["relative_error"] for row in rows),
        "species": len(species_rows), "max_species_relative_error": max(
            row["relative_error"] for row in species_rows),
        "sampler_moments": len(sampler_rows),
        "max_sampler_standard_errors": max((abs(row["standard_errors"]) for row in sampler_rows), default=None),
        "sha256": {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths},
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
