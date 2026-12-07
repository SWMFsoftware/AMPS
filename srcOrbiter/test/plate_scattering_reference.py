#!/usr/bin/env python3
"""Generate the flat-plate reference from the input and theoretical scattering laws.

The module also holds the case catalogue of the benchmark: read_cases() checks that the runtime input
defines exactly the 40 model and incidence cases (10 models x 4 angles). The analyzer srcOrbiter/tool/plot_plate_scattering.py
uses it. The nightly test (MakefileTest/Table, test_flat-plate-scattering) starts each case directly as
"mpiexec -n 4 ../amps -i ../flat-plate-scattering.in -case NAME" from run_test_flat-plate-scattering/NAME.
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

from plate_scattering_theory import diffuse, theory
from sphere_drag_check import case_parameters, parse_input, resolve_case

# Frozen benchmark constants from input/species.input (H2O), constants.AtomicData.h
# (_AMU_), and constants.h (Kbol), in kg and J/K respectively.
MASS = 18 * 1.66053906660e-27
KB = 1.3806503e-23
COMPONENTS = ("normal", "tangential", "transverse")
QUANTILES = (0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99)

INPUT_NAME = "flat-plate-scattering.in"
MODELS = ("adsorption", "specular", "diffuse", "maxwell", "cll", "quasi-specular-cll",
          "quasi-specular-nocilla", "quasi-specular-schamberg", "quasi-specular-nocilla-hs", "dria")
ANGLES = (0, 45, 75, 85)  # incidence from the inward normal [deg]; 85 is near-grazing


def read_cases(path):
    """The len(MODELS) x len(ANGLES) cases of the runtime input, in input order, with incidence, sample count
    and seed."""
    app = parse_input(path).find("application", "orbiter")
    names = [b.name for b in app.blocks if b.kind == "case"]
    expected = {f"{model}-{angle:02d}" for model in MODELS for angle in ANGLES}
    if len(names) != len(expected) or set(names) != expected:
        raise ValueError(f"{path} must define exactly the {len(expected)} model and incidence combinations")
    cases = []
    for name in names:
        model, suffix = name.rsplit("-", 1)
        run = resolve_case(path, name).find("run").keys
        angle = float(run["wall_angle_deg"])
        if angle != int(suffix):
            raise ValueError(f"{name} has inconsistent wall_angle_deg")
        cases.append(dict(name=name, directory=name, model=model, angle_deg=angle,
                          samples=int(run["wall_samples"]), seed=int(run["wall_seed"])))
    return cases


def reference_solution(path, case):
    p = case_parameters(path, case["name"], "H2O")
    speed = np.linalg.norm(p["velocity"])
    angle = math.radians(case["angle_deg"])
    thermal_speed = math.sqrt(2*KB*p["wall_temperature"]/MASS)
    incoming = speed/thermal_speed*np.array([-math.cos(angle), math.sin(angle), 0.0])
    kernel = theory(p["model"], incoming, thermal_speed, p)
    flux = p["density"]*speed*math.cos(angle)
    stress = MASS*flux*thermal_speed*(incoming-kernel.mean)
    row = dict(case=case["name"], samples=case["samples"], seed=case["seed"],
               pressure_pa=-stress[0], shear_pa=stress[1], transverse_stress_pa=stress[2])
    # Maxwell quantiles describe the continuous diffuse branch. Adsorption has
    # no outgoing velocity and the specular point mass is fixed by its mean.
    continuous = diffuse() if p["model"] == "maxwell" else kernel
    row["maxwell_diffuse_fraction"] = kernel.diffuse_fraction
    for i, component in enumerate(COMPONENTS):
        row["mean_"+component] = kernel.mean[i]
        row["second_moment_"+component] = kernel.second[i]
        for q in QUANTILES:
            row[f"q_{component}_{q:g}"] = continuous.quantile[i](q) if continuous.quantile else None
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = [reference_solution(args.input, case) for case in read_cases(args.input)]
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
