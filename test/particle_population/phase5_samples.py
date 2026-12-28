#!/usr/bin/env python3
"""Join sampled C16 plasma, spectra and optional sphere fluence to committed states."""

import argparse
import csv
from decimal import localcontext
import json
import math
from pathlib import Path

from phase5_metrics import case, p4, sample_steps, snapshot
from phase5_response import count, gate, require, settings, table
from phase5_wind_ledger import launch, number
from phase6_surface import charge_output, check_launch_cells, impact_ledger, surface_output


def budget(expected, found, spectrum, label):
    expected_count, expected_number = expected
    markers, population = found
    gate(markers == expected_count, f"{label}: sampled count {markers} differs from committed {expected_count}")
    difference = abs(population - expected_number)
    gate(difference <= p4.BALANCE_TOL * expected_number,
         f"{label}: sampled number and committed represented weight differ by {difference:.17g}")
    spectrum_total = math.fsum(spectrum)
    spectrum_error = abs(spectrum_total - population)
    gate(spectrum_error <= p4.SPECTRUM_TOL * population,
         f"{label}: spectrum sum and sampled number differ by {spectrum_error:.17g}")
    return dict(markers=markers, sampled_number=population, committed_number=expected_number,
                represented_error=difference / expected_number if expected_number else 0.,
                spectrum_number=spectrum_total, spectrum_error=spectrum_error / population if population else 0.,
                underflow_number=spectrum[0], overflow_number=spectrum[-1])


def committed_inventory(directory, steps, unit, *, sphere=False):
    initial, initial_weight, _, _ = launch(directory, steps, sphere=sphere)
    result = {0: {name: (initial, p4.nonnegative(initial_weight * unit)) for name in p4.SPECIES}}
    tags = dict(electron="electron", proton="ion")
    cols = ("push", *(f"{species}_{field}" for species in tags.values() for field in ("after", "weight_after")))
    for step, row in enumerate(table(directory / "population_wind_v1.tsv", cols), 1):
        require(count(row["push"], "push") == step <= steps, "invalid committed inventory clock")
        result[step] = {species: (count(row[f"{tag}_after"], "committed count"),
                                  p4.nonnegative(number(row[f"{tag}_weight_after"]) * unit))
                        for species, tag in tags.items()}
    require(len(result) == steps + 1, "incomplete committed inventory clock")
    return result


def score(directory, *, sphere=False):
    directory = Path(directory)
    steps, _, _, mode, _ = settings(directory / "run.in", sphere=sphere)
    config, _, deck, _ = case(directory, mode == "baseline", sphere=sphere)
    config["histogram_max_m_s"] = p4.nonnegative(deck["lunar_wind: setup"]["histogram_max_km_s"]) * 1000.
    require(config["histogram_max_m_s"] > 0, "missing spectrum range")
    log = (directory / "stdout.log").read_text(errors="replace").splitlines()
    setup = p4.single_receipt(log, "LUNAR_PILOT_SETUP")
    with localcontext() as precision:
        precision.prec = 36
        weight_unit = number(setup["marker_weight_unit"])
        require(weight_unit > 0, "invalid physical units per solver weight")
        states = committed_inventory(directory, steps, weight_unit, sphere=sphere)
    samples = sample_steps(config)
    if sphere:
        impacts = impact_ledger(log, steps)
        expected = {f"surface-{s}.csv" for s in samples}
        require(expected == {path.name for path in directory.glob("surface-*.csv")},
                "missing or extra surface samples")
        previous = (0, None, None)
    else:
        require(not p4.get_lines(log, "WIND_SPHERE_STEP") and not list(directory.glob("surface-*.csv")),
                "body-free run contains surface storage, contact or fluence outputs")
    for pattern, expected in (("plasma-*-r*.csv", {f"plasma-{s}-r{r}.csv" for s in samples for r in range(config["ranks"])}),
                              ("spectrum-*.csv", {f"spectrum-{s}.csv" for s in samples})):
        require(expected == {path.name for path in directory.glob(pattern)}, f"missing or extra {pattern} samples")
    grid = p4.mesh(config)
    require(len(grid) == 7680, "unexpected C16 sample tiling")
    coverage = None
    history = []
    for step in samples:
        cells, owners = snapshot(directory, step, config, grid)
        if coverage is None:
            coverage = owners
        require(owners == coverage, f"changed sample ownership at push {step}")
        bins = p4.spectrum_sample(directory / f"spectrum-{step}.csv", config)
        species = {}
        for tag in p4.SPECIES:
            values = [getattr(cell, tag) for cell in cells.values()]
            sampled = (sum(value[0] for value in values), math.fsum(value[1] for value in values))
            species[tag] = budget(states[step][tag], sampled, bins[tag], f"push {step} {tag}")
        row = dict(step=step, species=species)
        if sphere:
            if not step:
                check_launch_cells(cells, grid, config)
            surface_bins, collection = surface_output(directory, step, config, impacts[step], previous, weight_unit)
            charges = charge_output(cells, states[step], impacts[step], weight_unit, step)
            row["surface"] = dict(species=collection, **charges)
            previous = (step, impacts[step], surface_bins)
        history.append(row)
    maxima = {name: max(row["species"][tag][name] for row in history for tag in p4.SPECIES)
              for name in ("represented_error", "spectrum_error")}
    if sphere:
        maxima.update({name: max(row["surface"][name] for row in history)
                       for name in ("retained_charge_error_C", "total_charge_error_C")})
    label = "PASS" if sphere else "absent_body_free"
    return dict(status="PASS", path=str(directory), cells=len(grid), ranks=config["ranks"],
                marker_weight_unit=float(weight_unit), retained_charge=label,
                surface_fluence=label, maxima=maxima, history=history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--sphere", action="store_true")
    args = parser.parse_args()
    try:
        result = score(args.directory, sphere=args.sphere)
    except p4.Unavailable as issue:
        result = dict(status="SKIPPED", reason=str(issue))
    except ArithmeticError as issue:
        result = dict(status="FAIL", reason=str(issue))
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as issue:
        result = dict(status="ERROR", reason=str(issue))
    print(json.dumps(result, indent=2, allow_nan=False))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 3}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
