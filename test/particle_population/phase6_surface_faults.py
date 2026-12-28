#!/usr/bin/env python3
"""Plant receipt defects in private copies of a completed active sphere arm."""

import argparse
import csv
from decimal import Decimal
import io
import json
from pathlib import Path
import tempfile

from phase5_samples import score as score_samples
from phase5_wind_ledger import score as score_ledger


def change_hits(text, transform):
    lines = text.splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith("WIND_SPHERE_STEP "):
            row = line.split()
            if int(row[1]) > 0:
                lines[i] = transform(row)
    return "".join(lines)


def patch_hit(column, change):
    def transform(row):
        row[column] = str(change(Decimal(row[column])))
        return " ".join(row) + "\n"

    return lambda text: change_hits(text, transform)


def equal_and_opposite_hit_charge(text):
    def transform(row):
        # Change both physical inventories without changing the net
        # signed collected charge, signed store or marker census.
        row[4] = str(Decimal(row[4]) - Decimal("0.001"))
        row[5] = str(Decimal(row[5]) + Decimal("0.001"))
        return " ".join(row) + "\n"

    return change_hits(text, transform)


def patch_csv(text, edit):
    stream = io.StringIO(text)
    reader = csv.DictReader(stream)
    rows = list(reader)
    edit(rows)
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=reader.fieldnames, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def surface_bin(rows):
    return next(row for row in rows if row["species"] == "electron" and float(row["fluence_m2_inverse"]) > 0.)


def invert_fluence_sign(rows):
    hit = surface_bin(rows)
    hit["signed_charge_C_m2"] = str(-float(hit["signed_charge_C_m2"]))


def inflate_fluence(rows):
    # Preserve the per-bin charge conversion and change the integrated
    # collection. The signed-bin check alone cannot identify this fault.
    hit = surface_bin(rows)
    for key in ("fluence_m2_inverse", "signed_charge_C_m2"):
        hit[key] = str(2 * float(hit[key]))


def move_fluence(previous_csv):
    previous = list(csv.DictReader(io.StringIO(previous_csv)))
    anchor = surface_bin(previous)
    key = "species", "longitude_deg", "z_over_r"

    def transform(rows):
        source = next(row for row in rows if all(row[k] == anchor[k] for k in key))
        destination = next(row for row in rows if row["species"] == source["species"] and row is not source)
        # The angular grid has equal-area bins. Moving the cumulative
        # fluence can preserve the integrated quantity while erasing a hit.
        for name in ("fluence_m2_inverse", "signed_charge_C_m2"):
            destination[name] = str(Decimal(destination[name]) + Decimal(source[name]))
            source[name] = "0"

    return transform


def lost_spectrum_bin(rows):
    spectrum = next(row for row in rows if float(row["represented_particles"]) > 0.)
    spectrum["represented_particles"] = "0"


def retained_monopole(rows):
    rows[0]["rho_retained_C_m3"] = "1"


def retained_dipole(rows):
    # Choose equal-volume untouched cells so net charge is preserved.
    first = next(row for row in rows if float(row["rho_retained_C_m3"]) == 0.)
    second = next(row for row in rows if row is not first and row["width_m"] == first["width_m"]
                  and float(row["rho_retained_C_m3"]) == 0.)
    first["rho_retained_C_m3"] = "1"
    second["rho_retained_C_m3"] = "-1"


def mobile_charge(rows):
    rows[0]["rho_mobile_C_m3"] = "1"


def controls(directory):
    ledger = score_ledger(directory, sphere=True)
    samples = score_samples(directory, sphere=True)
    if ledger["mode"] == "baseline" or not all(ledger["surface_history"][1]["species"][name]["macro_count"]
                                               for name in ("electron", "proton")):
        raise ValueError("use an active sphere arm with both species collected on push 1")
    sampled_steps = [x["step"] for x in samples["history"]]
    if len(sampled_steps) < 3:
        raise ValueError("use a sphere arm with two or more post-launch samples")
    final = sampled_steps[-1]
    surface = f"surface-{final}.csv"
    prior_surface = directory / f"surface-{sampled_steps[-2]}.csv"
    plasma = f"plasma-{final}-r0.csv"
    tests = (
        ("missing_impact_clock", score_ledger, "stdout.log", lambda x: change_hits(x, lambda row: ""),
         ValueError, "incomplete sphere impact ledger"),
        ("incorrect_impact_sign", score_ledger, "stdout.log", patch_hit(4, lambda x: -x),
         ArithmeticError, "impact charge signs"),
        ("spurious_impact_marker", score_ledger, "stdout.log", patch_hit(3, lambda x: x + 1),
         ArithmeticError, "marker balance"),
        ("spurious_impact_weight", score_ledger, "stdout.log", equal_and_opposite_hit_charge,
         ArithmeticError, "represented balance"),
        ("retained_charge_ledger", score_ledger, "stdout.log", patch_hit(6, lambda x: x + 1),
         ArithmeticError, "retained charge ledger mismatch"),
        ("signed_surface_bin", score_samples, surface, lambda x: patch_csv(x, invert_fluence_sign),
         ArithmeticError, "signed surface fluence"),
        ("spurious_surface_weight", score_samples, surface, lambda x: patch_csv(x, inflate_fluence),
         ArithmeticError, "surface fluence total"),
        ("erased_earlier_impact", score_samples, surface,
         lambda x: patch_csv(x, move_fluence(prior_surface.read_text())),
         ArithmeticError, "decreasing surface fluence"),
        ("lost_live_spectrum_weight", score_samples, f"spectrum-{final}.csv", lambda x: patch_csv(x, lost_spectrum_bin),
         ArithmeticError, "spectrum sum"),
        ("retained_charge_sample", score_samples, plasma, lambda x: patch_csv(x, retained_monopole),
         ArithmeticError, "retained charge snapshot"),
        ("gross_retained_charge_sample", score_samples, plasma, lambda x: patch_csv(x, retained_dipole),
         ArithmeticError, "gross retained charge snapshot"),
        ("mobile_charge_sample", score_samples, plasma, lambda x: patch_csv(x, mobile_charge),
         ArithmeticError, "mobile charge census"),
    )
    passed = {}
    for label, scorer, filename, mutate, exception, reason in tests:
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            for source in directory.iterdir():
                target = path / source.name
                if source.name == filename:
                    original = source.read_text()
                    changed = mutate(original)
                    if changed == original:
                        raise RuntimeError(f"ineffective fault {label}")
                    target.write_text(changed)
                else:
                    target.symlink_to(source)
            try:
                scorer(path, sphere=True)
            except exception as exc:
                if reason not in str(exc):
                    raise
                passed[label] = str(exc)
            else:
                raise RuntimeError(f"undetected fault {label}")
    return dict(status="PASS", source=str(directory), controls=passed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(controls(args.directory.resolve(strict=True)), sort_keys=True, indent=2))
