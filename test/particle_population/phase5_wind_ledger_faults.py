#!/usr/bin/env python3
"""Plant independent ledger failures in private copies of a completed C16 run.

The source must be a warm downstream treatment with at least one rejection.
The test fails if the requested mutation makes no change, is accepted, or is
rejected for a different reason. No simulator data are modified in place.
"""
import argparse
import json
from pathlib import Path
import tempfile

from phase5_response_faults import column
from phase5_wind_ledger import score


def controls(directory):
    original = score(directory)
    if original["thermal"] != "warm" or not original["refusal_reasons"]:
        raise ValueError("supply a warm linked case with at least one refused group")
    layers = "population_wind_layers_v1.tsv"
    flux = "boundary-flux.tsv"
    files = [directory / name for name in ("run.in", "stdout.log", "exit.json",
                                           layers, flux, "population_wind_v1.tsv")]
    rank_files = sorted(directory.glob("population_wind_rank_v1_r*.tsv"))
    rejection_files = sorted(directory.glob("population_wind_refusals_v1_r*.tsv"))
    files += rank_files + rejection_files
    rejection = next(p for p in rejection_files if len(p.read_text().splitlines()) > 1)
    # Change only the first push. This also checks that later cancellation
    # cannot mask a violated prefix or an inconsistent first arrival set.
    tests = [
        ("missing_owner", rank_files[-1].name, None,
         ValueError, "missing or extra rank files"),
        ("transient_particle", rank_files[0].name, lambda x: column(x, "transient_slots", "1", 1),
         ArithmeticError, "rank accounting mismatch"),
        ("missing_group", rejection.name, lambda x: x[:1] + x[2:],
         ArithmeticError, "rank accounting mismatch"),
        ("duplicated_refusal", rejection.name, lambda x: x + x[1:2],
         ValueError, "invalid refusal summary"),
        ("truncated_layers", layers, lambda x: x[:-1],
         ValueError, "layer order or coverage"),
        ("wrong_mask", layers, lambda x: column(x, "cells", "255", 1),
         ArithmeticError, "layer accounting mismatch"),
        ("truncated_flux", flux, lambda x: x[:-1],
         ValueError, "face coverage or clock mismatch"),
        ("count_loss", flux, lambda x: column(x, "macro_count", "999999", 2),
         ArithmeticError, "marker balance"),
        ("charge_sign", flux, lambda x: column(x, "charge_norm", "1", 2),
         ArithmeticError, "species charge mismatch"),
        ("weight_loss", flux, lambda x: column(column(x, "represented_number", "1", 2),
                                               "charge_norm", "-1", 2),
         ArithmeticError, "represented balance"),
    ]
    passed = {}
    for label, filename, change, kind, expected in tests:
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            for p in files:
                if p.name != filename:
                    (path / p.name).symlink_to(p)
                elif change:
                    rows = p.read_text().splitlines()
                    changed = change(rows.copy())
                    if rows == changed:
                        raise RuntimeError("ineffective control " + label)
                    (path / filename).write_text("\n".join(changed) + "\n")
            try:
                score(path)
            except kind as exc:
                if expected not in str(exc):
                    raise
                passed[label] = str(exc)
            else:
                raise RuntimeError("unrecognized fault " + label)
    return dict(status="PASS", source=str(directory), controls=passed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(controls(args.directory.resolve(strict=True)), sort_keys=True, indent=2))
