#!/usr/bin/env python3
"""Require the same complete FWE27 fault evidence on each supplied layout.

Run on <layout>/controls or its native rank-local equivalent. The independent
class limits, per-cut audit and paired deterministic readbacks are scientific
outputs and must agree byte-for-byte for unchanged seeds. Build metadata, paths
and elapsed time are not part of that scientific comparison.
"""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path


def inventory(root):
    controls = ("K8", "K10", "K14", "K15", "double-compression")
    cases = ("G4-K2", "G4-K4", "G4-2-K2", "G4-2-K4", "cut-audits")
    expected = {
        f"{control}/FWE27-{case}.csv"
        for control in controls
        for case in (cases if control in controls[:3] else ("cut-control",))
    }
    actual = {p.relative_to(root).as_posix() for p in root.rglob("FWE27-*.csv")}
    if actual != expected:
        raise ValueError(f"{root}: missing {sorted(expected-actual)}, extra {sorted(actual-expected)}")
    return {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in sorted(expected)}


def detector_metrics(root):
    """Read the planned discriminator from its measured SI evidence.

    The three chronology faults must breach a six-standard-error class
    bound in every fixture, independently of failed energy moments. The
    two deterministic faults must break only their own operand identity.
    """
    metrics = {}
    for control in ("K8", "K10", "K14"):
        entries = {}
        for case in ("G4-K2", "G4-K4", "G4-2-K2", "G4-2-K4"):
            with (root / control / f"FWE27-{case}.csv").open() as stream:
                rows = [row for row in csv.DictReader(stream) if row["row"] == "class"]
            failed = sum(int(r["observed_count"]) < int(r["accepted_count_min"]) or
                         int(r["observed_count"]) > int(r["accepted_count_max"]) for r in rows)
            if not failed or failed != sum(r["verdict"] == "FAIL" for r in rows):
                raise ValueError(f"{root}: {control}/{case} failed-class detection missing or inconsistent")
            entries[case] = {"failed_classes": failed, "maximum_absolute_z": max(abs(float(r["z"])) for r in rows)}
        metrics[control] = entries
    rate_limit = 128 * sys.float_info.epsilon
    for control in ("K15", "double-compression"):
        with (root / control / "FWE27-cut-control.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        if [(row["pair"], row["K"]) for row in rows] != [("0","2"),("0","4"),("1","2"),("1","4")]:
            raise ValueError(f"{root}: {control} case coverage mismatch")
        entries = {}
        for row in rows:
            rate = float(row["control_rate_rel"])
            compression = float(row["control_compression_bound_fraction"])
            nominal_rate = float(row["nominal_rate_rel"])
            nominal_compression = float(row["nominal_compression_bound_fraction"])
            if not (0 <= nominal_rate <= rate_limit and 0 <= nominal_compression <= 1
                    and math.isfinite(rate) and math.isfinite(compression)
                    and (rate > rate_limit) == (control == "K15")
                    and (compression > 1) == (control == "double-compression")):
                raise ValueError(f"{root}: {control} did not isolate its planned cut failure")
            entries[f'{"G4-2" if row["pair"]=="1" else "G4"}-K{row["K"]}'] = {
                "rate_relative_difference": rate, "compression_bound_fraction": compression}
        metrics[control] = entries
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("layouts", nargs="+", type=Path)
    args = parser.parse_args()
    layouts = [p.resolve() for p in args.layouts]
    if len(set(layouts)) < 2 or len(set(layouts)) != len(layouts):
        parser.error("provide at least two distinct layout directories")
    hashes = {p.as_posix(): inventory(p) for p in layouts}
    reference = hashes[layouts[0].as_posix()]
    metrics = {p.as_posix(): detector_metrics(p) for p in layouts}
    differences = {
        path: [name for name in values if values[name] != reference[name]]
        for path, values in hashes.items()
    }
    passed = not any(differences.values())
    with args.output.open("x") as out:
        json.dump({"status": "PASS" if passed else "FAIL", "differing_csvs": differences,
                   "scientific_csv_sha256": hashes, "measured_control_detectors": metrics}, out, indent=2)
        out.write("\n")
    print(f"{'PASS' if passed else 'FAIL'} FWE27 replay of {len(reference)} control CSVs on {len(layouts)} layouts")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
