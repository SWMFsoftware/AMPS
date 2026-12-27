#!/usr/bin/env python3
"""Summarize the frozen 64-history Phase 4 charge family from run receipts."""

import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
import sys

from phase4_charge_run import CASES, CHANNELS, LEAVES, MASTERS, TRIALS, digest, emit_json, require


SEEDS = (*range(8101, 8109), *range(8201, 8209))
WINDOWS = 1400
EXPECTED = {(case, seed) for case in CASES for seed in SEEDS}
STATUSES = ("PASS", "FAIL", "ERROR", "SKIPPED")


def summarize_status(counts):
    return next((status for status in ("ERROR", "FAIL", "SKIPPED") if counts[status]), "PASS")


def check_receipt(data):
    require(data["status"] in STATUSES, "unknown receipt status")
    require(data["method"] == "diagonal" and data["scope"] == "fixed-field charge replay" and
            data["allocation"] == "PROVISIONAL" and not data["short_fixture"], "wrong charge experiment")
    require(data["step_s"] == "0.1" and data["sample_every"] == 10 and data["steps"] == 600 and
            data["ranks"] == 4 and data["full_windows"] == [[1, 600], [401, 600]], "wrong charge clock or layout")
    if data["status"] == "PASS" or "windows" in data:
        multiplier = WINDOWS * len(TRIALS) * len(CHANNELS)
        require(data["windows"] == WINDOWS and data["leaf_scores"] == multiplier*LEAVES and
                data["master_scores"] == multiplier*MASTERS and data["master_diagnostic"] in STATUSES and
                Decimal(data["midpoint_max_gross_relative"]) <= Decimal("2e-11"), "incomplete site or midpoint audit")
        leaf = [row for row in data["aggregates"] if row["site_kind"] == "leaf"]
        master = [row for row in data["aggregates"] if row["site_kind"] == "master"]
        require(len(leaf) == len(master) == 3 * len(TRIALS) * len(CHANNELS), "incomplete charge aggregates")
        for group, kind in ((leaf, "status"), (master, "master_diagnostic")):
            counts = Counter()
            counts["FAIL"] = sum(row["excess"] for row in group)
            counts["SKIPPED"] = sum(row["unresolved"] for row in group)
            require(data[kind] == summarize_status(counts), "receipt outcome differs from numerical score")


def audit(root):
    receipts = {}
    errors = []
    for path in sorted(root.rglob("result.json")):
        key = None
        try:
            data = json.loads(path.read_text())
            if data.get("scope") != "fixed-field charge replay" or data.get("short_fixture") is True:
                continue
            require(isinstance(data["case"], str) and type(data["seed"]) is int, "invalid receipt identity")
            key = data["case"], data["seed"]
            require(key in EXPECTED, f"unexpected receipt {key}")
            require(key not in receipts, f"duplicate receipt {key}")
            check_receipt(data)
            receipts[key] = {"receipt": str(path.relative_to(root)), "sha256": digest(path), **data}
        except (OSError, ValueError, KeyError, TypeError, ArithmeticError) as error:
            errors.append({"receipt": str(path), "status": "ERROR", "reason": str(error)})
            if key in EXPECTED:
                receipts[key] = {"case": key[0], "seed": key[1], **errors[-1]}
    coverage = []
    lanes = {}
    metric = Counter({status: 0 for status in STATUSES})
    for case in CASES:
        counts = Counter({status: 0 for status in STATUSES})
        for seed in SEEDS:
            row = receipts.get((case, seed), {"case": case, "seed": seed, "status": "SKIPPED",
                                              "reason": "missing long-window receipt"})
            counts[row["status"]] += 1
            coverage.append({field: row[field] for field in
                             ("case", "seed", "status", "master_diagnostic", "reason", "receipt", "sha256",
                              "windows", "leaf_scores", "master_scores", "midpoint_max_gross_relative") if field in row})
        metric.update(counts)
        lanes[case] = {"status": summarize_status(counts), "counts": counts}
    checked = [row for row in receipts.values() if "windows" in row]
    result = {"status": "ERROR" if errors else summarize_status(metric), "counts": metric,
              "cases": lanes, "receipts": coverage,
              "errors": errors, "expected_histories": len(EXPECTED), "expected_windows_per_history": WINDOWS,
              "scored_histories": len(checked), "leaf_scores": sum(row["leaf_scores"] for row in checked),
              "master_scores": sum(row["master_scores"] for row in checked), "allocation": "PROVISIONAL",
              "linked_intervention": "SKIPPED"}
    if checked:
        maximum = max(checked, key=lambda row: Decimal(row["midpoint_max_gross_relative"]))
        result["largest_midpoint_disagreement"] = {
            field: maximum[field] for field in ("case", "seed", "midpoint_max_gross_relative")}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="tree containing Phase 4 charge result.json files")
    parser.add_argument("report", type=Path, help="fresh campaign JSON path")
    args = parser.parse_args()
    result = audit(args.results.resolve())
    emit_json(args.report, result)
    print(f"{result['status']} {result['scored_histories']}/{result['expected_histories']} complete charge histories")
    return {"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 77}[result["status"]]


if __name__ == "__main__":
    sys.exit(main())
