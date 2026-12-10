#!/usr/bin/env python3
"""Run B12 source verification or publish the current native prerequisites."""

import argparse
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time

from b12_paired_contract import (FIXTURE, PHYSICS, blocked_row, blockers, case_matrix,
                                 conditions, fixture, report_identity)


def write_report(directory, payload):
    # A partial write is never eligible as an official report.
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=directory, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(payload, stream, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(temporary, directory / "results.json")
        finally:
            temporary.unlink(missing_ok=True)


def native_readiness(args, started):
    contract = fixture(args.manifest)
    if (args.ranks != contract["native_layouts"] or args.jobs < 1 or
            max(args.ranks)*args.jobs > contract["weekly_slots"]):
        raise ValueError("B12 readiness requires the declared one/two-rank layouts and slot cap")
    if not math.isfinite(args.timeout_s) or not 0 < args.timeout_s <= contract["weekly_budget_s"]:
        raise ValueError("B12 readiness deadline has expired or exceeds the cap")
    pending = conditions(contract)
    payload = report_identity(contract, args.manifest, args.suite, args.build_revision)
    rows = []
    for key, case in case_matrix(contract, args.suite, args.ranks).items():
        blocked = blockers(case, pending, key)
        if not blocked:
            raise ValueError(f"{key}: prerequisite records admitted the case but native dispatch is unavailable")
        rows.append(blocked_row(key, case, blocked))
    if time.monotonic()-started >= args.timeout_s:
        raise ValueError("B12 readiness deadline expired before publication")
    return {**payload, "results": rows, "launched": 0, "duration_s": time.monotonic()-started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=FIXTURE)
    parser.add_argument("--suite", choices=("source", "smoke", "weekly"), required=True)
    parser.add_argument("--case", help="single source test key")
    parser.add_argument("--build-revision")
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout-s", type=float, default=420)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    try:
        if args.suite == "source":
            # Preflight and listing need only the standard library. The
            # independent reference below uses SciPy on the source route.
            sys.path.insert(0, str(PHYSICS))
            from test_b12_paired_models import source_report
            payload = source_report(args.manifest, args.case)
        else:
            if args.output_dir is None or not args.build_revision or args.case is not None:
                parser.error("native readiness requires --output-dir and --build-revision")
            payload = native_readiness(args, started)
    except (ArithmeticError, ValueError, OSError, KeyError, TypeError, ImportError) as error:
        payload = {"schema": 1, "suite": args.suite, "launched": 0, "results": [
            {"check": "B12:input-or-execution", "status": "ERROR", "reason": str(error)}]}
    if args.output_dir:
        write_report(args.output_dir, payload)
    for row in payload["results"]:
        print(f"{row['status']} B12 {row['check'][4:]}")
        if row["status"] in ("FAIL", "ERROR"):
            print(f"B12 details for {row['check']}: {row['reason']}", file=sys.stderr)
    return int(any(row["status"] in ("FAIL", "ERROR") for row in payload["results"]))


if __name__ == "__main__":
    sys.exit(main())
