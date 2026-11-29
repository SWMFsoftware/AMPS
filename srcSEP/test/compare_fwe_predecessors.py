#!/usr/bin/env python3
"""Verify the A1/A2 scientific evidence across two FWE runs of one layout."""

import argparse
import hashlib
import json
from pathlib import Path


PREDECESSORS = {f"FWE{index:02d}" for index in range(1, 10)}


def reports(root):
    if root.is_file():
        return {"native": root}
    paths = sorted(root.rglob("results.json"))
    result = {path.parent.name: path for path in paths}
    if len(result) != len(paths) or not result:
        raise ValueError(f"missing or ambiguous FWE source layouts in {root}")
    return result


def evidence(path):
    # The registry writes numerical values at binary64 round-trip precision.
    # Preserve their JSON lexemes and order, including a possible signed zero.
    report = json.loads(path.read_text(), parse_float=str, parse_int=str)
    cases = {}
    for result in report["results"]:
        identity = result["id"]
        if identity not in PREDECESSORS:
            continue
        if identity in cases or result["status"] != "PASS":
            raise ValueError(f"duplicate or nonpassing {identity} in {path}")
        artifacts = {}
        for item in result["artifacts"]:
            csv = Path(item)
            if csv.suffix != ".csv":
                continue
            # Native rank zero publishes the registry artifact. Other ranks
            # use private sibling directories with the same evidence schema.
            for member in [csv, *sorted(csv.parent.glob(f"rank-*/{csv.name}"))]:
                key = member.relative_to(csv.parent).as_posix()
                artifacts[key] = hashlib.sha256(member.read_bytes()).hexdigest()
        if not artifacts or not result["metrics"]:
            raise ValueError(f"{identity} is missing CSV or metric evidence in {path}")
        rank_metrics = {}
        for setting in result["configuration"]:
            if setting.startswith("mpi_rank_"):
                rank, data = setting.split("=", 1)
                rank_metrics[rank] = [field for field in data.split(";")
                                      if field.startswith(("status=", "seed=", "metric="))]
        cases[identity] = (result["seed"], result["metrics"], rank_metrics, artifacts)
    return cases


def compare(baseline, candidate):
    before, after = reports(baseline), reports(candidate)
    if before.keys() != after.keys():
        raise ValueError("baseline and candidate report layouts differ")
    seen = set()
    for layout in sorted(before):
        previous, current = evidence(before[layout]), evidence(after[layout])
        if previous.keys() != current.keys():
            raise ValueError(f"A1/A2 selector coverage differs for {layout}")
        for identity in previous:
            if previous[identity] != current[identity]:
                raise ValueError(f"{identity} seed, metrics or CSV bytes changed in {layout}")
        seen.update(previous)
        print(f"{layout}: {len(previous)} A1/A2 results with matching seeds, metrics and CSV bytes")
    if seen != PREDECESSORS:
        raise ValueError(f"missing predecessor results: {', '.join(sorted(PREDECESSORS - seen))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="source report parent or native JSON report")
    parser.add_argument("candidate", type=Path, help="matching candidate report parent or native JSON")
    args = parser.parse_args()
    try:
        compare(args.baseline, args.candidate)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"A1/A2 preservation failed: {error}\n")
