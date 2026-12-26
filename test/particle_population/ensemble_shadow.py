#!/usr/bin/env python3
"""Replay one isolated sweep on each selected M0 push, never advancing the edits."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
from run_ensemble import digest


def score(data):
    result = {}
    with data.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            before = int(row["before"])
            after = int(row["after"])
            born = int(row["arrivals"])
            eligible = int(row["eligible"])
            if not 0 <= born <= after <= before:
                raise ValueError("invalid arrival or count")
            if (not eligible or before - born <= 40) and after != before:
                raise ValueError("protected population changed")
            if not eligible and (row["G"] != "0" or int(row["draws"])):
                raise ValueError("masked response changed")
            down, lateral = int(row["downstream"]), int(row["lateral"])
            regions = dict(downstream=down, lateral_only=lateral and not down,
                           union=down or lateral, upstream=int(row["upstream"]), wake=int(row["wake"]))
            for region, inside in regions.items():
                if not inside:
                    continue
                name = "-".join((row["species"], row["method"], region))
                sums = result.setdefault(name, Counter())
                sums["cells"] += 1
                sums["eligible"] += eligible
                sums["eligible_markers"] += eligible*(before-born)
                sums["triggered"] += int(eligible and before-born > 40)
                sums["changed"] += int(before != after)
                sums["removed"] += before - after
                for field in ("after", "before", "arrivals"):
                    sums[field] += int(row[field])
                for field in ("weight", "neff0", "neff1", "G"):
                    sums[field] += float(row[field])
                sums["peak_G"] = max(sums["peak_G"], float(row["G"]))
                for refusal in row["refusals"].strip(";").split(";"):
                    if refusal:
                        why, count = refusal.rsplit(":", 1)
                        sums["refused_" + why] += int(count)
    for name, sums in result.items():
        if sums["before"]:
            sums["reduction_fraction"] = sums["removed"]/sums["before"]
        sums["mean_G"] = sums["G"]/sums["cells"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("observer", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("steps", type=int, nargs="+")
    parser.add_argument("--species-map", nargs=2, type=int, metavar=("AMPS_E", "AMPS_I"),
                        help="required only for old observer files missing the compiled species IDs")
    args = parser.parse_args()
    root = args.output
    root.mkdir(parents=True)
    scores = {}
    info = dict(executable=digest(args.executable), scope="reset on each M0 state, no transport feedback",
                observer=str(args.observer), commands=[], paths={}, outputs={})
    for step in args.steps:
        for prefix in ("config", "balance", "particles", "ids", "cells"):
            suffix = "-s%d" % step if prefix not in ("config", "balance") else ""
            for path in args.observer.glob("population_%s_v1-r*%s.*" % (prefix, suffix)):
                info["paths"][path.name] = digest(path)
        data = root / ("shadow-%d.tsv" % step)
        command = [str(args.executable), str(args.observer), str(step)]
        if args.species_map is not None:
            command.extend(map(str, args.species_map))
        info["commands"].append(command)
        with data.open("xb") as out, data.with_suffix(".log").open("xb") as err:
            subprocess.run(command, stdout=out, stderr=err, check=True)
        scores[step] = score(data)
        info["outputs"][data.name] = digest(data)
        print(step, json.dumps(scores[step].get("1-fast-downstream")), flush=True)
    (root / "run_manifest.json").write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    (root / "result.json").write_text(json.dumps(scores, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
