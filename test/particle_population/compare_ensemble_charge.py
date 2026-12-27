#!/usr/bin/env python3
"""Collect the fixed Phase 3 charge-constrained comparison and verify its controls."""
import argparse
from collections import defaultdict
import csv
import gzip
from itertools import zip_longest
import json
from pathlib import Path
from statistics import median

from run_ensemble import digest


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read_runs(path):
    return {row["name"]: row for row in map(json.loads, path.read_text().splitlines())}


def ensemble(root, phase2, candidate, previous):
    runs = read_runs(root / "banks/runs.jsonl")
    proofs = json.loads((root / "bank-inputs.json").read_text())
    require(proofs["status"] == "PASS" and len(proofs["banks"]) == 34, "missing shared source arrays")
    verified = 0
    for sample in ("ions", "electrons"):
        folder = phase2 / "B" / sample
        old = read_runs(folder / "runs.jsonl")
        fast = {name: row for name, row in old.items() if name.split("-")[2] == "fast"}
        require(len(fast) == 34, "missing Phase 2 fast archive pairs")
        for name, row in fast.items():
            require(row["sha256"] == digest(folder / (name + ".tsv.gz")) == runs[name]["sha256"],
                    "changed fast control: " + name)
            require(name.replace("-fast-", "-" + candidate + "-") in runs, "missing counterpart: " + name)
            verified += 1
    charge_matches = 0
    if previous is not None:
        for name, row in read_runs(previous / "banks/runs.jsonl").items():
            if name.split("-")[2] == "charge":
                require(row["sha256"] == runs[name]["sha256"], "changed original charge candidate: " + name)
                charge_matches += 1
        require(charge_matches == verified, "missing original charge comparisons")
    require(len(runs) == 2 * verified + charge_matches, "unpaired bank comparison")
    with (root / "scores/summary.tsv").open() as scores:
        rows = list(csv.DictReader(scores, delimiter="\t"))
    failed = [dict(name=r["name"], sweep=int(r["sweep"]), **{key: float(r[key]) for key in
              ("x", "y", "z", "xyz", "ax", "ay") if r[key] and abs(float(r[key])) > .05})
              for r in rows if r["status"] == "FAIL"]
    require(any(r["name"] == "96-beams-fast-1-frozen-400-8054" and r["sweep"] == 60 for r in failed),
            "the original failed Phase 2 screen is missing")
    summary = json.loads((root / "scores/result.json").read_text())
    for counts in summary["scores"].values():
        for status in ("PASS", "FAIL", "ERROR", "SKIPPED", "DIAGNOSTIC"):
            counts.setdefault(status, 0)
    return dict(report=summary, exact_phase2_fast_banks=verified, exact_phase2_source_arrays=len(proofs["banks"]),
                exact_original_charge_banks=charge_matches, failures=failed)


def snapshot_activity(root, phase2, candidate):
    result = {}
    candidate_column = candidate.encode()
    for case in ("native-wind", "nodal-wind", "native-sphere", "nodal-sphere"):
        comparison = root / "snapshots" / case
        saved = phase2 / "B/final" / case
        data = json.loads((comparison / "result.json").read_text())
        result[case] = {}
        for step in range(4):
            name = "shadow-%d.tsv" % step
            with (saved / name).open("rb") as old, (comparison / name).open("rb") as new:
                phase2_only = (line for line in new if line.split(b"\t", 8)[7] != candidate_column)
                require(all(a == b for a, b in zip_longest(old, phase2_only)),
                        "changed Phase 2 snapshot control: %s state %d" % (case, step))
            result[case][step] = {method: {region: data[str(step)]["1-" + method + "-" + region]["removed"]
                                         for region in ("downstream", "lateral_only", "union")}
                                  for method in ("fast", "local", candidate)}
    return result


def response(root, phase2, candidate):
    result = {}
    for method in ("fast", candidate):
        path = root / ("response-" + method) / "shadow.log"
        rows = path.read_text().splitlines()
        require(rows[-1] == "PASS frozen and reconstructed response replay", "incomplete response replay")
        if method == "fast":
            require(digest(path) == digest(phase2 / "A/shadow-final.log"), "changed held-field fast control")
        export = json.loads((root / ("export-" + method + ".json")).read_text())
        require(int(rows[1].split()[-1]) == export["removed"], "response/export mismatch")
        metrics = {}
        for row in rows[2:-1]:
            name, relative_label, relative, peak_label, peak = row.split()
            require(relative_label == "rel_l2" and peak_label == "abs_peak", "unexpected response columns")
            metrics[name] = dict(rel_l2=float(relative), abs_peak=float(peak))
        result[method] = dict(status="PASS", export=export, original_vertex_defect=float(rows[0].split()[1]),
                              diagnostics=metrics)
    return result


def algorithm_cost(root):
    cost = defaultdict(list)
    for trial in sorted((root / "timing").glob("trial-*.tsv")):
        with trial.open() as data:
            for row in csv.DictReader(data, delimiter="\t"):
                key = (row["method"], int(row["species"]), row["region"])
                cost[key].append((int(row["calls"]), int(row["removed"]), int(row["plan_ns"])))
    result = {}
    require(cost, "missing algorithm cost trials")
    for key, trials in sorted(cost.items()):
        method, species, region = key
        calls, removed, elapsed = map(list, zip(*trials))
        require(len(trials) == 7 and len(set(calls)) == 1 and len(set(removed)) == 1,
                "inconsistent algorithm cost workload")
        require(calls == [sample[0] for sample in cost[("fast", species, region)]], "unequal planner calls")
        times = [sample / calls[0] / 1000 for sample in elapsed]
        result["%d-%s-%s" % (species, method, region)] = dict(calls=calls[0], removed=removed[0],
                median_us_per_call=median(times), min_us_per_call=min(times), max_us_per_call=max(times),
                median_us_per_removal=median(elapsed) / removed[0] / 1000 if removed[0] else None)
    return result


def sensitivity(root, candidate):
    result = {}
    for count, species in ((64, 1), (96, 0)):
        folder = root / ("%s-%d-%d-scores" % (candidate, count, species))
        with gzip.open(folder / "statistics.jsonl.gz", "rt") as stream:
            rows = list(map(json.loads, stream))
        require([r["sweep"] for r in rows] == [1, 2, 5, 10, 60], "missing sensitivity checkpoints")
        for row in (rows[0], rows[-1]):
            require(row["name"] == "%d-anisotropic-%s-%d-frozen-2000-98101" % (count, candidate, species) and
                    row["cells"] == 2000, "wrong sensitivity design")
            result["%d-%d-%d" % (count, species, row["sweep"])] = dict(status=row["status"],
                seed=row["seed"], initially_active=row["initially_active"],
                excess=row["cohorts"].get("initial", {}).get("bias", {}).get("ax"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase3", type=Path)
    parser.add_argument("phase2", type=Path)
    parser.add_argument("--candidate", choices=("charge", "diagonal"), default="charge")
    parser.add_argument("--previous", type=Path, help="also verify charge reruns against the primary evidence")
    parser.add_argument("--sensitivity", type=Path, help="include the independent seed-98101 diagnostics")
    args = parser.parse_args()
    root, phase2 = args.phase3, args.phase2
    result = dict(ensemble=ensemble(root, phase2, args.candidate, args.previous),
                  snapshot_removals=snapshot_activity(root, phase2, args.candidate),
                  response=response(root, phase2, args.candidate), algorithm_cost=algorithm_cost(root))
    if args.sensitivity is not None:
        result["sensitivity"] = sensitivity(args.sensitivity, args.candidate)
    print(json.dumps(result, allow_nan=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
