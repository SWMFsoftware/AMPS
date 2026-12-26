#!/usr/bin/env python3
"""Score population bank measurements with no decisions on live admission.

Each (population, species, starting count, mixing law, method) trial owns
one initial cohort. A trial with no removals cannot show safety. Subsequent
inactivity must not change membership. Separate mean distortion from noise
and report the empirical counts even when the decision is unavailable.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import numpy as np

STEPS = [1, 2, 5, 10, 60]
PATTERNS = ["x", "y", "z", "xyz"]
NOISE = {"charge": ["q%d" % i for i in range(8)]}
for axis in "xyz":
    NOISE["J" + axis] = ["j%s%d" % (axis, i) for i in range(8)]
for mode in PATTERNS:
    NOISE[mode] = [mode]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(root, name, digest):
    """Read one run at a time. Reject truncation or a changed numerical row."""
    path = root / (name + ".tsv.gz")
    require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, "hash mismatch")
    with gzip.open(path, "rt") as stream:
        columns = stream.readline().rstrip().split("\t")
        require(len(set(columns)) == len(columns), "duplicate header")
        j = columns.index("reasons")
        columns.pop(j)
        values, reasons = [], []
        for line in stream:
            row = line.rstrip("\n").split("\t")
            reason = row.pop(j)
            require(len(row) == len(columns), "row size")
            reasons.append(reason)
            values.append(np.fromstring("\t".join(row), dtype=np.float64, sep="\t"))
    matrix = np.asarray(values)
    require(len(values) > 0 and len(values) % 5 == 0 and matrix.shape[1] == len(columns), "invalid table")
    ids = len(values) // 5
    data = {key: matrix[:, j].reshape(ids, 5) for j, key in enumerate(columns)}
    require(np.all(data["sweep"] == STEPS) and np.all(data["case"] == np.arange(ids)[:, None]), "case order")
    require(np.all(np.isin(data["active"], [0, 1])) and np.all(data["active"] == data["active"][:, :1]),
            "active cohort changed")
    require(np.all(data["count"] > 0) and np.all(np.diff(data["count"], axis=1) <= 0) and
            np.all(data["neff"] <= data["count"] + 1.e-8) and np.all(data["neff"] >= 1.), "counts")
    for label, values in data.items():
        # An empty beam half has no peak, spread or centroid. Missing
        # pressure axes or moments cannot be silently dropped from a gate.
        if not any(part in label for part in ("_plus_", "_minus_")):
            require(np.isfinite(values).all(), label + " is nonfinite")
    return data, np.asarray(reasons).reshape(ids, 5)


def summary(values):
    return dict(mean=float(np.mean(values)), rms=float(np.sqrt(np.mean(values**2))),
                p95=float(np.percentile(values, 95)), p99=float(np.percentile(values, 99)),
                maximum=float(np.max(values)))


def ratio(numerator, denominator):
    # An absent denominator is unresolved even when numerator is also zero.
    return float(numerator / denominator) if denominator != 0 else None


def bias(data, mask, modes):
    result = {}
    for mode in modes:
        before, after = (data[p + mode][mask] for p in ("old_", "post_"))
        ref = np.mean(before)
        shift = after - before
        result[mode] = dict(before=float(ref), after=float(np.mean(after)),
                            relative=ratio(shift.mean(), ref),
                            paired_se=ratio(shift.std(ddof=1), len(shift)**.5 * abs(ref))
                            if len(shift) > 1 else None)
    return result


def variances(data, mask):
    """Compute a trace of covariance per node over the selected cells.

    Do not concatenate different nodes as if they were replicates. First
    calculate over cells at each node separately and only then average.
    Each redraw matches its own achieved count. Therefore the pooled law
    has the same count histogram and includes between-count variance.
    """
    out = {}
    if np.count_nonzero(mask) < 2:
        return {}
    for key, names in NOISE.items():
        pair = []
        for prefix in ("post_", "fresh_"):
            vals = np.vstack([data[prefix + col][mask] for col in names])
            pair.append(float(np.var(vals, axis=1, ddof=1).mean()))
        out[key] = dict(observed=pair[0], redraw=pair[1], ratio=ratio(*pair))
    return out


def means(data, mask):
    def finite(values):
        finite_vals = values[np.isfinite(values)]
        return dict(n=len(finite_vals), mean=float(finite_vals.mean()) if len(finite_vals) else None)
    return {key: finite(arr[mask]) for key, arr in data.items()
            if key.startswith(("old_", "post_")) and not key[5:].startswith(("q", "j"))}


def summarize(root, run, stripes):
    name = run["name"]
    n, shape, method, species, mixing, limit, seed = name.split("-")
    n = int(n)
    data, codes = read(root, name, run["sha256"])
    active = data["active"][:, 0] == 1
    require(len(active) <= int(limit), "more cells than requested")
    require(np.all((data["count"][:, 0] < n) == active), "invalid initial activity")
    gates = PATTERNS + {"anisotropic": ["ax"], "beams": ["ay"]}.get(shape, [])
    for j, step in enumerate(STEPS):
        d = {key: arr[:, j] for key, arr in data.items()}
        require(np.all((d["count"] <= n) & (d["count"] == d["count"].astype(int))), "invalid count")
        if method == "none":
            require(np.all(d["G"] == 0) and np.all(d["count"] == n), "disabled disturbance")
        reasons = Counter()
        for row in codes[:, j]:
            for field in row.strip(";").split(";"):
                if field:
                    why, number = field.rsplit(":", 1)
                    reasons[why] += int(number)
        hist = Counter(map(int, d["count"]))
        strata = {}
        # Equal-removal comparison is by (all design coordinates except
        # method, removed count). Keep unmatched values to expose selection
        # rather than extrapolating a low-activity control outside support.
        for after, total in sorted(hist.items()):
            mask = d["count"] == after
            strata[n-after] = dict(cells=total, G=float(d["G"][mask].mean()),
                                   bias=bias(d, mask, gates), noise=variances(d, mask))
            stripes[(n, shape, species, mixing, step, seed, n-after)][method] = total
        scored = {}
        for title, mask in [("all", np.ones(len(active), dtype=bool)), ("initial", active)]:
            if not mask.any():
                continue
            denom = np.mean(d["redraw_G"][mask])
            scored[title] = dict(cells=int(mask.sum()), G=summary(d["G"][mask]),
                                 G_over_20_percent=int((d["G"][mask] > .2).sum()),
                                 G_vs_fresh=ratio(np.mean(d["G"][mask]), denom),
                                 neff=summary(d["neff"][mask]), bias=bias(d, mask, gates),
                                 means=means(d, mask), noise=variances(d, mask))
        # The 5 percent rule compares a ratio of ensemble means, not
        # the mean of individual ratios, which explodes near zero excess.
        failures = []
        if step not in (1, 60) or method == "none":
            verdict = "DIAGNOSTIC"
        elif active.sum() < 200 or len(active) < 400:
            verdict = "SKIPPED"
        else:
            changes = {k: v["relative"] for k, v in scored["initial"]["bias"].items()}
            failures = [k for k, v in changes.items() if v is not None and abs(v) > .05]
            verdict = "FAIL" if failures else "SKIPPED" if None in changes.values() else "PASS"
        after = d["count"]
        fresh = "matched"
        if shape == "stratified":
            fresh = "uniform on count change or remix, otherwise stratified"
        yield dict(name=name, shape=shape, mode=mixing, species=int(species), method=method, before=n,
                   seed=int(seed), sweep=step, cells=len(active), initially_active=int(active.sum()),
                   eligible_fraction=float((d["triggered"] > 0).mean()),
                   changed_fraction=float((d["changed"] > 0).mean()),
                   changed_sweeps=int(d["changed"].sum()), triggered_sweeps=int(d["triggered"].sum()),
                   removed=int((n - after).sum()), added=0, clips=0, draws=int(d["draws"].sum()),
                   first_below=Counter(map(int, d["first_below"])), refusals=reasons,
                   n_histogram=hist, n_mean=float(after.mean()), neff_mean=float(d["neff"].mean()),
                   neff_fraction=float((d["neff"] / after).mean()),
                   weight={k: summary(v) for k, v in d.items() if k.startswith("w_")},
                   coincident_fraction=float((d["coincident"] / after).mean()),
                   achieved_counts=strata, cohorts=scored, fresh=fresh, status=verdict, failed=failures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.runs
    plan = json.loads((root / "plan.json").read_text())
    runs = [json.loads(row) for row in (root / "runs.jsonl").read_text().splitlines()]
    require(plan["jobs"] == [r["name"] for r in runs] and
            all(not r["code"] and not r["gzip"] for r in runs), "missing or incomplete runs")
    args.output.mkdir(parents=True)
    counts, stripes = defaultdict(Counter), defaultdict(dict)
    names = ["name", "sweep", "cells", "initially_active", "changed_fraction", "n_mean", "neff_mean",
             "G_mean", "coincident_fraction", "x", "y", "z", "xyz", "ax", "ay", "status"]
    with gzip.open(args.output / "statistics.jsonl.gz", "wt") as detail, (args.output / "summary.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, names, delimiter="\t")
        writer.writeheader()
        for run in runs:
            for record in summarize(root, run, stripes):
                print(json.dumps(record, allow_nan=False), file=detail)
                main_row = {key: record[key] for key in names if key in record}
                main_row["G_mean"] = record["cohorts"]["all"]["G"]["mean"]
                for key, val in record["cohorts"].get("initial", {}).get("bias", {}).items():
                    main_row[key] = val["relative"]
                writer.writerow(main_row)
                counts[record["method"]][record["status"]] += 1
    with (args.output / "overlap.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["count", "shape", "species", "mode", "sweep", "seed", "removed", "counts_by_method"])
        for key, totals in sorted(stripes.items()):
            writer.writerow(list(key) + [json.dumps(totals, sort_keys=True)])
    report = dict(banks=len(runs), scores=counts, seed=plan["seed"], max_cells=plan["max_cells"],
                  scope="local numerical ensembles, no live intervention")
    text = json.dumps(report, indent=2, sort_keys=True)
    (args.output / "result.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
