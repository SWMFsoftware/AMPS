#!/usr/bin/env python3
"""Summarize paired continuous or single-sweep snapshot metrics across independent seeds."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
import math
from pathlib import Path
import statistics

import phase5_metrics as metrics


def describe(values):
    values = [value for value in values if value is not None]
    if not values:
        return dict(n=0, mean=None, sample_sd=None, min=None, max=None)
    return dict(n=len(values), mean=statistics.mean(values),
                sample_sd=statistics.stdev(values) if len(values) > 1 else None,
                min=min(values), max=max(values))


def paired_stats(pairs):
    """Each entry is a seed pair at a named snapshot or scoring window."""
    if not pairs:
        return dict(n=0)
    left, right, difference = map(list, zip(*pairs))
    left_stats, right_stats = describe(left), describe(right)
    x = [value - left_stats["mean"] for value in left]
    y = [value - right_stats["mean"] for value in right]
    lx, ly = math.hypot(*x), math.hypot(*y)
    correlation = math.fsum((a / lx) * (b / ly) for a, b in zip(x, y)) if lx and ly else None
    if correlation is not None:
        correlation = min(1., max(-1., correlation))
    return dict(n=len(pairs), baseline=left_stats, active=right_stats,
                active_minus_baseline=describe(difference), pearson=correlation)


def summarize_value(baseline, active):
    return paired_stats([(a, b, b - a) for a, b in zip(baseline, active)
                         if a is not None and b is not None])


def reported_pairs(rows, table, key):
    samples = [tuple(row[table][arm][key] for arm in ("baseline", "active", "active_minus_baseline"))
               for row in rows]
    return paired_stats([values for values in samples if all(value is not None for value in values)])


def window_report(scans, name):
    if not scans:
        return dict(steps=[], metrics={})
    window = scans[0][name]["steps"]
    calculated = {}
    for metric in scans[0][name]["metrics"]:
        candidates = {pair["config"]["seed"]: pair[name]["metrics"][metric] for pair in scans}
        valid = {seed: value for seed, value in candidates.items() if value["status"] == "PASS"}
        samples = [(v["baseline"], v["active"], v["active_minus_baseline"]) for v in valid.values()]
        calculated[metric] = dict(status="PASS" if len(valid) == len(scans) else "SKIPPED", by_seed=candidates,
                                  paired=paired_stats(samples))
    return dict(steps=window, metrics=calculated)


def pressure(row, species, density, key):
    values = row.get(species, {})
    number_density = values.get("density_over_inlet")
    temperature = values.get(key)
    if number_density == 0.:
        return 0.
    if temperature is None:
        return None
    # Restrict local directional pressure to cells where B defines the
    # direction. Keep the full region volume as the final denominator.
    coverage = values["directional_weight_coverage"] if key != "temperature_K" else 1.
    return number_density * density * coverage * metrics.p4.KB * temperature


def region_history(rows, name, density):
    regions = [row["regions"][name] for row in rows]

    def sides(value):
        return summarize_value([value(row["baseline"]) for row in regions],
                               [value(row["active"]) for row in regions])

    fields = {key: sides(lambda row: row.get(key)) for key in ("B_rms_nT", "E_rms_mV_m")}
    transmission = {}
    for key, _, _ in metrics.VECTORS:
        samples = [row["active_minus_baseline"][key] for row in regions]
        transmission[key] = {quantity: describe([row[quantity] for row in samples if row is not None])
                             for quantity in ("rms", "peak")}
    pressures = {}
    for species in metrics.p4.SPECIES:
        pressures[species] = {
            label: sides(lambda row: pressure(row, species, density, key))
            for label, key in (("pooled_scalar_Pa", "temperature_K"), ("local_parallel_Pa", "local_parallel_K"),
                               ("local_perpendicular_Pa", "local_perpendicular_K"))}
        pressures[species]["local_Tperp_over_Tparallel"] = sides(
            lambda row: row.get(species, {}).get("local_Tperp_over_Tparallel"))
        pressures[species]["directional_weight_coverage"] = sides(
            lambda row: row.get(species, {}).get("directional_weight_coverage"))
    return dict(fields=fields, paired_vector_transmission=transmission, pressure=pressures)


def stage_group(stage, solver, thermal, seeds, arm, statistics_path, baseline_stage=None, sphere=False):
    scans, records = [], {}
    baseline_stage = stage if baseline_stage is None else baseline_stage
    for seed in seeds:
        stem = f"{solver}-{thermal}-{seed}-"
        baseline, active = baseline_stage / (stem + "baseline"), stage / (stem + arm)
        try:
            result = metrics.compare(baseline, active, statistics_path, sphere)
        except metrics.p4.Unavailable as issue:
            records[str(seed)] = dict(status="SKIPPED", reason=str(issue))
        except (ArithmeticError, OSError, ValueError, KeyError, TypeError, csv.Error) as issue:
            records[str(seed)] = dict(status="ERROR", reason=str(issue))
        else:
            scans.append(result)
            records[str(seed)] = dict(status="PASS", phase4_margins=result["phase4_margins"],
                                      baseline=result["baseline"], active=result["active"])
    statuses = {value["status"] for value in records.values()}
    result = dict(solver=solver, thermal=thermal, arm=arm, requested_seeds=seeds,
                  analyzed_seeds=[pair["config"]["seed"] for pair in scans], by_seed=records,
                  status="ERROR" if "ERROR" in statuses else ("SKIPPED" if "SKIPPED" in statuses else "PASS"))
    if not scans:
        return result
    config = {k: v for k, v in scans[0]["config"].items() if k != "seed"}
    identity = (scans[0]["executable_sha256"], scans[0]["source_revision"], scans[0]["intervention"])
    try:
        for scan in scans:
            metrics.p4.require({k: v for k, v in scan["config"].items() if k != "seed"} == config and
                               (scan["executable_sha256"], scan["source_revision"], scan["intervention"]) == identity,
                               "seed pairs have different durations, settings or executable identities")
        history = []
        for rows in zip(*(scan["history"] for scan in scans)):
            base = rows[0]
            metrics.p4.require(all(row["step"] == base["step"] for row in rows), "seed sample clocks differ")
            history.append(dict(step=base["step"], time_s=base["time_s"],
                                primary={key: reported_pairs(rows, "primary", key) for key in base["primary"]["baseline"]},
                                energy_J={key: reported_pairs(rows, "energy", key)
                                          for key in (*metrics.p4.ENERGY_KEYS, "total_J")},
                                regions={name: region_history(rows, name, config["density_m3"])
                                         for name in base["regions"]}))
            if sphere:
                history[-1]["impacts_by_seed"] = {scan["config"]["seed"]: row["impacts"]
                                                 for scan, row in zip(scans, rows)}
        result.update(config=config, startup=window_report(scans, "startup"),
                      window_41_60_s=window_report(scans, "window_41_60_s"), history=history)
    except (ArithmeticError, ValueError, KeyError, TypeError) as issue:
        result.update(status="ERROR", reason=str(issue))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="+", type=Path, help="Phase 5 stage directories containing the paired runs")
    parser.add_argument("--baselines", type=Path, help="separate baseline directory for a single active stage")
    parser.add_argument("--statistics", type=Path, help="optional archived Phase 4 statistics JSON")
    parser.add_argument("--seeds", nargs="+", default=list(range(8301, 8305)), type=int)
    parser.add_argument("--solvers", nargs="+", choices=("native", "nodal"), default=["native", "nodal"])
    parser.add_argument("--thermal", nargs="+", choices=("warm", "cold"), default=["warm"])
    parser.add_argument("--arm", choices=("downstream", "lateral", "impulse"), default="downstream")
    parser.add_argument("--sphere", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1,5), default=1,
                        help="parallel solver/thermal groups, never split a trajectory")
    args = parser.parse_args()
    if args.baselines is not None and len(args.stage) != 1:
        parser.error("--baselines requires exactly one active stage")
    for name in ("stage", "seeds", "solvers", "thermal"):
        values = getattr(args, name)
        if len(values) != len(set(values)):
            parser.error(f"duplicate {name}")
    stages = []
    for stage in args.stage:
        # Keep all seeds and time samples together within a group. The
        # wall-clock order of solver completion cannot change the order
        # of the reported statistics or the arithmetic inside each pair.
        tasks = [(stage, solver, thermal, args.seeds, args.arm, args.statistics, args.baselines, args.sphere)
                 for solver, thermal in product(args.solvers, args.thermal)]
        if args.workers == 1:
            groups = [stage_group(*task) for task in tasks]
        else:
            with ProcessPoolExecutor(max_workers=min(len(tasks), args.workers)) as pool:
                futures = [pool.submit(stage_group, *task) for task in tasks]
                groups = [future.result() for future in futures]
        stages.append(dict(directory=str(stage.resolve()), baseline_directory=str((args.baselines or stage).resolve()),
                           groups=groups))
    statuses = {group["status"] for stage in stages for group in stage["groups"]}
    status = "ERROR" if "ERROR" in statuses else ("SKIPPED" if "SKIPPED" in statuses else "PASS")
    print(json.dumps(dict(schema_version=1, status=status, statistical_unit="paired seed history",
                          scope="descriptive numerical comparison", stages=stages), indent=2, allow_nan=False))
    return 2 if status == "ERROR" else 0


if __name__ == "__main__":
    raise SystemExit(main())
