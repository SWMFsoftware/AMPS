#!/usr/bin/env python3
"""Decompose paired GOCE window changes using audited native force histories."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np

from goce_burn_in import FIRST_MATCHED_WINDOW, paired_difference
from goce_convergence_report import write_csv
from goce_sampling_convergence import REPO, read_json, read_rows, sha256, write_json


def projection(vector, tangent, mass):
    """Positive deceleration opposite the inertial spacecraft tangent."""
    return -1e6 * float(np.dot(vector, tangent)) / mass


def native_series(path, conditions, outcome):
    plots = path / "PT/plots"
    records = {}
    for name in ("force-history.jsonl", "force-components.jsonl"):
        native = plots / name
        if sha256(native) != outcome["force_files_sha256"][name]:
            raise ValueError(f"Native audited history changed at {native}")
        records[name] = [json.loads(line) for line in native.read_text().splitlines()][FIRST_MATCHED_WINDOW:]
    series = []
    for force, components in zip(*records.values()):
        if force["output_number"] != components["output_number"] or force["sample_length_iterations"]!=1000:
            raise ValueError("Force-component history or matched exposure disagrees")
        cuts = {row["name"]: row for row in components["species"]}
        amounts = {}
        for row in force["species"]:
            name = row["name"]
            along = conditions["along_grf"]
            mass = conditions["mass_kg"]
            amounts[name] = {
                "hits": row["hits"], "deceleration": projection(row["force_N"], along, mass),
                "normal": projection(cuts[name]["normal_force_N"], along, mass),
                "tangential": projection(cuts[name]["tangential_force_N"], along, mass),
            }
        series.append(amounts)
    if len(series)!=4:
        raise ValueError("Four matched 1000-move windows are required")
    return series


def rate_and_impulse(early, late, key):
    """Use the symmetric identity Δ(ab) = Δa b̄ + ā Δb at equal exposure."""
    first, end = early["hits"], late["hits"]
    first_force, end_force = early[key], late[key]
    before, after = first_force/first if first else None, end_force/end if end else None
    # If only one window contains impacts, its apparent count change carries
    # the entire contribution. No mean impulse is inferred for an empty window.
    if before is None or after is None:
        return end_force-first_force, 0.0, True
    return (end-first)*(before+after)/2, (after-before)*(first+end)/2, False


def diagnose(root, audit, output):
    """Refuse partial cells so the paired diagnostics use the full frozen seeds."""
    output.mkdir()
    plan = read_json(root / "burn-in-plan.json")
    status = read_json(audit / "status.json")
    if status["plan_sha256"]!=sha256(root / "burn-in-plan.json") or status["run_counts"]!={"AUDITED": len(plan["jobs"])}:
        raise ValueError("A matching, complete native re-audit is required")
    rows, rare_empty = [], 0
    late_values = defaultdict(list)
    for job in plan["jobs"]:
        path = REPO / job["directory"]
        case = job["case"]
        point = path / case
        conditions = read_json(point / "conditions.json")
        outcome = read_json(path / "burn-in-result.json")
        series = native_series(point / case, conditions, outcome)
        late_values[(case, job["level"])].append([
            sum(item["deceleration"] for item in window.values()) for window in series[1:]])
        early = series[0]
        for index, late in enumerate(series[1:], start=1):
            closure = sum(row["deceleration"] for row in late.values()) - sum(
                row["deceleration"] for row in early.values())
            rebuilt = 0.0
            for species in early:
                for component in ("deceleration", "normal", "tangential"):
                    count, impulse, empty = rate_and_impulse(early[species], late[species], component)
                    change = late[species][component]-early[species][component]
                    if not math.isclose(count+impulse, change, abs_tol=1e-13):
                        raise ValueError("Rate and impulse decomposition does not close")
                    if component=="deceleration":
                        rebuilt+=count+impulse
                    rare_empty+=empty
                    rows.append({"case": case, "level": job["level"], "seed": job["seed"],
                                 "window": index, "species": species, "component": component,
                                 "delta_um_s2": change, "count_um_s2": count, "mean_impulse_um_s2": impulse})
            if not math.isclose(rebuilt, closure, abs_tol=1e-13):
                raise ValueError("Native force changes disagree with species decomposition")
    write_csv(output / "paired-components.csv", rows)
    by_cell = defaultdict(dict)
    by_species = defaultdict(list)
    for row in rows:
        cell = tuple(row[k] for k in ("case", "level", "window", "component"))
        by_species[(*cell, row["species"])].append(row)
        per_seed = by_cell[cell].setdefault(row["seed"], dict(delta_um_s2=0.0, count_um_s2=0.0, mean_impulse_um_s2=0.0))
        for key in per_seed:
            per_seed[key]+=row[key]
    summary = []
    for group, outcomes in [(key, list(values.values())) for key, values in by_cell.items()] + list(by_species.items()):
        for key in ("delta_um_s2", "count_um_s2", "mean_impulse_um_s2"):
            changes = [row[key] for row in outcomes]
            summary.append(dict(zip(("case", "level", "window", "component", "species"), group),
                                quantity=key, **paired_difference(changes, np.zeros(len(changes)))))
    write_csv(output / "component-diagnostics.csv", summary)
    # Separate the empirical variance between late windows from the pointwise
    # hit estimator. The covariance terms use only eight seed realizations.
    # They quantify this sample of trajectories and do not identify a mechanism.
    scatter = []
    for (case, level), data in late_values.items():
        values = np.asarray(data)
        covariance = np.cov(values, rowvar=False, ddof=1)
        independent_var = float(np.trace(covariance)/9.0)
        actual_var = float(np.var(values.mean(axis=1), ddof=1))
        if not math.isclose(actual_var, float(covariance.sum()/9.0), abs_tol=1e-13):
            raise ValueError("Empirical force covariance reconstruction does not close")
        scatter.append({"case": case, "level": level, "replicates": len(values),
                        "independent_window_variance_um2_s4": independent_var,
                        "actual_pooled_variance_um2_s4": actual_var,
                        "cross_window_covariance_contribution_um2_s4": actual_var-independent_var,
                        "pooled_variance_ratio": actual_var/independent_var})
    write_csv(output / "late-window-variance.csv", scatter)
    write_json(output / "receipt.json", {
        "plan_sha256": status["plan_sha256"], "native_status_sha256": sha256(audit / "status.json"),
        "seeds": len(plan["jobs"]), "decomposition_rows": len(rows), "zero_impact_component_windows": rare_empty,
        "qualification": "descriptive attribution based on resolved model impulse per simulated impact",
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    diagnose(options.root, options.audit, options.output)


if __name__=="__main__":
    main()
