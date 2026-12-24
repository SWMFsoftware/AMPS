#!/usr/bin/env python3
"""Reopen every frozen GOCE Round 2A trajectory before testing its two families."""

import argparse
from collections import defaultdict
import math
from pathlib import Path
import shutil

import numpy as np
from scipy.stats import chi2, t

from goce_burn_in import FIRST_MATCHED_WINDOW, audit, checked_inputs, write_csv
from goce_burn_in_diagnostics import projection, rate_and_impulse
from goce_convergence_report import PRECISION_PERCENT
from goce_publication_round2a import (COHORTS, LANES, NATIVE_FORCE_NAMES, RESULT,
                                      check_input_deltas, command_for, for_job, load_plan)
from goce_sampling_convergence import REPO, read_json, read_rows, sha256, write_json
from goce_startup_statistics import covariance_partition
from goce_expanded_convergence import check_hash


ALPHA = 0.025
QUANTITIES = ("deceleration_um_s2", "hits_per_move")
MEAN_TARGETS = {"013": (2, QUANTITIES[0]), "038": (1, QUANTITIES[1])}
VARIANCE_DIRECTIONS = {"025": -1, "038": 1}


def paired_summary(differences):
    """Keep one paired difference per seed in all t intervals."""
    values = np.asarray(differences)
    dof = len(values) - 1
    if dof < 1 or not np.isfinite(values).all():
        raise ValueError("A paired estimate requires two or more finite independent seeds")
    mean = float(values.mean())
    sd = float(values.std(ddof=1))
    se = sd / math.sqrt(dof + 1)
    statistic = abs(mean) / se if se else (math.inf if mean else 0.0)
    result = dict(n=dof + 1, difference_mean=mean, paired_sd=sd, paired_se=se,
                  unadjusted_p=float(2 * t.sf(statistic, dof)),
                  two_se_screen="PASS" if abs(mean) <= 2 * se else "FAIL")
    for name, alpha in (("pointwise_95", 0.05), ("family_97_5", ALPHA)):
        half = float(t.ppf(1 - alpha / 2, dof) * se)
        result.update({f"{name}_low": mean - half, f"{name}_high": mean + half,
                       f"{name}_half_width": half})
    return result


def confirm(p_value, effect_from_null, direction):
    """Distinguish a directional reproduction from an unresolved or opposite result."""
    if p_value > ALPHA:
        result = "UNRESOLVED"
    else:
        result = "REPRODUCED_DIRECTION" if direction * effect_from_null > 0 else "OPPOSITE_DIRECTION"
    return dict(bonferroni_p=min(1.0, 2.0 * p_value), alpha=ALPHA, outcome=result)


def scatter_summary(values, native_variances):
    """Invert the fixed-relative-variance chi-square pivot for its common scale."""
    metrics, covariance = covariance_partition(values, native_variances)
    statistic, dof = metrics["chi_square"], metrics["degrees_of_freedom"]
    for name, alpha in (("pointwise_95", 0.05), ("family_97_5", ALPHA)):
        lower, upper = chi2.ppf([alpha / 2, 1 - alpha / 2], dof)
        metrics.update({f"{name}_low": float(statistic / upper), f"{name}_high": float(statistic / lower)})
    return metrics, covariance


def projection_series(plots, conditions, slot_count):
    """Read species contributions for the exact audited matched windows."""
    import json

    path = plots / "force-history.jsonl"
    history = [json.loads(line) for line in path.read_text().splitlines()][FIRST_MATCHED_WINDOW:]
    if len(history) != slot_count or any(row["sample_length_iterations"] != 1000 for row in history):
        raise ValueError(f"Unexpected matched window exposure in {path}")
    return [{species["name"]: {"hits": species["hits"],
                              "deceleration": projection(species["force_N"], conditions["along_grf"],
                                                         conditions["mass_kg"])}
             for species in row["species"]} for row in history]


def check_manifest(plan, digest, job, path, executable):
    manifest = read_json(path / "run-manifest.json")
    cpus = manifest["cpus"]
    expected = dict(plan_sha256=digest, rank_seeds=job["rank_seeds"],
                    executable_sha256=plan["executable_sha256"], build=plan["builds"]["500"],
                    source_revision=plan["source_revision"], mpi_ranks=6, threads_per_rank=1,
                    deck_sha256=job["deck_sha256"], conditions_sha256=job["conditions_sha256"],
                    epochs_sha256=job["epochs_sha256"], mesh_sha256=plan["mesh_sha256"],
                    species_sha256=plan["species_sha256"], command=command_for(job, cpus))
    if (cpus not in LANES.values() or any(manifest[key] != value for key, value in expected.items())
            or (path / job["case"] / "amps").resolve(strict=True) != executable.resolve(strict=True)):
        raise ValueError(f"Unexpected MPI or executable identity in {path}")


def reopen(plan, digest):
    """Re-audit native inputs and force hashes; no interim scoring is allowed."""
    if any(not (REPO / j["directory"] / RESULT).is_file()
           or read_json(REPO / j["directory"] / RESULT)["status"] != "AUDITED" for j in plan["jobs"]):
        raise ValueError("A complete and audited 64-trajectory cohort is required")
    histories, windows_all, receipts = defaultdict(list), [], []
    for job in plan["jobs"]:
        audit_plan = for_job(plan, job)
        path, receipt, executable = checked_inputs(audit_plan, job)
        check_input_deltas(plan, job, path)
        check_manifest(plan, digest, job, path, executable)
        plots, windows = audit(audit_plan, job, path, receipt)
        outcome = read_json(path / RESULT)
        if windows != outcome["windows"] or set(outcome["force_files_sha256"]) != NATIVE_FORCE_NAMES:
            raise ValueError(f"Native window readback differs from the audit receipt: {path}")
        for name, source_digest in outcome["force_files_sha256"].items():
            check_hash(plots / name, source_digest)
        matched = windows[FIRST_MATCHED_WINDOW:]
        native = projection_series(plots, read_json(path / job["case"] / "conditions.json"), len(matched))
        histories[job["epoch"]].append((job, matched, native))
        windows_all.extend(dict(job=job["id"], epoch=job["epoch"], seed=job["seed"], native_window=i,
                                **row) for i, row in enumerate(windows))
        receipts.append(dict(job=job["id"], epoch=job["epoch"], seed=job["seed"], wall_s=outcome["wall_s"],
                             run_result_sha256=sha256(path / RESULT),
                             run_manifest_sha256=sha256(path / "run-manifest.json"),
                             native_sha256=outcome["force_files_sha256"]))
    return histories, windows_all, receipts


def species_pool(series, indices):
    """Preserve exact simulated hit counts and average equal-exposure forces."""
    names = sorted(series[indices[0]])
    if any(sorted(series[index]) != names for index in indices):
        raise ValueError("Species identities changed within a trajectory")
    return {name: {quantity: sum(series[i][name][quantity] for i in indices) / divisor
                   for quantity, divisor in (("hits", 1), ("deceleration", len(indices)))}
            for name in names}


def attribute(job, windows, records, first, last, label):
    """Close the symmetric count–impulse decomposition against audited totals."""
    early, late = species_pool(records, first), species_pool(records, last)
    if len(first) != len(last) or early.keys() != late.keys():
        raise ValueError("Attribution requires the same species and exposure in both pools")
    exposure = 1000 * len(first)
    rows = []
    for name in early:
        before, after = early[name], late[name]
        count, impulse, empty = rate_and_impulse(before, after, "deceleration")
        if not math.isclose(count + impulse, after["deceleration"] - before["deceleration"], abs_tol=1e-14):
            raise ValueError(f"Species decomposition did not close for {job['id']}/{name}")
        rows.append(dict(job=job["id"], epoch=job["epoch"], seed=job["seed"], comparison=label, species=name,
                         delta_hits_per_move=(after["hits"] - before["hits"]) / exposure,
                         count_um_s2=count, mean_impulse_um_s2=impulse, empty_window=empty))
    expected_hits = sum(windows[index]["hits"] for index in last) - sum(windows[index]["hits"] for index in first)
    expected_force = (sum(windows[i][QUANTITIES[0]] for i in last)
                      - sum(windows[i][QUANTITIES[0]] for i in first)) / len(first)
    if (not math.isclose(sum(row["delta_hits_per_move"] for row in rows) * exposure, expected_hits, abs_tol=1e-9)
            or not math.isclose(sum(row["count_um_s2"] + row["mean_impulse_um_s2"] for row in rows),
                                expected_force, rel_tol=0, abs_tol=5e-8)):
        raise ValueError(f"Species sums disagree with the audited total differences for {job['id']}")
    return rows


def summarize_attribution(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["epoch"], row["comparison"], row["species"]].append(row)
    result = []
    for (epoch, comparison, species), group in sorted(groups.items()):
        for field in ("delta_hits_per_move", "count_um_s2", "mean_impulse_um_s2"):
            summary = paired_summary([row[field] for row in group])
            intervals = {key: value for key, value in summary.items()
                         if key.startswith("pointwise_95") or key in {"n", "difference_mean", "paired_se"}}
            result.append(dict(epoch=epoch, comparison=comparison, species=species, quantity=field,
                               empty_seed_pools=sum(row["empty_window"] for row in group), **intervals))
    return result


def describe(histories):
    """Compute just the preregistered endpoints and prespecified diagnostics."""
    tables = {name: [] for name in ("means", "scatter", "legacy_matched", "legacy_scatter", "covariance",
                                   "late_descriptive", "precision", "attribution", "attribution_summary")}
    for epoch, cohort in histories.items():
        if len(cohort) != COHORTS[epoch]:
            raise ValueError(f"Incomplete prespecified cohort at {epoch}")
        n = len(cohort)
        fields = {key: np.array([[row[key] for row in window] for _, window, _ in cohort]) for key in QUANTITIES}
        for key, values in fields.items():
            for end in (1, 2, 3):
                row = dict(epoch=epoch, quantity=key, contrast=f"W{end}-W0",
                           **paired_summary(values[:, end] - values[:, 0]))
                tables["legacy_matched"].append(row)
                if MEAN_TARGETS.get(epoch) == (end, key):
                    tables["means"].append(dict(
                        row, expected_direction="positive",
                        **confirm(row["unadjusted_p"], row["difference_mean"], 1)))
                    if epoch == "013":
                        ref = float(abs(values[:, 0].mean()))
                        width = 100 * row["pointwise_95_half_width"] / ref
                        tables["precision"].append(dict(epoch=epoch, quantity="W2-W0 deceleration", n=n,
                                                        reference_um_s2=ref, t95_half_width_percent=width,
                                                        historical_planning_target_percent=PRECISION_PERCENT))
            if epoch in MEAN_TARGETS:
                differences = values[:, 4:6].mean(axis=1) - values[:, 2:4].mean(axis=1)
                summary = paired_summary(differences)
                fields_95 = {name: value for name, value in summary.items()
                             if name.startswith("pointwise_95") or name in {"n", "difference_mean", "paired_sd", "paired_se"}}
                tables["late_descriptive"].append(dict(epoch=epoch, quantity=key, **fields_95))
        pooled_input = fields[QUANTITIES[0]][:, 1:4]
        pooled = pooled_input.mean(axis=1)
        variances = np.square([[row["hit_sigma_um_s2"] for row in window[1:4]] for _, window, _ in cohort])
        scatter, covariance = scatter_summary(pooled_input, variances)
        tables["legacy_scatter"].append(dict(epoch=epoch, n=n, **scatter))
        for i in range(3):
            for j in range(i, 3):
                tables["covariance"].append(dict(epoch=epoch, window_i=i+1, window_j=j+1,
                                                 covariance_um2_s4=float(covariance[i, j]),
                                                 correlation=float(covariance[i, j] / math.sqrt(
                                                     covariance[i, i] * covariance[j, j]))))
        if epoch in VARIANCE_DIRECTIONS:
            direction = VARIANCE_DIRECTIONS[epoch]
            tables["scatter"].append(dict(epoch=epoch, n=n, **scatter,
                                         expected_direction="below_one" if direction < 0 else "above_one",
                                         **confirm(scatter["chi_square_two_sided_p"],
                                                   scatter["chi_square_per_dof"] - 1, direction)))
        mean = float(pooled.mean())
        sd = float(pooled.std(ddof=1))
        se = sd / math.sqrt(n)
        tables["precision"].append(dict(epoch=epoch, quantity="W1-W3 pooled deceleration", n=n,
                                        reference_um_s2=mean, single_run_sd_um_s2=sd, ensemble_se_um_s2=se,
                                        single_run_sd_percent=100 * sd / mean, ensemble_se_percent=100 * se / mean,
                                        t95_half_width_percent=100 * float(t.ppf(0.975, n-1)) * se / mean))
        if epoch in MEAN_TARGETS:
            end, _ = MEAN_TARGETS[epoch]
            for job, windows, records in cohort:
                tables["attribution"].extend(attribute(job, windows, records, (0,), (end,), f"W{end}-W0"))
                tables["attribution"].extend(attribute(job, windows, records, (2, 3), (4, 5), "mean(W4,W5)-mean(W2,W3)"))
    tables["attribution_summary"] = summarize_attribution(tables["attribution"])
    return tables


def report(root, output):
    plan, digest = load_plan(root)
    histories, windows, receipts = reopen(plan, digest)
    tables = describe(histories)
    output.mkdir()
    for relative, expected in plan["historical_report_sha256"].items():
        source = REPO / relative
        target = output / f"historical-{source.name}"
        shutil.copyfile(source, target)
        check_hash(target, expected)
    # Read the four original screens into a compact historical comparison,
    # preserving the complete original tables in their own CSV files.
    original_means = read_rows(output / "historical-contrasts.csv")
    original_scatter = read_rows(output / "historical-variance.csv")
    original_flags = [row for row in original_means if row["group"] == "legacy_matched" and row["two_se_screen"] == "FAIL"]
    original_scatter_flags = [row for row in original_scatter if row["scatter_criterion"] == "FAIL"]
    if len(original_flags) != 2 or len(original_scatter_flags) != 2:
        raise ValueError("The preserved historical flag counts changed")
    for name, rows in dict(tables, windows=windows).items():
        write_csv(output / f"{name}.csv", rows)
    write_json(output / "report.json", dict(
        status="COMPLETE_NATIVE_AUDIT", plan_sha256=digest, cohorts=COHORTS,
        native_audits=len(receipts), family_alpha=0.05, endpoint_alpha=ALPHA,
        primary_means=tables["means"], primary_scatter=tables["scatter"],
        historical_two_se_flags=original_flags, historical_scatter_flags=original_scatter_flags,
        files_sha256={path.name: sha256(path) for path in sorted(output.glob("*.csv"))},
        runs=receipts, interpretation="Fixed-state model experiment; causal startup and flight qualification remain separate."))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.root.resolve(), args.output.resolve())


if __name__ == "__main__":
    main()
