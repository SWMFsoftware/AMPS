#!/usr/bin/env python3
"""Quantify the boundary-flux change with independent MT production-setting runs."""

import argparse
from collections import Counter
import math
from pathlib import Path

from goce_convergence_report import (audit_run, group_metrics, load_builds, plt, run_status,
                                     save, validate_plan, write_csv)
from goce_expanded_convergence import CASES, LEGACY_FLUX_MT_SEED_START, RANKS, REPLICATES
from goce_sampling_convergence import REPO, read_json, sha256, write_json


def report(old_root, corrected_root, output, legacy_build, corrected_build):
    older = read_json(old_root / "plan.json")
    corrected = read_json(corrected_root / "plan.json")
    validate_plan(corrected)
    if (older["experiment"] != "mt-legacy-flux-contrast" or len(older["jobs"]) != len(CASES)
            or set(job["case"] for job in older["jobs"]) != set(CASES)):
        raise ValueError("Expected the frozen five-case MT legacy-flux experiment")
    corrected_seeds = {seed for job in corrected["jobs"] for seed in job["rank_seeds"]}
    old_seeds = [seed for job in older["jobs"] for seed in job["rank_seeds"]]
    expected = set(range(LEGACY_FLUX_MT_SEED_START, LEGACY_FLUX_MT_SEED_START + RANKS * len(CASES)))
    if len(set(old_seeds)) != len(old_seeds) or set(old_seeds) != expected or corrected_seeds.intersection(old_seeds):
        raise ValueError("Legacy MT and corrected MT streams must have disjoint rank seed allocations")
    old_receipt = load_builds([legacy_build])["500"]
    new_receipt = load_builds([corrected_build])["500"]
    for key in ("source_revision", "source_sha256", "shared_library_sha256", "mpi", "compiler", "rng"):
        if old_receipt[1][key] != new_receipt[1][key]:
            raise ValueError(f"Different physics baseline identity or RNG in {key}")
    output.mkdir()
    results = []
    for old in older["jobs"]:
        case = old["case"]
        matches = [job for job in corrected["jobs"] if (job["case"], job["level"]) == (case, "500")]
        old_status, message = run_status(REPO / old["directory"], case)
        available = [job for job in matches if run_status(REPO / job["directory"], case)[0] == "COMPLETE"]
        row = {"case": case, "utc": old["utc"], "legacy_run_id": old["directory"], "legacy_seed": old["seed"],
               "corrected_runs_complete": len(available), "status": old_status, "diagnostic": message}
        if old_status == "COMPLETE" and len(available) == REPLICATES:
            try:
                old_metrics = audit_run(old, old_receipt, older)[0]
                corrected_metrics = [audit_run(job, new_receipt, corrected)[0] for job in available]
                group = group_metrics(corrected_metrics)
                mean = group["mean_deceleration_um_s2"]
                change = mean - old_metrics["deceleration_um_s2"]
                sigma = math.hypot(group["seed_mean_se_um_s2"], old_metrics["hit_sigma_um_s2"])
                row.update(status="AUDITED", corrected_mean_um_s2=mean,
                           legacy_deceleration_um_s2=old_metrics["deceleration_um_s2"],
                           corrected_seed_mean_se_um_s2=group["seed_mean_se_um_s2"],
                           corrected_hit_mean_se_um_s2=group["hit_mean_se_um_s2"],
                           legacy_independent_hit_sigma_um_s2=old_metrics["hit_sigma_um_s2"],
                           corrected_minus_legacy_um_s2=change,
                           corrected_minus_legacy_pct_of_corrected=100 * change / mean,
                           combined_conditional_se_um_s2=sigma,
                           exceeds_two_combined_se=abs(change) > 2 * sigma,
                           legacy_hit_count=old_metrics["hits"], corrected_mean_hit_count=group["mean_hits"])
            except (KeyError, OSError, ValueError) as error:
                row.update(status="ERROR", diagnostic=str(error))
        elif old_status == "COMPLETE":
            row["status"] = "PENDING_CORRECTED_REPEATS"
        results.append(row)
    write_csv(output / "flux-contrast.csv", results)
    write_json(output / "summary.json", {"status_counts": dict(Counter(row["status"] for row in results)),
               "legacy_plan_sha256": sha256(old_root / "plan.json"), "corrected_plan_sha256": sha256(corrected_root / "plan.json"),
               "legacy_build_sha256": sha256(legacy_build), "corrected_build_sha256": sha256(corrected_build),
               "scope": "paired state and MT generator, eight corrected runs versus one legacy-flux run per state"})
    valid = [row for row in results if row["status"] == "AUDITED"]
    if valid:
        fig, ax = plt.subplots(figsize=(6.5, 3.4), constrained_layout=True)
        ax.axhline(0, color="#737373", linewidth=0.8)
        ax.errorbar([CASES.index(row["case"]) for row in valid], [row["corrected_minus_legacy_um_s2"] for row in valid],
                    yerr=[2 * row["combined_conditional_se_um_s2"] for row in valid], fmt="o", color="#21646a",
                    capsize=3, label="±2 combined SE")
        ax.set_xticks(range(len(CASES)))
        ax.set_xticklabels([case[-3:] for case in CASES])
        ax.set_xlabel("Epoch")
        ax.set_ylabel("Corrected minus legacy deceleration (µm/s²)")
        ax.legend(frameon=False)
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        save(fig, output, "goce-mt-inflow-flux-contrast")
    return int(any(row["status"] != "AUDITED" for row in results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("legacy_root", "corrected_root", "output", "legacy_build", "corrected_build"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    raise SystemExit(report(*(path.resolve() for path in vars(args).values())))


if __name__ == "__main__":
    main()
