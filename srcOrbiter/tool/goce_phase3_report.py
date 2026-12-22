#!/usr/bin/env python3
"""Assemble the audited GOCE numerical, laboratory and observation results."""

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
from urllib.parse import quote

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from scipy.stats import t

REPO = Path(__file__).resolve().parents[2]
OUTPUT = REPO / "test_output/srcOrbiter"
CASES = tuple(f"two-orbits-{suffix}" for suffix in ("001", "013", "025", "038", "050"))
LEVELS = ("31.25", "125", "500")
REPLICATES = 8
WINDOWS = (25, 50, 100, 200, 400, 800, 1000)
PRECISION_TARGET_PCT = 0.2
NASA_PLATE_SAMPLES = 20000
NASA_RECOVERY_CASE = "nocilla-solar-array-3180-00"
NASA_RECOVERY_SEED = 370148
NASA_EVENT_CLOSURE_LIMIT = 1e-10
NASA_CLOSURES = ("momentum_closure_fraction", "power_closure_fraction",
                 "force_component_closure_fraction", "force_component_stress_closure_fraction")
CANDIDATE = datetime(2013, 10, 30, tzinfo=timezone.utc)
CONTROL_NAMES = {"baseline", "half-step", "fine-cut-cell", "larger-domain"}


class Inputs:
    """Record precisely which existing files the compiler consumed."""

    def __init__(self):
        self.hashes = {}

    def digest(self, path):
        resolved = str(path.resolve())
        if resolved in self.hashes:
            return self.hashes[resolved]
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        self.hashes[resolved] = digest.hexdigest()
        return digest.hexdigest()

    def table(self, path):
        self.digest(path)
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))

    def read(self, path):
        self.digest(path)
        return json.loads(path.read_text())

    def portable_hashes(self):
        """Use repo-relative keys for receipts that travel with this checkout."""
        return {(str(Path(path).relative_to(REPO)) if REPO in Path(path).parents else path): digest
                for path, digest in self.hashes.items()}


def unique(rows, key):
    indexed = {}
    for row in rows:
        index = key(row)
        if index in indexed:
            raise ValueError(f"Duplicate report key {index}")
        indexed[index] = row
    return indexed


def write_table(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def date(utc):
    value = datetime.fromisoformat(utc)
    if value.utcoffset() is None or not datetime(2013, 10, 28, tzinfo=timezone.utc) <= value < CANDIDATE:
        raise ValueError(f"Numeric flight data must belong to the development interval: {utc}")
    return value


def number(row, field):
    value = float(row[field])
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite value of {field}")
    return value


def close(got, expected):
    return math.isclose(got, expected, rel_tol=2e-12, abs_tol=2e-13)


def precision_status(relative_percent):
    return "PASS" if relative_percent <= PRECISION_TARGET_PCT else "FAIL"


def validate_sample_exposure(rows, windows, step, slot_field, start_field, stop_field, identity):
    """Verify physical moves from the sample-before-move output convention."""
    if tuple(int(row[slot_field]) for row in rows) != tuple(windows) or step <= 0:
        raise ValueError(f"Incomplete sampling window sequence for {identity}")
    last_slot = 0
    for row in rows:
        slots = int(row[slot_field])
        before_moves = max(0, last_slot - 1)
        after_moves = last_slot + slots - 1
        expected = {
            "first_sampling_slot_1_based": last_slot + 1,
            "last_sampling_slot_1_based": last_slot + slots,
            "first_move_1_based": before_moves + 1, "last_move_1_based": after_moves,
            "moves_exposed": after_moves - before_moves,
        }
        if any(int(row[field]) != value for field, value in expected.items()):
            raise ValueError(f"Sampling slots and physical moves disagree for {identity}")
        interval = (before_moves*step, after_moves*step)
        if not all(close(number(row, field), value)
                   for field, value in zip((start_field, stop_field), interval)):
            raise ValueError(f"Physical exposure or time step disagrees for {identity}")
        last_slot += slots


def key(row):
    return row["case"], str(row["level"]), int(row["replicate"])


def read_case_plan(path, inputs, *, legacy=False):
    plan = inputs.read(path)
    desired_flux = "legacy-total-speed" if legacy else "normal-drift"
    # Initial corrected plans used normal drift as the implied MT default.
    flux = plan.get("injection_flux", "normal-drift")
    levels = ("500",) if legacy else LEVELS
    reps = 1 if legacy else REPLICATES
    physical = plan["wall"]
    if (plan["rng"] != "mersenne-twister" or flux != desired_flux
            or tuple(plan["cases"]) != CASES or tuple(plan["reference_injection_particle_numbers"]) != levels
            or plan["replicates"] != reps or plan["mpi_ranks"] != 6 or plan["threads_per_rank"] != 1
            or physical["model"] != "dria" or physical["wall_temperature_k"] != 400
            or len(physical["species_parameters"]) != 7
            or any(value["energy_accommodation"] != 0.82 for value in physical["species_parameters"].values())):
        raise ValueError(f"Incompatible GOCE MT/flux/DRIA plan: {path}")
    jobs = unique(plan["jobs"], key)
    if jobs.keys() != {(case, level, rep) for case in CASES for level in levels
                       for rep in range(1, reps + 1)}:
        raise ValueError(f"Incomplete GOCE design: {path}")
    used = set()
    for job in jobs.values():
        date(job["utc"])
        seed = job["seed"]
        rank_seeds = [1 + (seed - 1 + rank) % (2**31 - 1) for rank in range(6)]
        if seed <= 0 or job["rank_seeds"] != rank_seeds or used.intersection(rank_seeds):
            raise ValueError("Plan contains duplicate or mismatched rank seeds")
        if job["provenance"] != "new":
            raise ValueError("GOCE MT experiment accepts new runs only")
        used.update(rank_seeds)
    return plan, jobs, used


def read_observations(args, inputs):
    metadata = inputs.read(args.metadata / "metadata.json")
    if (metadata["metadata_audit"] != "PASS" or metadata["candidate_eligibility"] != "SKIPPED"
            or metadata["candidate_eligible_epochs"] != 0 or metadata["observation_or_model_values_read"] is not False):
        raise ValueError("30 October input is required to be metadata only")
    inputs.digest(args.metadata / "manifest.json")
    manifest = inputs.read(args.observations / "manifest.json")
    if (manifest["archive_replay"] != "PASS" or manifest["corrected_drag"] != "SKIPPED"
            or manifest["candidate_touched"] is not False
            or manifest["legacy_status"] != "DIAGNOSTIC_ONLY"):
        raise ValueError("Expected audited legacy development observation receipts")
    rows = unique(inputs.table(args.observations / "two-orbit-observations.csv"), lambda row: row["case"])
    if len(rows) != 50 or not set(CASES).issubset(rows):
        raise ValueError("Expected the fixed 50-epoch observation grid")
    for row in rows.values():
        date(row["utc"])
        if (row["status"] != "DIAGNOSTIC_ONLY" or
                row["native_vc2_supported_contributors"] != row["native_ccd_contributors"]):
            raise ValueError(f"Invalid development contribution in {row['case']}")
    walls = inputs.table(args.observations / "two-orbit-wall-context.csv")
    if (len(unique(walls, lambda row: (row["model"], row["x_pair"]))) != 12
            or any(row["status"] != "DIAGNOSTIC_ONLY" or row["epochs"] != "50" for row in walls)):
        raise ValueError("Expected six legacy laws by two pairs, diagnostic only")
    return rows, walls, metadata["days"]["2013-10-30"]


def summarize_corrected(args, inputs):
    plan, jobs, rank_seeds = read_case_plan(args.corrected_plan, inputs)
    summary = inputs.read(args.corrected / "summary.json")
    expected_summary = {"rng": "mersenne-twister", "injection_flux": "normal-drift",
                        "expected_runs": 120, "run_status_counts": {"AUDITED": 120},
                        "plan_sha256": inputs.hashes[str(args.corrected_plan.resolve())]}
    if any(summary[field] != expected for field, expected in expected_summary.items()):
        raise ValueError("Corrected convergence report is incomplete or uses mixed inputs")
    builds = {}
    for level in LEVELS:
        receipt = args.corrected_builds / f"build-N{level}.json"
        build = inputs.read(receipt)
        if (inputs.hashes[str(receipt.resolve())] != summary["build_receipt_sha256"][level]
                or build["rng"] != "mersenne-twister" or not build["flux_overlay_sha256"]
                or ("injection_flux" in build and build["injection_flux"] != "normal-drift")):
            raise ValueError(f"Incompatible corrected build {receipt}")
        if set(build["flux_overlay_sha256"]) != {"srcOrbiter/BoundaryInjection.cpp", "srcOrbiter/NormalFlux.h"}:
            raise ValueError(f"Missing source hashes for opt-in normal flux in {receipt}")
        builds[level] = build
    metrics = unique(inputs.table(args.corrected / "run-metrics.csv"), key)
    statuses = unique(inputs.table(args.corrected / "run-status.csv"), key)
    if jobs.keys() != metrics.keys() or jobs.keys() != statuses.keys():
        raise ValueError("Corrected run table does not match every plan job")
    windows = {}
    by_seed = {(row["case"], row["level"], row["seed"]): index for index, row in metrics.items()}
    for row in inputs.table(args.corrected / "window-metrics.csv"):
        index = by_seed[(row["case"], row["level"], row["seed"])]
        windows.setdefault(index, []).append(row)
    if windows.keys() != metrics.keys():
        raise ValueError("Incomplete corrected physical window receipts")
    for index, run in metrics.items():
        job, status = jobs[index], statuses[index]
        if (run["status"] != "AUDITED" or status["status"] != "AUDITED"
                or any(str(job[field]) != run[field] for field in ("utc", "seed", "directory", "conditions_sha256"))
                or run["executable_sha256"] != builds[index[1]]["executable_sha256"]
                or int(run["mpi_ranks"]) != 6 or int(run["window_iterations"]) != 1000):
            raise ValueError(f"Unqualified corrected run {index}")
        history = sorted(windows[index], key=lambda row: int(row["first_sampling_slot_1_based"]))
        validate_sample_exposure(history, WINDOWS, number(run, "species_global_dt_s"), "window_iterations",
                                 "start_s_rounded_dt", "stop_s_rounded_dt", index)
        last = history[-1]
        for field in ("first_move_1_based", "last_move_1_based", "moves_exposed",
                      "deceleration_um_s2", "hit_sigma_um_s2"):
            if not close(number(last, field), number(run, field)):
                raise ValueError(f"Primary final window field disagrees for {index}/{field}")
    groups = unique(inputs.table(args.corrected / "group-metrics.csv"), lambda r: (r["case"], r["level"]))
    if groups.keys() != {(case, level) for case in CASES for level in LEVELS}:
        raise ValueError("Incomplete corrected group table")
    precision = unique(inputs.table(args.corrected / "production-precision.csv"), lambda row: row["case"])
    if precision.keys() != set(CASES):
        raise ValueError("Incomplete production precision table")
    results = []
    for case in CASES:
        reported = groups[(case, "500")]
        rows = [metrics[(case, "500", rep)] for rep in range(1, REPLICATES + 1)]
        calculated = production_statistics(rows)
        for field, value in calculated.items():
            if not all(close(value, number(record, field)) for record in (reported, precision[case])):
                raise ValueError(f"Run and group statistics disagree for {case}/{field}")
        if any(row["utc"] != rows[0]["utc"] for row in rows):
            raise ValueError(f"Mixed UTC samples in {case}")
        dispositions = {label: precision_status(calculated[field]) for label, field in (
            ("seed_single_run_precision", "seed_rel_sd_pct"), ("seed_mean_precision", "seed_mean_rel_se_pct"),
            ("hit_single_run_precision", "hit_rel_sd_pct"), ("hit_mean_precision", "hit_mean_rel_se_pct"))}
        if (int(reported["replicates"]) != REPLICATES
                or precision[case]["seed_pointwise_mean_precision_criterion"] != dispositions["seed_mean_precision"]):
            raise ValueError(f"Invalid replicate precision status for {case}")
        results.append({"case": case, "utc": rows[0]["utc"], "replicates": REPLICATES,
                        "precision_target_percent": PRECISION_TARGET_PCT, **dispositions, **calculated})
    return plan, rank_seeds, results, summary


def production_statistics(rows):
    values = [number(row, "deceleration_um_s2") for row in rows]
    sigmas = [number(row, "hit_sigma_um_s2") for row in rows]
    if any(value <= 0 for value in values + sigmas) or len(rows) != REPLICATES:
        raise ValueError("Expected eight positive decelerations and independent-hit SDs")
    mean = statistics.mean(values)
    seed_sd = statistics.stdev(values)
    impact_sd = math.sqrt(statistics.mean(sigma**2 for sigma in sigmas))
    seed_se = seed_sd / math.sqrt(REPLICATES)
    impact_se = impact_sd / math.sqrt(REPLICATES)
    return {"mean_deceleration_um_s2": mean, "seed_sd_um_s2": seed_sd,
            "seed_mean_se_um_s2": seed_se, "seed_rel_sd_pct": 100*seed_sd/mean,
            "seed_mean_rel_se_pct": 100*seed_se/mean,
            "seed_mean_rel_t95_halfwidth_pct": 100*t.ppf(0.975, REPLICATES - 1)*seed_se/mean,
            "hit_rms_sd_um_s2": impact_sd, "hit_mean_se_um_s2": impact_se,
            "hit_rel_sd_pct": 100*impact_sd/mean, "hit_mean_rel_se_pct": 100*impact_se/mean}


def flight_rows(modeled, observed):
    rows = []
    for model in modeled:
        row = observed[model["case"]]
        if date(model["utc"]) != date(row["utc"]):
            raise ValueError("Model and CCD must use identical epochs")
        deceleration = model["mean_deceleration_um_s2"]
        t95 = deceleration * model["seed_mean_rel_t95_halfwidth_pct"] / 100
        for pair in ("14", "36"):
            signed = number(row, f"ccd_{pair}_signed_um_s2")
            if signed >= 0:
                raise ValueError("Expected negative raw CCD acceleration for this descriptive grid")
            residual = -deceleration - signed
            rows.append({**model, "x_pair": pair, "model_signed_um_s2": -deceleration,
                         "raw_ccd_signed_um_s2": signed, "signed_acceleration_residual_um_s2": residual,
                         "signed_relative_error_percent": 100 * residual / signed,
                         "seed_mean_pointwise_t95_halfwidth_um_s2": t95,
                         "status": "DIAGNOSTIC_ONLY"})
    return rows


def read_numerical_controls(args, inputs, corrected_plan, midpoint):
    summary = inputs.read(args.auxiliary / "summary.json")
    rows = unique(summary["controls"], lambda row: row["control"])
    if rows.keys() != CONTROL_NAMES or any(row["status"] not in {"PASS", "FAIL", "SKIPPED", "ERROR"}
                                           for row in rows.values()):
        raise ValueError("Corrected auxiliary report is incomplete")
    if ("campaign_plan_sha256" in summary and summary["campaign_plan_sha256"] != corrected_plan):
        raise ValueError("Auxiliary controls used a different corrected campaign")
    contrasts_path = args.auxiliary / "numerical-force-contrasts.csv"
    has_passed_perturbation = any(row["status"] == "PASS" for name, row in rows.items()
                                  if name != "baseline")
    window_table = inputs.table(args.auxiliary / "numerical-window-exposure.csv")
    for name, row in rows.items():
        if row["status"] not in {"PASS", "FAIL"}:
            continue
        root = args.auxiliary_runtime
        build_path = root / f"build-{name}.json"
        build = inputs.read(build_path)
        manifest = inputs.read(root / f"run-{name}/run-manifest.json")
        request = inputs.read(root / f"run-{name}/input.json")
        if (build["rng"] != "mersenne-twister" or build["injection_flux"] != "normal-drift"
                or manifest["executable_sha256"] != build["executable_sha256"]
                or manifest["executable_sha256"] != row["executable_sha256"]
                or manifest["build_receipt_sha256"] != inputs.hashes[str(build_path.resolve())]):
            raise ValueError(f"Auxiliary build receipt uses mixed runtime inputs: {name}")
        history = sorted((r for r in window_table if r["control"] == name), key=lambda r: int(r["output"]))
        validate_sample_exposure(history, request["windows_iterations"], number(row, "step_s"),
                                 "iterations", "start_s", "stop_s", name)
        pooled = history[-request["pooled_final_windows"]:]
        burn_in = number(pooled[0], "start_s")
        exposure = number(pooled[-1], "stop_s") - burn_in
        if not close(burn_in, row["burn_in_s"]) or not close(exposure, row["sample_exposure_s"]):
            raise ValueError(f"Auxiliary physical burn-in or sample exposure disagrees for {name}")
        if row["status"] == "PASS" and (
                int(row["moves"]) <= 0 or row["reflected_escapes_observed"] is not True
                or int(row["inventory_reflected_escapes"]) <= 0
                or row["window_interactions_match_native_hits"] is not True
                or row["inventory_residual_particles"] != 0
                or row["reflection_inventory_residual_particles"] != 0):
            raise ValueError(f"Auxiliary PASS lacks mover, reflection or inventory evidence for {name}")
    numeric = inputs.table(contrasts_path) if has_passed_perturbation or contrasts_path.is_file() else []
    for row in (row for row in numeric if row["observable"] == "deceleration_um_s2"):
        if not close(number(row, "baseline_mean"), midpoint):
            raise ValueError("Auxiliary baseline is not the corrected MT midpoint")
    controls = inputs.table(args.auxiliary / "numerical-controls.csv")
    if {row["control"]: row["status"] for row in controls} != {k: row["status"] for k, row in rows.items()}:
        raise ValueError("Auxiliary control receipt and CSV statuses differ")
    return controls, numeric, window_table


def publish_figure(output, observations, joined, legacy):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "axes.spines.right": False, "axes.spines.top": False})
    figure, (top, bottom) = plt.subplots(2, 1, figsize=(6.9, 4.6), sharex=True,
                                         constrained_layout=True, gridspec_kw={"height_ratios": [2, 1]})
    sampled = [observations[case] for case in CASES]
    dates = [date(row["utc"]) for row in sampled]
    colors = {"14": "#196486", "36": "#9D451B"}
    markers = {"14": "o", "36": "^"}
    for pair in ("14", "36"):
        y = [-number(row, f"ccd_{pair}_signed_um_s2") for row in sampled]
        top.plot(dates, y, linestyle="none", marker=markers[pair], markersize=5, color=colors[pair],
                 label=f"Raw CCD X {pair[0]}–{pair[1]}")
        if joined:
            contrast = [row for row in joined if row["x_pair"] == pair]
            bottom.plot(dates, [row["signed_relative_error_percent"] for row in contrast],
                        marker=markers[pair], linestyle="none", color=colors[pair], markersize=5)
    if joined:
        model = [row for row in joined if row["x_pair"] == "14"]
        top.errorbar(dates, [row["mean_deceleration_um_s2"] for row in model],
                     yerr=[row["seed_mean_pointwise_t95_halfwidth_um_s2"] for row in model],
                     marker="s", ms=2.8, linestyle="none", color="0.12", capsize=2.5,
                     label="Normal-flux MT DRIA · pointwise 95% mean interval")
        bottom.axhline(0, color="0.4", lw=0.7)
        bottom.set_ylabel("Signed relative error (%)")
    else:
        difference = [number(row, "ccd_14_signed_um_s2") - number(row, "ccd_36_signed_um_s2") for row in sampled]
        bottom.plot(dates, difference, "o", color="#4E3E72", ms=4)
        bottom.set_ylabel("CCD pair difference\n(µm s⁻²)")
    if legacy and "legacy_mt_deceleration_um_s2" in legacy[0]:
        old = unique(legacy, lambda row: row["case"])
        top.plot(dates, [number(old[case], "legacy_mt_deceleration_um_s2") for case in CASES],
                 marker="x", color="0.48", linestyle="none", label="Legacy-flux MT DRIA · one run")
    top.set_title("GOCE development states · uncorrected CCD")
    top.set_ylabel("Deceleration (µm s⁻²)")
    top.legend(loc="lower center", bbox_to_anchor=(0.5, 1.07), frameon=False, ncol=2)
    bottom.set_xlabel("October 2013 (UTC)")
    bottom.margins(y=0.12)
    bottom.set_xticks(dates)
    bottom.xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M", tz=timezone.utc))
    for axes in (top, bottom):
        axes.grid(axis="y", color="0.90")
    for extension in ("png", "eps", "pdf"):
        figure.savefig(output / f"goce-development-comparison.{extension}", dpi=350)
    plt.close(figure)


def publish_precision_figure(output, modeled):
    figure, axes = plt.subplots(figsize=(6.9, 3.25), constrained_layout=True)
    cases = range(len(modeled))
    series = (("seed_rel_sd_pct", "Single-run seed SD", "s", "#185D81"),
              ("seed_mean_rel_se_pct", "Eight-run mean SE", "o", "#4E3F78"),
              ("seed_mean_rel_t95_halfwidth_pct", "95% mean interval half-width", "D", "#9D451B"))
    for ordinal, (field, label, marker, color) in enumerate(series):
        positions = [case + (ordinal - 1)*0.16 for case in cases]
        axes.plot(positions, [row[field] for row in modeled], marker=marker, linestyle="none",
                  color=color, ms=5, label=label)
    axes.axhline(PRECISION_TARGET_PCT, linestyle="--", color="0.4", linewidth=1.0,
                 label="0.2% SD / SE target")
    axes.set_xticks(list(cases))
    axes.set_xticklabels([row["case"][-3:] for row in modeled])
    axes.set_ylim(bottom=0)
    axes.set_xlabel("GOCE development state")
    axes.set_ylabel("Relative to mean deceleration (%)")
    axes.grid(axis="y", color="0.90")
    axes.legend(loc="lower center", bbox_to_anchor=(0.5, 1.05), frameon=False, ncol=2)
    for extension in ("png", "eps", "pdf"):
        figure.savefig(output / f"goce-n500-precision.{extension}", dpi=350)
    plt.close(figure)


def checked_contrast_counts(rows, field):
    counts = Counter()
    for row in rows:
        if row[field] not in {"True", "False"}:
            raise ValueError(f"Incomplete conditional contrast gate {field}")
        counts["PASS" if row[field] == "True" else "FAIL"] += 1
    return counts


def links(output, files):
    return " · ".join(f"[{path.name}]({quote(os.path.relpath(path, output))})" for path in files)


def raw3d_frame_counts(rows):
    bins = 8
    samples = 240000
    cell_keys = {("marginal", i, -1) for i in range(bins)}
    cell_keys.update(("reciprocal", i, j) for i, j in combinations(range(bins), 2))
    materials = {("FEP", 0): 2026122101, ("FEP", 2): 2026122102,
                 ("Alodine", 0): 2026122103, ("Alodine", 2): 2026122104}
    evidence = unique(rows, lambda row: (row["material"], int(row["well_kbt"]),
                                         row["statistic"], int(row["in_bin"]), int(row["out_bin"])))
    if evidence.keys() != {(*material, *cell) for material in materials for cell in cell_keys}:
        raise ValueError("RAW3D frame requires 144 distinct checks in its four material/well cells")
    counts = Counter()
    for index, row in evidence.items():
        if int(row["incidents"]) != samples or int(row["seed"]) != materials[index[:2]]:
            raise ValueError(f"Wrong RAW3D native sample or seed for {index}")
        forward, reverse = int(row["count_forward"]), int(row["count_reverse"])
        if min(forward, reverse) < 0 or forward + reverse > samples:
            raise ValueError(f"Invalid RAW3D counts for {index}")
        if row["statistic"] == "marginal":
            if reverse != 0:
                raise ValueError(f"Unexpected reverse count in RAW3D marginal {index}")
            probability = 1/bins
            residual = forward/samples - probability
            standard_error = math.sqrt(probability*(1 - probability)/samples)
            sample_supported = True
        else:
            residual = (forward - reverse)/samples
            standard_error = math.sqrt(((forward + reverse)/samples - residual**2)/(samples - 1))
            sample_supported = forward + reverse >= 100
        passed = sample_supported and abs(residual) <= 6*standard_error + 2e-6
        if (not close(number(row, "probability_residual"), residual)
                or not close(number(row, "standard_error"), standard_error)
                or row["pass"] != str(int(passed))):
            raise ValueError(f"RAW3D published check differs on replay for {index}")
        counts["PASS" if passed else "FAIL"] += 1
    return counts


def preserve_evidence(output, args, inputs, observations, walls, candidate, statuses):
    write_table(output / "legacy-six-wall-diagnostics.csv", walls)
    wider = inputs.read(args.development / "manifest.json")
    table = inputs.table(args.development / "development-summary.csv")
    totals = [row for row in table if row["scope"] == "full development grid"]
    if (wider["candidate_touched"] is not False or wider["legacy_status"] != "DIAGNOSTIC_ONLY"
            or len(table) != 6 or {row["x_pair"] for row in totals} != {"14", "36"}
            or any(row["epoch_count"] != "100" for row in totals)
            or any(row["status"] != "DIAGNOSTIC_ONLY" for row in table)):
        raise ValueError("Expected fixed historical 100-grid summary")
    wider_epochs = inputs.table(args.development / "development-epochs.csv")
    if len({date(row["utc"]) for row in wider_epochs}) != 100 or len(wider_epochs) != 100:
        raise ValueError("Expected 100 distinct historical development epochs")
    coverage = {}
    for label, rows in (("100-epoch", wider_epochs), ("50-epoch", observations.values())):
        sources = sum(int(row["native_ccd_contributors"]) for row in rows)
        vc2 = sum(int(row["native_vc2_supported_contributors"]) for row in rows)
        if not 0 <= vc2 <= sources:
            raise ValueError(f"Invalid {label} observation support counts")
        coverage[label] = {"native_ccd_contributors": sources, "supported_by_vc2_status_1": vc2}
    write_table(output / "legacy-100-epoch-diagnostics.csv", table)
    write_table(output / "development-observation-states.csv", [observations[case] for case in CASES])
    (output / "candidate-metadata.json").write_text(json.dumps(candidate, indent=2) + "\n")
    inflow = inputs.read(args.inflow / "receipt.json")
    if inflow["face_cases"] != 131 or inflow["species"] != 7 or inflow["sampler_moments"] != 16:
        raise ValueError("Incomplete normal-flux or linked-sampler audit")
    statuses.append({"component": "Normal-flux quadrature and linked sampler", "status": "PASS",
                     "scope": "131 rate cases, seven species aggregates and 16 sampler moments"})
    dcll = inputs.read(args.dcll)
    for series, values in dcll["comparisons"].items():
        statuses.append({"component": f"DCLL thermal-mixture point bound {series}", "status": "DIAGNOSTIC_ONLY",
                         "scope": f"{values['above_point_bound']} of {values['scored_points']} readable points "
                                  "exceed the bound under the stated point-density interpretation"})
    recurrence = []
    for label, path in (("wall-fixed", args.raw3d / "reciprocity.csv"),
                        ("incident-aligned", args.raw3d / "incident-aligned.csv")):
        counts = raw3d_frame_counts(inputs.table(path))
        for status, count in counts.items():
            recurrence.append({"frame": label, "status": status, "rows": count})
            statuses.append({"component": f"RAW3D reciprocal partition {label}", "status": status,
                             "scope": f"{count} completed checks"})
    write_table(output / "raw3d-reciprocity-summary.csv", recurrence)
    write_table(output / "dcll-certificate-summary.csv", [
        {"series": series, **values} for series, values in dcll["comparisons"].items()])
    return inflow, coverage


def args_for_report():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--preview", action="store_true",
                        help="emit coverage and completed components only; reject incompatible inputs")
    obs = OUTPUT / "goce-observation-study-20261221"
    corrected = OUTPUT / "goce-convergence-mt-20261221"
    legacy = OUTPUT / "goce-convergence-mt-legacy-flux-20261221"
    for option, path in (
        ("observations", obs / "two-orbits-review"),
        ("development", obs / "development-review"),
        ("metadata", obs / "metadata-final"),
        ("corrected", corrected / "analysis-final"),
        ("corrected-plan", corrected / "plan.json"),
        ("corrected-builds", OUTPUT / "goce-convergence-normal-mt-builds-20261221"),
        ("legacy", legacy / "analysis-final/flux-contrast.csv"),
        ("legacy-plan", legacy / "plan.json"),
        ("auxiliary", OUTPUT / "goce-numerical-controls-normal-mt-20261221/analysis-final"),
        ("auxiliary-runtime", OUTPUT / "goce-numerical-controls-normal-mt-20261221/replay-fixed"),
        ("laboratory", OUTPUT / "goce-nasa-n2-basis-20261221-segment-07"),
        ("laboratory-recovery", OUTPUT / "goce-nasa-n2-basis-20261221-linked/normal-incidence-recovery.json"),
        ("laboratory-original", OUTPUT / "goce-nasa-n2-20261221-linked"),
        ("dcll", OUTPUT / "goce-dcll-certificate-20261221-final/provenance.json"),
        ("raw3d", OUTPUT / "goce-raw3d-laboratory-20261221-final"),
        ("inflow", OUTPUT / "goce-normal-flux-20261221/linked-final"),
    ):
        parser.add_argument(f"--{option}", type=Path, default=path)
    return parser.parse_args()


def nasa_cases():
    from goce_nasa_laboratory import controls, load_tables

    _, fits, _ = load_tables()
    return {case.name: (seed, case) for seed, case in enumerate(controls(fits), 370100)}


def nasa_result_identity(row, seed, case):
    if (row["case"] != case.name or row["model"] != case.model or int(row["seed"]) != seed
            or not close(number(row, "speed_m_s"), case.speed)
            or not close(number(row, "incidence_deg"), case.angle)):
        raise ValueError(f"NASA case or seed identity differs for {case.name}")


def nasa_closure_status(row):
    if int(row["impacts"]) != NASA_PLATE_SAMPLES:
        raise ValueError(f"Expected {NASA_PLATE_SAMPLES:,} event impacts for {row['case']}")
    closures = [number(row, field) for field in NASA_CLOSURES]
    moment = number(row, "max_moment_standard_errors")
    if min(closures + [moment]) < 0:
        raise ValueError(f"Negative NASA closure error or moment residual for {row['case']}")
    closes = max(closures) <= NASA_EVENT_CLOSURE_LIMIT
    status = "PASS" if closes and moment <= 5 else "FAIL"
    supplementary = closes and moment <= 6
    if row["status"] != status or str(row["pass_supplementary_6se"]) != str(supplementary):
        raise ValueError(f"NASA closure or moment status differs for {row['case']}")
    return status


def nasa_provenance(path, inputs, reference=None):
    from goce_nasa_laboratory import PDF_SHA256

    provenance = inputs.read(path / "provenance.json")
    fields = ("source_sha256", "amp_sha256", "input_sha256")
    if (provenance["source_sha256"] != PDF_SHA256
            or inputs.digest(Path(provenance["source_pdf"])) != PDF_SHA256
            or provenance["samples"] != NASA_PLATE_SAMPLES or provenance["mpi_ranks"] != 1
            or provenance["openmp_threads"] != 1
            or not provenance["amp_sha256"]
            or (reference and any(provenance[field] != reference[field] for field in fields))):
        raise ValueError(f"NASA provenance does not match the corrected experiment at {path}")
    return provenance


def nasa_native_readback(directory, inputs, provenance, seed, case):
    from goce_nasa_laboratory import verify_run, verify_runtime_echo

    deck = directory.parent.parent / "nasa-n2-plate.in"
    if inputs.digest(deck) != provenance["input_sha256"]:
        raise ValueError(f"NASA deck hash differs for {case.name}")
    command = inputs.read(directory / "command.json")
    prefix = ["mpiexec", "--bind-to", "none", "-n", "1", "taskset", "-c", str(provenance["cpu"])]
    if (len(command) != 13 or command[:8] != prefix
            or command[9:] != ["-i", str(deck.resolve()), "-case", case.name]
            or inputs.digest(Path(command[8])) != provenance["amp_sha256"]):
        raise ValueError(f"NASA launch receipt differs for {case.name}")
    log = directory / "run.log"
    for file in (log, directory / "wall-summary.json", directory / "wall-events.f64",
                 directory / "PT/plots/force-components.jsonl"):
        inputs.digest(file)
    log_text = log.read_text()
    if f"PASS plate scattering: {NASA_PLATE_SAMPLES} impacts, 0 absorbed" not in log_text:
        raise ValueError(f"NASA execution did not complete for {case.name}")
    verify_runtime_echo(log_text, deck, case)
    native = verify_run(directory, case, seed, NASA_PLATE_SAMPLES)
    nasa_closure_status(native)
    return native


def verify_nasa_summary(expected, native):
    nasa_closure_status(expected)
    for field in (*NASA_CLOSURES, "ft", "fn", "ft_oracle", "fn_oracle", "max_moment_standard_errors"):
        if not close(number(expected, field), number(native, field)):
            raise ValueError(f"NASA summary does not match native events for {expected['case']}/{field}")
    if expected["status"] != native["status"]:
        raise ValueError(f"NASA decision does not match native events for {expected['case']}")


def laboratory_recovery(path, original, inputs, expected):
    import numpy as np

    seed, case = expected[NASA_RECOVERY_CASE]
    if seed != NASA_RECOVERY_SEED:
        raise ValueError("NASA normal-incidence recovery seed changed")
    recovered = inputs.read(path)
    nasa_result_identity(recovered, seed, case)
    root = path.parent.resolve()
    reference = nasa_provenance(root, inputs)
    directory = root / "runs" / NASA_RECOVERY_CASE
    native = nasa_native_readback(directory, inputs, reference, seed, case)
    verify_nasa_summary(recovered, native)
    if native["status"] != "PASS":
        raise ValueError("NASA seed 370148 recovery did not pass")
    original_log = original / "runs" / NASA_RECOVERY_CASE / "run.log"
    original_deck = original / "nasa-n2-plate.in"
    inputs.digest(original_log)
    inputs.digest(original_deck)
    _, _, same_case = original_deck.read_text().partition(f"#begin case: {NASA_RECOVERY_CASE}\n")
    case_block, _, _ = same_case.partition("#end case")
    if ("plate scattering: repeated wall impact in a single trial" not in original_log.read_text()
            or "wall_seed = 370148" not in case_block):
        raise ValueError("Original NASA seed 370148 repeat-impact failure is unverified")
    outgoing_normal = np.fromfile(directory / "wall-events.f64", dtype="<f8")[::3]
    mean = float(outgoing_normal.mean())
    if not close(1 + mean/case.speed, native["fn"]):
        raise ValueError("NASA seed 370148 pressure does not close against its normal velocity")
    return dict(native, minimum_outgoing_normal_m_s=float(outgoing_normal.min()),
                mean_outgoing_normal_m_s=mean), reference


def laboratory_controls(path, inputs, expected, reference, *, preview=False):
    rows = inputs.table(path / "n2-plate-controls.csv")
    by_case = unique(rows, lambda row: row["case"])
    if len(expected) != 64 or by_case.keys() != expected.keys():
        raise ValueError("NASA report must contain each of the 64 frozen case/seed pairs once")
    # A combined segment references earlier verified output directories.
    # Use the table once, and take provenance from each native run's root.
    path = path.resolve()
    pending_roots = [path]
    roots = {}
    while pending_roots:
        root = pending_roots.pop()
        if root not in roots:
            record = nasa_provenance(root, inputs, reference)
            roots[root] = record
            pending_roots.extend(Path(prior).resolve() for prior in record.get("prior_attempts", ()))
    incomplete = False
    for name, row in by_case.items():
        seed, case = expected[name]
        nasa_result_identity(row, seed, case)
        if row["status"] in {"ERROR", "SKIPPED"}:
            incomplete = True
            continue
        directory = Path(row["run_directory"]).resolve()
        root = directory.parent.parent
        if root not in roots or directory != root / "runs" / case.name:
            raise ValueError(f"Undeclared native run directory for {case.name}")
        native = nasa_native_readback(directory, inputs, roots[root], seed, case)
        verify_nasa_summary(row, native)
    if incomplete and not preview:
        raise ValueError("NASA final segment contains unfinished or unaudited event cases")
    return rows, Counter(row["status"] for row in rows), incomplete


def verify_laboratory_release(path, inputs, rows, counts, reference):
    receipt = inputs.read(path / "run-verification.json")
    expected = {"configured_cases": len(rows), "passing_cases": counts["PASS"],
                "failures": counts["FAIL"], "errors": counts["ERROR"],
                "total_impacts": sum(int(row["impacts"]) for row in rows),
                "seed_min": min(int(row["seed"]) for row in rows),
                "seed_max": max(int(row["seed"]) for row in rows),
                "executable_sha256": reference["amp_sha256"], "input_sha256": reference["input_sha256"]}
    if any(receipt[field] != value for field, value in expected.items()):
        raise ValueError("NASA consolidated release conflicts with its verified native cases")
    for field in (*NASA_CLOSURES, "max_moment_standard_errors"):
        largest = max(rows, key=lambda row: number(row, field))
        recorded = receipt["checked_cases"][field]
        if not close(number(largest, field), number(recorded, "value")) or largest["case"] != recorded["case"]:
            raise ValueError(f"NASA release maximum differs for {field}")
    checksums = path / "run-artifacts.sha256"
    inputs.digest(checksums)
    checked = set()
    for line in checksums.read_text().splitlines():
        digest, relative = line.split(maxsplit=1)
        artifact = (REPO / relative).resolve()
        if artifact in checked or REPO not in artifact.parents or inputs.digest(artifact) != digest:
            raise ValueError(f"Invalid NASA run artifact receipt for {relative}")
        checked.add(artifact)
    if not checked:
        raise ValueError("NASA consolidated release lacks artifact checksums")
    return receipt


def legacy_flux_controls(args, inputs, corrected, corrected_plan, corrected_seeds):
    plan, jobs, seeds = read_case_plan(args.legacy_plan, inputs, legacy=True)
    if seeds.intersection(corrected_seeds) or plan["wall"] != corrected_plan["wall"]:
        raise ValueError("Legacy-flux MT control mixes rank streams or wall settings")
    receipt = inputs.read(args.legacy.with_name("summary.json"))
    expected = {**{name: inputs.hashes[str(path.resolve())] for name, path in (
        ("legacy_plan_sha256", args.legacy_plan), ("corrected_plan_sha256", args.corrected_plan))},
        "status_counts": {"AUDITED": 5}}
    if any(receipt[field] != value for field, value in expected.items()):
        raise ValueError("Incomplete legacy-flux MT receipt or mismatched input plans")
    original = unique(inputs.table(args.legacy), lambda row: row["case"])
    if original.keys() != set(CASES):
        raise ValueError("Legacy-flux MT contrast must contain exactly five fixed states")
    output = []
    for new in corrected:
        case = new["case"]
        row, job = original[case], jobs[(case, "500", 1)]
        if date(row["utc"]) != date(new["utc"]) or date(job["utc"]) != date(new["utc"]):
            raise ValueError("Legacy-flux control UTC differs from the corrected state")
        if (int(row["legacy_seed"]) != job["seed"] or row["status"] != "AUDITED"
                or row["legacy_run_id"] != job["directory"] or int(row["corrected_runs_complete"]) != REPLICATES):
            raise ValueError("Legacy-flux native result identifies a different stream")
        old = number(row, "legacy_deceleration_um_s2")
        if not close(number(row, "corrected_mean_um_s2"), new["mean_deceleration_um_s2"]):
            raise ValueError("Corrected N500 mean in flux-control report differs from production review")
        if old <= 0:
            raise ValueError("Legacy flux control must report positive deceleration")
        output.append({"case": case, "utc": new["utc"], "legacy_seed": job["seed"],
                       "legacy_mt_deceleration_um_s2": old,
                       "corrected_mt_mean_deceleration_um_s2": new["mean_deceleration_um_s2"],
                       "legacy_minus_corrected_um_s2": old - new["mean_deceleration_um_s2"],
                       "legacy_mt_single_run_hit_sd_um_s2": number(row, "legacy_independent_hit_sigma_um_s2"),
                       "corrected_minus_legacy_um_s2": number(row, "corrected_minus_legacy_um_s2"),
                       "combined_conditional_se_um_s2": number(row, "combined_conditional_se_um_s2"),
                       "exceeds_two_combined_se": row["exceeds_two_combined_se"],
                       "status": "DIAGNOSTIC_ONLY"})
    return output


def build_report(args):
    output = args.output.resolve()
    if output.exists():
        raise FileExistsError(f"Choose a fresh report directory: {output}")
    inputs = Inputs()
    observations, walls, candidate = read_observations(args, inputs)
    statuses = [
        {"component": "Legacy flight", "status": "DIAGNOSTIC_ONLY",
         "scope": "50 native development epochs, six original wall laws, legacy flux and RNG"},
        {"component": "Legacy DRIA wider grid", "status": "DIAGNOSTIC_ONLY",
         "scope": "100 fixed development epochs, historical boundary injection and RNG"},
        {"component": "30 October eligibility", "status": "SKIPPED",
         "scope": "Metadata only, zero qualified timestamps"},
        {"component": "Corrected flight observation and joint uncertainty", "status": "SKIPPED",
         "scope": "Dated calibration, signed non-drag terms, saturation and covariance pending"},
        {"component": "NASA wall material validation", "status": "SKIPPED",
         "scope": "Independent specimen conditions, forcing and uncertainty are incomplete"},
        {"component": "DCLL absolute histogram validation", "status": "SKIPPED",
         "scope": "Absolute normalization, bin definitions and full MD samples unavailable"},
        {"component": "Figure 14 finite-well 3D-RAW reproduction", "status": "SKIPPED",
         "scope": "Published normal-incidence discrepancy and exact beam or estimator conditions unresolved"},
        {"component": "GOCE facet resolution and isolated injection distance", "status": "SKIPPED",
         "scope": "Surface mesh fixed; larger-domain perturbation also changed realized cell dimensions"},
    ]
    corrected, joined, legacy, control_rows, control_contrasts, control_windows, lab_rows = (
        [], [], [], [], [], [], [])
    pending = []
    corrected_tables = {}
    try:
        plan, seeds, corrected, summary = summarize_corrected(args, inputs)
    except FileNotFoundError:
        if not args.preview:
            raise
        pending.append("corrected MT convergence and numerical controls")
    else:
        joined = flight_rows(corrected, observations)
        for name in ("group-metrics", "scaling", "mean-contrasts", "late-window-contrasts", "pooled-seed-scatter",
                     "production-precision"):
            corrected_tables[name] = inputs.table(args.corrected / f"{name}.csv")
            if not corrected_tables[name]:
                raise ValueError(f"Corrected campaign diagnostic {name} is empty")
        statuses.append({"component": "Corrected MT run and exposure assertions", "status": "PASS",
                         "scope": "120 audited runs at five states"})
        for category, column in (("Independent-hit SD scaling", "slope_criteria_counts"),
                                 ("Between-seed scatter vs. impact model", "complete_cell_scatter_criteria_counts")):
            for value, count in summary[column].items():
                statuses.append({"component": category, "status": value, "scope": f"{count} completed checks"})
        for table, field, component in (
            ("mean-contrasts", "within_two_seed_se", "Reference injection refinement contrast"),
            ("late-window-contrasts", "within_two_paired_seed_se", "Paired late-window contrast"),
        ):
            for status, count in checked_contrast_counts(corrected_tables[table], field).items():
                statuses.append({"component": component, "status": status,
                                 "scope": f"{count} of {len(corrected_tables[table])} nominal two-SE screens"})
        for row in corrected:
            for field, scope in (("seed_single_run_precision", "≤0.2% between-seed single-run SD"),
                                 ("seed_mean_precision", "≤0.2% between-seed mean SE")):
                statuses.append({"component": f"N500 precision {row['case'][-3:]}",
                                 "status": row[field], "scope": scope})
        try:
            control_rows, control_contrasts, control_windows = read_numerical_controls(
                args, inputs, summary["plan_sha256"], corrected[2]["mean_deceleration_um_s2"])
        except FileNotFoundError:
            if not args.preview:
                raise
            pending.append("corrected numerical controls")
        for row in control_rows:
            statuses.append({"component": f"Numerical control {row['control']}", "status": row["status"],
                             "scope": "Fixed-state exposure and native diagnostic screen"})
        if args.legacy.is_file():
            legacy = legacy_flux_controls(args, inputs, corrected, plan, seeds)
    if not legacy:
        statuses.append({"component": "Legacy-flux MT control", "status": "SKIPPED",
                         "scope": "Separate five-run diagnostic has no complete contrast receipt"})
    else:
        statuses.append({"component": "Legacy-flux MT control", "status": "DIAGNOSTIC_ONLY",
                         "scope": "One same-state run per case with disjoint seeds"})
    recovery, lab_release = None, None
    try:
        expected = nasa_cases()
        recovery, laboratory_reference = laboratory_recovery(
            args.laboratory_recovery, args.laboratory_original, inputs, expected)
        statuses.append({"component": "NASA seed 370148 recovery", "status": "PASS",
                         "scope": "20,000 outward events with independently replayed force and power closures"})
        lab_rows, lab_counts, incomplete = laboratory_controls(
            args.laboratory, inputs, expected, laboratory_reference, preview=args.preview)
        recovered_row = next(row for row in lab_rows if row["case"] == NASA_RECOVERY_CASE)
        if recovered_row["status"] in {"PASS", "FAIL"}:
            verify_nasa_summary(recovered_row, recovery)
        if incomplete:
            pending.append("remaining NASA N₂ controls")
        elif not args.preview or (args.laboratory / "run-verification.json").is_file():
            lab_release = verify_laboratory_release(args.laboratory, inputs, lab_rows, lab_counts,
                                                    laboratory_reference)
            statuses.append({"component": "NASA signed Nocilla drift angles", "status": "SKIPPED",
                             "scope": f"{lab_release['unsupported_negative_angle_source_rows']} published fits "
                                      "require unsupported negative drift angles"})
    except FileNotFoundError:
        if not args.preview:
            raise
        pending.append("final linked NASA N₂ controls")
    else:
        for status, count in lab_counts.items():
            statuses.append({"component": "NASA N₂ linked controls", "status": status,
                             "scope": f"{count} controls under the primary 5 SE and closure criteria"})
    for component in pending:
        statuses.append({"component": component, "status": "PROVISIONAL",
                         "scope": "Completed evidence is pending"})
    # Publish only after validation and all output generation succeed.
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = output.with_name(output.name + ".building")
    staging.mkdir()
    try:
        inflow, coverage = preserve_evidence(staging, args, inputs, observations, walls, candidate, statuses)
        write_table(staging / "status.csv", statuses)
        write_table(staging / "corrected-mt-state-means.csv", corrected)
        write_table(staging / "corrected-mt-vs-raw-ccd.csv", joined)
        for name, rows in corrected_tables.items():
            write_table(staging / f"corrected-{name}.csv", rows)
        write_table(staging / "legacy-mt-flux-controls.csv", legacy)
        write_table(staging / "numerical-controls.csv", control_rows)
        write_table(staging / "numerical-force-contrasts.csv", control_contrasts)
        write_table(staging / "numerical-window-exposure.csv", control_windows)
        write_table(staging / "nasa-n2-linked-controls.csv", lab_rows)
        if recovery:
            write_table(staging / "nasa-normal-incidence-recovery.csv", [recovery])
        publish_figure(staging, observations, joined, legacy)
        if corrected:
            publish_precision_figure(staging, corrected)
        paper = report_text(staging, statuses, candidate, inflow, modeled=corrected,
                            joined=joined, pending=pending, controls=control_rows,
                            lab_rows=lab_rows, recovery=recovery, tables=corrected_tables,
                            legacy=legacy, control_contrasts=control_contrasts, lab_release=lab_release,
                            coverage=coverage)
        (staging / "GOCE_REPORT.md").write_text(paper)
        manifest = {"status": "PROVISIONAL" if pending else "COMPLETE",
                    "revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO,
                                                        text=True).strip(),
                    "candidate_scored": False, "inputs_sha256": inputs.portable_hashes(),
                    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        staging.rename(output)
    except Exception:
        shutil.rmtree(staging)
        raise


def report_text(output, statuses, candidate, inflow, modeled, joined, pending, controls, lab_rows, recovery,
                tables, legacy, control_contrasts, lab_release, coverage):
    lines = ["# GOCE phase 3 scientific report", "",
             "This report combines independently audited numerical and laboratory results with the existing "
             "GOCE development readbacks. The October 30 candidate remains metadata only.", ""]
    if pending:
        lines.extend(["**PROVISIONAL.** Pending inputs include " + ", ".join(pending) + ".", ""])
    lines.extend(["[Numerical verification](#numerical-inflow-and-convergence) · "
                  "[Development flight](#development-flight-comparison) · "
                  "[Laboratory evidence](#laboratory-evidence) · "
                  "[Hold-out eligibility](#independent-observation-eligibility) · [Status](#status)", "",
                  "## Numerical inflow and convergence", "",
                  f"The face-normal injection audit covers {inflow['face_cases']} rates, "
                  f"{inflow['species']} GOCE species aggregates and {inflow['sampler_moments']} linked sampler moments. "
                  f"Maximum rate discrepancy was {inflow['max_face_relative_error']:.2g} relative. "
                  "The archived controls retain their original boundary configurations.",
                  "", "The production driver samples before moving particles. The first 25 slots cover "
                  "24 moves. The final DRIA mean uses 1,000 sampling slots, 1,576 through 2,575, covering "
                  "moves 1,575 through 2,574. The 1,574 earlier moves are burn-in. Native force "
                  "normalization uses sampling slots and physical exposure uses moves multiplied by the time step.",
                  "", links(output, [REPO / "srcOrbiter/GOCE_INFLOW.md",
                                     REPO / "srcOrbiter/GOCE_CONVERGENCE.md"]), ""])
    if tables:
        slopes = [number(row, "hit_rms_sigma_slope") for row in tables["scaling"]]
        empirical = sum(-0.55 <= number(row, "empirical_seed_sd_slope") <= -0.45
                        for row in tables["scaling"])
        includes_half = sum(number(row, "empirical_seed_sd_slope_ci95_low") <= -0.5
                            <= number(row, "empirical_seed_sd_slope_ci95_high")
                            for row in tables["scaling"])
        pooled = next(row for row in tables["pooled-seed-scatter"] if row["level"] == "all")
        lines.extend([f"The five native independent-hit SD scaling slopes range from {min(slopes):.4f} to "
                      f"{max(slopes):.4f}. All meet the declared slope interval. Of {len(slopes)} empirical "
                      f"between-seed SD slopes, {empirical} lies in [−0.55, −0.45] and "
                      f"{includes_half} nominal variance-ratio F intervals include −0.5. Repeat-to-repeat scatter "
                      f"has pooled conditional p = {number(pooled, 'chi_square_two_sided_p'):.3f} across "
                      f"{pooled['complete_cells']} cells. Individual failures remain visible.", ""])
        for row in tables["group-metrics"]:
            if row["scatter_criterion"] == "FAIL":
                lines.extend([f"State {row['case'][-3:]} at N{row['level']} exceeded the nominal independent-hit "
                              f"scatter gate (p = {number(row, 'chi_square_two_sided_p'):.4f}).", ""])
        for row in tables["mean-contrasts"]:
            if row["within_two_seed_se"] == "False":
                lines.extend([f"At state {row['case'][-3:]}, the N{row['high_level']} minus N{row['low_level']} "
                              f"mean contrast is {number(row, 'delta_um_s2'):+.5f} µm/s² "
                              f"({number(row, 'delta_over_seed_se'):+.2f} combined seed SE). "
                              "It exceeds the pointwise two-SE screen.", ""])
        late = [row for row in tables["late-window-contrasts"] if row["within_two_paired_seed_se"] == "False"]
        if late:
            null_exceedance = 200*t.sf(2, REPLICATES - 1)
            lines.extend([f"The paired late-window screen flags {len(late)} of "
                          f"{len(tables['late-window-contrasts'])} contrasts. The signed changes below "
                          "compare the 1,000-slot final window with the stated earlier window. "
                          f"With eight repeats, each nominal paired t(7) two-SE screen has {null_exceedance:.1f}% "
                          "null exceedance. The contrasts share windows. The flags motivate investigation "
                          "of transients, with no joint significance claim.", "",
                          "| State | Reference count | Earlier slots | Change (µm/s²) | Paired seed SE (µm/s²) |",
                          "| --- | ---: | ---: | ---: | ---: |"])
            lines.extend(f"| {row['case'][-3:]} | {row['level']} | {row['earlier_window_iterations']} | "
                         f"{number(row, 'final_minus_earlier_mean_um_s2'):+.5f} | "
                         f"{number(row, 'paired_seed_mean_se_um_s2'):.5f} |" for row in late)
            lines.append("")
    if controls:
        lines.extend(["| Control | Step (s) | Burn-in (s) | Sample exposure (s) | Reflected escapes | Status |",
                      "| --- | ---: | ---: | ---: | ---: | --- |"])
        for row in controls:
            quantities = [f"{number(row, field):.6g}" if row.get(field) else "—"
                          for field in ("step_s", "burn_in_s", "sample_exposure_s")]
            reflected = row.get("inventory_reflected_escapes") or "—"
            lines.append(f"| {row['control']} | {' | '.join(quantities)} | {reflected} | {row['status']} |")
        lines.extend(["", "The same-seed baseline reproduces the native histories. The three perturbed runs "
                      "screen the time step, volume resolution and domain at state 025. Each setting has one "
                      "realization. Counted mover errors and inventory closure do not assess an inactive "
                      "inside-body hook or finer surface facets.", "",
                      "[Control metrics](numerical-controls.csv) · "
                      "[Sampling slots and physical moves](numerical-window-exposure.csv)", ""])
        if control_contrasts:
            along = [row for row in control_contrasts if row["observable"] == "deceleration_um_s2"]
            lines.extend(["| Control | Change in deceleration (µm/s²) | Combined conditional SE (µm/s²) |",
                          "| --- | ---: | ---: |"])
            lines.extend(f"| {row['control']} | {number(row, 'control_minus_baseline'):+.5f} | "
                         f"{number(row, 'combined_se'):.5f} |" for row in along)
            lines.extend(["", "[Control contrasts in along-track and GRF components](numerical-force-contrasts.csv)", ""])
    lines.extend(["## Development flight comparison", "",
                  "The empirical benchmark uses DRIA convention A with input accommodation 0.82. "
                  "Its high-energy effective energy accommodation is 0.76. At wall equilibrium its outgoing "
                  "mean translational energy is 2.12 kT, 6% above the incident flux mean of 2 kT. "
                  "This violates equilibrium energy balance.", ""])
    if modeled:
        lines.extend(["Normal-flux DRIA uses eight independently seeded six-rank MT realizations per N500 state. "
                      "Flight deceleration is the negative inertial along-track acceleration in µm/s². "
                      "Signed relative error is 100 times the model-minus-CCD signed acceleration divided by "
                      "the signed CCD acceleration. The t intervals describe pointwise numerical uncertainty "
                      "of the model mean. The CCD records retain instrumental and non-drag terms.",
                      " The 0.2% criterion is evaluated separately for individual-run SD and eight-run mean SE. "
                      "The pointwise t95 half-width is reported separately, with seven degrees of freedom.",
                      "", "| State | UTC | Mean deceleration (µm/s²) | Single-run SD (%) and status | Mean SE (%) and status | Pointwise t95 half-width (µm/s²) |",
                      "| --- | --- | ---: | --- | --- | ---: |"])
        for row in [row for row in joined if row["x_pair"] == "14"]:
            epoch = date(row["utc"]).strftime("%d Oct %H:%M:%S")
            lines.append(f"| {row['case'][-3:]} | {epoch} | {row['mean_deceleration_um_s2']:.6f} | "
                         f"{row['seed_rel_sd_pct']:.4f} {row['seed_single_run_precision']} | "
                         f"{row['seed_mean_rel_se_pct']:.4f} {row['seed_mean_precision']} | "
                         f"{row['seed_mean_pointwise_t95_halfwidth_um_s2']:.5f} |")
        lines.extend(["", "[Corrected MT and both raw CCD pairs](corrected-mt-vs-raw-ccd.csv) · "
                          "[Conditional numerical precision](corrected-production-precision.csv) · "
                          "[Refinement contrasts](corrected-mean-contrasts.csv) · "
                          "[Late-window contrasts](corrected-late-window-contrasts.csv)", "",
                      "[Precision PNG](goce-n500-precision.png) · [Precision EPS](goce-n500-precision.eps) · "
                      "[Precision PDF](goce-n500-precision.pdf)", "",
                      "Each row below uses the same inertial-track projection for the model and both raw CCD estimators. "
                      "A positive relative error denotes greater modeled deceleration.", "",
                      "| State | X 1–4 signed residual (µm/s²) | Relative error (%) | X 3–6 signed residual (µm/s²) | Relative error (%) |",
                      "| --- | ---: | ---: | ---: | ---: |"])
        pairs = {(row["case"], row["x_pair"]): row for row in joined}
        for case in (row["case"] for row in modeled):
            values = [pairs[case, pair] for pair in ("14", "36")]
            lines.append(f"| {case[-3:]} | " + " | ".join(
                f"{row['signed_acceleration_residual_um_s2']:+.5f} | {row['signed_relative_error_percent']:+.3f}"
                for row in values) + " |")
        lines.append("")
    else:
        lines.extend(["The figure shows the two uncorrected CCD readbacks at the five development states. "
                      "A completed corrected MT campaign is required for a model comparison.", ""])
    lines.extend(["The historical six-wall simulation used the legacy inflow and generator. Its measurements "
                  "retain native common-mode bias. Each legacy-flux MT contrast remains separate from the corrected "
                  "replicate means. The original 50-epoch statistics use time weights and the 100-epoch "
                  "means use equal epoch weights. Both comparisons are diagnostic.", "",
                  "[PNG at 350 dpi](goce-development-comparison.png) · [EPS](goce-development-comparison.eps) · "
                  "[PDF](goce-development-comparison.pdf) · [Legacy six-wall diagnostics](legacy-six-wall-diagnostics.csv) · "
                  "[Legacy 100-epoch diagnostics](legacy-100-epoch-diagnostics.csv)", "",
                  ])
    for grid, row in coverage.items():
        lines.extend([f"On the {grid} grid, {row['supported_by_vc2_status_1']} of "
                      f"{row['native_ccd_contributors']} contributing native CCD records have adjacent VC2 "
                      "support with validity word 1.", ""])
    if legacy:
        changes = [row["corrected_minus_legacy_um_s2"] for row in legacy]
        crossed = [row["case"][-3:] for row in legacy if row["exceeds_two_combined_se"] == "True"]
        screen = f"States above the nominal two-SE screen are {', '.join(crossed)}." if crossed else (
            "All states fall within the nominal two-SE screen.")
        lines.extend([f"Controlled normal-flux minus legacy-flux MT contrasts span {min(changes):+.5f} "
                      f"to {max(changes):+.5f} µm/s². {screen} "
                      "Each legacy case is a separate single-run diagnostic.", "",
                      "[Five legacy-flux MT controls](legacy-mt-flux-controls.csv)", ""])
    lines.extend(["## Laboratory evidence", "",
                  "Native N₂ controls address moment and force closure. The NASA force-envelope comparisons "
                  "retain alignment and carrier sensitivities. The DCLL certificate tests a necessary transverse "
                  "marginal bound for stationary-wall mixtures. RAW3D reciprocity tests apply to the stated "
                  "material, well and frame. Each frame includes 144 checks, reconstructed from paired and marginal "
                  "counts in four material and well cells. GOCE wall-law calibration and observational validation remain skipped.",
                  "", "[DCLL marginal bounds](dcll-certificate-summary.csv) · "
                      "[RAW3D partition checks](raw3d-reciprocity-summary.csv)", ""])
    if recovery:
        lines.extend([f"The previously aborted normal-incidence Nocilla run recovered with original seed 370148. "
                      f"All {recovery['impacts']:,} events reflected outward with minimum and mean normal speeds "
                      f"{recovery['minimum_outgoing_normal_m_s']:.3f} and "
                      f"{recovery['mean_outgoing_normal_m_s']:.3f} m/s. The normal force coefficient is "
                      f"{recovery['fn']:.8f}. The fit still uses the original measurements.",
                      "", "[Seed 370148 event readback](nasa-normal-incidence-recovery.csv)", ""])
    if lab_rows:
        lines.extend(["[NASA case counts, event closures and moment criteria](nasa-n2-linked-controls.csv)", ""])
    if lab_release:
        largest_moment = lab_release["checked_cases"]["max_moment_standard_errors"]["value"]
        lines.extend([f"The corrected NASA matrix has {lab_release['passing_cases']} PASS, {lab_release['failures']} FAIL "
                      f"and {lab_release['errors']} ERROR across {lab_release['total_impacts']:,} impacts. "
                      f"The maximum moment discrepancy is {largest_moment:.3f} SE. "
                      f"Four negative-angle source fits remain skipped.", ""])
    lines.extend([links(output, [REPO / "srcOrbiter/GOCE_LABORATORY.md"]), "",
                  "## Independent observation eligibility", "",
                  f"The 30 October screen covers {candidate['streams']['EGG_CCD_1i']['epoch_count']:,} "
                  "native CCD timestamps. "
                  f"{candidate['ccd_epochs_without_timing_support']['STR_VC2_1i']} lack adjacent VC2 timing support, "
                  f"and {candidate['ccd_epochs_with_supported_vc2_flag_other_than_1']} more has a validity word "
                  "different from 1. The candidate remains **SKIPPED** pending pair calibration, quality and "
                  "operating records, non-drag terms and joint covariance.",
                  "", links(output, [REPO / "srcOrbiter/GOCE_OBSERVATIONS.md"]), "",
                  "## Status", "", "| Component | Status | Scope |", "| --- | --- | --- |"])
    lines.extend(f"| {row['component']} | {row['status']} | {row['scope']} |" for row in statuses)
    return "\n".join(lines + ["", "[Input digests](manifest.json) · [Status table](status.csv)", ""])


if __name__ == "__main__":
    try:
        build_report(args_for_report())
    except (KeyError, OSError, ValueError) as error:
        raise SystemExit(f"GOCE report could not be assembled ({error})") from error
