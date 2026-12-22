#!/usr/bin/env python3
"""Audit and summarize GOCE DRIA refinement from native AMPS force histories."""

import argparse
from collections import Counter
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2, f, norm, t

from goce_expanded_convergence import (CASES, LEVELS, PILOT, RANKS, REPLICATES, WINDOWS,
                                        FLIGHT_TOOLS, RNG_MODES, check_hash, mt_reserved_seeds,
                                        required_injection_flux, reserved_seeds, verify_job)
from goce_sampling_convergence import REPO, read_json, sha256, write_json
from goce_snapshot_compare import evaluate, numeric_array

ALPHA = 0.05
PRECISION_PERCENT = 0.2
SLOPE_LIMITS = (-0.55, -0.45)
RANK_SEED_RULE = "1+((run_seed-1+rank) mod 2147483647)"
LATE_WINDOWS = WINDOWS[-3:]
WEIGHT_RTOL = 2e-6  # Native startup logs use seven significant digits.
MESH = REPO / "input/goce-flight/goce.bdf"
SPECIES = REPO / "input/species.input"


def write_csv(path, rows):
    if not rows:
        return
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def validate_plan(plan):
    shape = {(case, level, rep) for case in CASES for level in LEVELS for rep in range(1, REPLICATES + 1)}
    declared = [(job["case"], job["level"], job["replicate"]) for job in plan["jobs"]]
    if len(declared) != len(shape) or set(declared) != shape:
        raise ValueError("Plan does not contain exactly the declared five-by-three-by-eight design")
    rng = plan.get("rng", "default")
    if rng not in RNG_MODES:
        raise ValueError(f"Unrecognized plan generator {rng}")
    if rng == "mersenne-twister" and required_injection_flux(plan) != "normal-drift":
        raise ValueError("Only the corrected normal-flux MT plan qualifies for this report")
    reserved = mt_reserved_seeds() if rng == "mersenne-twister" else reserved_seeds()
    sources = set()
    used = set()
    archive_jobs = read_json(PILOT / "pilot.json")["jobs"]
    reused = {(job["directory"], job["run_seed"]) for job in archive_jobs
              if job["reference_particle_number"] == 500}
    for job in plan["jobs"]:
        block = [(job["seed"] - 1 + rank) % (2**31 - 1) + 1 for rank in range(RANKS)]
        if not 1 <= job["seed"] <= 2**31 - 1 or block != job["rank_seeds"] or used.intersection(block):
            raise ValueError(f"Duplicate or misidentified rank seeds in {job['directory']}")
        used.update(block)
        if job["directory"] in sources:
            raise ValueError(f"Duplicate run directory {job['directory']}")
        sources.add(job["directory"])
        if job["provenance"] == "N1 pilot":
            if rng != "default" or (Path(job["directory"]).name, job["seed"]) not in reused:
                raise ValueError(f"Unexpected reused run {job['directory']}")
        elif job["provenance"] != "new" or reserved.intersection(block):
            raise ValueError(f"Unexpected origin or seed reused by a new run in {job['directory']}")


def load_builds(paths):
    receipts = {}
    for path in paths:
        value = read_json(path)
        level = f"{value['reference_particle_number']:g}"
        if level in receipts or level not in (*LEVELS, "1000"):
            raise ValueError(f"Duplicate or unplanned build level {level}")
        executable = Path(value["executable"])
        check_hash(executable, value["executable_sha256"])
        check_hash(executable.parent / "goce-flight.conf", value["production_case_config_sha256"])
        check_hash(SPECIES, value["species_sha256"])
        if "generated_weight_source_sha256" in value:
            check_hash(executable.parent / "build/pic/pic_weight_time.cpp", value["generated_weight_source_sha256"])
        receipts[level] = (path, value)
    baseline = receipts["500"][1]
    for path, value in receipts.values():
        for key in ("source_revision", "source_sha256", "shared_library_sha256", "mpi", "compiler"):
            if value[key] != baseline[key]:
                raise ValueError(f"Unmatched build {key} in {path}")
        if value.get("rng", "default") != baseline.get("rng", "default"):
            raise ValueError(f"Unmatched build random generator in {path}")
        if value.get("flux_overlay_sha256", {}) != baseline.get("flux_overlay_sha256", {}):
            raise ValueError(f"Unmatched boundary implementation in {path}")
    return receipts


def pilot_diagnostics():
    pilot = read_json(PILOT / "pilot.json")
    for job in pilot["jobs"]:
        if job["reference_particle_number"] == 1000:
            yield dict(job, provenance="N1 diagnostic", level="1000", case=pilot["case"], utc=pilot["utc"],
                       directory=str((PILOT / job["directory"]).relative_to(REPO)), seed=job["run_seed"])


def parameters_from_log(path, expected):
    text = path.read_text()
    parameters = []
    for field in ("Time Step", "Particle Weight"):
        matches = re.findall(rf"Global {field} \(([^)]+)\) = ([0-9.eE+-]+)", text)
        values = {species: float(value) for species, value in matches}
        if len(matches) != len(values) or values.keys() != expected or any(
                not math.isfinite(value) or value <= 0 for value in values.values()):
            raise ValueError(f"Incorrect species {field} records in {path}")
        parameters.append(values)
    return parameters


def read_windows(native_dir, along, mass, seed, dt_s, *, sample_windows=WINDOWS):
    """Return disjoint native windows in the flight direction with audited covariance."""
    path = native_dir / "force-history.jsonl"
    start = 0
    rows = []
    for line in path.read_text().splitlines():
        record = json.loads(line)
        if record["random_seed"] != {"run_seed": seed, "rank_seed_rule": RANK_SEED_RULE}:
            raise ValueError(f"Rank-seed evidence disagrees in {path}")
        total = record["total"]
        force = numeric_array(total["force_N"], (3,), "force", path)
        covariance = numeric_array(total["force_covariance_N2"], (3, 3), "force covariance", path)
        tolerance = 64 * np.finfo(float).eps * np.abs(covariance).max()
        if (not np.allclose(covariance, covariance.T, rtol=0, atol=tolerance)
                or np.linalg.eigvalsh(covariance)[0] < -tolerance):
            raise ValueError(f"Invalid covariance in {path}, starting at iteration {start}")
        length = record["sample_length_iterations"]
        # PIC::TimeStep samples before injection and movement. Sampling slot
        # 1 observes the empty initial state, so the first native accumulator
        # is divided by 25 slots even though only 24 moves can contribute.
        first_move = max(1, start)
        last_move = start + length - 1
        moves = last_move - first_move + 1
        row = {"window_iterations": length, "first_sampling_slot_1_based": start + 1,
               "last_sampling_slot_1_based": start + length, "first_move_1_based": first_move,
               "last_move_1_based": last_move, "moves_exposed": moves,
               "start_s_rounded_dt": (first_move - 1) * dt_s, "stop_s_rounded_dt": last_move * dt_s,
               "duration_s_rounded_dt": moves * dt_s, "hits": total["hits"],
               "hits_per_iteration": total["hits"] / length, "hits_per_move": total["hits"] / moves,
               "deceleration_um_s2": float(-1e6 * (force @ along) / mass),
               "hit_sigma_um_s2": float(1e6 * math.sqrt(max(0.0, along @ covariance @ along)) / mass)}
        if length in LATE_WINDOWS and (row["hits"] <= 0 or row["deceleration_um_s2"] <= 0 or row["hit_sigma_um_s2"] <= 0):
            raise ValueError(f"Late window is empty or lacks physical deceleration or hit covariance in {path}")
        rows.append(row)
        start += length
    if tuple(row["window_iterations"] for row in rows) != tuple(sample_windows):
        raise ValueError(f"Unexpected window sequence in {path}")
    return rows


def audit_run(job, receipt_pair, plan):
    """Use the existing native audit and require a matching executable and input manifest."""
    receipt_path, receipt = receipt_pair
    injection_flux = required_injection_flux(plan)
    path = verify_job(job, receipt_path, plan.get("rng", "default"), injection_flux)
    native = path / job["case"] / job["case"]
    manifest = read_json(path / "run-manifest.json")
    expected = {"executable_sha256": receipt["executable_sha256"], "wall": plan["wall"],
                "flight_input_sha256": job["deck_sha256"], "epoch_manifest_sha256": job["epochs_sha256"],
                "mesh_sha256": sha256(MESH), "species_sha256": receipt["species_sha256"],
                "build_receipt_sha256": sha256(receipt_path),
                "ranks_per_case": RANKS, "threads_per_rank": 1}
    if any(manifest[key] != value for key, value in expected.items()):
        raise ValueError(f"Run manifest does not match build, wall or prepared selection in {path}")
    if (native.parent / "amps").resolve(strict=True) != Path(receipt["executable"]).resolve(strict=True):
        raise ValueError(f"Executable symlink does not match the launch receipt in {path}")
    (cpus,) = manifest["cpu_groups"]
    command = read_json(native / "command.json")
    expected_command = ["taskset", "-c", ",".join(map(str, cpus)), "mpiexec", "--bind-to", "none", "-n", str(RANKS),
                        "../amps", "-i", "../../flight.in", "-case", job["case"]]
    if len(set(cpus)) != RANKS or command != expected_command:
        raise ValueError(f"MPI launch identity mismatch in {path}")
    conditions = read_json(native.parent / "conditions.json")
    if conditions["cases"] != {job["case"]: job["seed"]} or conditions["utc"] != job["utc"]:
        raise ValueError(f"Input seed or UTC receipt differs in {path}")
    densities = {f"{symbol}_NRLMSIS": value for symbol, value in conditions["species_number_density_m3"].items()}
    conditions["species_number_density_m3"] = densities
    metrics = evaluate(native.parent, conditions, mpi_ranks=RANKS, wall=plan["wall"],
                       deck_path=path / "flight.in", deck_sha256=job["deck_sha256"],
                       mesh_sha256=expected["mesh_sha256"], require_components=True)[0]
    dt, weights = parameters_from_log(native / "amps.log", densities.keys())
    if injection_flux == "normal-drift" and "GOCE normal-flux injection enabled" not in (native / "amps.log").read_text():
        raise ValueError(f"No native normal-flux opt-in diagnostic in {native}")
    if len(set(dt.values())) != 1:
        raise ValueError(f"Species use different time steps in {path}")
    windows = read_windows(native / "PT/plots", np.asarray(conditions["along_grf"]), conditions["mass_kg"],
                           job["seed"], next(iter(dt.values())))
    (last,) = windows[-1:]
    if (last["hits"] != metrics["impacts"] or not np.isclose(last["deceleration_um_s2"], -1e6 * metrics["signed_along_accel_m_s2"])
            or not np.isclose(last["hit_sigma_um_s2"], 1e6 * metrics["along_poisson_sigma_m_s2"])):
        raise ValueError(f"Final window differs from the independently reopened force record in {path}")
    row = {key: job[key] for key in ("case", "utc", "level", "replicate", "seed", "directory", "provenance")}
    split = metrics["force_components"]
    row.update(last, mpi_ranks=RANKS, cpu_list=",".join(map(str, cpus)), species_global_dt_s=next(iter(dt.values())),
               rank_seed_last=job["rank_seeds"][-1],
               normal_along_force_N=split["normal_signed_along_force_N"],
               tangential_along_force_N=split["tangential_signed_along_force_N"],
               gas_translational_power_W=split["gas_translational_power_W"],
               mesh_sha256=expected["mesh_sha256"], species_sha256=expected["species_sha256"],
               executable_sha256=expected["executable_sha256"], deck_sha256=job["deck_sha256"],
               conditions_sha256=job["conditions_sha256"],
               force_sha256=sha256(native / "PT/plots/force.json"),
               history_sha256=sha256(native / "PT/plots/force-history.jsonl"),
               components_sha256=sha256(native / "PT/plots/force-components.jsonl"),
               status="AUDITED", drag_area_m2=metrics["drag_area_m2"],
               last_vs_800_percent=metrics["last_vs_previous_along_percent"])
    if (path / "launch-result.json").is_file():
        row["solver_audit_wall_s"] = read_json(path / "launch-result.json")["wall_s"]
    weight_rows = [dict(case=job["case"], level=job["level"], seed=job["seed"], species=name,
                        model_particle_weight=weight, step_s=dt[name],
                        weight_times_reference_count=weight * float(job["level"]))
                   for name, weight in weights.items()]
    window_rows = [dict(w, case=job["case"], level=job["level"], seed=job["seed"]) for w in windows]
    return row, weight_rows, window_rows


def run_status(path, case):
    native = path / case / case
    if (path / "launch-error.txt").is_file():
        return "ERROR", (path / "launch-error.txt").read_text().strip()
    if (native / "force-check-error.txt").is_file():
        return "ERROR", (native / "force-check-error.txt").read_text().strip()
    if (native / "run.status").is_file():
        code = (native / "run.status").read_text().strip()
        return ("COMPLETE", "") if code == "0" else ("ERROR", f"Solver exit {code}")
    return ("RUNNING", "") if (path / "launch.lock").exists() else ("PENDING", "")


def exposure_checks(rows):
    """Verify proportional particle weighting and equal logged species time steps."""
    for case in CASES:
        reference = {}
        for row in (row for row in rows if row["case"] == case):
            name = row["species"]
            weight_dt = (row["weight_times_reference_count"], row["step_s"])
            origin = reference.setdefault(name, weight_dt)
            if not math.isclose(weight_dt[0], origin[0], rel_tol=WEIGHT_RTOL) or weight_dt[1] != origin[1]:
                raise ValueError(f"Fixed weighting flux or time step did not hold for {case}/{name}")


def scatter_check(values, sigmas):
    """Chi-square diagnostic against the native heteroscedastic hit model."""
    weights = 1 / np.square(sigmas)
    center = np.average(values, weights=weights)
    q = float(np.sum(weights * np.square(values - center)))
    dof = len(values) - 1
    return q, dof


def chi_square_metrics(q, dof):
    p_value = min(1.0, 2 * min(chi2.cdf(q, dof), chi2.sf(q, dof)))
    return {"chi_square": q, "degrees_of_freedom": dof, "chi_square_per_dof": q / dof,
            "chi_square_two_sided_p": float(p_value), "scatter_criterion": "PASS" if p_value >= ALPHA else "FAIL"}


def planned_replicates(sigma_percent, critical=1.0):
    """Exposure planning at the same state, level and final window length."""
    return max(1, math.ceil((critical * sigma_percent / PRECISION_PERCENT) ** 2))


def group_metrics(rows):
    runs = len(rows)
    values = np.array([row["deceleration_um_s2"] for row in rows])
    sigmas = np.array([row["hit_sigma_um_s2"] for row in rows])
    mean = float(values.mean())
    hit_sd = float(np.sqrt(np.mean(sigmas**2)))
    mean_se = hit_sd / math.sqrt(runs)
    hit_rel_sd = 100 * hit_sd / mean
    result = {"replicates": runs, "mean_deceleration_um_s2": mean,
              "mean_hits": float(np.mean([row["hits"] for row in rows])),
              "hit_rms_sd_um_s2": hit_sd, "hit_mean_se_um_s2": mean_se,
              "hit_rel_sd_pct": hit_rel_sd, "hit_mean_rel_se_pct": 100 * mean_se / mean,
              "sizing_hit_1sd_total_runs": planned_replicates(hit_rel_sd),
              "sizing_hit_normal95_total_runs": planned_replicates(hit_rel_sd, float(norm.ppf(1 - ALPHA / 2)))}
    if runs > 1:
        seed_sd = float(values.std(ddof=1))
        seed_rel_sd = 100 * seed_sd / mean
        seed_mean_rel_se = seed_rel_sd / math.sqrt(runs)
        relative_upper_sd = seed_rel_sd * math.sqrt((runs - 1) / chi2.ppf(ALPHA, runs - 1))
        result.update(seed_sd_um_s2=seed_sd, seed_rel_sd_pct=seed_rel_sd,
                      seed_mean_se_um_s2=seed_sd / math.sqrt(runs), seed_mean_rel_se_pct=seed_mean_rel_se,
                      seed_mean_rel_t95_halfwidth_pct=float(t.ppf(1 - ALPHA / 2, runs - 1) * seed_mean_rel_se),
                      seed_to_hit_variance_ratio=(seed_sd / hit_sd)**2,
                      sizing_seed_1sd_total_runs=planned_replicates(seed_rel_sd),
                      sizing_seed_1sd_upper95_total_runs=planned_replicates(relative_upper_sd),
                      sizing_seed_normal95_total_runs=planned_replicates(seed_rel_sd, float(norm.ppf(1 - ALPHA / 2))),
                      sizing_seed_normal95_upper95_total_runs=planned_replicates(relative_upper_sd, float(norm.ppf(1 - ALPHA / 2))),
                      **chi_square_metrics(*scatter_check(values, sigmas)))
    return result


def contrasts(case, groups):
    for low, high in combinations(LEVELS, 2):
        if (case, low) not in groups or (case, high) not in groups:
            continue
        a, b = groups[case, low], groups[case, high]
        hit_se = math.hypot(a["hit_mean_se_um_s2"], b["hit_mean_se_um_s2"])
        delta = b["mean_deceleration_um_s2"] - a["mean_deceleration_um_s2"]
        row = {"case": case, "low_level": low, "high_level": high,
               "low_n": a["replicates"], "high_n": b["replicates"],
               "exposure_count_ratio": b["mean_hits"] / a["mean_hits"],
               "hit_sigma_ratio": b["hit_rms_sd_um_s2"] / a["hit_rms_sd_um_s2"],
               "delta_um_s2": delta, "delta_pct_of_high": 100 * delta / b["mean_deceleration_um_s2"],
               "combined_hit_se_um_s2": hit_se, "delta_over_hit_se": delta / hit_se}
        if "seed_mean_se_um_s2" in a and "seed_mean_se_um_s2" in b:
            seed_se = math.hypot(a["seed_mean_se_um_s2"], b["seed_mean_se_um_s2"])
            row.update(combined_seed_se_um_s2=seed_se, delta_over_seed_se=delta / seed_se,
                       within_two_seed_se=bool(abs(delta) <= 2 * seed_se))
        yield row


def window_contrasts(case, level, rows):
    """Pair nonoverlapping windows by run to retain their actual covariance."""
    by_window = {length: {row["seed"]: row for row in rows if row["window_iterations"] == length}
                 for length in LATE_WINDOWS}
    ref = by_window[LATE_WINDOWS[-1]]
    for length in LATE_WINDOWS[:-1]:
        earlier = by_window[length]
        diffs = np.array([row["deceleration_um_s2"] - earlier[seed]["deceleration_um_s2"]
                          for seed, row in ref.items()])
        final_rates = [row["hits_per_iteration"] for row in ref.values()]
        early_rates = [row["hits_per_iteration"] for row in earlier.values()]
        hit_sigma = np.array([math.hypot(row["hit_sigma_um_s2"], earlier[seed]["hit_sigma_um_s2"])
                              for seed, row in ref.items()])
        metrics = dict(case=case, level=level, replicates=len(diffs), earlier_window_iterations=length,
                       final_window_iterations=LATE_WINDOWS[-1], final_minus_earlier_mean_um_s2=float(diffs.mean()),
                       final_vs_earlier_mean_hit_rate_ratio=float(np.mean(final_rates) / np.mean(early_rates)),
                       conditional_hit_se_um_s2=float(np.linalg.norm(hit_sigma) / len(diffs)))
        if len(diffs) > 1:
            se = float(np.std(diffs, ddof=1) / math.sqrt(len(diffs)))
            metrics.update(paired_seed_mean_se_um_s2=se, within_two_paired_seed_se=bool(abs(diffs.mean()) <= 2 * se))
        yield metrics


def scaling(case, groups):
    if any((case, level) not in groups for level in LEVELS):
        return None
    members = [groups[case, level] for level in LEVELS]
    levels = np.array(LEVELS, dtype=float)
    log_levels = np.log(levels)
    def slope(key):
        return float(np.polyfit(log_levels, np.log([row[key] for row in members]), 1)[0])
    hit_slope = slope("hit_rms_sd_um_s2")
    complete = all(row["replicates"] == REPLICATES for row in members)
    result = {"case": case, "all_seeds_present": complete, "hit_rms_sigma_slope": hit_slope,
              "mean_hit_count_slope": slope("mean_hits"),
              "reported_sigma_slope_criterion": ("PASS" if SLOPE_LIMITS[0] <= hit_slope <= SLOPE_LIMITS[1] else "FAIL")
              if complete else "PENDING"}
    if all(row.get("seed_sd_um_s2", 0) > 0 for row in members):
        seed_slope = slope("seed_sd_um_s2")
        low_df, high_df = members[0]["replicates"] - 1, members[-1]["replicates"] - 1
        # Equal log spacing makes the least-squares slope depend on the two
        # end levels only. A pointwise F interval follows from independent
        # normal seed estimates of the ratio of the two end variances.
        span = log_levels[-1] - log_levels[0]
        result.update(empirical_seed_sd_slope=seed_slope,
                      empirical_seed_sd_slope_ci95_low=seed_slope - math.log(f.ppf(1 - ALPHA / 2, high_df, low_df)) / (2 * span),
                      empirical_seed_sd_slope_ci95_high=seed_slope - math.log(f.ppf(ALPHA / 2, high_df, low_df)) / (2 * span))
    return result


def save(fig, output, stem):
    for suffix in ("png", "eps", "pdf"):
        fig.savefig(output / f"{stem}.{suffix}", dpi=300, facecolor="white")
    plt.close(fig)


def figures(output, groups, delta, windows):
    colors = {"hit": "#21646a", "seed": "#a8432e"}
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "figure.dpi": 140, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axs = plt.subplots(2, 3, figsize=(8.7, 5.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.12, bottom=0.15, right=0.98, top=0.95, wspace=0.25, hspace=0.33)
    levels = np.asarray(LEVELS, dtype=float)
    positive_sd = [row[key] for row in groups.values() if row["level"] in LEVELS
                   for key in ("hit_rel_sd_pct", "seed_rel_sd_pct") if row.get(key, 0) > 0]
    y_low = min(0.17, 0.9 * min(positive_sd, default=0.2))
    y_high = max(2.2, 1.1 * max(positive_sd, default=2))
    ticks = [tick for tick in (0.1, 0.2, 0.3, 0.5, 1, 2, 3) if y_low <= tick <= y_high]
    for case, ax in zip(CASES, axs.flat):
        members = [groups[case, level] for level in LEVELS if (case, level) in groups]
        x = [float(row["level"]) for row in members]
        hit, = ax.plot(x, [row["hit_rel_sd_pct"] for row in members], "o-", color=colors["hit"], label="Independent-impact RMS")
        seed, = ax.plot(x, [row.get("seed_rel_sd_pct", np.nan) for row in members], "s-", color=colors["seed"], label="Between-seed SD")
        guide = None
        if x:
            # Anchor the reference at the highest *available* level. All
            # members span the same 1,000-iteration final sample.
            guide, = ax.plot(levels, members[-1]["hit_rel_sd_pct"] * np.sqrt(x[-1] / levels),
                             "--", color="#777777", linewidth=1, zorder=1, label=r"$N^{-1/2}$ reference")
        ax.set_title(f"Epoch {case[-3:]}", loc="left")
        ax.grid(axis="y", color="#e3e3e3", linewidth=0.65)
    # Set locators after toggling the shared scales. Matplotlib replaces the
    # locator when setting a scale, including on every shared partner axis.
    axs[0, 0].set_xscale("log")
    axs[0, 0].set_yscale("log")
    axs[0, 0].set_xlim(26, 600)
    axs[0, 0].set_ylim(y_low, y_high)
    axs[0, 0].set_xticks(levels)
    axs[0, 0].set_xticklabels(LEVELS)
    axs[0, 0].set_yticks(ticks)
    axs[0, 0].set_yticklabels([str(tick) for tick in ticks])
    legend_ax = axs.flat[-1]
    legend_ax.axis("off")
    handles = [hit, seed]
    if guide is not None:
        handles.append(guide)
    else:
        handles.append(plt.Line2D([0], [0], linestyle="--", color="#666666", label=r"$N^{-1/2}$ reference"))
    legend_ax.legend(handles=handles, loc="center", frameon=False)
    fig.text(0.025, 0.55, "Single-run relative standard deviation (%)", va="center", rotation=90)
    fig.text(0.55, 0.035, "Reference injection particle number", ha="center")
    save(fig, output, "goce-sampling-refinement")

    if delta:
        fig, axes = plt.subplots(1, 3, figsize=(8.7, 3.2), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.11, bottom=0.23, right=0.98, top=0.78, wspace=0.24)
        for ax, (low, high) in zip(axes, combinations(LEVELS, 2)):
            ax.axhline(0, color="#777777", linewidth=0.7)
            rows = [row for row in delta if row["low_level"] == low and row["high_level"] == high]
            for row in rows:
                scale = 100 / groups[row["case"], high]["mean_deceleration_um_s2"]
                idx = CASES.index(row["case"])
                ax.errorbar(idx - 0.09, row["delta_pct_of_high"], yerr=2 * row["combined_hit_se_um_s2"] * scale,
                            fmt="o", capsize=2, markersize=4, color=colors["hit"])
                if "combined_seed_se_um_s2" in row:
                    ax.errorbar(idx + 0.09, row["delta_pct_of_high"], yerr=2 * row["combined_seed_se_um_s2"] * scale,
                                fmt="s", capsize=2, markersize=4, color=colors["seed"])
            ax.set_title(f"{high} minus {low}", loc="left")
            ax.set_xticks(range(len(CASES)))
            ax.set_xticklabels([name[-3:] for name in CASES])
        fig.text(0.025, 0.53, "Change in mean deceleration (%)", va="center", rotation=90)
        fig.text(0.55, 0.055, "Epoch", ha="center")
        fig.legend(handles=handles[:2], labels=["±2 independent-impact SE", "±2 between-seed SE"],
                   loc="upper center", bbox_to_anchor=(0.55, 0.99), ncol=2, frameon=False)
        save(fig, output, "goce-refinement-mean-contrasts")

    if windows:
        fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.5), constrained_layout=True)
        palette = ("#2c567f", "#8d5232", "#4e7152")
        for level, color in zip(LEVELS, palette):
            rows = [r for r in windows if r["level"] == level]
            final = {(r["case"], r["seed"]): r for r in rows if r["window_iterations"] == WINDOWS[-1]}
            for ax, column, ylabel in zip(axs, ("hits_per_iteration", "deceleration_um_s2"),
                                          ("Impact rate / final impact rate", "Deceleration / final deceleration")):
                values = [[r[column] / final[r["case"], r["seed"]][column] for r in rows if r["window_iterations"] == length]
                          for length in WINDOWS]
                means = [np.mean(v) if v else np.nan for v in values]
                errors = [np.std(v, ddof=1) if len(v) > 1 else 0 for v in values]
                x = np.array(range(len(WINDOWS))) + LEVELS.index(level) * 0.13 - 0.13
                ax.errorbar(x, means, yerr=errors, fmt="o-", capsize=2, lw=0.9, markersize=3.5, color=color, label=f"N = {level}")
                ax.set(ylabel=ylabel, xlabel="Window length (iterations)")
                ax.set_xticks(range(len(WINDOWS)))
                ax.set_xticklabels(WINDOWS)
        axs[0].legend(loc="best", frameon=False)
        save(fig, output, "goce-sampling-window-history")

    baseline = [groups[case, "500"] for case in CASES if (case, "500") in groups]
    if baseline:
        fig, ax = plt.subplots(figsize=(6.5, 3.2), constrained_layout=True)
        loc = [CASES.index(row["case"]) for row in baseline]
        ax.axhline(PRECISION_PERCENT, linestyle="--", color="#333333", label="0.2% one-SD target")
        ax.plot(loc, [row["hit_mean_rel_se_pct"] for row in baseline], "o", color=colors["hit"], label="Independent-impact SE")
        ax.plot(loc, [row.get("seed_mean_rel_se_pct", np.nan) for row in baseline], "s", color=colors["seed"], label="Between-seed SE")
        ax.set(ylabel="Relative SE of N = 500 mean (%)", xlabel="Epoch", ylim=(0, None))
        ax.set_xticks(range(len(CASES)))
        ax.set_xticklabels([name[-3:] for name in CASES])
        ax.legend(loc="best", frameon=False)
        save(fig, output, "goce-production-precision")


def report(root, output, receipts, allow_incomplete=False):
    plan_path = root / "plan.json"
    plan = read_json(plan_path)
    validate_plan(plan)
    rng = plan.get("rng", "default")
    if any(value.get("rng", "default") != rng for path, value in receipts.values()):
        raise ValueError(f"Report cannot mix generator families: the design declares {rng}")
    for relative, digest in plan["archive_inputs_sha256"].items():
        check_hash(REPO / relative, digest)
    output.mkdir()
    jobs = []
    audits = []
    weights = []
    windows = []
    for job in [*plan["jobs"], *(pilot_diagnostics() if "1000" in receipts else [])]:
        status, message = run_status(REPO / job["directory"], job["case"])
        if status == "COMPLETE":
            try:
                row, species_rows, window_rows = audit_run(job, receipts[job["level"]], plan)
                audits.append(row)
                weights.extend(species_rows)
                windows.extend(window_rows)
                status = "AUDITED"
            except (KeyError, OSError, ValueError) as error:
                status, message = "ERROR", str(error)
        jobs.append(dict(job, status=status, diagnostic=message))
    write_csv(output / "run-status.csv", jobs)
    write_csv(output / "run-metrics.csv", audits)
    write_csv(output / "window-metrics.csv", windows)
    write_csv(output / "particle-weights.csv", weights)
    exposure_checks(weights)

    groups = {}
    for case in CASES:
        for level in (*LEVELS, "1000"):
            available = [row for row in audits if (row["case"], row["level"]) == (case, level)]
            if available:
                cell = group_metrics(available)
                if cell["replicates"] != REPLICATES and "scatter_criterion" in cell:
                    cell["scatter_criterion"] = "DIAGNOSTIC" if level == "1000" else "PENDING"
                groups[case, level] = dict(case=case, level=level, **cell)
    delta = [row for case in CASES for row in contrasts(case, groups)]
    late = [row for case, level in groups for row in window_contrasts(case, level, [
        row for row in windows if (row["case"], row["level"]) == (case, level)])]
    slopes = [row for case in CASES if (row := scaling(case, groups)) is not None]
    pooled = []
    for level in (*LEVELS, "all"):
        cells = [row for row in groups.values() if row["replicates"] == REPLICATES and row["level"] in LEVELS
                 and (row["level"] == level or level == "all")]
        if cells:
            pooled.append(dict(level=level, complete_cells=len(cells), **chi_square_metrics(
                sum(row["chi_square"] for row in cells), sum(row["degrees_of_freedom"] for row in cells))))
    write_csv(output / "group-metrics.csv", list(groups.values()))
    write_csv(output / "mean-contrasts.csv", delta)
    write_csv(output / "late-window-contrasts.csv", late)
    write_csv(output / "scaling.csv", slopes)
    write_csv(output / "pooled-seed-scatter.csv", pooled)
    production = [groups[case, "500"] for case in CASES if (case, "500") in groups]
    for row in production:
        n = row["replicates"]
        row.update({key.replace("total_runs", "additional_runs"): max(0, value - n)
                    for key, value in row.items() if key.startswith("sizing_") and key.endswith("total_runs")})
        if n == REPLICATES:
            row["seed_pointwise_mean_precision_criterion"] = (
                "PASS" if row["seed_mean_rel_se_pct"] <= PRECISION_PERCENT else "FAIL"
            )
    write_csv(output / "production-precision.csv", production)
    main_jobs = [job for job in jobs if job["provenance"] != "N1 diagnostic"]
    counts = dict(Counter(job["status"] for job in main_jobs))
    sources = [Path(__file__).resolve(), Path(__file__).with_name("goce_expanded_convergence.py").resolve(),
               FLIGHT_TOOLS / "goce_snapshot_compare.py", FLIGHT_TOOLS / "run_goce_interval.py",
               FLIGHT_TOOLS / "run_gracefo_sample.py"]
    checkout_revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    write_json(output / "summary.json", {
        "plan_sha256": sha256(plan_path), "expected_runs": len(main_jobs), "run_status_counts": counts,
        "rng": rng,
        "injection_flux": required_injection_flux(plan),
        "rng_interpretation": ("separately seeded MT19937 streams, statistical diagnostics assume independent realizations"
                               if rng == "mersenne-twister" else
                               "legacy default generator with seed-dependent short periods, results conditional and excluded from precision qualification"),
        "analysis_checkout_revision": checkout_revision,
        "analysis_source_sha256": {str(path.relative_to(REPO)): sha256(path) for path in sources},
        "extra_N1000_diagnostic": dict(Counter(job["status"] for job in jobs if job["provenance"] == "N1 diagnostic")),
        "slope_criteria_counts": dict(Counter(row["reported_sigma_slope_criterion"] for row in slopes)),
        "complete_cell_scatter_criteria_counts": dict(Counter(row["scatter_criterion"] for row in groups.values()
                                                              if row["replicates"] == REPLICATES)),
        "pointwise_nominal_confidence": 1 - ALPHA, "one_standard_error_target_percent": PRECISION_PERCENT,
        "build_receipt_sha256": {level: sha256(path) for level, (path, value) in receipts.items()},
    })
    figures(output, groups, delta, windows)
    return int(any(job["status"] == "ERROR" or (not allow_incomplete and job["status"] != "AUDITED") for job in jobs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--build", action="append", type=Path, required=True)
    parser.add_argument("--allow-incomplete", action="store_true")
    args = parser.parse_args()
    raise SystemExit(report(args.root.resolve(), args.output.resolve(),
                            load_builds([path.resolve() for path in args.build]), args.allow_incomplete))


if __name__ == "__main__":
    main()
