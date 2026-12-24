"""Read back Round 2 V4 slab histories and evaluate the registered contrasts."""

import csv
import json
import math

import numpy as np
from scipy.stats import t

import goce_drifting_slab as slab
from goce_slab_discrepancies import check_accounting, check_weights
from goce_slab_integration import OXYGEN, carried_gates, load, verify_case, verify_digest
from goce_slab_round3_runs import native_result


SPEEDS = (2, 5, 10)
STRATA = tuple((wall, angle) for wall in ("dria", "cll") for angle in (0, 45, 75, 85))
REPLICATES = 8
ENDPOINTS = ("signed_location", "increased_dispersion")
RESAMPLING_SEEDS = (2016189000, 2016189001)
DRAWS = 99_999
ALPHA = 0.05
SCORED = (OXYGEN, "total")


def case_name(wall, angle, speed):
    return f"{wall}-s{speed}-a{angle:02}-o"


def holm(p_values):
    """Step-down adjusted p-values in the original endpoint order."""
    values = np.asarray(p_values)
    order = values.argsort()
    adjusted = np.empty_like(values)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(values[order] * np.arange(len(values), 0, -1)))
    return adjusted


def pair_scores(values):
    """Remove each cell's fixed location without estimating it from a shared fit."""
    changes = values[:, :, 1::2] - values[:, :, 0::2]
    return np.sum(changes**2, axis=-1) / 4.0


def location_test(values, rng, draws):
    contrast = values[:, 1] - (values[:, 0] + values[:, 2]) / 2
    squares = np.sum(contrast**2, axis=1)
    # A structurally constant zero contrast contributes exactly zero to
    # every sign pattern. A common sign acts on both species coordinates.
    inverse = np.divide(1.0, squares, out=np.zeros_like(squares), where=squares > 0)
    stat = float(np.sum(contrast.sum(axis=1)**2 * inverse))
    exceed = 0
    for first in range(0, draws, 2048):
        size = min(draws - first, 2048)
        signs = 2 * rng.integers(0, 2, (size, *contrast.shape[:2])) - 1
        projected = np.einsum("bsr,srk->bsk", signs, contrast)
        shuffled = np.sum(projected**2 * inverse, axis=(1, 2))
        exceed += np.count_nonzero(shuffled >= stat - 1e-12)
    return stat, (int(exceed) + 1) / (draws + 1)


def dispersion_test(values, rng, draws):
    q = pair_scores(values).transpose(0, 2, 1).reshape(-1, len(SPEEDS))
    comparisons = (3 * q - q.sum(axis=1, keepdims=True)) / 2
    stat = float(comparisons[:, 1].mean())
    exceed = 0
    for first in range(0, draws, 2048):
        size = min(draws - first, 2048)
        center = rng.integers(0, len(SPEEDS), (size, len(q)))
        shuffled = comparisons[np.arange(len(q)), center].mean(axis=1)
        exceed += np.count_nonzero(shuffled >= stat - 1e-12)
    return stat, (int(exceed) + 1) / (draws + 1)


def inference(values, draws=DRAWS):
    """Axes are wall-angle stratum, speed, replicate and the two drag coordinates."""
    if values.shape != (len(STRATA), len(SPEEDS), REPLICATES, 2) or not np.all(np.isfinite(values)):
        raise ValueError("Inference requires the full, finite, balanced frozen cohort")
    tests = (location_test, dispersion_test)
    statistics = [fn(values, np.random.default_rng(seed), draws)
                  for fn, seed in zip(tests, RESAMPLING_SEEDS)]
    adjusted = holm([p for _, p in statistics])
    return {name: dict(statistic=x, raw_p=p, holm_p=float(a), reject=bool(a <= ALPHA))
            for name, (x, p), a in zip(ENDPOINTS, statistics, adjusted)}


def standardized(oxygen_error, total_error, sd):
    # The other gases form a disjoint sum. Standardize against model
    # shot noise frozen before launch, including the count contribution.
    return [oxygen_error / sd[OXYGEN], (total_error - oxygen_error) / sd["non_O"]]


def audit_trial(work, trial, plan):
    """Reopen one complete native attempt, preserving the original V4 verdict."""
    name, spec = trial["name"], trial["spec"]
    verify_case(work, spec, plan)
    job = dict(spec, name=name, group=list(slab.MASS), grid_sha256=spec["native_grid_sha256"])
    fresh = native_result(work, job, "V6")  # Shared native mixture reader, including grid verification.
    audited = slab.audit(work, name, spec, dict(plan, windows=spec["windows"]))
    # The V6 reader checks final native state; also read both aligned histories
    # and reconcile species, force projections, counts and covariance per window.
    plots = work / "PT/plots"
    history = read_json_lines(plots / "force-history.jsonl")
    components = read_json_lines(plots / "force-components.jsonl")
    if ([line["sample_length_iterations"] for line in components] != spec["windows"]
            or [line["output_number"] for line in components] != list(range(len(components)))):
        raise ValueError(f"Force component history is incomplete at {work}")
    normal_path = work / spec["mover_normal_file"]
    verify_digest(normal_path, spec["mover_normal_sha256"])
    reference = plan["normalizers"][name]
    check_weights(work, reference["time_step_s"], reference["weight_rates_per_s"])
    direction = np.asarray(spec["velocity_m_s"]) / np.linalg.norm(spec["velocity_m_s"])
    for force, component in zip(history, components):
        if (force["random_seed"]["run_seed"] != spec["seed"]
                or force["openmp_threads_per_process"] != 1 or force["mpi_processes"] != 1
                or force["runtime_input"]["case"] != name):
            raise ValueError(f"Native window rank, thread, case or seed changed at {work}")
        check_accounting(force, direction, reference["weight_rates_per_s"])
        parts = {row["name"]: row for row in component["species"]}
        if (len(parts) != len(component["species"]) or set(parts) != set(slab.MASS)
                or any(not np.allclose(np.add(parts[gas]["normal_force_N"], parts[gas]["tangential_force_N"]),
                                       row["force_N"], rtol=1e-9, atol=1e-16)
                       for row in force["species"] for gas in (row["name"],))
                or not np.allclose(np.add(component["total"]["normal_force_N"], component["total"]["tangential_force_N"]),
                                   force["total"]["force_N"], rtol=1e-9, atol=1e-16)):
            raise ValueError(f"Native force components fail closure at {work}")
    manifest = {
        item: slab.digest(work / item) for item in (
            "slab.in", "goce.bdf", "run.log", "run.status", "PT/plots/force.json",
            "PT/plots/drag-coefficient-test.dat", "PT/plots/VolumeMesh.dat",
        )
    }
    manifest.update({
        spec["mover_normal_file"]: spec["mover_normal_sha256"],
        "PT/plots/force-history.jsonl": fresh["force_history_sha256"],
        "PT/plots/force-components.jsonl": fresh["component_history_sha256"],
    })
    return audited, manifest


def read_json_lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def rows_and_audit(output, plan):
    """Use only successful native completions, including scientific failures."""
    rows, manifests = [], {}
    counts = dict.fromkeys(("PASS", "FAIL", "ERROR", "PENDING"), 0)
    for trial in plan["trials"]:
        receipt = output / trial["path"] / "result.json"
        final = load(receipt) if receipt.exists() else {"status": "PENDING"}
        counts[final["status"]] += 1
        if final["status"] not in ("PASS", "FAIL"):
            continue
        work = receipt.parent / final["attempt"] / trial["name"]
        for name, expected in final["native_sha256"].items():
            verify_digest(work / name, expected)
        audited, manifest = audit_trial(work, trial, plan)
        carried_gates(audited, final, trial["path"])
        if manifest != final["native_sha256"]:
            raise ValueError(f"Native manifest differs at {work}")
        manifests[trial["path"]] = dict(attempt=final["attempt"],
                                       result_sha256=slab.digest(receipt), native_sha256=manifest)
        spec = trial["spec"]
        row = dict(case=trial["name"], speed=spec["oxygen_speed_ratio"], wall=spec["wall"],
                   angle_deg=spec["incidence_deg"], replicate=trial["replicate"], seed=spec["seed"],
                   native_status=audited["status"])
        for label, gas in (("O", OXYGEN), ("total", "total")):
            result = audited["species"][gas]
            row[f"{label}_error_N"] = result["drag_N"] - result["drag_reference_N"]
            row[f"{label}_residual_pct"] = 100 * row[f"{label}_error_N"] / result["drag_reference_N"]
            row[f"{label}_native_drag_z"] = result["drag_residual_sigma"]
            row[f"{label}_cartesian_abs_max_z"] = max(map(abs, result["force_residual_sigma"]))
            row[f"{label}_modeled_hits"] = result["hits"]
        row["O_shot_z"], row["non_O_shot_z"] = standardized(
            row["O_error_N"], row["total_error_N"], plan["normalizers"][trial["name"]]["shot_sd_N"])
        rows.append(row)
    return rows, counts, manifests


def descriptions(rows, values):
    """Report pointwise effects for interpretation without extra hypothesis tests."""
    detail, by_speed = [], []
    critical = float(t.ppf(0.975, REPLICATES - 1))
    for wall, angle in STRATA:
        for speed in SPEEDS:
            subset = [r for r in rows if (r["wall"], r["angle_deg"], r["speed"]) == (wall, angle, speed)]
            cell = dict(wall=wall, angle_deg=angle, speed=speed,
                        native_passes=sum(r["native_status"] == "PASS" for r in subset))
            for key in ("O_error_N", "total_error_N", "O_residual_pct", "total_residual_pct", "O_shot_z", "non_O_shot_z"):
                sample = np.asarray([r[key] for r in subset])
                center, sd = float(sample.mean()), float(sample.std(ddof=1))
                half_width = critical * sd / math.sqrt(REPLICATES)
                cell.update({f"{key}_mean": center, f"{key}_sd": sd,
                             f"{key}_pointwise_low": center - half_width,
                             f"{key}_pointwise_high": center + half_width})
            detail.append(cell)
    q = pair_scores(values)
    for index, speed in enumerate(SPEEDS):
        subset = [r for r in rows if r["speed"] == speed]
        by_speed.append(dict(
            speed=speed, runs=len(subset),
            native_failures=sum(r["native_status"] == "FAIL" for r in subset),
            either_drag_misses=sum(max(abs(r["O_native_drag_z"]), abs(r["total_native_drag_z"])) > 1.959963984540054
                                  for r in subset),
            O_shot_mean=float(values[:, index, :, 0].mean()),
            non_O_shot_mean=float(values[:, index, :, 1].mean()),
            mean_pair_dispersion=float(q[:, index].mean()),
        ))
    return detail, by_speed


def make_figure(output, values):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                                "axes.unicode_minus": False, "ps.fonttype": 42,
                                "font.size": 10, "savefig.dpi": 300})
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), constrained_layout=True)
    contrasts = values[:, 1] - (values[:, 0] + values[:, 2]) / 2
    means = contrasts.mean(axis=1)
    widths = t.ppf(0.975, REPLICATES - 1) * contrasts.std(axis=1, ddof=1) / math.sqrt(REPLICATES)
    position = np.arange(len(STRATA))[::-1]
    for k, (label, symbol, color) in enumerate(
            (("Atomic oxygen", "o", "#233e74"), ("Other gases", "s", "#a74924"))):
        axes[0].errorbar(means[:, k], position + (0.12 if k == 0 else -0.12),
                         xerr=widths[:, k], fmt=symbol, color=color, capsize=3, label=label)
    axes[0].axvline(0, color="0.5", lw=0.7)
    axes[0].set(yticks=position, yticklabels=[f"{wall.upper()} {angle}°" for wall, angle in STRATA],
                xlabel="Signed center-speed contrast (shot-noise SD)", title="Location")
    axes[0].legend(frameon=False)
    dispersion = pair_scores(values).mean(axis=2)
    for row in dispersion:
        axes[1].plot(SPEEDS, row, color="0.65", lw=0.8, marker="o", ms=3)
    axes[1].plot(SPEEDS, dispersion.mean(axis=0), color="#233e74", lw=2.0, marker="o", label="Stratum mean")
    axes[1].axhline(1, color="0.5", lw=0.7, ls=":")
    axes[1].set(xticks=SPEEDS, xlabel="Oxygen speed ratio", ylabel="Mean squared pair difference / 4",
                title="Dispersion")
    axes[1].legend(frameon=False)
    for suffix in ("png", "eps"):
        fig.savefig(output / f"v4-speed-contrast.{suffix}")
    plt.close(fig)


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def report(output, plan, destination):
    """Write a read-only audit in a fresh directory, then charts for a complete cohort."""
    rows, counts, manifests = rows_and_audit(output, plan)
    destination.mkdir(parents=True)
    document = dict(plan_sha256=slab.digest(output / "plan.json"), native_counts=counts,
                    native_manifest=manifests, inference_status="PENDING")
    if counts["ERROR"]:
        document["inference_status"] = "BLOCKED"
    if not counts["ERROR"] and not counts["PENDING"]:
        matrix = np.full((len(STRATA), len(SPEEDS), REPLICATES, 2), np.nan)
        for row in rows:
            key = (STRATA.index((row["wall"], row["angle_deg"])), SPEEDS.index(row["speed"]), row["replicate"] - 1)
            if np.any(np.isfinite(matrix[key])):
                raise ValueError(f"Duplicate realization in the report at {key}")
            matrix[key] = [row["O_shot_z"], row["non_O_shot_z"]]
        results = inference(matrix)
        cells, by_speed = descriptions(rows, matrix)
        write_csv(destination / "cells.csv", cells)
        write_csv(destination / "speed-summary.csv", by_speed)
        make_figure(destination, matrix)
        document.update(inference_status="EVALUATED", endpoints=results, descriptive_by_speed=by_speed)
    if rows:
        write_csv(destination / "runs.csv", rows)
    document["artifact_sha256"] = {p.name: slab.digest(p) for p in sorted(destination.iterdir())}
    slab.write_json(destination / "report.json", document)
    return document
