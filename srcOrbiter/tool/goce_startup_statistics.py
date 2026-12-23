#!/usr/bin/env python3
"""Describe five archived GOCE N500 ensembles with seed-level uncertainty."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import numpy as np
from scipy.special import nctdtr
from scipy.stats import chi2, t

from goce_burn_in import FIRST_MATCHED_WINDOW, REQUEST, SCHEDULE, paired_difference, report
from goce_burn_in_diagnostics import native_series, rate_and_impulse
from goce_configuration_evidence import replications
from goce_convergence_report import PRECISION_PERCENT, chi_square_metrics, plt, scatter_check, write_csv
from goce_expanded_convergence import CASES, RANKS, REPLICATES, check_hash
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, read_rows, sha256, write_json


ARCHIVES = (RUN_ROOT / "goce-phase3a-burn-in-20261222", RUN_ROOT / "goce-phase4a-long-n500-20261223")
ALPHA = 0.05
DESIRED_POWER = 0.80
FOCUS = {"two-orbits-013": (2, "deceleration_um_s2"), "two-orbits-038": (1, "hits_per_move")}
QUANTITIES = ("deceleration_um_s2", "hits_per_move")


def holm(probabilities):
    """Holm adjustment works with dependent screens that share an early window."""
    adjusted = np.empty(len(probabilities))
    previous = 0.0
    for index, original in enumerate(np.argsort(probabilities)):
        previous = max(previous, (len(probabilities) - index) * probabilities[original])
        adjusted[original] = min(previous, 1.0)
    return adjusted


def sign_flip_probability(differences):
    """Enumerate the seed signs under independent symmetric zero-centered differences."""
    signs = np.array(list(product((-1, 1), repeat=len(differences))))
    # Use one sign per seed difference and include ties at rounding precision.
    absolute_sums = np.abs(signs @ differences)
    observed = abs(sum(differences))
    ties_tolerance = 8 * np.finfo(float).eps * sum(np.abs(differences))
    return float(np.mean(absolute_sums >= observed - ties_tolerance))


def contrast(late, early):
    differences = np.asarray(late) - np.asarray(early)
    n = len(differences)
    metrics = paired_difference(late, early)
    mean, se = metrics["difference_mean"], metrics["paired_se"]
    statistic = abs(mean) / se if se else (math.inf if mean else 0.0)
    omitted = (differences.sum() - differences) / (n - 1)
    return dict(metrics, n=n, reference_mean=float(np.mean(early)),
                t_two_sided_p=float(2 * t.sf(statistic, n - 1)),
                sign_flip_p=sign_flip_probability(differences),
                leave_one_out_mean_min=float(omitted.min()), leave_one_out_mean_max=float(omitted.max()),
                n_negative=int(np.sum(differences < 0)), n_positive=int(np.sum(differences > 0)))


def covariance_partition(values, variances):
    """Trace and cross-window terms in the variance of a seed's pooled estimate."""
    n, k = values.shape
    covariance = np.cov(values, rowvar=False, ddof=1).reshape(k, k)
    native_by_seed = variances.sum(axis=1) / k**2
    native = float(native_by_seed.mean())
    pooled = np.mean(values, axis=1)
    empirical = float(pooled.var(ddof=1))
    marginal = float(np.trace(covariance) / k**2)
    off_diagonal = float((covariance.sum() - np.trace(covariance)) / k**2)
    if not math.isclose(empirical, marginal + off_diagonal, rel_tol=1e-12, abs_tol=1e-24):
        raise ValueError("Sample covariance does not reconstruct empirical pooled variance")
    if native <= 0 or marginal <= 0:
        raise ValueError("A late-window comparison requires positive native and empirical marginal variance")
    omitted_ratios = [float(np.delete(pooled, i).var(ddof=1) / np.delete(native_by_seed, i).mean())
                      for i in range(n)]
    metrics = dict(native_variance_um2_s4=native, empirical_variance_um2_s4=empirical,
                   empirical_marginal_contribution_um2_s4=marginal,
                   empirical_cross_window_contribution_um2_s4=off_diagonal,
                   empirical_to_native=empirical / native, marginal_to_native=marginal / native,
                   cross_window_to_native=off_diagonal / native, empirical_to_marginal=empirical / marginal,
                   leave_one_out_ratio_min=min(omitted_ratios), leave_one_out_ratio_max=max(omitted_ratios),
                   **chi_square_metrics(*scatter_check(pooled, np.sqrt(native_by_seed))))
    return metrics, covariance


def prospective_detect_n(effect_in_seed_sd, alpha=ALPHA / 2, power=DESIRED_POWER):
    """Independent paired Student-t power at a specified effect/single-seed SD."""
    for n in range(2, 10001):
        critical = t.ppf(1 - alpha / 2, n - 1)
        noncentral = abs(effect_in_seed_sd) * math.sqrt(n)
        # Reflect the right tail into the lower-tail CDF for numerical stability.
        rejection = nctdtr(n - 1, noncentral, -critical) + nctdtr(n - 1, -noncentral, -critical)
        if rejection >= power:
            return n
    raise ValueError("Contrast scenario requires more than 10,000 independent seeds")


def prospective_scatter_n(variance_ratio, alpha=ALPHA / 2, power=DESIRED_POWER):
    """Idealized normal, common-variance power with fixed native variances."""
    for n in range(2, 10001):
        low, high = chi2.ppf([alpha / 2, 1 - alpha / 2], n - 1) / variance_ratio
        if chi2.cdf(low, n - 1) + chi2.sf(high, n - 1) >= power:
            return n
    raise ValueError("Variance scenario requires more than 10,000 independent seeds")


def load_cases(output, audits):
    """Regenerate or reuse native audits and bind all 40 trajectories to their plans."""
    histories, input_hashes, rank_seeds, executables = {}, {}, set(), set()
    for index, archive in enumerate(ARCHIVES):
        path = archive / "burn-in-plan.json"
        plan = read_json(path)
        check_hash(Path(plan["parent_plan"]), plan["parent_plan_sha256"])
        audit_dir = audits[index] if audits else output / f"native-audit-{index+1}"
        if not audits and report(archive, audit_dir, allow_incomplete=False):
            raise ValueError(f"Incomplete native audit at {archive}")
        status = read_json(audit_dir / "status.json")
        if (status["plan_sha256"] != sha256(path) or status["run_counts"] != {"AUDITED": len(plan["jobs"])}
                or (plan["iterations_requested"], tuple(plan["windows_iterations"])) != (REQUEST, SCHEDULE)):
            raise ValueError(f"Incomplete or different preceding experiment at {archive}")
        input_hashes[str(path)] = sha256(path)
        input_hashes[str(audit_dir / "status.json")] = sha256(audit_dir / "status.json")
        input_hashes[str(audit_dir / "windows.csv")] = sha256(audit_dir / "windows.csv")
        build = plan["builds"]["500"]
        build_path = Path(build["receipt"])
        check_hash(build_path, build["sha256"])
        input_hashes[str(build_path)] = build["sha256"]
        executable = read_json(build_path)["executable_sha256"]
        audited = {(row["case"], row["level"], int(row["seed"]), int(row["window_index"])): row
                   for row in read_rows(audit_dir / "windows.csv")}
        for job in plan["jobs"]:
            if job["level"] != "500":
                continue
            case, seed = job["case"], job["seed"]
            run = REPO / job["directory"]
            result_path = run / "burn-in-result.json"
            manifest_path = run / "run-manifest.json"
            result, manifest = read_json(result_path), read_json(manifest_path)
            seeds = list(range(seed, seed + RANKS))
            if (rank_seeds.intersection(seeds) or result["status"] != "AUDITED"
                    or job["rank_seeds"] != seeds or manifest["rank_seeds"] != seeds
                    or manifest["build"] != build or manifest["executable_sha256"] != executable
                    or manifest["plan_sha256"] != status["plan_sha256"]):
                raise ValueError(f"Overlapping rank seeds or inconsistent native audit at {run}")
            rank_seeds.update(seeds)
            executables.add(manifest["executable_sha256"])
            for i, row in enumerate(result["windows"]):
                reference = audited[case, "500", seed, i]
                if any(float(value) != float(reference[key]) for key, value in row.items()):
                    raise ValueError(f"Native and re-audited windows disagree at {run}")
            if len(result["windows"]) != len(SCHEDULE):
                raise ValueError(f"Incomplete native windows at {run}")
            input_hashes[str(result_path)] = sha256(result_path)
            input_hashes[str(manifest_path)] = sha256(manifest_path)
            point = run / case
            conditions_path = point / "conditions.json"
            # The earliest long-window audit checked printed AMR summaries.
            # Require the actual emitted volume mesh to match its short-window
            # reference at all five states, including both of those older cells.
            mesh = Path(case) / case / "PT/plots/VolumeMesh.dat"
            reference_mesh = REPO / job["reference_directory"] / mesh
            mesh_digest = sha256(reference_mesh)
            check_hash(run / mesh, mesh_digest)
            check_hash(run / "flight.in", job["deck_sha256"])
            check_hash(conditions_path, job["conditions_sha256"])
            input_hashes[str(run / mesh)] = mesh_digest
            input_hashes[str(reference_mesh)] = mesh_digest
            conditions = read_json(conditions_path)
            series = native_series(point / case, conditions, result)
            histories.setdefault(case, []).append((seed, result["wall_s"], result["windows"], series))
    if (set(histories) != set(CASES) or any(len(data) != REPLICATES for data in histories.values())
            or len(executables) != 1):
        raise ValueError("Expected five states, eight independent seeds per state and one N500 executable")
    return histories, input_hashes, executables.pop()


def describe(histories):
    windows_all, screens, partitions, covariances, precision, attribution, scenarios = [], [], [], [], [], [], []
    for case in CASES:
        trajectories = sorted(histories[case])
        history = [row[2] for row in trajectories]
        matched = [rows[FIRST_MATCHED_WINDOW:] for rows in history]
        force = np.array([[row["deceleration_um_s2"] for row in windows] for windows in matched])
        hit_variances = np.square([[row["hit_sigma_um_s2"] for row in windows] for windows in matched])
        wall_s = float(np.median([row[1] for row in trajectories]))
        for quantity in QUANTITIES:
            all_values = np.array([[row[quantity] for row in run] for run in history])
            values = all_values[:, FIRST_MATCHED_WINDOW:]
            for i, window in enumerate(history[0]):
                observable = all_values[:, i]
                windows_all.append(dict(case=case, quantity=quantity, native_window=i,
                                        first_move=window["first_move_1_based"], last_move=window["last_move_1_based"],
                                        start_ms=1e3 * window["start_s_rounded_dt"], stop_ms=1e3 * window["stop_s_rounded_dt"],
                                        mean=float(observable.mean()), empirical_sd=float(observable.std(ddof=1))))
            for i in range(1, values.shape[1]):
                screens.append(dict(case=case, window=i, quantity=quantity, group="legacy_matched",
                                    **contrast(values[:, i], values[:, 0])))
            for label, a, b in (("late_pool_minus_first", values[:, 1:].mean(axis=1), values[:, 0]),
                                ("last_two_minus_first_two", values[:, 2:].mean(axis=1), values[:, :2].mean(axis=1))):
                screens.append(dict(case=case, window=label, quantity=quantity, group="exploratory_pool",
                                    **contrast(a, b)))
        # Use precisely the three late windows of the archived pooled result.
        metrics, covariance = covariance_partition(force[:, 1:], hit_variances[:, 1:])
        partitions.append(dict(case=case, **metrics))
        for i in range(3):
            for j in range(i, 3):
                covariances.append(dict(case=case, window_i=i+1, window_j=j+1,
                                        covariance_um2_s4=float(covariance[i, j]),
                                        correlation=float(covariance[i, j] / math.sqrt(covariance[i, i] * covariance[j, j]))))
        for count in range(1, 4):
            pooled = force[:, 1:1+count].mean(axis=1)
            n = len(pooled)
            mean, sd = float(pooled.mean()), float(pooled.std(ddof=1))
            relative = sd / mean
            upper = relative * math.sqrt((n - 1) / chi2.ppf(ALPHA, n - 1))
            relative_se = relative / math.sqrt(n)
            half = t.ppf(0.975, n-1) * relative_se
            precision.append(dict(case=case, pooled_moves=1000*count, n=n, mean_um_s2=mean,
                                  single_run_sd_pct=100*relative, ensemble_se_pct=100*relative_se,
                                  t95_halfwidth_pct=100*half,
                                  single_run_within_target=bool(100*relative <= PRECISION_PERCENT),
                                  ensemble_se_within_target=bool(100*relative_se <= PRECISION_PERCENT),
                                  t95_halfwidth_within_target=bool(100*half <= PRECISION_PERCENT),
                                  upper95_relative_sd_pct=100*upper,
                                  fixed_exposure_n_for_pointwise_t95=replications(relative, True),
                                  fixed_exposure_n_for_pointwise_t95_upper_sd=replications(upper, True),
                                  archive_median_wall_s=wall_s))

        if case in FOCUS:
            window, quantity = FOCUS[case]
            for seed, _, _, native in trajectories:
                for species, early in sorted(native[0].items()):
                    late = native[window][species]
                    count, impulse, empty = rate_and_impulse(early, late, "deceleration")
                    if not math.isclose(count + impulse, late["deceleration"] - early["deceleration"], abs_tol=1e-15):
                        raise ValueError("Species hit-count decomposition does not close")
                    attribution.append(dict(case=case, window=window, seed=seed, species=species,
                                            delta_hits_per_move=(late["hits"]-early["hits"])/1000,
                                            count_um_s2=count, mean_impulse_um_s2=impulse, empty_window=empty))
            observed = next(row for row in screens if (row["case"], row["window"], row["quantity"]) == (case, window, quantity))
            seed_sd = observed["paired_se"] * math.sqrt(observed["n"])
            effect_sd = observed["difference_mean"] / seed_sd
            for fraction in (1.0, 0.5):
                n = prospective_detect_n(effect_sd * fraction)
                scenarios.append(dict(case=case, calculation="paired_effect_detection", quantity=quantity,
                                      scenario=f"{fraction:.0%} of archived effect", effect_in_seed_sd=effect_sd*fraction,
                                      test_alpha=ALPHA/2, desired_power=DESIRED_POWER, independent_n=n,
                                      rank_hours_at_archive_median=n*RANKS*wall_s/3600))
            if quantity == "deceleration_um_s2":
                ref = abs(observed["reference_mean"])
                df = observed["n"] - 1
                for label, sd in (("observed SD", seed_sd),
                                  ("one-sided 95% upper SD", seed_sd * math.sqrt(df / chi2.ppf(ALPHA, df)))):
                    n = replications(sd / ref, True)
                    scenarios.append(dict(case=case, calculation="paired_interval_halfwidth",
                                          quantity=quantity, scenario=label, test_alpha=ALPHA,
                                          independent_n=n, rank_hours_at_archive_median=n*RANKS*wall_s/3600))
        if case in ("two-orbits-025", "two-orbits-038"):
            for label, ratio in (("observed ratio", metrics["empirical_to_native"]),
                                 ("half log distance from one", math.sqrt(metrics["empirical_to_native"]))):
                n = prospective_scatter_n(ratio)
                scenarios.append(dict(case=case, calculation="pooled_variance_ratio_detection",
                                      quantity="deceleration_um_s2", scenario=label, variance_ratio=ratio,
                                      test_alpha=ALPHA/2, desired_power=DESIRED_POWER, independent_n=n,
                                      rank_hours_at_archive_median=n*RANKS*wall_s/3600))

    legacy = [row for row in screens if row["group"] == "legacy_matched"]
    for rows, field in ((legacy, "t_two_sided_p"), (legacy, "sign_flip_p"), (partitions, "chi_square_two_sided_p")):
        for row, probability in zip(rows, holm([row[field] for row in rows])):
            row[f"{field}_holm"] = float(probability)
    return dict(windows=windows_all, contrasts=screens, variance=partitions, covariance=covariances,
                precision=precision, attribution=attribution, attribution_summary=summarize_attribution(attribution),
                scenarios=scenarios)


def summarize_attribution(attribution):
    """Retain covariance across species by summing each seed before computing the SE."""
    fields = ("delta_hits_per_move", "count_um_s2", "mean_impulse_um_s2")
    groups = defaultdict(list)
    by_seed = defaultdict(lambda: np.zeros(len(fields)))
    for row in attribution:
        label = row["case"], row["window"]
        values = np.array([row[field] for field in fields])
        groups[(*label, row["species"])].append(values)
        by_seed[(*label, row["seed"])] += values
    for (case, window, _), values in by_seed.items():
        groups[case, window, "TOTAL"].append(values)
    rows = []
    for (case, window, species), values in sorted(groups.items()):
        for field, column in zip(fields, np.asarray(values).T):
            summary = paired_difference(column, np.zeros(len(column)))
            # These are physical attributions of observed changes, with no
            # separate significance screen for the selected species or terms.
            del summary["two_se_screen"]
            rows.append(dict(case=case, window=window, species=species, quantity=field, **summary))
    return rows


def plot(output, tables):
    """Render paired contrasts and the signed empirical variance contributions."""
    figure, axes = plt.subplots(1, 3, figsize=(11.25, 3.2), constrained_layout=True)
    for axis, (case, (_, quantity)), ylabel in zip(
            axes, FOCUS.items(), ("Along-track deceleration (µm/s²)", "Impact rate (hits/move)")):
        rows = [row for row in tables["contrasts"] if row["case"] == case and row["quantity"] == quantity
                and row["group"] == "legacy_matched"]
        central = np.array([row["difference_mean"] for row in rows])
        lower = central - np.array([row["t95_low"] for row in rows])
        axis.axhline(0, color="0.35", linewidth=0.8)
        axis.errorbar(range(1, 4), central, yerr=lower, color="#275780", fmt="o", capsize=4)
        axis.set_xticks(range(1, 4))
        axis.set_xticklabels(["W1−W0", "W2−W0", "W3−W0"])
        axis.set_ylabel(ylabel)
        axis.set_title(f"Epoch {case[-3:]} paired differences")
    axis = axes[-1]
    x = np.arange(len(CASES))
    rows = tables["variance"]
    axis.axhline(0, color="0.35", linewidth=0.8)
    axis.axhline(1, color="0.35", linewidth=1, linestyle="--", label="Native reference")
    axis.bar(x - 0.18, [row["marginal_to_native"] for row in rows], 0.36, color="#275780", label="Marginal")
    axis.bar(x + 0.18, [row["cross_window_to_native"] for row in rows], 0.36, color="#c78342", label="Cross-window")
    axis.plot(x, [row["empirical_to_native"] for row in rows], "ko", markersize=3, label="Pooled")
    axis.set_xticks(x)
    axis.set_xticklabels([case[-3:] for case in CASES])
    axis.set_xlabel("Fixed GOCE epoch")
    axis.set_ylabel("Variance contribution / native variance")
    axis.set_title("Pooled late-window variance")
    # Leave space for the legend above the highest pooled-ratio marker.
    axis.set_ylim(top=1.3 * max(row["empirical_to_native"] for row in rows))
    axis.legend(fontsize="x-small", ncol=2, loc="upper left", framealpha=1)
    for extension in ("eps", "png"):
        figure.savefig(output / f"startup-and-seed-scatter.{extension}", dpi=300)
    plt.close(figure)


def analyze(output, audits):
    output.mkdir()
    histories, input_hashes, executable = load_cases(output, audits)
    tables = describe(histories)
    for label, rows in tables.items():
        write_csv(output / f"{label}.csv", rows)
    plot(output, tables)
    write_json(output / "summary.json", dict(
        archive_inputs_sha256=input_hashes, executable_sha256=executable, analysis_sha256=sha256(Path(__file__)),
        fixed_state_runs=sum(map(len, histories.values())), independent_rank_seeds=sum(map(len, histories.values()))*RANKS,
        legacy_two_se_counts=dict(Counter(row["two_se_screen"] for row in tables["contrasts"]
                                          if row["group"] == "legacy_matched")),
        legacy_scatter_counts=dict(Counter(row["scatter_criterion"] for row in tables["variance"])),
        conditional_inference="Pointwise normal-seed t and native-variance chi-square approximations",
        sign_flip_assumption="Independent paired seed differences symmetric around zero under the null",
        multiplicity="Holm across 30 legacy window contrasts per p method and separately across five pooled scatter screens",
        population_scope="Exploratory analysis of fixed states; no burn-in bias bound or replacement of archived verdicts",
        precision_target_pct=PRECISION_PERCENT,
    ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--audits", type=Path, nargs=2, metavar=("FIRST", "EXTENSION"),
                        help="Reuse complete native audits from the same plans")
    args = parser.parse_args()
    analyze(args.output, args.audits)


if __name__ == "__main__":
    main()
