#!/usr/bin/env python3
"""Estimate fixed-state GOCE sampling precision from whole trajectories."""

import argparse
import csv
from io import StringIO
import math
from pathlib import Path
import re
from statistics import mean, variance

import numpy as np
from scipy.stats import chi2, f, t

from goce_burn_in import FIRST_MATCHED_WINDOW, RANKS
from goce_convergence_report import PRECISION_PERCENT, plt, write_csv
from goce_publication_round2a import COHORTS, load_plan
from goce_publication_round2a_report import reopen
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json
from goce_startup_statistics import ARCHIVES, load_cases


ROUND2 = RUN_ROOT / "goce-publication-r2a-20261223"
PRIOR = RUN_ROOT / "goce-round1a-startup-analysis-20261223-6ac1bb5/verified-report"
EPOCHS = tuple(sorted(COHORTS))
QUANTITY = "deceleration_um_s2"
BOOTSTRAP_SEED = 2016210200
BOOTSTRAP_REPLICATES = 19999
# These contrasts describe the same fixed exposures across the cohorts.
# The registered Round 2 outcomes remain in their original report.
CONTRASTS = {
    "W1": [0, 1, 0, 0],
    "W1–W2 pool": [0, 1 / 2, 1 / 2, 0],
    "W1–W3 pool": [0, 1 / 3, 1 / 3, 1 / 3],
    "W1 minus W0": [-1, 1, 0, 0],
    "W2 minus W0": [-1, 0, 1, 0],
    "W1–W3 pool minus W0": [-1, 1 / 3, 1 / 3, 1 / 3],
}


def matched_four(windows):
    """Select native W0–W3 by equal mover exposures, including the start slot."""
    if len(windows) < 4:
        raise ValueError("Expected four matched windows")
    matched = windows[:4]
    for j, row in enumerate(matched):
        first_move = 1575 + 1000 * j
        observed = tuple(row[key] for key in (
            "window_iterations", "first_move_1_based", "last_move_1_based", "moves_exposed"))
        if observed != (1000, first_move, first_move + 999, 1000):
            raise ValueError(f"Unexpected W{j} native exposure: {observed}")
    return matched


def compare_native_settings(round2_plan, prior_histories, prior_executable):
    """Require shared production inputs and disjoint rank seeds across cohorts."""
    if round2_plan["executable_sha256"] != prior_executable:
        raise ValueError("The cohort executables differ")
    round2_seed_ids = {seed for job in round2_plan["jobs"] for seed in job["rank_seeds"]}
    used = set(round2_seed_ids)
    historical_jobs = {}
    for root in ARCHIVES:
        plan = read_json(root / "burn-in-plan.json")
        for field in ("mesh_sha256", "species_sha256", "parent_plan_sha256",
                      "rng", "injection_flux", "wall"):
            if plan[field] != round2_plan[field]:
                raise ValueError(f"Cohort setting differs: {field}")
        for job in plan["jobs"]:
            if job["level"] != "500" or job["case"][-3:] not in EPOCHS:
                continue
            if len(set(job["rank_seeds"])) != RANKS or used.intersection(job["rank_seeds"]):
                raise ValueError("The cohorts reuse a rank seed")
            used.update(job["rank_seeds"])
            historical_jobs[job["case"], job["seed"]] = job
    if len(round2_seed_ids) != 64 * RANKS or len(historical_jobs) != 24:
        raise ValueError("Unexpected trajectory or rank seed count")

    jobs = list(round2_plan["jobs"]) + list(historical_jobs.values())
    by_case = {}
    for job in jobs:
        folder = REPO / job["directory"]
        deck = (folder / "flight.in").read_text()
        deck, stop_count = re.subn(r"(?m)^(    iterations = )\d+$", r"\g<1>STOP", deck)
        deck, seed_count = re.subn(r"(?m)^(      seed = )\d+$", r"\g<1>SEED", deck)
        case = job["case"]
        conditions = read_json(folder / case / "conditions.json")
        if stop_count != 1 or seed_count != 1 or conditions.pop("cases") != {case: job["seed"]}:
            raise ValueError(f"Unexpected seed or stop fields in {folder}")
        # Historical and Round 2 jobs may point to different baseline seeds
        # in the shared parent plan. Compare the realized mesh contents.
        volume_mesh = folder / case / case / "PT/plots/VolumeMesh.dat"
        signature = (deck, conditions, sha256(volume_mesh))
        if by_case.setdefault(case, signature) != signature:
            raise ValueError(f"Fixed state or numerical settings changed at {folder}")
    for epoch in EPOCHS:
        case = f"two-orbits-{epoch}"
        if {k[1] for k in historical_jobs if k[0] == case} != {row[0] for row in prior_histories[case]}:
            raise ValueError(f"Historical audit seed roster differs for {case}")
    return len(used)


def metrics(values, native_sigmas, weights, rng, n_bootstrap=BOOTSTRAP_REPLICATES):
    """Separate the empirical covariance and native hit-based estimates.

    Each row is one independently seeded trajectory. A signed coefficient
    vector covers both pooled means and paired startup contrasts. Resample
    a whole row to preserve the correlations between its four force values
    and between those values and the native hit-based uncertainties.
    """
    n, columns = values.shape
    if (n < 3 or not np.isfinite(values).all() or not np.isfinite(native_sigmas).all()
            or (native_sigmas <= 0).any()):
        raise ValueError("Require finite seed vectors with positive native uncertainties")
    estimates = values @ weights
    diag = float(variance_column_sum(values, weights))
    pooled = float(estimates.var(ddof=1))
    off_diag = pooled - diag
    cov = np.cov(values, rowvar=False, ddof=1)
    native_run_variances = (native_sigmas ** 2) @ (weights ** 2)
    native = float(native_run_variances.mean())

    # Independent scalar arithmetic check of both the projection and full
    # covariance identity, including the signed off-diagonal contribution.
    # Native C++ records define the units and original per-window sigmas.
    scalar_projection = [sum(float(x) * float(w) for x, w in zip(row, weights)) for row in values]
    centered = []
    for column in zip(*values):
        center = mean(column)
        centered.append([float(x) - center for x in column])
    manual = math.fsum(float(weights[i] * weights[j]) *
                       math.fsum(x * y for x, y in zip(centered[i], centered[j])) / (n - 1)
                       for i in range(columns) for j in range(columns))
    if (not math.isclose(pooled, variance(scalar_projection), rel_tol=1e-10, abs_tol=1e-18)
            or not math.isclose(pooled, manual, rel_tol=1e-10, abs_tol=1e-18)
            or not math.isclose(pooled, float(weights @ cov @ weights), rel_tol=1e-10, abs_tol=1e-18)):
        raise ValueError("Projected sample variance disagrees with covariance")

    draws = rng.integers(0, n, size=(n_bootstrap, n))
    pooled_draws = estimates[draws].var(axis=1, ddof=1)
    marginal_draws = variance_column_sum(values[draws], weights)
    native_draws = native_run_variances[draws].mean(axis=1)
    ratio_low, ratio_high = np.quantile(pooled_draws / native_draws, [0.025, 0.975])
    off_low, off_high = np.quantile((pooled_draws - marginal_draws) / native_draws, [0.025, 0.975])
    df = n - 1
    center = float(estimates.mean())
    sd = math.sqrt(pooled)
    se = sd / math.sqrt(n)
    half_width = float(t.ppf(0.975, df)) * se
    return dict(n=n, mean_um_s2=center, sd_um_s2=sd, se_um_s2=se,
                t95_low_um_s2=center - half_width, t95_high_um_s2=center + half_width,
                sd_normal_95_low_um_s2=math.sqrt(df * pooled / chi2.ppf(0.975, df)),
                sd_normal_95_high_um_s2=math.sqrt(df * pooled / chi2.ppf(0.025, df)),
                t95_half_width_um_s2=half_width,
                native_diagonal_variance_um2_s4=native,
                empirical_full_variance_um2_s4=pooled,
                empirical_diagonal_um2_s4=diag, empirical_off_diagonal_um2_s4=off_diag,
                empirical_full_to_native=pooled / native,
                empirical_diagonal_to_native=diag / native,
                empirical_off_diagonal_to_native=off_diag / native,
                full_to_native_bootstrap_95_low=float(ratio_low),
                full_to_native_bootstrap_95_high=float(ratio_high),
                off_diagonal_to_native_bootstrap_95_low=float(off_low),
                off_diagonal_to_native_bootstrap_95_high=float(off_high))


def variance_column_sum(values, weights):
    """Return the weighted empirical diagonal term with the seed axis intact."""
    return values.var(axis=-2, ddof=1) @ (weights ** 2)


def summarize(cohorts):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    rows, matrix_rows = [], []
    for cohort, epochs in cohorts.items():
        for epoch, runs in sorted(epochs.items()):
            values = np.array([[row[QUANTITY] for row in windows] for windows in runs])
            native_sigmas = np.array([[row["hit_sigma_um_s2"] for row in windows] for windows in runs])
            cov = np.cov(values, rowvar=False, ddof=1)
            corr = np.corrcoef(values, rowvar=False)
            for i in range(4):
                for j in range(i, 4):
                    matrix_rows.append(dict(cohort=cohort, epoch=epoch, window_i=i, window_j=j,
                                            covariance_um2_s4=cov[i, j], correlation=corr[i, j]))
            for name, coefficients in CONTRASTS.items():
                result = metrics(values, native_sigmas, np.array(coefficients), rng)
                reference = abs(mean(values[:, 0]))
                if reference == 0:
                    raise ValueError("Expected a positive-magnitude W0 deceleration")
                rows.append(dict(cohort=cohort, epoch=epoch, estimate=name,
                                 reference_W0_um_s2=reference,
                                 sd_pct_W0=100 * result["sd_um_s2"] / reference,
                                 se_pct_W0=100 * result["se_um_s2"] / reference,
                                 t95_half_width_pct_W0=100 * result["t95_half_width_um_s2"] / reference,
                                 **result))
    return rows, matrix_rows


def cross_cohort(rows):
    """Describe transfer of the historical pooled SD without combining seeds."""
    index = {(row["cohort"], row["epoch"]): row
             for row in rows if row["estimate"] == "W1–W3 pool"}
    out = []
    for epoch in EPOCHS:
        old, latest = index["historical", epoch], index["round2", epoch]
        old_sd, new_sd = old["sd_um_s2"], latest["sd_um_s2"]
        d1, d2 = latest["n"] - 1, old["n"] - 1
        ratio = (new_sd / old_sd) ** 2
        out.append(dict(epoch=epoch, historical_n=old["n"], round2_n=latest["n"],
                        historical_sd_um_s2=old_sd, round2_sd_um_s2=new_sd,
                        historical_sd_predicted_round2_se_um_s2=old_sd / math.sqrt(latest["n"]),
                        round2_empirical_se_um_s2=latest["se_um_s2"], variance_ratio=ratio,
                        normal_f95_low=ratio / f.ppf(0.975, d1, d2),
                        normal_f95_high=ratio / f.ppf(0.025, d1, d2)))
    return out


def plot(output, rows):
    """Draw pooled-variance ratios and pointwise paired startup intervals."""
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), constrained_layout=True)
    for label, color, offset in (("historical", "#9b5020", -0.11), ("round2", "#286b98", 0.11)):
        for axis, estimate, field, low, high in (
            (axes[0], "W1–W3 pool", "empirical_full_to_native", "full_to_native_bootstrap_95_low",
             "full_to_native_bootstrap_95_high"),
            (axes[1], "W1–W3 pool minus W0", "mean_um_s2", "t95_low_um_s2", "t95_high_um_s2"),
        ):
            selected = [row for row in rows if row["cohort"] == label and row["estimate"] == estimate]
            x = np.arange(len(EPOCHS)) + offset
            axis.vlines(x, [row[low] for row in selected], [row[high] for row in selected], color=color)
            axis.scatter(x, [row[field] for row in selected], color=color, label=label, s=24)
            axis.set_xticks(range(len(EPOCHS)))
            axis.set_xticklabels(EPOCHS)
            axis.set_xlabel("Fixed GOCE epoch")
    for axis, baseline in zip(axes, (1, 0)):
        axis.axhline(baseline, color="0.4", linestyle="--", linewidth=0.8)
    axes[0].set_ylabel("Pooled variance / native variance")
    axes[1].set_ylabel("W1–W3 pooled minus W0 (µm/s²)")
    axes[0].legend(framealpha=1)
    for suffix in ("png", "eps"):
        fig.savefig(output / f"goce-covariance-precision.{suffix}", dpi=300)
    plt.close(fig)


def analyze(output):
    plan, digest = load_plan(ROUND2)
    r2, native_rows, _ = reopen(plan, digest)
    previous = ROUND2 / "complete-report"
    report = read_json(previous / "report.json")
    expected_csv = report["files_sha256"]["windows.csv"]
    # Recomputed numeric rows must reproduce the archived analysis exactly,
    # following the same CSV serialization as its reporting entry point.
    buffer = StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(native_rows[0]))
    writer.writeheader()
    writer.writerows(native_rows)
    if (report["plan_sha256"] != digest or sha256(previous / "windows.csv") != expected_csv
            or buffer.getvalue().encode() != (previous / "windows.csv").read_bytes()):
        raise ValueError("Reopened Round 2 windows differ from the archived report")
    print(f"Reopened {len(native_rows)} Round 2 native windows", flush=True)
    historical, history_hashes, executable = load_cases(
        output, (PRIOR / "native-audit-1", PRIOR / "native-audit-2"))
    seed_count = compare_native_settings(plan, historical, executable)
    # All 40 eligible archived N500 runs are read back. The 16 runs from
    # 001 and 050 provide no matched Round 2 cohort and are omitted here.
    cohorts = {
        "historical": {e: [matched_four(r[2][FIRST_MATCHED_WINDOW:])
                            for r in historical[f"two-orbits-{e}"]] for e in EPOCHS},
        "round2": {e: [matched_four(record[1]) for record in r2[e]] for e in EPOCHS},
    }
    rows, matrices = summarize(cohorts)
    cross = cross_cohort(rows)
    output.mkdir()
    write_csv(output / "covariance-precision.csv", rows)
    write_csv(output / "window-covariance.csv", matrices)
    write_csv(output / "cross-cohort.csv", cross)
    plot(output, rows)
    write_json(output / "summary.json", dict(
        status="COMPLETE", scope="Post hoc numerical precision of fixed-state simulated forces",
        round2_plan_sha256=digest, round2_report_sha256=sha256(previous / "report.json"),
        round2_windows_sha256=expected_csv, historical_inputs_sha256=history_hashes,
        executable_sha256=executable, rank_seed_ids=seed_count,
        trajectories={c: {e: len(v) for e, v in cohort.items()} for c, cohort in cohorts.items()},
        resampling="Whole trajectories with replacement within each cohort and epoch",
        bootstrap_seed=BOOTSTRAP_SEED, bootstrap_replicates=BOOTSTRAP_REPLICATES,
        historical_planning_target_pct=PRECISION_PERCENT,
        source_sha256=sha256(Path(__file__)),
        files_sha256={path.name: sha256(path) for path in sorted(output.iterdir())}))
    print(f"Wrote {len(rows)} precision estimates and {len(cross)} cohort comparisons", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New report directory")
    args = parser.parse_args()
    analyze(args.output.resolve())


if __name__ == "__main__":
    main()
