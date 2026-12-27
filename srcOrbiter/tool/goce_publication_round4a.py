#!/usr/bin/env python3
"""Audit available late GOCE windows and size follow-up trajectory ensembles."""

import argparse
import csv
from io import StringIO
import math
from pathlib import Path
from statistics import mean, stdev

from scipy.stats import chi2, norm, t

from goce_convergence_report import PRECISION_PERCENT, write_csv
from goce_publication_round2a import COHORTS, load_plan
from goce_publication_round2a_report import reopen
from goce_publication_round3a import QUANTITY, ROUND2, matched_four
from goce_sampling_convergence import read_json, sha256, write_json


# Each contrast assigns one later-minus-earlier value to one trajectory.
CONTRASTS = {
    "candidate_minus_W0": ((1, 2, 3), (0,)),
    "late_pair_minus_prior_pair": ((4, 5), (2, 3)),
    "late_pair_minus_candidate": ((4, 5), (1, 2, 3)),
    "late_pair_minus_W0": ((4, 5), (0,)),
    "late_triplet_minus_candidate": ((4, 5, 6), (1, 2, 3)),
}
POINTWISE_ALPHA = 0.05
# This illustrates the width of a future simultaneous family at the
# three fixed epochs. The 0.2% precision scale remains a benchmark.
THREE_STATE_ALPHA = POINTWISE_ALPHA / len(COHORTS)


def paired_force(windows, later, earlier):
    """Form a force-derived contrast in µm/s² or return an absent late reference."""
    matched_four(windows)
    if max((*later, *earlier)) >= len(windows):
        return None

    def average(indices):
        for index in indices:
            row = windows[index]
            first = 1575 + 1000 * index
            if (row["window_iterations"], row["moves_exposed"], row["first_move_1_based"],
                    row["last_move_1_based"]) != (1000, 1000, first, first + 999):
                raise ValueError(f"Wrong native exposure for W{index}")
        return mean(windows[i][QUANTITY] for i in indices)

    return average(later) - average(earlier)


def sized_count(sigma, half_width, alpha):
    """Return the smallest fixed n meeting the specified t-width under a given SD."""
    if half_width <= 0:
        return None
    if sigma < 0 or not 0 < alpha < 1:
        raise ValueError("Expected a nonnegative SD and two-sided error in (0,1)")
    # The normal quantile is the lower limit of the t quantile. It
    # starts the search below the required n, including very small n.
    n = max(2, math.ceil((norm.ppf(1 - alpha / 2) * sigma / half_width) ** 2))
    while t.ppf(1 - alpha / 2, n - 1) * sigma / math.sqrt(n) > half_width:
        n += 1
    return n


def summarize(windows_by_seed, epoch):
    """Report independent paired estimates and leave unrecorded contrasts missing."""
    n = len(windows_by_seed)
    if n != COHORTS[epoch]:
        raise ValueError(f"Incomplete audited seed roster at {epoch}")
    reference = abs(mean(w[0][QUANTITY] for w in windows_by_seed))
    scale = PRECISION_PERCENT / 100 * reference
    results, sizing = [], []
    for label, (later, earlier) in CONTRASTS.items():
        pairs = [paired_force(w, later, earlier) for w in windows_by_seed]
        available = [p for p in pairs if p is not None]
        row = dict(epoch=epoch, contrast=label, available_pairs=len(available), candidate_seeds=n,
                   w0_reference_um_s2=reference, comparison_scale_um_s2=scale)
        if len(available) != n:
            results.append(dict(row, status="MISSING_WINDOWS"))
            continue
        center, sigma = mean(available), stdev(available)
        se = sigma / math.sqrt(n)
        row.update(status="DESCRIPTIVE", difference_um_s2=center, sd_um_s2=sigma, se_um_s2=se)
        # The upper SD illustrates uncertainty in the pilot scatter under
        # independent normal seed contrasts. Neither scenario is a power
        # calculation, and neither allocates new seeds or sets a gate.
        upper_sd = sigma * math.sqrt((n - 1) / chi2.ppf(0.05, n - 1))
        for name, alpha in (("pointwise_95", POINTWISE_ALPHA), ("three_state_95", THREE_STATE_ALPHA)):
            half = float(t.ppf(1 - alpha / 2, n - 1) * se)
            lo, hi = center - half, center + half
            row.update({f"{name}_low_um_s2": lo, f"{name}_high_um_s2": hi,
                        f"{name}_inside_reference": lo > -scale and hi < scale})
            for scenario, center_abs in (("zero", 0.0), ("observed", abs(center))):
                target = scale - center_abs
                sizing.append(dict(epoch=epoch, contrast=label, confidence=name, center=scenario,
                                   absolute_center_um_s2=center_abs, target_half_width_um_s2=target,
                                   estimated_sd_um_s2=sigma, upper_sd_um_s2=upper_sd,
                                   n_at_estimated_sd=sized_count(sigma, target, alpha),
                                   n_at_upper_sd=sized_count(upper_sd, target, alpha)))
        results.append(row)
    return results, sizing


def analyze(output):
    plan, digest = load_plan(ROUND2)
    results, windows, receipts = reopen(plan, digest)
    previous = ROUND2 / "complete-report"
    original = read_json(previous / "report.json")
    csv_digest = sha256(previous / "windows.csv")
    audit = StringIO(newline="")
    writer = csv.DictWriter(audit, fieldnames=list(windows[0]))
    writer.writeheader()
    writer.writerows(windows)
    if (original["plan_sha256"] != digest or original["files_sha256"]["windows.csv"] != csv_digest
            or audit.getvalue().encode() != (previous / "windows.csv").read_bytes()):
        raise ValueError("Native audit did not reproduce the archived window report")
    rows, sizing = [], []
    for epoch, cohort in sorted(results.items()):
        comparisons, scenarios = summarize([w for _, w, _ in cohort], epoch)
        rows.extend(comparisons)
        sizing.extend(scenarios)

    # Recover the original late-versus-previous pair difference. Its
    # separately archived computation checks all the index offsets.
    archived_late = previous / "late_descriptive.csv"
    if sha256(archived_late) != original["files_sha256"]["late_descriptive.csv"]:
        raise ValueError("The archived late comparison changed")
    with archived_late.open(newline="") as stream:
        expected = {r["epoch"]: r for r in csv.DictReader(stream) if r["quantity"] == QUANTITY}
    for row in rows:
        if row["contrast"] == "late_pair_minus_prior_pair" and row["status"] == "DESCRIPTIVE":
            ref = expected.pop(row["epoch"])
            for key, previous_key in (("difference_um_s2", "difference_mean"), ("sd_um_s2", "paired_sd"),
                                      ("pointwise_95_low_um_s2", "pointwise_95_low"),
                                      ("pointwise_95_high_um_s2", "pointwise_95_high")):
                if not math.isclose(row[key], float(ref[previous_key]), rel_tol=1e-12, abs_tol=1e-14):
                    raise ValueError(f"Original late pair did not reproduce at {row['epoch']}")
    if expected:
        raise ValueError("Some original late pair differences were not reproduced")
    output.mkdir()
    write_csv(output / "late-reference-comparisons.csv", rows)
    write_csv(output / "conditional-sizing.csv", sizing)
    write_json(output / "summary.json", dict(
        status="READINESS_AUDIT_COMPLETE", production_window_status="OPEN",
        native_trajectories=len(receipts), native_windows=len(windows), source_sha256=sha256(Path(__file__)),
        round2_plan_sha256=digest, round2_report_sha256=sha256(previous / "report.json"),
        round2_windows_sha256=csv_digest, round2_late_descriptive_sha256=sha256(archived_late),
        pairing="Independent trajectory differences with within-trajectory window covariance",
        sizing="Conditional t-width scenarios under approximately normal paired seed differences",
        interpretation="The existing 0.2 percent precision scale does not specify a startup-bias gate",
        files_sha256={path.name: sha256(path) for path in sorted(output.iterdir())}))
    print(f"Reopened {len(receipts)} trajectories and {len(windows)} native sampling windows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New report directory")
    analyze(parser.parse_args().output.resolve())


if __name__ == "__main__":
    main()
