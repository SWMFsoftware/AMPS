#!/usr/bin/env python3
"""Check and summarize the fixed Phase 2/3 charge replay comparison."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import filecmp
import json
from pathlib import Path


CASES = ("native-wind", "native-sphere", "nodal-wind", "nodal-sphere")
TRIALS = ("M1b-reset", "M1b-evolving", "M2b-reset", "M2b-evolving")
WINDOWS = (1, 2)
CHANNELS = ("electron", "ion", "signed")
PUSHES = (1, 2, 3)
LEAVES = 7680
MASTERS = 7945
BUDGET = Decimal("0.1")
TABLES = (
    "charge-steps.tsv",
    "charge-single.tsv",
    "charge-summary.tsv",
    *(f"charge-{kind}-from-{k}.tsv" for kind in ("cells", "masters") for k in WINDOWS),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def check_cell(row):
    """Recompute the cell decision from the exported arithmetic bounds.

    These are decimal renderings of long doubles. Confirm both the enclosure
    and the decision, allowing the final elementary rounding in comparisons
    at the scale of a long double. The taped results have wide margins.
    """
    p, d, u, p_lo, p_hi, d_lo, d_hi, budget_lo, budget_hi = map(
        lambda field: Decimal(row[field]),
        ("P_C", "D_C", "u_C", "P_lo_C", "P_hi_C", "D_lo_C", "D_hi_C", "budget_lo_C", "budget_hi_C"),
    )
    require(0 <= p_lo <= p <= p_hi and 0 <= d_lo <= d <= d_hi, "invalid peak enclosure")
    require(0 <= budget_lo <= d_lo * BUDGET <= d_hi * BUDGET <= budget_hi, "invalid budget enclosure")
    require(u >= 0, "negative arithmetic allowance")
    allowance = max(p - p_lo, p_hi - p) + max(d * BUDGET - budget_lo, budget_hi - d * BUDGET)
    # The C++ budget center is rounded to long double before finding its
    # endpoint errors. Account for this rounding and decimal rendering
    # when checking u against the exact decimal product here.
    rounding = max(p_hi, budget_hi) * Decimal("1e-19")
    require(allowance <= u + rounding, "arithmetic allowance does not enclose peak errors")
    if p_hi == 0 or p_hi <= budget_lo:
        state = "WITHIN"
    elif p > d * BUDGET + u + rounding:
        state = "EXCESS"
    else:
        state = "UNRESOLVED"
    require(row["diagnostic"] == state, "cell decision differs from its arithmetic interval")
    if row["channel"] == "0":
        require(p_hi == 0, "electron charge changed in an ion-only replay")
    return state


def windows(fast, candidate, summaries):
    results = []
    for window in WINDOWS:
        map_name = f"charge-cells-from-{window}.tsv"
        master_name = f"charge-masters-from-{window}.tsv"

        def off(path):
            with (path / master_name).open() as stream:
                return [line for line in stream if line.startswith("OFF\t")]

        reference = off(fast)
        require(len(reference) == MASTERS * len(CHANNELS) and reference == off(candidate), "OFF master mismatch")
        groups = defaultdict(Counter)
        worst_ratio = {}
        worst_peak = {}
        seen = set()
        for row in rows(candidate / map_name):
            trial, channel, leaf = row["trial"], int(row["channel"]), int(row["leaf"])
            require(trial in TRIALS and 0 <= channel < len(CHANNELS) and 0 <= leaf < LEAVES, "unexpected cell")
            key = trial, channel
            site = trial, channel, leaf
            require(site not in seen, "duplicate cell score")
            seen.add(site)
            state = check_cell(row)
            groups[key][state] += 1
            if Decimal(row["D_C"]) == 0:
                groups[key]["ZERO_D"] += 1
                if state == "EXCESS":
                    groups[key]["ZERO_D_EXCESS"] += 1
            # Keep the first occurrence of a tied maximum, as in the TSV.
            for peaks, field in ((worst_ratio, "lower_ratio"), (worst_peak, "P_C")):
                if key not in peaks or Decimal(row[field]) > Decimal(peaks[key][field]):
                    peaks[key] = row
        require(len(seen) == len(TRIALS) * len(CHANNELS) * LEAVES, "cell map incomplete")
        for trial in TRIALS:
            for channel, name in enumerate(CHANNELS):
                key = trial, channel
                count = groups[key]
                summary = summaries[(window, *key)]
                require(count["EXCESS"] == int(summary["excess_cells"]) and
                        count["UNRESOLVED"] == int(summary["unresolved_cells"]) and
                        count["ZERO_D"] == int(summary["zero_D"]) and
                        count["ZERO_D_EXCESS"] == int(summary["zero_D_excess"]), "summary count differs from cell map")
                require(Decimal(worst_peak[key]["P_C"]) == Decimal(summary["max_P_C"]), "summary peak mismatch")
                if count["ZERO_D_EXCESS"] == 0 and count["ZERO_D"] < LEAVES:
                    require(Decimal(worst_ratio[key]["lower_ratio"]) == Decimal(summary["max_ratio"]),
                            "summary lower ratio mismatch")
                results.append({
                    "window": window,
                    "trial": trial,
                    "channel": name,
                    "within": count["WITHIN"],
                    "excess": count["EXCESS"],
                    "unresolved": count["UNRESOLVED"],
                    "zero_denominator": count["ZERO_D"],
                    "zero_denominator_excess": count["ZERO_D_EXCESS"],
                    "worst_ratio_cell": worst_ratio[key],
                    "worst_charge_cell": worst_peak[key],
                })
    return results


def check_activity(candidate, aggregate):
    per_push = defaultdict(Counter)
    seen = set()
    for row in rows(candidate / "charge-activity.tsv"):
        step, trial, leaf = int(row["step"]), row["trial"], int(row["leaf"])
        site = step, trial, leaf
        require(site not in seen and step in PUSHES and trial in TRIALS and 0 <= leaf < LEAVES,
                "duplicate or unexpected active leaf")
        seen.add(site)
        group = per_push[step, trial]
        group["eligible_cells"] += 1
        for field in ("attempts", "accepted_groups", "removed", "draws", "refusals"):
            group[field] += int(row[field])
        group["operated_cells"] += int(int(row["removed"]) > 0)
    for row in aggregate:
        group = per_push[int(row["step"]), row["trial"]]
        for field in ("eligible_cells", "attempts", "accepted_groups", "removed", "draws", "refusals"):
            require(int(row[field]) == group[field], "activity counters differ from recorded sum")
        expected = 512 if row["trial"].startswith("M1b") else 1632
        require(group["eligible_cells"] == expected, "mask changes eligible cell count")
        require(group["removed"] == group["accepted_groups"], "charge merge did not remove one per group")
        row["operated_cells"] = group["operated_cells"]
    require(len(aggregate) == len(PUSHES) * len(TRIALS) == len(per_push), "incomplete push activity")
    for trial in TRIALS:
        first = [row for row in aggregate if row["trial"] == trial and row["step"] == "1"]
        require(len(first) == 1 and int(first[0]["removed"]) > 0, "first sweep did not exercise the candidate")


def run(output, phase2, method):
    results = {}
    for case in CASES:
        fast, candidate = output / "fast" / case, output / method / case
        for path in TABLES:
            require(filecmp.cmp(fast / path, phase2 / case / path, shallow=False),
                    f"{case}/{path} changed from the archived fast replay")
        summaries = {(int(row["start"]), row["trial"], int(row["channel"])): row
                     for row in rows(candidate / "charge-summary.tsv")}
        aggregate = list(rows(candidate / "charge-steps.tsv"))
        check_activity(candidate, aggregate)
        scores = windows(fast, candidate, summaries)
        results[case] = {
            "fast_table_matches": list(TABLES),
            "fast_activity": list(rows(fast / "charge-steps.tsv")),
            "fast_scores": list(rows(fast / "charge-summary.tsv")),
            "charge_activity": aggregate,
            "charge_scores": scores,
        }
        print(f"PASS {case}: {len(TABLES)} fast tables, both OFF windows, per-leaf activity and "
              f"{len(scores) * LEAVES:,} cell decisions", flush=True)
    return {
        "replay_comparison": "PASS",
        "candidate": method,
        "scored_cell_channel_window_records": len(CASES) * len(WINDOWS) * len(TRIALS) * len(CHANNELS) * LEAVES,
        "window_seconds": {"1": 0.3, "2": 0.2},
        "provisional_fraction": str(BUDGET),
        "si_charge_unit": "C",
        "qualification_60_s": "SKIPPED",
        "cases": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="campaign with fast/CASE and candidate results")
    parser.add_argument("phase2", type=Path, help="archived Phase 2 C/final directory")
    parser.add_argument("--method", default="charge", choices=("charge", "diagonal"))
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        results = run(args.output, args.phase2, args.method)
    name = "result.json" if args.method == "charge" else "diagonal-result.json"
    with (args.output / name).open("x") as destination:
        json.dump(results, destination, indent=2)
        destination.write("\n")
