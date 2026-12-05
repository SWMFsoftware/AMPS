#!/usr/bin/env python3
"""Test frozen-work control variates on the archived one-branch weekly pilots.

Rebuild from native and independent solver products with --weekly and --reference,
or reproduce the numerical screening from the compact --receipt. Never launches
a native case. These data can size a prospective trial, not qualify one.
"""

import argparse
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean, variance

from scipy.stats import chi2, norm, t

COUNTS = (3, 15, 60)
SIGNS = ("growth", "damping")
PAIRS = 4
FIRST_SEED = 1111201
SLOTS = 8
SCHEMA = "b9-frozen-work-control-preflight-v1"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def group_seeds(sign, count):
    # The B11 weekly matrix preassigns disjoint keys to every sign and count.
    # Only the live and frozen arms in the same pair share a key.
    first = FIRST_SEED + PAIRS * (2 * COUNTS.index(count) + SIGNS.index(sign))
    return list(range(first, first + PAIRS))


def extract(weekly_path, reference_path):
    weekly_bytes, ref_bytes = weekly_path.read_bytes(), reference_path.read_bytes()
    weekly, reference = json.loads(weekly_bytes), json.loads(ref_bytes)
    rows = {}
    for record in weekly["results"]:
        if "case" not in record:
            continue
        case = record["case"]
        require(case["arm"].startswith("feedback-"), "unexpected control arm")
        arm = case["arm"][len("feedback-"):]
        sign = arm[:-len("-frozen")] if arm.endswith("-frozen") else arm
        require(sign in SIGNS and case["model"] == "integrated" and
                (case["branch"], case["orientation"], case["ranks"]) == (1, 1, 1),
                "unexpected preparation or layout")
        key = (sign, case["representatives"], case["seed"], arm.endswith("-frozen"))
        require(key not in rows, "duplicate archive member")
        outcome = record["outcome"]
        require((outcome, record["status"]) in
                (("completed", "PASS"), ("budget-refusal", "SKIP")), "invalid archive outcome")
        rows[key] = {"work_j": record["audit"]["work_j"] if outcome == "completed" else None,
                     "outcome": outcome, "wall_s": record["process_wall_s"]}

    pairs = []
    for sign in SIGNS:
        for count in COUNTS:
            for seed in group_seeds(sign, count):
                key = (sign, count, seed)
                require(all((*key, frozen) in rows for frozen in (False, True)), "missing arm")
                pairs.append({"sign": sign, "representatives": count, "seed": seed,
                              "live": rows.pop((*key, False)), "frozen": rows.pop((*key, True))})
    require(not rows, "unregistered extra archive case")
    targets = {}
    for sign, epsilon in zip(SIGNS, ("0.2", "-0.2")):
        case = reference["cases"][epsilon]
        frozen = case["matched_native_mesh"]["integrated"]["frozen"]
        require(frozen["time_s"][-1] == 2400, "mismatched exposure")
        targets[sign] = {"matched_frozen_work_j": frozen["work_j"][-1],
                         "matched_pitch_mesh_sha256": frozen["pitch_mesh_sha256"],
                         "expected_continuum_contrast_j": case["integrated"]["contrast_j"]}
    return {"native_revision": weekly["revision"], "native_executable_sha256": weekly["executable_sha256"],
            "native_fixture_sha256": weekly["fixture_sha256"], "native_results_sha256": sha256(weekly_bytes).hexdigest(),
            "reference_results_sha256": sha256(ref_bytes).hexdigest(),
            "reference_dependencies": reference["dependencies"], "references": targets, "pairs": pairs}


def contrasts(group):
    return [r["live"]["work_j"] - r["frozen"]["work_j"] for r in group]


def fit_coefficient(train):
    # For independent replicas minimize Var(Y - beta F) in the TRAINING cohort.
    # Y = L - F is the signed plasma-frame work contrast in joules. Re-using
    # those four keys for evaluation would systematically understate variance.
    f = [r["frozen"]["work_j"] for r in train]
    y = contrasts(train)
    sum_squares = sum((x - mean(f))**2 for x in f)
    require(sum_squares > 0, "unidentifiable training slope")
    return sum((x - mean(f)) * (v - mean(y)) for x, v in zip(f, y)) / sum_squares


def evaluate(group, coefficient, ref):
    f = [r["frozen"]["work_j"] for r in group]
    y = contrasts(group)
    # E[Y*] = E[Y] - beta (E[F] - mu_F). mu_F comes from the independent
    # frozen master equation on the native mesh. Finite-marker loading or an
    # implementation discrepancy can bias its use; retain that cost explicitly.
    mu_f = ref["matched_frozen_work_j"]
    adjusted = [v - coefficient*(x-mu_f) for v, x in zip(y, f)]
    count = len(group)
    df = count-1
    target = abs(ref["expected_continuum_contrast_j"])
    pair_wall = mean(r["live"]["wall_s"] + r["frozen"]["wall_s"] for r in group)
    # Conditional on the independent training slope, assume iid Gaussian
    # evaluation residuals for this pilot projection only. Each s^2 upper
    # bound is marginal one-sided 90%, and uses all three degrees of freedom.
    # No agreement/multiplicity, finite-weight bias, build or refusal time is
    # charged here. Eight slots bound ideal throughput from below in wall time.
    def sizing(values):
        var = variance(values)
        upper = var*df/float(chi2.ppf(.10, df))
        z = float(norm.ppf(.995) + norm.ppf(.90))
        pairs = math.ceil(z*z*upper/(target*target))
        return {"variance_j2": var, "upper90_variance_j2": upper, "pairs": pairs,
                "ideal_hours_eight_slots": pairs*pair_wall/(SLOTS*3600)}
    # A 90% two-sided Student interval on E[F] gives a diagnostic upper
    # limit to the introduced centering shift |beta|*|E[F] - mu_F|. Do not
    # treat a noisy estimate of this shift as a correction to the model.
    half_width = float(t.ppf(.95, df))*math.sqrt(variance(f)/count)
    bound = abs(coefficient)*(abs(mean(f)-mu_f) + half_width)
    raw, corrected = sizing(y), sizing(adjusted)
    return {"seeds": [r["seed"] for r in group], "mean_pair_wall_s": pair_wall,
            "mean_contrast_j": mean(y), "mean_adjusted_contrast_j": mean(adjusted),
            "mean_frozen_work_j": mean(f), "centering_shift_upper90_j": bound,
            "centering_shift_upper90_over_signal": bound/target,
            "raw": raw, "adjusted": corrected,
            "adjusted_over_raw_variance": corrected["variance_j2"]/raw["variance_j2"]}


def analyze(inputs):
    groups = {(sign, n): [] for sign in SIGNS for n in COUNTS}
    seen = set()
    for row in inputs["pairs"]:
        key = (row["sign"], row["representatives"])
        require(key in groups and row["seed"] not in seen, "duplicate or reused seed")
        seen.add(row["seed"])
        for arm in ("live", "frozen"):
            member = row[arm]
            work = member["work_j"]
            require(member["wall_s"] > 0 and math.isfinite(member["wall_s"]), "invalid timing")
            require((member["outcome"] == "completed" and work is not None and math.isfinite(work))
                    or (member["outcome"] == "budget-refusal" and work is None),
                    "invalid completed/refused work")
        groups[key].append(row)
    result = {}
    for (sign, n), group in groups.items():
        group.sort(key=lambda r: r["seed"])
        require([r["seed"] for r in group] == group_seeds(sign, n), "wrong pilot seed set")

    for sign in SIGNS:
        cohorts = {n: groups[sign, n] for n in COUNTS}
        refused = {str(n): [r["seed"] for r in group if
                             any(r[a]["outcome"] == "budget-refusal" for a in ("live", "frozen"))]
                   for n, group in cohorts.items()}
        # A refused trial has no full-window reward. No zero imputation,
        # replacement, or analysis of successful pairs alone, even for training.
        row = {"attempted_pairs_by_count": {str(n): len(group) for n, group in cohorts.items()},
               "refused_seeds_by_count": refused, "training_seeds": group_seeds(sign, 3)}
        result[sign] = row
        if any(refused.values()):
            row["status"] = "unconditional sizing unavailable"
            continue
        coefficient = fit_coefficient(cohorts[3])
        row.update(status="development preflight", training_slope=coefficient)
        row["held_out"] = {str(n): evaluate(cohorts[n], coefficient, inputs["references"][sign])
                           for n in (15, 60)}
    return result


def self_test(inputs):
    # An incomplete or repeated key is an archive error. A real refusal is
    # valid evidence and must disable unconditional estimation for that sign.
    for edit in ("missing", "overlap"):
        bad = deepcopy(inputs)
        if edit == "missing":
            bad["pairs"].pop()
        else:
            bad["pairs"][-1]["seed"] = bad["pairs"][0]["seed"]
        try:
            analyze(bad)
        except ValueError:
            continue
        raise ValueError("accepted invalid " + edit)
    refused = deepcopy(inputs)
    arm = refused["pairs"][0]["live"]
    arm.update(outcome="budget-refusal", work_j=None)
    result = analyze(refused)[refused["pairs"][0]["sign"]]
    require("held_out" not in result and any(result["refused_seeds_by_count"].values()),
            "silently dropped refusal")
    # For a known linear relation the independent held-out adjustment has
    # zero within-cohort variance while retaining the chosen mean shift.
    train = [{"frozen": {"work_j": float(i)}, "live": {"work_j": 3.*i + 1}} for i in range(4)]
    require(fit_coefficient(train) == 2., "lost sign or subtracted the frozen arm twice")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--weekly", type=Path, help="B11 native weekly results.json")
    src.add_argument("--receipt", type=Path, help="versioned compact input and projections")
    ap.add_argument("--reference", type=Path, help="independent B11 refinement-final.json")
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    if bool(args.weekly) != bool(args.reference):
        ap.error("--weekly and --reference must be supplied together")
    previous = None
    if args.weekly:
        inputs = extract(args.weekly, args.reference)
    else:
        previous = json.loads(args.receipt.read_bytes())
        require(previous["schema"] == SCHEMA, "unexpected receipt schema")
        inputs = previous["inputs"]
    self_test(inputs)
    result = analyze(inputs)
    if previous:
        # Report a failed replay when a recorded value, count or classification
        # changes beyond arithmetic roundoff across SciPy/library builds.
        def agree(current, stored):
            if isinstance(current, dict):
                return (isinstance(stored, dict) and current.keys() == stored.keys()
                        and all(agree(x, stored[k]) for k, x in current.items()))
            if isinstance(current, float):
                return isinstance(stored, (int, float)) and math.isclose(current, stored, rel_tol=1e-12)
            return current == stored
        require(agree(result, previous["results"]), "changed archived projection")
    payload = {"schema": SCHEMA, "inputs": inputs, "results": result}
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
