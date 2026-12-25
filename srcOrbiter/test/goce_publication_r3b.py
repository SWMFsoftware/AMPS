#!/usr/bin/env python3
"""Exploratory audit of the completed, balanced Round 2 mixed-gas slab cohort."""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, t

import goce_drifting_slab as slab
import goce_publication_r2b_analysis as registered
from goce_slab_discrepancies import diagnostics, miss_distribution
from goce_slab_integration import OXYGEN, load, verify_digest, verify_limits


GASES = (*slab.MASS, "non_O", "total")
SCORED = (OXYGEN, "total")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def final_evidence(campaign, plan):
    """Bind the archived native files to the final published Round 2 audit."""
    marker = load(campaign / "final-report.json")
    plan_hash = (campaign / "plan.sha256").read_text().strip()
    require(marker["status"] == "EVALUATED" and marker["plan_sha256"] == plan_hash,
            "Round 2 plan and completed report disagree")
    verify_digest(campaign / "plan.json", plan_hash)
    verify_limits(plan)
    path = campaign / marker["report"]
    verify_digest(path, marker["report_sha256"])
    report = load(path)
    counts = marker["native_counts"]
    require(report["plan_sha256"] == plan_hash and report["native_counts"] == counts
            and counts["ERROR"] == counts["PENDING"] == 0, "Incomplete Round 2 evidence")
    actual = {(row["name"], row["replicate"]) for row in plan["trials"]}
    expected = {(registered.case_name(wall, angle, speed), replicate)
                for wall, angle in registered.STRATA for speed in registered.SPEEDS
                for replicate in range(1, registered.REPLICATES + 1)}
    require(len(plan["trials"]) == len(expected) and actual == expected,
            "Expected all 24 cells with eight replicas per cell")
    require(len({row["spec"]["seed"] for row in plan["trials"]}) == len(expected),
            "Trajectories share a seed")
    require(len(report["native_manifest"]) == len(expected), "Native manifest is incomplete")
    return marker, report


def sum_non_oxygen(native, rows):
    """Sum the six disjoint gas terms before dividing by the predicted SD."""
    other = [row for row in rows if row["gas"] in slab.MASS and row["gas"] != OXYGEN]
    total = {key: math.fsum(row[key] for row in other) for key in (
        "hits", "expected_steady_hits", "measured_N", "steady_N", "count_N", "impulse_N",
    )}
    total["hits"] = int(total["hits"])
    variance = math.fsum(row["steady_se_N"]**2 for row in other)
    count_variance = math.fsum(row["count_variance_fraction"] * row["steady_se_N"]**2
                               for row in other)
    total.update(gas="non_O", steady_se_N=math.sqrt(variance),
                 native_se_N=math.sqrt(sum(native[row["gas"]]["sigma_drag_N"]**2 for row in other)),
                 count_variance_fraction=count_variance / variance, startup_upper_pct=None)
    return total


def read_trials(campaign, plan, report):
    """Verify original native artifact and result hashes before using each run."""
    rows, gates, counts = [], [], Counter()
    for trial in plan["trials"]:
        path = trial["path"]
        spec = trial["spec"]
        manifest = report["native_manifest"][path]
        receipt = campaign / path / "result.json"
        verify_digest(receipt, manifest["result_sha256"])
        final = load(receipt)
        require(final["attempt"] == manifest["attempt"] and final["native_sha256"] == manifest["native_sha256"],
                f"Attempt differs from the Round 2 manifest at {path}")
        base = receipt.parent / final["attempt"] / trial["name"]
        for relative, digest in manifest["native_sha256"].items():
            verify_digest(base / relative, digest)
        force = load(base / "PT/plots/force.json")
        slots = force["sample_length_iterations"]
        require(slots == spec["windows"][-1] == 1000 and force["random_seed"]["run_seed"] == spec["seed"],
                f"Wrong sample exposure or seed at {path}")
        native = {entry["name"]: entry for entry in force["species"]}
        native["total"] = force["total"]
        require(set(native) == {*slab.MASS, "total"}, f"Wrong gases at {path}")
        direction = np.asarray(spec["velocity_m_s"])
        direction /= np.linalg.norm(direction)
        prediction = plan["normalizers"][trial["name"]]["independent_oracle"]
        data = list(diagnostics(native, spec, prediction, slots, None, direction))
        data.append(sum_non_oxygen(native, data))
        labels = dict(case=trial["name"], wall=spec["wall"], angle_deg=spec["incidence_deg"],
                      speed=spec["oxygen_speed_ratio"], replicate=trial["replicate"], seed=spec["seed"],
                      trial=path, native_status=final["status"])
        start = len(gates)
        for row in data:
            gas = row["gas"]
            row.update(labels, drag_residual_N=row["measured_N"] - row["steady_N"])
            row["native_z"] = row["drag_residual_N"] / row["native_se_N"]
            row["steady_z"] = row["drag_residual_N"] / row["steady_se_N"]
            row["residual_percent"] = 100 * row["drag_residual_N"] / row["steady_N"]
            row["signed_percent_count"] = 100 * row["count_N"] / row["steady_N"]
            row["signed_percent_impulse"] = 100 * row["impulse_N"] / row["steady_N"]
            if gas in SCORED:
                original = final["species"][gas]
                require(row["hits"] == original["hits"] and math.isclose(
                    row["native_z"], original["drag_residual_sigma"], abs_tol=1e-11),
                    f"Recomputed drag residual disagrees at {path}/{gas}")
                cart = (np.asarray(native[gas]["force_N"]) - spec["reference_force_N"][gas])
                cart /= np.asarray(native[gas]["sigma_force_N"])
                require(np.allclose(cart, original["force_residual_sigma"], atol=1e-11, rtol=1e-10),
                        f"Recomputed Cartesian residual disagrees at {path}/{gas}")
                checks = (*zip(("X", "Y", "Z"), cart, (plan["component_sigma_limit"],) * 3),
                          ("drag", row["native_z"], plan["drag_sigma_limit"]))
                failed = [(quantity, z, limit) for quantity, z, limit in checks if abs(z) > limit]
                require(bool(failed) == (original["status"] == "FAIL"), f"Changed {gas} verdict at {path}")
                gates.extend(dict(labels, gas=gas, quantity=quantity, native_z=float(z),
                                  gate_limit=limit, drag_count_N=row["count_N"],
                                  drag_impulse_N=row["impulse_N"],
                                  drag_count_z=row["count_z"], drag_impulse_z=row["impulse_z"])
                             for quantity, z, limit in failed)
        require((len(gates) != start) == (final["status"] == "FAIL"), f"Changed verdict at {path}")
        counts[final["status"]] += 1
        rows.extend(data)
    require(all(counts[status] == n for status, n in report["native_counts"].items()),
            "Recomputed run totals differ from Round 2")
    return rows, gates


def scale_interval(scale, df):
    """Pointwise variance interval conditional on independent Gaussian seeds."""
    return (scale * df / chi2.ppf(0.975, df), scale * df / chi2.ppf(0.025, df))


def cell_summary(rows):
    """Estimate scatter within one fixed wall, angle and speed cell."""
    require(len(rows) == registered.REPLICATES, "Wrong within-cell replicate count")
    first = rows[0]
    row = {k: first[k] for k in ("case", "gas", "wall", "angle_deg", "speed")}
    values = np.array([r["drag_residual_N"] for r in rows])
    count = np.array([r["count_N"] for r in rows])
    impulse = np.array([r["impulse_N"] for r in rows])
    covariance = np.cov(count, impulse, ddof=1)
    observed = float(values.var(ddof=1))
    predicted = first["steady_se_N"]**2
    native = np.mean([r["native_se_N"]**2 for r in rows])
    n = len(rows)
    require(math.isclose(observed, covariance.sum(), rel_tol=1e-10),
            "Count and impulse cross covariance does not close")
    low, high = scale_interval(observed / predicted, n-1)
    row.update(n=n, reference_drag_N=first["steady_N"], residual_mean_N=float(values.mean()),
               mean_residual_pct=float(values.mean()) * 100 / first["steady_N"],
               observed_variance_N2=observed, native_mean_variance_N2=native,
               oracle_variance_N2=predicted, observed_over_oracle=observed / predicted,
               observed_over_native=observed / native, native_over_oracle=native / predicted,
               observable_scale_low95=low, observable_scale_high95=high,
               count_mean_N=float(count.mean()), impulse_mean_N=float(impulse.mean()),
               observed_count_over_oracle=covariance[0, 0] / predicted,
               observed_impulse_over_oracle=covariance[1, 1] / predicted,
               observed_twice_covariance_over_oracle=2 * covariance[0, 1] / predicted,
               oracle_variance_count_fraction=first["count_variance_fraction"])
    return row


def pooled_summary(cells, gas, stratum):
    """Equal-cell mean of dimensionless within-cell ratios and equal-cell bias."""
    scale = np.array([r["observed_over_oracle"] for r in cells])
    df = np.array([r["n"] - 1 for r in cells])
    # Match the first two moments of the sum of independent scaled
    # chi-square variates. Approximate when true cell scales differ.
    scale_df = scale.sum()**2 / np.sum(scale**2 / df)
    low, high = scale_interval(scale.mean(), scale_df)
    mean_residual = np.mean([r["mean_residual_pct"] for r in cells])
    variances = np.array([r["observed_variance_N2"] / r["n"] *
                          (100 / r["reference_drag_N"])**2 for r in cells])
    bias_df = variances.sum()**2 / np.sum(variances**2 / df)
    half_width = t.ppf(0.975, bias_df) * math.sqrt(variances.sum()) / len(cells)
    return dict(gas=gas, stratum=stratum, cells=len(cells), runs=sum(r["n"] for r in cells),
                mean_within_cell_variance_ratio_oracle=scale.mean(), conditional_low95=low,
                conditional_high95=high, conditional_df=scale_df,
                mean_within_cell_variance_ratio_native=np.mean([r["observed_over_native"] for r in cells]),
                mean_native_variance_ratio_oracle=np.mean([r["native_over_oracle"] for r in cells]),
                mean_count_variance_ratio_oracle=np.mean([r["observed_count_over_oracle"] for r in cells]),
                mean_impulse_variance_ratio_oracle=np.mean([r["observed_impulse_over_oracle"] for r in cells]),
                mean_twice_covariance_ratio_oracle=np.mean([r["observed_twice_covariance_over_oracle"] for r in cells]),
                mean_oracle_variance_count_fraction=np.mean([r["oracle_variance_count_fraction"] for r in cells]),
                equal_cell_mean_residual_pct=mean_residual, bias_pointwise_low95=mean_residual-half_width,
                bias_pointwise_high95=mean_residual+half_width)


def mixture_covariance(case, oxygen, other, total):
    """Compare within-cell cross-gas covariance with the oracle's zero term."""
    arrays = []
    expected_seeds = None
    for group in (oxygen, other, total):
        ordered = sorted(group, key=lambda r: r["seed"])
        seeds = [r["seed"] for r in ordered]
        if expected_seeds is None:
            expected_seeds = seeds
        require(seeds == expected_seeds and len(set(seeds)) == registered.REPLICATES,
                "The three mixture quantities need the same eight seeds")
        arrays.append(np.array([r["drag_residual_N"] for r in ordered]))
    require(np.allclose(arrays[0]+arrays[1], arrays[2], rtol=1e-8, atol=1e-15),
            "Per-seed mixture drag residual does not sum")
    observed = np.cov(*arrays[:2], ddof=1)
    predicted = total[0]["steady_se_N"]**2
    require(math.isclose(oxygen[0]["steady_se_N"]**2+other[0]["steady_se_N"]**2, predicted,
                         rel_tol=1e-12), "Oracle mixture variance does not sum")
    return dict(case=case, O_variance_over_mixture_oracle=observed[0, 0]/predicted,
                non_O_variance_over_mixture_oracle=observed[1, 1]/predicted,
                twice_O_non_O_covariance_over_mixture_oracle=2*observed[0, 1]/predicted,
                total_variance_over_mixture_oracle=observed.sum()/predicted)


def plot(output, cells, runs, gates):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                                "axes.unicode_minus": False, "font.size": 9, "savefig.dpi": 300})
    import matplotlib.pyplot as plt

    fig, (scatter, failure) = plt.subplots(1, 2, figsize=(11, 4.7), constrained_layout=True)
    palette = ((OXYGEN, "Atomic oxygen", "#204879"), ("non_O", "Other species", "#a95224"),
               ("total", "Total", "#206454"))
    order = {registered.case_name(wall, angle, speed): i for i, (wall, angle, speed) in enumerate(
        (wall, angle, speed) for wall, angle in registered.STRATA for speed in registered.SPEEDS)}
    for i, (gas, label, color) in enumerate(palette):
        subset = [r for r in cells if r["gas"] == gas]
        scatter.plot([order[r["case"]] + (i - 1)*0.17 for r in subset],
                     [r["observed_over_oracle"] for r in subset], "o", color=color, ms=3, label=label)
    scatter.axhline(1.0, color="0.5", lw=1)
    scatter.set(yscale="log", ylabel="Empirical variance / predicted variance",
                xticks=[1+3*i for i in range(len(registered.STRATA))],
                xticklabels=[f"{wall.upper()}\n{angle}°" for wall, angle in registered.STRATA],
                xlabel="Oxygen speed ratios 2, 5 and 10 within each group")
    scatter.legend(frameon=False)

    drag = [r for r in gates if r["quantity"] == "drag"]
    lookup = {(r["trial"], r["gas"]): r for r in runs}
    positions, labels = [], []
    for i, gate in enumerate(drag):
        row = lookup[(gate["trial"], gate["gas"])]
        gas = "O" if row["gas"] == OXYGEN else "total"
        cell = f"{row['wall'].upper()}, ratio {row['speed']}, {row['angle_deg']}°"
        labels.append(f"{cell}, run {row['replicate']} ({gas})")
        positions.append(i)
        failure.barh(i+0.16, row["count_N"]/row["native_se_N"], height=0.29,
                     color="#204879", label="Count" if i == 0 else None)
        failure.barh(i-0.16, row["impulse_N"]/row["native_se_N"], height=0.29,
                     color="#a95224", label="Impulse" if i == 0 else None)
        failure.plot(row["native_z"], i, marker="D", color="0.15", ms=3,
                     label="Sum" if i == 0 else None)
    failure.axvline(0, color="0.5", lw=1)
    failure.set(yticks=positions, yticklabels=labels, xlabel="Residual contributions (native drag SE)")
    failure.invert_yaxis()
    if drag:
        failure.legend(frameon=False)
    for suffix in ("png", "eps"):
        fig.savefig(output / f"slab-scatter-and-failures.{suffix}")
    plt.close(fig)


def run(campaign, output):
    plan = load(campaign / "plan.json")
    marker, report = final_evidence(campaign, plan)
    rows, gates = read_trials(campaign, plan, report)
    grouped, paired = defaultdict(list), defaultdict(dict)
    for row in rows:
        grouped[row["case"], row["gas"]].append(row)
        if row["gas"] in SCORED:
            paired[row["trial"]][row["gas"]] = row
    cells = [cell_summary(group) for group in grouped.values()]
    selects = [("all", lambda r: True)]
    selects.extend((f"speed_{s}", lambda r, speed=s: r["speed"] == speed) for s in registered.SPEEDS)
    selects.extend((wall, lambda r, w=wall: r["wall"] == w) for wall in ("dria", "cll"))
    summary = [pooled_summary([r for r in cells if r["gas"] == gas and member(r)], gas, stratum)
               for gas in GASES for stratum, member in selects]
    mix = [mixture_covariance(case, grouped[case, OXYGEN], grouped[case, "non_O"], grouped[case, "total"])
           for case in sorted({case for case, _ in grouped})]
    miss = miss_distribution([(entry[OXYGEN], entry["total"]) for entry in paired.values()])
    output.mkdir(parents=True)
    for name, table in (("runs", rows), ("cells", cells), ("pooled", summary), ("failed-gates", gates),
                        ("mixture-covariance", mix)):
        fields = tuple(dict.fromkeys(k for row in table for k in row))
        with (output / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(table)
    plot(output, cells, rows, gates)
    document = dict(status="EXPLORATORY_READBACK_COMPLETE", original_native_counts=report["native_counts"],
                    original_endpoints=report["endpoints"], plan_sha256=marker["plan_sha256"],
                    original_report_sha256=marker["report_sha256"], script_sha256=slab.digest(Path(__file__)),
                    verified_native_files=sum(len(r["native_sha256"]) for r in report["native_manifest"].values()),
                    scored_gate_misses=dict(Counter(r["quantity"] for r in gates)),
                    drag_miss_reference=miss, pooled_all_cells=[r for r in summary if r["stratum"] == "all"],
                    equal_cell_mixture_covariance={k: np.mean([r[k] for r in mix])
                                                   for k in mix[0] if k != "case"},
                    artifact_sha256={p.name: slab.digest(p) for p in sorted(output.iterdir())})
    slab.write_json(output / "report.json", document)
    print(json.dumps({k: document[k] for k in ("status", "original_native_counts", "scored_gate_misses")}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path, help="Completed Round 2 B archive")
    parser.add_argument("output", type=Path, help="New output directory")
    args = parser.parse_args()
    run(args.campaign, args.output)


if __name__ == "__main__":
    main()
