#!/usr/bin/env python3
"""Reweight corrected-inflow GOCE seed ensembles at fixed geometry and wall law."""

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np

from goce_burn_in import FIRST_MATCHED_WINDOW, write_csv
from goce_publication_round2a import COHORTS, load_plan
from goce_publication_round2a_report import paired_summary, reopen
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json


TRACKED_DECK = REPO / "input/goce-flight/flight-two-orbits-50.in"
ORIGINAL_INPUT = RUN_ROOT / "goce-two-orbits-50-20261216"
DEFAULT_COHORT = RUN_ROOT / "goce-publication-r2a-20261223"
SPECIES = tuple(f"{name}_NRLMSIS" for name in ("N2", "O2", "O", "HE", "H", "AR", "N"))
MIXTURE_022_TO_028 = ("two-orbits-022", "two-orbits-028")
METRICS = ("drag_N", "drag_area_m2", "deceleration_um_s2")
CASES = tuple(f"two-orbits-{i:03d}" for i in range(1, 51))
WINDOW_INDICES = tuple(FIRST_MATCHED_WINDOW + i for i in (1, 2, 3))
HOLDOUT_START = datetime(2013, 10, 30, tzinfo=timezone.utc)


def need(condition, message):
    if not condition:
        raise ValueError(message)


def mixtures(text):
    """Read only the 50 documented model inputs and UTC labels from the deck."""
    rows = []
    cases = re.findall(r"^\s*! ([^\n]+)\n\s*#begin case:\s*(two-orbits-\d{3})\s*\n"
                       r"(.*?)^\s*#end case\s*$", text, re.M | re.S)
    need(tuple(name for _, name, _ in cases) == CASES, "Incomplete two-orbit mixture roster")
    for utc, case, body in cases:
        time = datetime.fromisoformat(utc.strip())
        need(time.tzinfo == timezone.utc and time < HOLDOUT_START, "Input must precede the candidate arc")
        blocks = re.findall(r"^\s*#begin upstream\s*\n(.*?)^\s*#end upstream\s*$", body, re.M | re.S)
        need(len(blocks) == 1, f"Incomplete upstream section at {case}")
        gases = re.findall(r"^\s*#begin species:\s*(\w+)\s*\n\s*number_density_m-3\s*=\s*([^\n!]+)"
                           r"\n\s*#end species\s*$", blocks[0], re.M)
        need(len(gases) == 7 and set(dict(gases)) == set(SPECIES), f"Unexpected gas inventory at {case}")
        densities = np.array([float(dict(gases)[gas]) for gas in SPECIES])
        need(np.all(np.isfinite(densities) & (densities >= 0)) and np.any(densities),
             f"Bad model number densities at {case}")
        rows.append(dict(case=case, utc=time.isoformat(), number_densities=densities))
    return rows


def coefficients(number_densities, masses, reference_number):
    """Return multipliers on the fixed state's seven native force contributions."""
    target = np.asarray(number_densities)
    masses, reference_number = np.asarray(masses), np.asarray(reference_number)
    need(target.ndim == 2 and target.shape[1:] == masses.shape == reference_number.shape
         and np.all(np.isfinite(target)) and np.all(target >= 0) and np.all(masses > 0)
         and np.all(reference_number > 0), "Invalid reference or target mixture")
    reference_density = reference_number @ masses
    target_mass = target @ masses
    need(np.all(target_mass > 0), "Total mass density must be positive")
    density_scale = target_mass / reference_density
    number_ratio = target / reference_number
    fixed_density = number_ratio / density_scale[:, None]
    density_only = np.broadcast_to(density_scale[:, None], fixed_density.shape).copy()
    need(np.allclose((fixed_density*reference_number) @ masses, reference_density, rtol=1e-14, atol=0),
         "Fixed-density mass did not close")
    return {"composition": fixed_density, "density": density_only, "density_and_composition": number_ratio}


def force_and_state(job, windows):
    """Read native Cartesian force and audited reference units at each matched window."""
    run = REPO / job["directory"] / job["case"]
    conditions = read_json(run / "conditions.json")
    plots = run / job["case"] / "PT/plots"
    records = [json.loads(line) for line in (plots / "force-history.jsonl").read_text().splitlines()]
    values, max_closure, state = [], 0., None
    for i in WINDOW_INDICES:
        sample = records[i]
        need(sample["sample_length_iterations"] == 1000 and windows[i]["window_iterations"] == 1000,
             "Unexpected matched native exposure")
        inflow = sample["inflow"]
        species = {gas["name"]: gas for gas in inflow["species"]}
        geometry = np.asarray(inflow["velocity_m_s"])
        speed = np.linalg.norm(geometry)
        flow = geometry / speed
        along = np.asarray(conditions["along_grf"])
        need(np.isclose(np.linalg.norm(along), 1, atol=1e-13, rtol=0),
             "Along-track direction is not a unit vector")
        masses = np.array([species[name]["mass_kg"] for name in SPECIES])
        number = np.array([species[name]["number_density_m-3"] for name in SPECIES])
        rho = float(masses @ number)
        q = 0.5 * rho * speed**2
        force = {gas["name"]: gas for gas in sample["species"]}
        vectors = np.array([force[name]["force_N"] for name in SPECIES])
        native = np.array(sample["total"]["force_N"])
        max_closure = max(max_closure, float(np.max(np.abs(vectors.sum(axis=0) - native))))
        projection = vectors @ flow
        longitudinal = -1e6 * vectors @ along / conditions["mass_kg"]
        need(np.allclose(vectors.sum(axis=0), native, rtol=1e-10, atol=1e-18)
             and math.isclose(projection.sum(), sample["total"]["drag_N"], rel_tol=1e-11)
             and math.isclose(longitudinal.sum(), windows[i]["deceleration_um_s2"], rel_tol=1e-11),
             "Nominal species force or projection did not reproduce the native record")
        need(math.isclose(rho, inflow["mass_density_kg_m-3"], rel_tol=1e-12)
             and math.isclose(speed, inflow["speed_m_s"], rel_tol=1e-12), "Incorrect reference q")
        current = dict(native_number=number.tolist(), mass_kg=masses.tolist(), density_kg_m3=rho,
                       mass_spacecraft_kg=conditions["mass_kg"], velocity_m_s=geometry.tolist(),
                       gas_temperature_k=inflow["temperature_k"], dynamic_pressure_Pa=q,
                       along_grf=along.tolist())
        need(state is None or state == current, "Inputs changed within the native trajectory")
        state = current
        values.append(np.column_stack((projection, projection/q, longitudinal)))
    return np.mean(values, axis=0), state, max_closure


def weighted_difference(seed_values, scale):
    """Cross-check paired seed scatter with the full species covariance."""
    # Remove a shared offset before computing scatter. For a deterministic
    # contrast this avoids roundoff in the sample mean creating false variance.
    origin = float(seed_values[0] @ scale)
    shifted = seed_values - seed_values[0]
    seed_contrast = shifted @ scale
    mean_covariance = np.cov(shifted, rowvar=False, ddof=1) / len(seed_values)
    se = math.sqrt(max(float(scale @ mean_covariance @ scale), 0.))
    summary = paired_summary(seed_contrast)
    need(math.isclose(se, summary["paired_se"], rel_tol=1e-10, abs_tol=1e-15),
         "The paired contrast does not match species covariance propagation")
    return {name: summary[name] + (0. if name == "paired_se" else origin)
            for name in ("difference_mean", "paired_se", "pointwise_95_low", "pointwise_95_high")}


def derive(cohort, target, states):
    """Construct same-seed counterfactuals and retain all pre-existing scenarios."""
    scenarios, gas_rows, cov_rows, anchor = [], [], [], []
    summary = {}
    for epoch, native in sorted(cohort.items()):
        state = states[epoch]
        numbers = np.array([item["number_densities"] for item in target])
        mass = np.asarray(state["mass_kg"])
        num_ref = np.asarray(state["native_number"])
        ref_key = f"two-orbits-{epoch}"
        ref = CASES.index(ref_key)
        need(np.allclose(numbers[ref], num_ref, rtol=1e-12, atol=0),
             f"The archived mixture does not reconstruct reference {epoch}")
        weights = coefficients(numbers, mass, num_ref)
        nominal = native.sum(axis=1)
        for k, metric in enumerate(METRICS):
            value = native[:, :, k]
            cov = np.cov(value, rowvar=False, ddof=1)
            for i, gas in enumerate(SPECIES):
                gas_rows.append(dict(epoch=epoch, quantity=metric, species=gas, number_density_m3=num_ref[i],
                                     mean_native=value[:, i].mean(), seed_sd=value[:, i].std(ddof=1)))
                for j, other in enumerate(SPECIES):
                    cov_rows.append(dict(epoch=epoch, quantity=metric, first_species=gas, second_species=other,
                                         covariance_across_seed_means=cov[i, j]))
            for mode, factors in weights.items():
                need(np.allclose(factors[ref], np.ones(len(SPECIES)), rtol=1e-12, atol=0),
                     "Factors do not reconstruct native force at the reference case")
                # Set exact identity after independently passing round-trip
                # check. The nominal contrast is deterministically zero.
                factors[ref] = 1.
                evaluated = value @ factors.T
                need(np.allclose(evaluated[:, ref], nominal[:, k], rtol=1e-12, atol=1e-15),
                     "Nominal reweighting does not reproduce the trajectory")
                mean_vector = evaluated.mean(axis=0)
                for j, item in enumerate(target):
                    # Density-only drag area keeps its physical denominator
                    # consistent with the new density. Joint drag area uses
                    # the same pressure adjustment as density-only.
                    coeff = factors[j]
                    if metric == "drag_area_m2" and mode == "density":
                        coeff = np.ones(len(SPECIES))
                    elif metric == "drag_area_m2" and mode == "density_and_composition":
                        coeff = weights["composition"][j]
                    difference = weighted_difference(value, coeff - 1.)
                    native_mean = nominal[:, k].mean()
                    scenarios.append(dict(epoch=epoch, reference_case=ref_key, case=item["case"],
                                          utc=item["utc"], quantity=metric, scenario=mode,
                                          n=len(value), nominal_mean=native_mean,
                                          mean=native_mean+difference["difference_mean"],
                                          change_pct=100*difference["difference_mean"]/native_mean, **difference))
                if mode == "composition":
                    first, second = [CASES.index(c) for c in MIXTURE_022_TO_028]
                    contrast = weighted_difference(value, factors[second] - factors[first])
                    anchor.append(dict(epoch=epoch, quantity=metric, mixture_a=CASES[first],
                                       mixture_b=CASES[second], **contrast))
                    selected = [row for row in scenarios if row["epoch"] == epoch
                                and row["quantity"] == metric and row["scenario"] == mode]
                    summary.setdefault(epoch, {})[metric] = dict(
                        nominal_mean=float(nominal[:, k].mean()), nominal_seed_sd=float(nominal[:, k].std(ddof=1)),
                        range_min_case=CASES[int(np.argmin(mean_vector))],
                        range_max_case=CASES[int(np.argmax(mean_vector))],
                        range_min_pct=min(row["change_pct"] for row in selected),
                        range_max_pct=max(row["change_pct"] for row in selected),
                        span_pct=float(100*np.ptp(mean_vector)/nominal[:, k].mean()))
    return scenarios, gas_rows, cov_rows, anchor, summary


def figures(output, scenarios):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({"axes.spines.right": False, "axes.spines.top": False,
                                "font.size": 9, "axes.unicode_minus": False, "savefig.dpi": 300})
    from matplotlib.colors import to_rgb
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(8.2, 6.2), sharex=True, constrained_layout=True)
    for epoch, color in zip(sorted(COHORTS), ("#164677", "#a34e26", "#27624a")):
        common = [row for row in scenarios if row["epoch"] == epoch and row["quantity"] == "deceleration_um_s2"]
        for axis, mode in zip(axes, ("composition", "density")):
            rows = [r for r in common if r["scenario"] == mode]
            x = np.arange(1, len(rows)+1)
            values = [r["change_pct"] for r in rows]
            axis.plot(x, values, lw=1.3, color=color, label=f"Reference {epoch}")
            if mode == "composition":
                pale = [1. - 0.15*(1.-component) for component in to_rgb(color)]
                axis.fill_between(x, [100*r["pointwise_95_low"]/r["nominal_mean"] for r in rows],
                                  [100*r["pointwise_95_high"]/r["nominal_mean"] for r in rows],
                                  color=pale, linewidth=0)
    for axis, title in zip(axes, ("Composition at fixed total mass density", "Total mass density at fixed composition")):
        axis.axhline(0, color="0.5", lw=0.7)
        axis.set(title=title, ylabel="Change in deceleration (%)")
    axes[0].legend(loc="best", frameon=False)
    axes[-1].set(xlabel="Mixture or density from two-orbit model epoch")
    for extension in ("png", "pdf", "eps"):
        fig.savefig(output / f"fixed-state-sensitivity.{extension}")
    plt.close(fig)


def report(root, output):
    archive_manifest = ORIGINAL_INPUT / "run-manifest.json"
    frozen_deck = ORIGINAL_INPUT / "flight.in"
    expected = read_json(archive_manifest)["flight_input_sha256"]
    need(sha256(frozen_deck) == expected == sha256(TRACKED_DECK), "The historical mixture deck changed")
    target = mixtures(TRACKED_DECK.read_text())
    plan, digest = load_plan(root)
    need(plan["injection_flux"] == "normal-drift" and plan["rng"] == "mersenne-twister",
         "Corrected normal-flux MT ensemble is required")
    _, windows, receipts = reopen(plan, digest)
    output_native = {job["id"]: [] for job in plan["jobs"]}
    for record in windows:
        output_native[record["job"]].append(record)
    groups, states, max_closure = {}, {}, 0.
    for job in plan["jobs"]:
        native, state, closure = force_and_state(job, output_native[job["id"]])
        epoch = job["epoch"]
        need(epoch not in states or state == states[epoch], f"Reference inputs changed at {epoch}")
        states[epoch] = state
        groups.setdefault(epoch, []).append(native)
        max_closure = max(max_closure, closure)
    need({epoch: len(group) for epoch, group in groups.items()} == COHORTS, "Incomplete audited cohort")
    scenarios, responses, covariances, anchor, summary = derive(
        {epoch: np.array(values) for epoch, values in groups.items()}, target, states)
    output.mkdir(parents=True)
    for name, rows in (("counterfactuals", scenarios), ("species-response", responses),
                       ("species-covariance", covariances), ("mixture-022-to-028", anchor)):
        write_csv(output / f"{name}.csv", rows)
    figures(output, scenarios)
    write_json(output / "report.json", dict(
        status="FIXED_STATE_SENSITIVITY_COMPLETE", cohort_sizes=COHORTS, rounds_source_plan_sha256=digest,
        matched_windows=["W1", "W2", "W3"], audited_trajectories=receipts,
        max_nominal_species_cartesian_closure_N=max_closure, reference_states=states, species=SPECIES,
        mixture_count=len(target), descriptive_composition_summary=summary, anchored_composition=anchor,
        input_sha256={str(path.relative_to(REPO)): sha256(path) for path in (
            TRACKED_DECK, frozen_deck, archive_manifest, Path(__file__).resolve())},
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
        artifact_sha256={p.name: sha256(p) for p in sorted(output.iterdir())}))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--cohort", type=Path, default=DEFAULT_COHORT)
    args = cli.parse_args()
    report(args.cohort.resolve(), args.output.resolve())


if __name__ == "__main__":
    main()
