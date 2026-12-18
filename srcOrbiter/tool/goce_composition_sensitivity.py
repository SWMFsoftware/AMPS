#!/usr/bin/env python3
"""Evaluate composition-only GOCE drag using archived collisionless forces."""

import argparse
import csv
from datetime import datetime
import json
import math
from pathlib import Path

import numpy as np

from goce_drag_area_decomposition import CASES, MODELS, close, read_json, sha256, write_csv


ANCHOR = "two-orbits-022"
PILOT_TARGET = "two-orbits-028"
METHOD = (
    "Reweight species force per unit species density while fixing the velocity, "
    "temperature, total density, geometry and wall at the selected reference epoch. "
    "The modeled gas species are uncoupled in this collisionless calculation."
)
UNCERTAINTY = (
    "Conditional independent-hit propagation uses per-species native force variances. "
    "Each trajectory of mixtures reuses the same sampled reference responses. "
    "Repeated hits by one particle can correlate the recorded impacts. "
    "The range across reference states includes both dependence on the physical "
    "reference state and its Monte Carlo sampling variation."
)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def unique_index(rows, keys):
    indexed = {tuple(row[key] for key in keys): row for row in rows}
    if len(indexed) != len(rows):
        raise ValueError(f"Duplicate rows for {keys}")
    return indexed


def mass_fractions(inflow):
    density = inflow["mass_density_kg_m-3"]
    entries = inflow["species"]
    result = {row["name"]: row["mass_kg"] * row["number_density_m-3"] / density
              for row in entries}
    if len(result) != len(entries) or len(result) != 7 or min(result.values()) <= 0:
        raise ValueError("Expected seven unique species with positive mass densities")
    close(math.fsum(result.values()), 1.0, "Total mass fraction")
    return result


def read_species_response(rows, model, case, force):
    """Return drag area and its conditional error per unit mass fraction."""
    fractions = mass_fractions(force["inflow"])
    q = force["inflow"]["mass_density_kg_m-3"] * force["inflow"]["speed_m_s"]**2 / 2
    native = {row["name"]: row for row in force["species"]}
    if native.keys() != fractions.keys() or len(force["species"]) != 7:
        raise ValueError(f"Force and inflow species differ in {model}/{case}")
    response = {}
    for species, fraction in fractions.items():
        row = rows[model, case, species]
        drag_area = native[species]["drag_N"] / q
        sigma = native[species]["sigma_drag_N"] / q
        if not math.isfinite(sigma) or sigma < 0:
            raise ValueError(f"Invalid independent-hit uncertainty for {model}/{case}/{species}")
        close(fraction, float(row["mass_fraction"]), f"{model}/{case}/{species} mass fraction")
        close(drag_area, float(row["drag_area_m2"]), f"{model}/{case}/{species} area")
        close(drag_area / fraction, float(row["drag_area_per_mass_fraction_m2"]),
              f"{model}/{case}/{species} response")
        response[species] = drag_area / fraction, sigma / fraction
    close(math.hypot(*(entry["sigma_drag_N"] for entry in native.values())),
          force["total"]["sigma_drag_N"], f"{model}/{case} independent-hit quadrature")
    return fractions, response


def read_archive(m3, d2, decomposition):
    input_paths = {name: decomposition / f"{name}.csv"
                   for name in ("drag-area", "species-drag-area", "source-sha256")}
    totals = unique_index(read_csv(input_paths["drag-area"]), ("model", "case"))
    rows = unique_index(read_csv(input_paths["species-drag-area"]), ("model", "case", "species"))
    hashes = unique_index(read_csv(input_paths["source-sha256"]), ("model", "case"))
    expected = {(model, case) for model in MODELS for case in CASES}
    if totals.keys() != expected or hashes.keys() != expected or len(rows) != 7 * len(expected):
        raise ValueError("Incomplete drag-area decomposition archive")

    masses, responses, fixed_inflows, rank_seeds, source_paths = {}, {}, {}, set(), {}
    for model in MODELS:
        campaign = d2 / "campaign" if model.startswith("folded-") else m3
        for case in CASES:
            root = campaign / model / "rep-1" / case / case
            path = root / "PT/plots/force.json"
            if (root / "run.status").read_text().strip() != "0":
                raise ValueError(f"Run is incomplete at {root}")
            if sha256(path) != hashes[model, case]["force_json_sha256"]:
                raise ValueError(f"Native record hash mismatch at {path}")
            force = read_json(path)
            if (force["schema"] != "amps-orbiter-force-record/1"
                    or force["runtime_input"]["case"] != case
                    or force["sample_length_iterations"] != 1000 or force["mpi_processes"] != 6):
                raise ValueError(f"Unexpected native record at {path}")
            seed = force["random_seed"]["run_seed"]
            new_seeds = set(range(seed, seed + force["mpi_processes"]))
            if rank_seeds & new_seeds:
                raise ValueError(f"Duplicate archive rank seeds at {path}")
            rank_seeds.update(new_seeds)

            fractions, response = read_species_response(rows, model, case, force)
            if model == "dria":
                masses[case] = fractions
                fixed_inflows[case] = force["inflow"]
            elif force["inflow"] != fixed_inflows[case]:
                raise ValueError(f"Inflow mismatch across walls for {case}")
            close(math.fsum(fractions[k] * response[k][0] for k in fractions),
                  float(totals[model, case]["drag_area_m2"]), f"{model}/{case} native drag area")
            if totals[model, case]["utc"] != totals["dria", case]["utc"]:
                raise ValueError(f"UTC mismatch across walls for {case}")
            responses[model, case] = response
            source_paths[model, case] = path
    return (totals, masses, responses, fixed_inflows, rank_seeds, source_paths,
            {name: sha256(path) for name, path in input_paths.items()})


def evaluate(totals, masses, responses):
    """Use all 50 archived response states for each composition series."""
    gases = sorted(masses[ANCHOR])
    weights = np.array([[masses[case][gas] for gas in gases] for case in CASES])
    anchor_index = CASES.index(ANCHOR)
    delta_weights = weights - weights[anchor_index]
    matrix_rows, reference_rows, response_rows, contributions, primary = [], [], [], [], {}
    for model in MODELS:
        response = np.array([[responses[model, ref][gas][0] for gas in gases] for ref in CASES])
        sigma = np.array([[responses[model, ref][gas][1] for gas in gases] for ref in CASES])
        area = response @ weights.T
        change = response @ delta_weights.T
        # The delta uses the same sampled response at both mixtures, so
        # the variance uses the squared difference of the weights.
        sigma_change = np.sqrt((sigma**2) @ (delta_weights**2).T)
        anchor_area = area[:, anchor_index]
        close(area - anchor_area[:, None], change, f"{model} change from the anchor mixture")
        close(np.diag(area), [float(totals[model, case]["drag_area_m2"]) for case in CASES],
              f"{model} reconstruction at native mixtures")
        close(sigma_change[:, anchor_index], 0.0, f"{model} shared-reference cancellation")
        percent = 100 * change / anchor_area[:, None]
        fixed_changes = delta_weights * response[anchor_index]
        close(fixed_changes.sum(axis=1), change[anchor_index], f"{model} species change sum")
        for j, mixture in enumerate(CASES):
            for k, gas in enumerate(gases):
                contributions.append(dict(
                    model=model, mixture_epoch=mixture, mixture_utc=totals[model, mixture]["utc"],
                    species=gas, mass_fraction=weights[j, k],
                    change_from_anchor_mixture_m2=fixed_changes[j, k],
                    conditional_sigma_change_m2=abs(delta_weights[j, k]) * sigma[anchor_index, k],
                ))
        for i, ref in enumerate(CASES):
            for k, gas in enumerate(gases):
                response_rows.append(dict(
                    model=model, reference_epoch=ref, species=gas, native_mass_fraction=weights[i, k],
                    drag_area_per_mass_fraction_m2=response[i, k],
                    conditional_sigma_drag_area_per_mass_fraction_m2=sigma[i, k],
                ))
            for j, mixture in enumerate(CASES):
                matrix_rows.append(dict(
                    model=model, reference_epoch=ref, mixture_epoch=mixture,
                    mixture_utc=totals[model, mixture]["utc"], drag_area_m2=area[i, j],
                    change_from_anchor_mixture_m2=change[i, j],
                    change_from_anchor_mixture_percent=percent[i, j],
                    conditional_sigma_change_m2=sigma_change[i, j],
                ))
            low, high = area[i].argmin(), area[i].argmax()
            reference_rows.append(dict(
                model=model, reference_epoch=ref, anchor_mixture_drag_area_m2=anchor_area[i],
                min_mixture_epoch=CASES[low], max_mixture_epoch=CASES[high],
                min_drag_area_m2=area[i, low], max_drag_area_m2=area[i, high],
                peak_to_peak_m2=area[i, high] - area[i, low],
                peak_to_peak_percent=percent[i, high] - percent[i, low],
            ))
        spans = np.ptp(percent, axis=1)
        fixed = area[anchor_index]
        low, high = fixed.argmin(), fixed.argmax()
        by_species = dict(zip(gases, fixed_changes[high] - fixed_changes[low]))
        close(math.fsum(by_species.values()), fixed[high] - fixed[low], f"{model} species range sum")
        primary[model] = {
            "fixed_reference": reference_rows[-len(CASES):][anchor_index],
            "fixed_reference_min_to_max_species_contributions_m2": by_species,
            "all_references_min_peak_to_peak_percent": float(spans.min()),
            "all_references_max_peak_to_peak_percent": float(spans.max()),
            "plot_percent": percent,
        }
    return matrix_rows, reference_rows, response_rows, contributions, primary


def pilot_check(pilot, matrix_index, masses, fixed_inflows, rank_seeds, source_paths):
    plan = read_json(pilot / "pilot.json")
    if sha256(pilot / "flight.in") != plan["deck_sha256"]:
        raise ValueError("Pilot deck hash mismatch")
    for key, case in (("reference_a", ANCHOR), ("reference_b", PILOT_TARGET)):
        expected_path = source_paths["dria", case]
        if plan[key]["case"] != case or plan[key]["sha256"] != sha256(expected_path):
            raise ValueError(f"Pilot {key} differs from the archived reference")
    reference_path = source_paths["dria", ANCHOR]
    archived_manifest = read_json(reference_path.parents[4] / "run-manifest.json")
    pilot_manifest = read_json(pilot / "run-manifest.json")
    for key in ("wall", "mesh_sha256", "species_sha256"):
        if pilot_manifest[key] != archived_manifest[key]:
            raise ValueError(f"Pilot {key} differs from the archived reference")
    archived_wall = read_json(reference_path)["gas_surface_interaction"]
    by_case = {row["case"]: row for row in plan["cases"]}
    report = unique_index(read_csv(pilot / "inflow-pilot.csv"), ("case",))
    drag_areas, sigmas, checked = {}, {}, {}
    for name, composition in (("baseline", ANCHOR), ("mixture", PILOT_TARGET)):
        case_dir = pilot / name / name
        path = case_dir / "PT/plots/force.json"
        controls = by_case[name]
        if ((case_dir / "run.status").read_text().strip() != "0"
                or sha256(pilot / name / "conditions.json") != controls["conditions_sha256"]
                or sha256(case_dir / "goce.bdf") != pilot_manifest["mesh_sha256"]):
            raise ValueError(f"Pilot run or conditions mismatch at {case_dir}")
        force = read_json(path)
        seed = force["random_seed"]["run_seed"]
        if (force["schema"] != "amps-orbiter-force-record/1"
                or force["runtime_input"]["case"] != name or seed != controls["seed"]
                or force["mpi_processes"] != 6 or force["sample_length_iterations"] != 1000):
            raise ValueError(f"Pilot run metadata mismatch at {case_dir}")
        seeds = set(range(seed, seed + force["mpi_processes"]))
        if seeds & rank_seeds:
            raise ValueError(f"Pilot {name} reuses archived or pilot rank seeds")
        rank_seeds.update(seeds)

        inflow = force["inflow"]
        archived = fixed_inflows[ANCHOR]
        for key in ("velocity_m_s", "temperature_k"):
            close(inflow[key], archived[key], f"Pilot {name} fixed {key}")
        # The ambient density is of order 1e-10 kg/m³.
        if not math.isclose(inflow["mass_density_kg_m-3"], archived["mass_density_kg_m-3"],
                            rel_tol=1e-12):
            raise ValueError(f"Pilot {name} total mass density differs from the reference")
        fractions = mass_fractions(inflow)
        if fractions.keys() != masses[composition].keys():
            raise ValueError(f"Pilot {name} has different species")
        for gas, fraction in fractions.items():
            close(fraction, masses[composition][gas], f"Pilot {name} {gas} fraction")
        if force["gas_surface_interaction"] != archived_wall:
            raise ValueError(f"Pilot {name} wall differs from the reference")
        q = inflow["mass_density_kg_m-3"] * inflow["speed_m_s"]**2 / 2
        drag_areas[name] = force["total"]["drag_N"] / q
        sigmas[name] = force["total"]["sigma_drag_N"] / q
        close(drag_areas[name], float(report[name,]["drag_area_m2"]), f"Pilot {name} drag area")
        close(sigmas[name], float(report[name,]["drag_area_independent_hit_sigma_m2"]),
              f"Pilot {name} conditional sigma")
        checked[name] = sha256(path)

    observed_change = drag_areas["mixture"] - drag_areas["baseline"]
    observed_sigma = math.hypot(sigmas["mixture"], sigmas["baseline"])
    close(observed_change, float(report["mixture",]["difference_from_baseline_m2"]), "Pilot contrast")
    close(observed_sigma, float(report["mixture",]["difference_independent_hit_sigma_m2"]),
          "Pilot contrast sigma")
    prediction = matrix_index["dria", ANCHOR, PILOT_TARGET]
    predicted_change = prediction["change_from_anchor_mixture_m2"]
    predicted_sigma = prediction["conditional_sigma_change_m2"]
    return dict(
        reference_epoch=ANCHOR, target_mixture_epoch=PILOT_TARGET, model="dria",
        reweighted_change_m2=predicted_change,
        reweighted_conditional_sigma_m2=predicted_sigma, pilot_change_m2=observed_change,
        pilot_conditional_sigma_m2=observed_sigma,
        pilot_minus_reweighted_change_m2=observed_change - predicted_change,
        difference_in_conditional_standard_deviations=(
            (observed_change - predicted_change) / math.hypot(observed_sigma, predicted_sigma)),
        pilot_force_sha256=checked,
        pilot_manifest_sha256=sha256(pilot / "run-manifest.json"),
    )


def plot(totals, primary, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    anchor_index = CASES.index(ANCHOR)
    times = [datetime.fromisoformat(totals["dria", case]["utc"]) for case in CASES]
    fig, axes = plt.subplots(2, 1, figsize=(9, 6.1), sharex=True, constrained_layout=True)
    for model, (label, color, style) in MODELS.items():
        axes[0].plot(times, primary[model]["plot_percent"][anchor_index], style,
                     label=label, color=color)
    axes[0].legend(ncol=3, fontsize=8, frameon=False, loc="upper left")
    axes[0].set_title("Six wall settings at the epoch 022 reference state", loc="left", fontsize=10)
    dria = primary["dria"]["plot_percent"]
    axes[1].fill_between(times, dria.min(axis=0), dria.max(axis=0), color="#a3b9ca",
                         label="Range across all 50 reference states")
    axes[1].plot(times, dria[anchor_index], label="Epoch 022 reference state", color="#243e60")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")
    axes[1].set_title("DRIA dependence on the reference state", loc="left", fontsize=10)
    for axis in axes:
        axis.axhline(0, color="#59616a", linewidth=0.8)
        axis.axvline(times[anchor_index], color="#59616a", linestyle=":", linewidth=0.8)
        axis.set_ylabel("Drag-area change (%)")
        axis.grid(axis="y", alpha=0.22)
        axis.margins(x=0.01, y=0.17)
    axes[1].set_xlabel("Epoch of substituted atmospheric mixture (UTC)")
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    fig.suptitle("GOCE composition-only drag relative to the epoch 022 mixture", fontsize=13)
    fig.savefig(output / "composition-sensitivity.pdf")
    fig.savefig(output / "composition-sensitivity.png", dpi=220)
    plt.close(fig)


def write_methods(path):
    path.write_text(r"""# GOCE composition sensitivity

This analysis uses the six wall controls in the audited M3 and D2
collisionless AMPS archive. It holds velocity, temperature, geometry, total
density and wall setting at the reference epoch while varying the atmospheric
mass fractions across the 50 archived epochs.

For reference r and mixture t, sum the mass fraction of species i at t
times its drag area per unit mass fraction at r. This assumes linear
species force with incident density for fixed wall and collisionless flow.
All percentages are relative to the epoch 022 mixture evaluated at r.
The results represent sensitivity to modeled mixture inputs for prescribed
wall settings.

The conditional variance of a change from mixture 022 uses the squared
mass-fraction differences times the archived per-species response
variances. For two different mixture changes, replace the squared
differences with the product of their respective differences to obtain
their covariance in the same approximation. Pointwise estimates share
the response from each reference state. The native uncertainty model
assumes independent impacts. Repeated hits by one particle may limit that
approximation. The spread across references includes changes in the
reference flow and statistical sampling. The plotted spread is the
minimum-to-maximum range across the archived reference states.

## Outputs

- `fixed-022.csv` gives 300 wall and mixture combinations at the fixed reference.
- `fixed-022-species.csv` gives the corresponding 2,100 species contributions.
- `all-reference-contrasts.csv` gives 15,000 wall, reference and mixture combinations.
- `reference-ranges.csv` gives the composition range at each reference for each wall.
- `species-reference-response.csv` gives the response and conditional uncertainty per species.
- `summary.json` records source hashes, wall-level summaries and the independently seeded DRIA pilot comparison.
- `composition-sensitivity.pdf` and `composition-sensitivity.png` show the time series and the DRIA reference-state range.

## Reproduce from the AMPS root

```sh
/usr/bin/python3 -B srcOrbiter/tool/goce_composition_sensitivity.py \
    test_output/srcOrbiter/goce-gsi-m3-20261217 \
    test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5 \
    test_output/srcOrbiter/goce-drag-area-decomposition-20261217 \
    test_output/srcOrbiter/goce-drag-inflow-pilot-20261217-J4NV7gl7/run \
    test_output/srcOrbiter/goce-composition-replay
```
""")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m3", type=Path, help="M3 campaign directory")
    parser.add_argument("d2", type=Path, help="D2 results directory containing campaign/")
    parser.add_argument("decomposition", type=Path, help="previous drag-area decomposition directory")
    parser.add_argument("pilot", type=Path, help="controlled DRIA pilot run directory")
    parser.add_argument("output", type=Path, help="fresh result directory")
    args = parser.parse_args()
    totals, masses, responses, inflows, seeds, paths, hashes = read_archive(
        args.m3, args.d2, args.decomposition)
    matrix, ranges, species, contributions, primary = evaluate(totals, masses, responses)
    indexed = unique_index(matrix, ("model", "reference_epoch", "mixture_epoch"))
    cross_check = pilot_check(args.pilot, indexed, masses, inflows, seeds, paths)
    fixed = [row for row in matrix if row["reference_epoch"] == ANCHOR]
    args.output.mkdir(exist_ok=False)
    for name, rows in (("fixed-022", fixed), ("all-reference-contrasts", matrix),
                       ("reference-ranges", ranges), ("species-reference-response", species),
                       ("fixed-022-species", contributions)):
        write_csv(args.output / f"{name}.csv", rows)
    plot(totals, primary, args.output)
    summaries = {model: {key: value for key, value in report.items() if key != "plot_percent"}
                 for model, report in primary.items()}
    report = dict(
        schema="amps-goce-composition-sensitivity/1", method=METHOD, uncertainty=UNCERTAINTY,
        anchor_mixture=ANCHOR, primary_reference_epoch=ANCHOR, models=summaries,
        epochs=len(CASES), fixed_reference_rows=len(fixed), all_reference_rows=len(matrix),
        fixed_reference_species_rows=len(contributions),
        pilot_cross_check=cross_check, derived_inputs_sha256=hashes,
        pilot_plan_sha256=sha256(args.pilot / "pilot.json"),
        script_sha256=sha256(Path(__file__)),
    )
    (args.output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    write_methods(args.output / "README.md")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
