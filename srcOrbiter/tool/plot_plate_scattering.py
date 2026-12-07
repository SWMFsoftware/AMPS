#!/usr/bin/env python3
"""Verify the plate scattering samples and regenerate the paper figures."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

TEST_DIR = Path(__file__).resolve().parents[1] / "test"
sys.path.insert(0, str(TEST_DIR))
from plate_scattering_reference import ANGLES, COMPONENTS, INPUT_NAME, MODELS, QUANTILES, read_cases
from plate_scattering_theory import diffuse, theory
from sphere_drag_check import case_parameters
LIMIT = 5.0
FLOOR = 1e-10
LABELS = ("Adsorption", "Specular", "Diffuse", "Maxwell", "CLL", "Quasi-specular CLL",
          "Nocilla", "Schamberg", "Nocilla–HS")
PALETTE = ("#121620", "#005d79", "#b14500", "#6737ab", "#177245", "#af5365",
           "#3977a9", "#6c4f30", "#777000")
FRAME = np.array([[0.8, 0.48, 0.36], [-0.6, 0.64, 0.48], [0.0, -0.6, 0.8]])


def metric(metrics, case, name, actual, expected, se=0.0, roundoff=0.0):
    # Store plain Python floats and bools: se and roundoff are often NumPy scalars, and a numpy.bool_
    # pass flag cannot be written to verification.json, which would hide the failed checks.
    delta, se, roundoff = float(actual-expected), float(se), float(roundoff)
    z = delta/se if se > FLOOR+roundoff else None
    metrics.append({"model": case["model"], "angle_deg": case["angle_deg"], "check": name,
                    "sampled": float(actual), "theory": float(expected), "standard_error": se,
                    "standardized_error": z, "accumulation_roundoff_bound": roundoff,
                    "pass": bool(math.isfinite(delta) and abs(delta) <= LIMIT*se+FLOOR+roundoff)})


def mean_metric(metrics, case, name, sample, expected):
    metric(metrics, case, name, sample.mean(), expected, sample.std(ddof=1)/math.sqrt(len(sample)))


def distribution_metrics(metrics, case, sample, kernel, reference):
    for dimension, coordinate in enumerate(COMPONENTS):
        axis = np.sort(sample[:, dimension])
        for probability in QUANTILES:
            bound = kernel.quantile[dimension](probability)
            actual = axis.searchsorted(bound, side="right")/len(axis)
            se = math.sqrt(probability*(1-probability)/len(axis))
            metric(metrics, case, f"cdf_{coordinate}_{probability:g}", actual, probability, se)
            if reference is not None:
                frozen_quantile = float(reference[f"q_{coordinate}_{probability:g}"])
                fraction = axis.searchsorted(frozen_quantile, side="right")/len(axis)
                metric(metrics, case, f"reference_cdf_{coordinate}_{probability:g}", fraction, probability, se)


def save_curves(case, sample, kernel, grids, scope="velocity"):
    for dimension, coordinate in enumerate(COMPONENTS[:len(grids)]):
        if kernel.atom is not None and kernel.diffuse_fraction is None:
            expected = (grids[dimension] >= kernel.atom[dimension]).astype(float)
        else:
            expected = [kernel.cdf[dimension](x) for x in grids[dimension]]
        empirical = np.searchsorted(np.sort(sample[:, dimension]), grids[dimension], side="right")/len(sample)
        for x, f, ref in zip(grids[dimension], empirical, expected):
            yield (case["model"], case["angle_deg"], scope, coordinate, x, f, ref)


def analyze_case(root, case, input_path, reference=None, required_ranks=None):
    directory = root / Path(case["directory"]).name
    summary = json.loads((directory / "wall-summary.json").read_text())
    samples = case["samples"]
    if required_ranks is not None:
        counts = summary.get("samples_by_rank", [])
        if (summary.get("mpi_ranks") != required_ranks or len(counts) != required_ranks
                or any(type(n) is not int or n < 0 for n in counts) or sum(counts) != samples):
            raise ValueError(f"{directory.name} has invalid {required_ranks}-rank impact accounting")
    if (summary["samples"], summary["seed"], summary["angle_deg"]) != (samples, case["seed"], case["angle_deg"]):
        raise ValueError(f"{directory.name} did not use the declared samples, seed, and incidence")
    observed = np.fromfile(directory / "wall-events.f64", dtype="<f8").reshape(-1, 3)
    if observed.shape != (samples, 3):
        raise ValueError(f"{directory.name} has {len(observed)} event records for {samples} impacts")
    parameters = case_parameters(input_path, case.get("name", case["model"]), "H2O")
    temperature, mass = parameters["wall_temperature"], summary["mass_kg"]
    if temperature != summary["wall_temperature_k"]:
        raise ValueError(f"{directory.name} wall temperature differs from the input")
    a = math.sqrt(2*summary["boltzmann_j_k"]*temperature/mass)
    speed = np.linalg.norm(parameters["velocity"])
    theta = math.radians(case["angle_deg"])
    incoming = speed/a*np.array([-math.cos(theta), math.sin(theta), 0.0])
    flux = parameters["density"]*speed*math.cos(theta)
    if not np.allclose(summary["incoming_m_s"], incoming*a, rtol=0, atol=1e-10):
        raise ValueError(f"{directory.name} incident velocity differs from the configured beam")
    if not math.isclose(summary["impact_flux_m-2_s-1"], flux, rel_tol=1e-14):
        raise ValueError(f"{directory.name} incident flux differs from the configured beam")
    model = parameters["model"]
    kernel = theory(model, incoming, a, parameters)
    metrics, curves = [], []
    metric(metrics, case, "wall_hit_plane_error_m", summary["max_hit_plane_error_m"], 0.0)
    # Bound sequential binary64 summation with gamma_n = n*u/(1-n*u).
    absolute_unit_roundoff = samples*np.finfo(float).eps/2
    sum_error_bound = absolute_unit_roundoff/(1-absolute_unit_roundoff)
    metric(metrics, case, "normalized_incident_flux", summary["measured_impact_flux_m-2_s-1"]/flux, 1.0,
           roundoff=sum_error_bound)
    metric(metrics, case, "absorbed", summary["absorbed"], samples if model=="adsorption" else 0)

    if model == "adsorption":
        metric(metrics, case, "missing_outgoing_count", np.count_nonzero(np.isnan(observed).all(axis=1)), samples)
        observed.fill(0.0)  # momentum remaining in the gas after ideal adsorption
    else:
        if not np.isfinite(observed).all():
            raise ValueError(f"{directory.name} contains nonfinite reflected velocities")
        observed /= a
        metric(metrics, case, "non_outgoing", np.count_nonzero(observed[:, 0]<=0), 0)
        if model == "specular":
            metric(metrics, case, "specular_max_error", np.max(np.abs(observed-kernel.atom)), 0.0)
        elif model == "maxwell":
            atom = np.max(np.abs(observed-kernel.atom), axis=1) < 1e-11
            alpha = kernel.diffuse_fraction
            metric(metrics, case, "maxwell_diffuse_fraction", 1-atom.mean(), alpha,
                   math.sqrt(alpha*(1-alpha)/samples))
            distribution_metrics(metrics, case, observed[~atom], diffuse(), reference)
        else:
            distribution_metrics(metrics, case, observed, kernel, reference)

        if case["angle_deg"] == 0 and case["model"] == "quasi-specular-nocilla":
            azimuth = np.arctan2(observed[:, 2], observed[:, 1])
            for harmonic in (1, 2, 4):
                for component, wave in (("cosine", np.cos), ("sine", np.sin)):
                    mean_metric(metrics, case, f"azimuth_{component}_{harmonic}", wave(harmonic*azimuth), 0.0)

        speed2 = np.einsum("ij,ij->i", observed, observed)
        mean_metric(metrics, case, "outgoing_speed_squared", speed2, kernel.second.sum())
        if kernel.speed2 is not None:
            metric(metrics, case, "fixed_speed_squared_max_error", np.max(np.abs(speed2-kernel.speed2)), 0.0)
            sin_axis = math.sin(theta)**parameters["par"]["nu"]
            axis = np.array([math.sqrt(1-sin_axis**2), sin_axis, 0.0])
            bound = math.cos(math.radians(parameters["par"]["beam_half_angle_deg"]))
            cosine = observed@axis/math.sqrt(kernel.speed2)
            metric(metrics, case, "outside_schamberg_cone", np.count_nonzero(cosine < bound-1e-11), 0)

        if case["angle_deg"] == 45:
            grids = [np.linspace(-2.7, 7, 137), np.linspace(-2.7, 7, 137)]
            if kernel.atom is not None:
                grids = [np.sort(np.r_[x, v-1e-10, v+1e-10]) for x, v in zip(grids, kernel.atom)]
            curves.extend(save_curves(case, observed, kernel, grids))
        if model in ("diffuse", "schamberg"):
            mu = observed[:, 0]/np.sqrt(speed2)
            grid = np.linspace(0., 1., 101)
            if model == "diffuse":
                expected = grid**2
                for q in QUANTILES:
                    mean_metric(metrics, case, f"diffuse_outgoing_cosine_cdf_{q:g}", mu<=math.sqrt(q), q)
            else:
                expected = [kernel.cdf[0](u*math.sqrt(kernel.speed2)) for u in grid]
            measured = np.searchsorted(np.sort(mu), grid, side="right")/samples
            curves.extend((case["model"], case["angle_deg"], "angle", "normal", x, f, ref)
                          for x, f, ref in zip(grid, measured, expected))

    measured = np.array(summary["wall_stress_pa"])
    scale = flux*mass*a
    # AMPS sums Cartesian impulses and rotates the sum into the plate frame.
    mean_absolute_impulse = np.abs((incoming-observed)@FRAME).mean(axis=0)
    stress_error_bound = sum_error_bound*(np.abs(FRAME)@mean_absolute_impulse)
    for dimension, coordinate in enumerate(COMPONENTS):
        v = observed[:, dimension]
        mean_metric(metrics, case, f"mean_{coordinate}", v, kernel.mean[dimension])
        mean_metric(metrics, case, f"second_moment_{coordinate}", v*v, kernel.second[dimension])
        se = v.std(ddof=1)/math.sqrt(samples)
        metric(metrics, case, f"wall_stress_{coordinate}_normalized", measured[dimension]/scale,
               incoming[dimension]-kernel.mean[dimension], se, roundoff=stress_error_bound[dimension])
        metric(metrics, case, f"wall_force_accounting_{coordinate}", measured[dimension]/scale,
               incoming[dimension]-v.mean(), roundoff=stress_error_bound[dimension])
    force = {"model": case["model"], "angle_deg": case["angle_deg"],
             "pressure_pa": -measured[0], "shear_pa": measured[1],
             "transverse_stress_pa": measured[2],
             "pressure_ref_pa": scale*(kernel.mean[0]-incoming[0]),
             "shear_ref_pa": scale*(incoming[1]-kernel.mean[1]),
             "transverse_ref_pa": -scale*kernel.mean[2],
             "pressure_se_pa": scale*observed[:, 0].std(ddof=1)/math.sqrt(samples),
             "shear_se_pa": scale*observed[:, 1].std(ddof=1)/math.sqrt(samples)}
    if reference is not None:
        if (samples, case["seed"]) != (int(reference["samples"]), int(reference["seed"])):
            raise ValueError(f"{directory.name} sample count or seed differs from the reference")
        for row in metrics.copy():
            name = row["check"]
            if name.startswith(("mean_", "second_moment_")) or name == "maxwell_diffuse_fraction":
                metric(metrics, case, "reference_"+name, row["sampled"], float(reference[name]),
                       row["standard_error"])
        # Compare dimensional frozen stresses using the same normalized error
        # budget as the live-theory force checks (pressure is positive inward).
        for i, key in enumerate(("pressure_pa", "shear_pa", "transverse_stress_pa")):
            metric(metrics, case, "reference_"+key[:-3]+"_normalized", force[key]/scale, float(reference[key])/scale,
                   observed[:, i].std(ddof=1)/math.sqrt(samples), roundoff=stress_error_bound[i])
    return metrics, curves, force


def save_figure(fig, output, name):
    for extension in ("png", "eps"):
        fig.savefig(output / f"{name}.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def velocity_figure(output, curves):
    fig, panels = plt.subplots(3, 3, figsize=(11.0, 7.7), sharex=True, sharey=True)
    for ax, name, title in zip(panels.flat, MODELS, LABELS):
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        for coordinate, color, symbol, offset in (("normal", "#007577", "o", 2),
                                                   ("tangential", "#ba4b18", "s", 6)):
            rows = np.array([row[4:] for row in curves if row[:4] == (name, 45, "velocity", coordinate)])
            if not len(rows):
                continue
            ax.plot(rows[:, 0], rows[:, 2], c=color, lw=1.4, label=f"{coordinate.capitalize()} theory")
            indices = np.arange(offset, len(rows), 8)
            ax.plot(rows[indices, 0], rows[indices, 1], marker=symbol, linestyle="none", markeredgewidth=0.65,
                    ms=3.0, markerfacecolor="white", markeredgecolor=color, label=f"{coordinate.capitalize()} AMPS")
        if name == "adsorption":
            ax.text(0.5, 0.51, "All incident particles absorbed", transform=ax.transAxes,
                    ha="center", va="center", color="#40444d", fontsize=9)
        if name == "specular":
            ax.text(0.04, 0.73, "Normal and tangential\ncurves coincide", transform=ax.transAxes,
                    va="center", color="#40444d", fontsize=8.5)
        ax.set(xlim=(-2.7, 7), ylim=(-0.035, 1.035))
        ax.grid(axis="y", color="#e3e6e9", lw=0.65)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.text(0.032, 0.53, "Cumulative probability", rotation=90, va="center", fontsize=12)
    fig.text(0.52, 0.075, r"Outgoing velocity component / $\sqrt{2k_{\mathrm{B}}T_w/m}$",
             ha="center", fontsize=12)
    fig.legend(*panels[0, 2].get_legend_handles_labels(), ncol=4, loc="lower center",
               bbox_to_anchor=(0.5, 0.006), frameon=False)
    fig.subplots_adjust(left=0.094, bottom=0.145, right=0.985, top=0.86, wspace=0.15, hspace=0.32)
    fig.text(0.093, 0.965, "Velocity distributions after a single wall impact", fontsize=17, fontweight="bold")
    fig.text(0.093, 0.925, "H₂O beam · 3 km/s · 45° incidence · 300 K wall", fontsize=10.5, color="#454d57")
    save_figure(fig, output, "outgoing_velocity_cdf")


def force_figure(output, forces):
    rows = {model: [row for row in forces if row["model"] == model] for model in MODELS}
    fig, panels = plt.subplots(1, 2, figsize=(10.2, 4.6))
    for ax, key, title in zip(panels, ("pressure", "shear"), ("Normal pressure", "Tangential shear")):
        for model, label, color in zip(MODELS, LABELS, PALETTE):
            values = rows[model]
            x = [r["angle_deg"] for r in values]
            ax.plot(x, [r[f"{key}_ref_pa"] for r in values], lw=1.2, c=color, label=label)
            ax.errorbar(x, [r[f"{key}_pa"] for r in values], yerr=[1.96*r[f"{key}_se_pa"] for r in values],
                        ls="none", fmt="o", ms=3.25, color=color, mfc="white", capsize=2.5, elinewidth=0.6)
        ax.set(xticks=ANGLES, xlabel="Incidence from the inward normal (°)", ylabel=f"{title} (Pa)")
        # Diffuse re-emission has zero mean tangential velocity, so its theoretical shear equals that of
        # adsorption and the diffuse line hides the adsorption line. Say so only when the values coincide.
        if np.allclose([r[f"{key}_ref_pa"] for r in rows["adsorption"]],
                       [r[f"{key}_ref_pa"] for r in rows["diffuse"]], rtol=1e-12, atol=1e-9):
            ax.text(0.03, 0.97, "Adsorption and diffuse\ntheory lines coincide", transform=ax.transAxes,
                    va="top", color="#40444d", fontsize=8.5)
        ax.grid(axis="y", color="#e3e6e9", lw=0.65)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.legend(*panels[0].get_legend_handles_labels(), ncol=5, loc="lower center", frameon=False,
               bbox_to_anchor=(0.5, 0.005), fontsize=8.7)
    fig.subplots_adjust(left=0.085, right=0.98, top=0.78, bottom=0.23, wspace=0.28)
    fig.text(0.085, 0.94, "Momentum transfer to a flat plate", fontsize=17, fontweight="bold")
    fig.text(0.085, 0.875, "Lines connect theoretical values at the three test angles. Circles show AMPS with 95% intervals.",
             fontsize=9.2, color="#454d57")
    save_figure(fig, output, "wall_pressure_and_shear")


def angle_figure(output, curves):
    fig, panels = plt.subplots(1, 2, figsize=(9.5, 4.2), sharex=True, sharey=True)
    for ax, model, title in zip(panels, ("diffuse", "quasi-specular-schamberg"), ("Diffuse", "Schamberg")):
        ax.set_title(title, loc="left", fontweight="bold")
        for angle, color, marker, offset in zip(ANGLES, ("#005d79", "#b14500", "#7137a2"),
                                                ("o", "s", "^"), (3, 7, 11)):
            rows = np.array([row[4:] for row in curves if row[:4] == (model, angle, "angle", "normal")])
            if model == "diffuse":
                if angle == ANGLES[0]:
                    ax.plot(rows[:, 0], rows[:, 2], c="#40444d", lw=1.4)
            else:
                ax.plot(rows[:, 0], rows[:, 2], c=color, lw=1.4)
            ax.plot(rows[offset::15, 0], rows[offset::15, 1], marker, c=color, mfc="white", ms=4,
                    label=f"{angle}° incidence")
        ax.set(xlabel=r"Cosine of outgoing angle to wall normal", xlim=(0, 1), ylim=(0, 1))
        ax.grid(color="#e3e6e9", lw=0.65)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    panels[0].set_ylabel("Cumulative probability")
    fig.legend(*panels[1].get_legend_handles_labels(), loc="lower center", frameon=False, ncol=3,
               bbox_to_anchor=(0.5, 0.01), fontsize=9)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.76, bottom=0.19, wspace=0.15)
    fig.text(0.09, 0.94, "Angular distributions in the outgoing hemisphere", fontsize=16, fontweight="bold")
    fig.text(0.09, 0.88, "Lines show theory. Symbols show AMPS samples at each incidence angle.",
             fontsize=10, color="#454d57")
    save_figure(fig, output, "outgoing_angular_cdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("--ranks", type=int, help="require this measured MPI size and global impact count")
    parser.add_argument("--reference", type=Path, help="frozen analytical solutions for the nightly cases")
    args = parser.parse_args()
    input_path = args.runs / INPUT_NAME
    references = {}
    if args.reference:
        cases = read_cases(input_path)
        with args.reference.open(newline="") as stream:
            for row in csv.DictReader(stream):
                name = row["case"]
                if name in references:
                    parser.error(f"duplicate reference for {name}")
                references[name] = row
        if set(references) != {case["name"] for case in cases}:
            parser.error("reference case list differs from the 27 runtime input cases")
    else:
        cases = json.loads((args.runs / "cases.json").read_text())
        if not input_path.exists():  # Paper campaigns made with the sphere model inputs.
            input_path = args.runs / "sphere-drag-coefficient.in"
    unsuccessful_runs = []
    for case in cases:
        name = Path(case["directory"]).name
        status = args.runs / name / "run.status"
        if not status.is_file() or status.read_text().strip() != "0":
            unsuccessful_runs.append(name)
    if unsuccessful_runs:
        parser.error("successful MPI exit missing for " + ", ".join(unsuccessful_runs))
    metrics, curves, forces = [], [], []
    for case in cases:
        m, c, f = analyze_case(args.runs, case, input_path, references.get(case.get("name")), args.ranks)
        metrics.extend(m)
        curves.extend(c)
        forces.append(f)
    for path, rows in (("checks.csv", metrics), ("force_comparison.csv", forces)):
        with (args.runs / path).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    with (args.runs / "curve_data.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case", "incidence_deg", "distribution", "component", "x", "AMPS_CDF", "theory_CDF"))
        writer.writerows(curves)
    failed = [row for row in metrics if not row["pass"]]
    worst = sorted((row for row in metrics if row["standardized_error"] is not None),
                   key=lambda row: abs(row["standardized_error"]), reverse=True)[:5]
    failed_cases = {(row["model"], row["angle_deg"]) for row in failed}
    summary = {"cases": len(forces), "cases_passed": len(forces)-len(failed_cases), "checks": len(metrics),
               "failed": failed, "largest_absolute_z_scores": worst,
               "analysis_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                   for p in (Path(__file__), TEST_DIR / "plate_scattering_theory.py",
                                             TEST_DIR / "plate_scattering_reference.py")},
               "versions": {"python": sys.version.split()[0], "numpy": np.__version__,
                            "scipy": scipy.__version__, "matplotlib": matplotlib.__version__}}
    if args.ranks is not None:
        summary["mpi_ranks_per_case"] = args.ranks
    if args.reference:
        summary["reference_sha256"] = hashlib.sha256(args.reference.read_bytes()).hexdigest()
    (args.runs / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    plots = args.runs / "figures"
    plots.mkdir(exist_ok=True)
    velocity_figure(plots, curves)
    force_figure(plots, forces)
    angle_figure(plots, curves)
    print(f"{len(forces)} cases, {len(metrics)} checks, {len(failed)} failed")
    for row in failed:
        print("FAIL", row)
    return bool(failed)


if __name__ == "__main__":
    raise SystemExit(main())
