#!/usr/bin/env python3
"""Audit linked AMPS beam samples and plot their published laboratory context.

A numerical PASS concerns execution, statistics of the declared sampler
and conservation. Plot residuals and physical limitations are independent
of that decision. The digitized curves are fit context, never hold-outs.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "test"))
import experimental_beams as runs
from goce_plate_controls import check_components, SPECIES
from plot_plate_scattering import metric, mean_metric
from audit_dcll import analytic, load_beam
from compare_dcll_beam import PANELS, shape_error
from compare_raw3d_fig14 import read_fits, read_reference, standard_error
from verify_dcll_energy import physical_gates

DATA = Path("/data/vtenishe/goce/processed/gas-surface-interaction")
SYMBOL = "O_NRLMSIS"
MASS = SPECIES[SYMBOL]
KB = 1.380649e-23
VARIANT = "folded_independent_phases"
# Historical fully escaped normal samples (4,096 atoms each) reported in
# GOCE_RAW3D_FIGURE14.md. These use the same chain with separate draws,
# so this is a linkage check only. The dimensionless energy ratios at
# identical incident energy and wall temperature are mass-independent.
REPLAY = {"FEP": (0.8059538872449511, 0.0019281615566570146),
          "Alodine": (0.8434324042777376, 0.0019102569052343893)}
PINNED = {
    "coefficients/3d-raw-jorge.csv": "1c39382dad3d25eadd8e3b5e4370411975db62df410feaa69fdf7725b8379eae",
    "coefficients/dcll-table-3.csv": "ca3959b120fa165f592d8292a48463673d530f46de00b0cb1f765addf45cd3bd",
    "benchmarks/oxygen-beam-xu-jorge/jorge-figure-14.csv": "20f19e6abc4dfe6bfb8cdc5927a31c66adf33f941ec9f991005406316abed9e1",
    "benchmarks/dcll-appar-figure8/figure8-readback.csv": "e521227c4a4b43febf3ca6d5367bd6bf611b85ef588cdc4a2e93964417e82c95",
    "benchmarks/dcll-appar-figure8/energy-tail-check.json": "d4ab9828f0e1028d50967b459ddc866354224ab8b3384d170586ea64aef766e7",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def expected(case, fits, beam):
    """Independently reconstruct the ledger from the two published fits."""
    if case == "dcll-silica":
        keys = dict(beam_energy_ev=beam.energy_ev, beam_incidence_deg=beam.incidence_deg,
                    normal_energy_accommodation=beam.alpha_n, tangential_energy_accommodation=beam.alpha_t)
        for prefix, factors in (("d", beam.diffuse), ("s", beam.impulsive)):
            keys.update({prefix+"_"+name: x for name, x in zip(("normal", "in_plane", "out_of_plane"), factors)})
        return "dcll_beam_experimental", keys, beam.energy_ev*1.602176634e-19, beam.temperature_k
    # The one-collision, lossless control exercises both square-well steps.
    a, b, alpha, depth = ((0, 1, 0, 45) if case == "raw-smooth" else
                          fits["FEP" if case == "raw-fep" else "Alodine"])
    keys = dict(mean_slope=a, anisotropy=b, normal_energy_accommodation=alpha,
                well_depth_kj_mol=depth, principal_x=-0.6, principal_y=0.64, principal_z=0.48,
                max_collisions=1 if case == "raw-smooth" else 134217728)
    return "raw3d_experimental", keys, 451900/6.02214076e23, 373.15


def read_case(directory, row, fits, beam, checks):
    """Check native input echoes, counts, impulse and wall/gas energy signs."""
    label, case, angle, seed, count = row
    model, keys, energy, tw = expected(case, fits, beam)
    receipt = json.loads((directory / "run.json").read_text())
    require(receipt["exit_status"] == 0 and receipt["samples"] == count and receipt["seed"] == seed,
            f"{label} failed or differs from plan")
    for name in ("wall-events.f64", "wall-summary.json", "wall-parameters.txt", "PT/plots/force-components.jsonl"):
        require(runs.sha(directory / name) == receipt["sha256"][name], f"{label} changed {name}")
    title, *lines = (directory / "wall-parameters.txt").read_text().splitlines()
    params = {k: float(v) for k, v in (line.split("=") for line in lines)}
    require(title.startswith(f"species {SYMBOL}: model {model} ") and len(lines) == len(keys)
            and params == {f"species.{SYMBOL}.{k}": v for k, v in keys.items()}, f"{label} parameter mismatch")
    s = json.loads((directory / "wall-summary.json").read_text())
    require((s["samples"], s["angle_deg"], s["seed"], s["mpi_ranks"], s["absorbed"],
             s["mass_kg"], s["wall_temperature_k"], s["boltzmann_j_k"], s["aperture_m2"]) ==
            (count, angle, seed, runs.RANKS, 0, MASS, tw, KB, 1), f"{label} incorrect beam state")
    require(len(s["samples_by_rank"]) == runs.RANKS and sum(s["samples_by_rank"]) == count
            and min(s["samples_by_rank"]) >= 0 and 0 <= s["max_hit_plane_error_m"] < 1e-10,
            f"{label} impact accounting problem")
    rays = np.fromfile(directory / "wall-events.f64", dtype="=f8").reshape(count, 3)
    require(np.isfinite(rays).all() and np.all(rays[:, 0] > 0), f"{label} missing or nonoutgoing atom")
    v = np.array(s["incoming_m_s"])
    speed = math.sqrt(2*energy/MASS)
    theta = math.radians(angle)
    target = speed*np.array([-math.cos(theta), math.sin(theta), 0.0])
    require(np.allclose(v, target, rtol=0, atol=1e-9), f"{label} wrong incident velocity")
    # Density is one atom per m^3. Verify the flux independently of the
    # reported particle weight, then recover the full signed plate stress.
    meta = dict(model=label, angle_deg=angle)
    for k in ("impact_flux_m-2_s-1", "measured_impact_flux_m-2_s-1"):
        metric(checks, meta, k, s[k]/(-target[0]), 1.0, roundoff=count*np.finfo(float).eps)
    measured = np.array(s["wall_stress_pa"])/(-target[0]*MASS*speed)
    impulse = (v-rays)/speed
    for j, direction in enumerate(("normal", "parallel", "transverse")):
        metric(checks, meta, "stress_"+direction, measured[j], impulse[:, j].mean(),
               roundoff=count*np.finfo(float).eps*np.abs(impulse[:, j]).mean())
    check_components(directory, meta, SYMBOL, checks)
    # This is translational accommodation per Eq. 15, using every exit,
    # including the part of the DCLL distribution outside the plot.
    ratio = np.einsum("ij,ij->i", rays, rays)/speed**2
    alpha = (1-ratio)/(1-2*KB*tw/energy)
    summary = dict(case=label, incidence_deg=angle, samples=count, seed=seed,
                   energy_accommodation=float(alpha.mean()), mc_se=float(standard_error(alpha)),
                   mean_Eout_over_Ein=float(ratio.mean()), fraction_Eout_above_Ein=None if case == "raw-smooth" else float((ratio > 1).mean()),
                   normal_stress_Pa=s["wall_stress_pa"][0], parallel_stress_Pa=s["wall_stress_pa"][1],
                   transverse_stress_Pa=s["wall_stress_pa"][2])
    if case == "raw-smooth":
        # An equality test on the full vector is more stringent than a mean.
        metric(checks, meta, "max_specular_error_over_speed",
               np.max(np.abs(rays-target*[-1, 1, 1]))/speed, 0.0)
    elif case.startswith("raw-") and angle == 0:
        old, se = REPLAY["FEP" if case == "raw-fep" else "Alodine"]
        metric(checks, meta, "natural_escape_replay", summary["energy_accommodation"], old,
               math.hypot(se, summary["mc_se"]))
    if case == "dcll-silica":
        # Both mass conventions cancel in v/c_mp at the same incident
        # energy. Use the compiled oxygen mass for dimensional velocities.
        scaled = rays/math.sqrt(2*KB*tw/MASS)
        theory = analytic(beam, v/math.sqrt(2*KB*tw/MASS), True, False)
        for j, coord in enumerate(("normal", "in_plane", "transverse")):
            for order, name in enumerate(("mean_", "square_"), start=1):
                mean_metric(checks, meta, name+coord, scaled[:, j]**order, theory[name+coord])
    return summary, rays, ratio


def write_table(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save(fig, output, stem):
    for ext in ("png", "pdf", "eps"):
        fig.savefig(output / f"{stem}.{ext}", dpi=350, bbox_inches="tight")
    plt.close(fig)


def plot_raw(summaries, reference, output):
    """Use the published model markers and the beam-derived estimates separately."""
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.3), sharex=True, gridspec_kw={"height_ratios": (2.1, 1)})
    table = []
    for col, name in enumerate(("FEP", "Alodine")):
        rows = [r for r in summaries if r["case"].startswith("raw-"+name.lower()+"-")]
        angles = np.array([r["incidence_deg"] for r in rows])
        alpha = np.array([r["energy_accommodation"] for r in rows])
        se = np.array([r["mc_se"] for r in rows])
        ax, residual = axes[:, col]
        def curve(series, key):
            return np.array([float(reference[name, a, series, "energy_accommodation"][key]) for a in angles])
        fitted = curve("3D-RAW", "y")
        readback = curve("3D-RAW", "y_readback_bound")
        derived = curve("beam_derived_estimate", "y")
        for i, r in enumerate(rows):
            table.append(dict(r, jorge_model=fitted[i], model_readback_bound=readback[i],
                              beam_derived=derived[i], amps_minus_model=alpha[i]-fitted[i]))
        ax.errorbar(angles, alpha, yerr=se, color="#006b73", marker="o", capsize=3,
                    label="AMPS, ±1 MC SE")
        ax.plot(angles, fitted, "D--", color="#ba461e", ms=5, label="Jorge et al. model")
        ax.plot(angles, derived, "s", mfc="white", mec="#232644", label="Beam-derived estimate")
        ax.set_title(name if col == 0 else "Alodine-coated aluminum", loc="left", weight="bold")
        residual.axhline(0, lw=0.8, color="#59646e")
        residual.errorbar(angles, alpha-fitted, yerr=se, color="#006b73", marker="o", capsize=3)
        residual.set(xticks=angles, xlabel="Incidence from normal (deg)")
    axes[0, 0].set_ylabel("Energy accommodation")
    axes[1, 0].set_ylabel("AMPS − published model")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.94))
    fig.suptitle("3D-RAW  /  Atomic oxygen at 451.9 kJ/mol, 373.15 K wall", weight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    write_table(output / "raw3d-comparison.csv", table)
    save(fig, output, "raw3d-accommodation")


def plot_dcll(rays, ratio, path, output):
    """Compare shapes on the published axes without inferring lost tail mass."""
    with path.open(newline="") as stream:
        source = list(csv.DictReader(stream))
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 6.6), sharey=True)
    histograms, metrics = [], {}
    for ax, panel, values in zip(axes.flat, PANELS, [*(rays.T/1000), ratio]):
        lo, hi, n = panel.bin_range
        counts, edges = np.histogram(values, np.linspace(lo, hi, n+1))
        centers = (edges[:-1]+edges[1:])/2
        # Use the full incident count even when the display has finite
        # support. Only the shape overlay is divided by the maximum.
        density = counts / (len(values)*np.diff(edges))
        shape = density/density.max()
        for i in range(n):
            histograms.append(dict(component=panel.key, left=edges[i], right=edges[i+1],
                                   count=counts[i], density=density[i], peak_scaled=shape[i]))

        def read(series):
            return np.array([[float(r[key]) for key in ("x_km_s_or_energy_ratio", "peak_scaled_density",
                             "x_raster_half_width", "y_raster_half_width")] for r in source
                             if r["series"] == series and r["component"] == panel.key]).T
        x, y, dx, dy = read("published_DCLL")
        md = read("published_MD_readable_subset")
        # Preserve the tip exclusion and raster uncertainty of the original
        # extraction. Correlated columns are descriptive shape evidence.
        mask = (x >= x[0]+3*dx[0]) & (x <= x[-1]-3*dx[0])
        metrics[panel.key] = dict(shape_error(x[mask], y[mask], dx[mask], dy[mask], centers, shape),
                                  samples_outside_histogram=int(len(values)-counts.sum()))
        ax.fill_between(x, y-dy, y+dy, color="#f5dfcc", lw=0)
        ax.plot(x, y, color="#ba461e", lw=1.7, label="Published DCLL")
        ax.plot(centers, shape, color="#006b73", lw=1.5, ls="--", label="AMPS")
        ax.scatter(md[0], md[1], marker="s", s=16, facecolors="none", edgecolors="#232644",
                   lw=0.9, label="Published MD, readable points")
        ax.set(xlabel=panel.xlabel, xlim=panel.figure_range, ylim=(-0.025, 1.06))
        if panel.key == "energy_ratio":
            ax.axvline(1, color="#667984", ls=":", lw=1)
    for ax in axes[:, 0]:
        ax.set_ylabel("Peak-scaled density")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.94))
    fig.suptitle("Diffuse–CLL  /  5 eV atomic oxygen on silica at 60°, 675 K wall", weight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    write_table(output / "dcll-histograms.csv", histograms)
    save(fig, output, "dcll-figure8")
    return metrics


def compare(root, data, output):
    """Rebuild a report from sealed events, without restarting MPI."""
    plan = json.loads((root / "plan.json").read_text())
    require(plan["deck_sha256"] == runs.sha(root/runs.DECK.name) == runs.sha(runs.DECK)
            and plan["geometry_sha256"] == runs.sha(runs.ROOT/"srcOrbiter/test/flat-plate/plate.mail")
            and plan["mpi_ranks"] == runs.RANKS and plan["threads"] == 1
            and plan["matrix"] == [list(row) for row in runs.matrix()], "unexpected beam plan")
    for path, digest in PINNED.items():
        require(runs.sha(data/path) == digest, "changed laboratory source "+path)
    fits = read_fits(data/"coefficients/3d-raw-jorge.csv")
    beam, _ = load_beam(data/"coefficients/dcll-table-3.csv")
    fig14 = read_reference(data/"benchmarks/oxygen-beam-xu-jorge/jorge-figure-14.csv")
    fig8 = data/"benchmarks/dcll-appar-figure8"
    quadrature = json.loads((fig8/"energy-tail-check.json").read_text())
    bounds = quadrature["independent_component_binning"]["total_energy_above_incident"]["fine"][VARIANT]

    checks, summaries = [], []
    for row in runs.matrix():
        summary, rays, ratios = read_case(root/row[0], row, fits, beam, checks)
        summaries.append(summary)
        if row[1] == "dcll-silica":
            silica = rays, ratios
            # Include the half-width of the deterministic integration bound.
            # Binomial SE uses the maximum variance on that interval.
            mid = sum(bounds)/2
            sigma = max(math.sqrt(p*(1-p)/len(rays)) for p in bounds)
            metric(checks, dict(model=row[0], angle_deg=row[2]), "energy_tail",
                   summary["fraction_Eout_above_Ein"], mid, sigma, (bounds[1]-bounds[0])/2)
    output.mkdir(parents=True, exist_ok=False)
    write_table(output / "beam-summary.csv", summaries)
    write_table(output / "numerical-checks.csv", checks)
    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.labelsize": 10, "font.size": 10})
    plot_raw(summaries, fig14, output)
    shapes = plot_dcll(*silica, fig8/"figure8-readback.csv", output)
    passed = sum(r["pass"] for r in checks)
    report = dict(numerical_checks_passed=passed, numerical_checks_total=len(checks),
                  sampled_impacts=sum(r["samples"] for r in summaries), dcll_shapes=shapes,
                  dcll_energy_tail_reference=bounds, dcll_equilibrium_extrapolation=physical_gates(beam)[VARIANT],
                  raw3d_published_fit="Discrepancy unresolved", independent_validation="SKIPPED",
                  executable_sha256=plan["executable_sha256"], plan_sha256=runs.sha(root/"plan.json"),
                  reference_sha256=PINNED)
    (output / "results.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(f"{passed}/{len(checks)} numerical checks passed. See results.json for physical limitations.")
    if passed != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    compare(args.campaign, args.data, args.output)
