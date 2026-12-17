#!/usr/bin/env python3
"""Prepare and verify the GOCE control laws on the existing rotated plate fixture.

Prepare into a fresh directory. Copy or link the generated .input files into the
isolated AMPS build's input/test directory and configure one species per build.
Use -amps-test=on -openmp=off and set -model-data-path to srcOrbiter/test/flat-plate.
For each case, invoke amps from its own directory with mpiexec -n 4, the .in deck
for that species, and -case MODEL-ANGLE. Write the actual launcher exit code to
run.status in each case directory. Store each species under the output root as
O_NRLMSIS or N2_NRLMSIS. The check subcommand reads those directories.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from plot_plate_scattering import FRAME, analyze_case, metric  # noqa: E402
from plate_scattering_reference import ANGLES, KB  # noqa: E402
from sphere_drag_check import case_parameters, resolve_case  # noqa: E402

# This beam is a controlled numerical experiment. It uses the same thermal wall
# and scattering parameters as the GOCE sensitivity comparison. The speed of
# 7.84 km/s lies inside the two-orbit deck's bulk-speed range.
SPEED_M_S = 7840
DENSITY_M3 = 1.5e21  # Kept from the original plate experiment. It scales all forces linearly.
WALL_K = 400
RANKS = 4
MODELS = {
    "dria": {"energy_accommodation": 0.82},
    "diffuse": {},
    "maxwell": {"accommodation": 0.76},
    "cll": {"normal_energy_accommodation": 0.76,
            "tangential_momentum_accommodation": 1-math.sqrt(0.24)},
}
# Match the exact NRLMSIS definitions in input/species.input. Division by the
# Avogadro constant converts molar mass to mass per particle. Check compiled mass
# separately so a wrong build cannot pass by using its own reported value.
SPECIES = {"O_NRLMSIS": 15.9994/(1000*6.02214076e23),
           "N2_NRLMSIS": 28.0134/(1000*6.02214076e23)}
REPO = Path(__file__).resolve().parents[2]


def name_for(symbol):
    """Use the same file stem for AMPS configuration input and runtime input."""
    return "goce-plate-" + symbol.split("_")[0].lower()


def all_cases(symbol, samples, models=MODELS, first_seed=121_000):
    """Allocate distinct seed ranges to all species, models, angles and ranks."""
    # A separate experiment may give several settings of the same runtime law
    # distinct case labels. Keep the original M1 labels and seed ranges by default.
    start = first_seed + tuple(SPECIES).index(symbol)*10_000
    for i, model in enumerate(models):
        for angle in ANGLES:
            name = f"{model}-{angle:02}"
            yield dict(name=name, directory=name, model=model, angle_deg=angle,
                       samples=samples, seed=start+1000*i+10*angle)


def prepare(root, samples, models=MODELS, first_seed=121_000, runtime_law=None):
    """Create two compile inputs and two complete runtime decks from one template."""
    root.mkdir(parents=True, exist_ok=False)
    template = (REPO / "input/test/flat-plate-scattering.input").read_text()
    if template.count("SpeciesList=H2O\n") != 1:
        raise ValueError("The compile template no longer defines exactly one H2O SpeciesList")
    for symbol in SPECIES:
        stem = name_for(symbol)
        config = template.replace("SpeciesList=H2O\n", f"SpeciesList={symbol}\n")
        # A new comment identifies the sole compile-time variation from the H2O benchmark.
        (root / f"{stem}.input").write_text(f"! GOCE beam verification using {symbol}.\n"+config)
        lines = [
            "! Monoenergetic beam test of GOCE wall controls with the production mover.",
            "! Upstream temperature is a parser input. The test injects one speed,",
            "! with a fixed aperture and no thermal spread at the inlet.",
            "#begin application: orbiter", "  schema = 1",
            "  #begin upstream", f"    velocity_m_s = -{SPEED_M_S}, 0, 0",
            "    temperature_k = 293", f"    #begin species: {symbol}",
            f"      number_density_m-3 = {DENSITY_M3!r}", "    #end species",
            "  #end upstream",
            "  #begin time_step", "    characteristic_speed_m_s = 11000", "  #end time_step",
            "  #begin run", "    iterations = 100", f"    wall_samples = {samples}", "  #end run",
            "  #begin physics: gas_surface_interaction", f"    wall_temperature_k = {WALL_K}",
            "  #end physics",
        ]
        for case in all_cases(symbol, samples, models, first_seed):
            model = case["model"]
            # P1 uses one law with different eccentricities. Its case name is
            # an experiment label, whereas 'model' must name an AMPS kernel.
            law = runtime_law or model
            lines += ["", f"  #begin case: {case['name']}", "    #begin run",
                      f"      wall_angle_deg = {case['angle_deg']}",
                      f"      wall_seed = {case['seed']}", "    #end run",
                      "    #begin physics: gas_surface_interaction", f"      model = {law}"]
            if models[model]:
                lines += [f"      #begin species: {symbol}"]
                lines += [f"        {key} = {value!r}" for key, value in models[model].items()]
                lines += ["      #end species"]
            lines += ["    #end physics", "  #end case"]
        (root / f"{stem}.in").write_text("\n".join(lines+["#end application", ""]))


def check_components(directory, case, symbol, metrics):
    """Check the production component record against raw single-hit velocities.

    Independent analytical distribution, stress and energy checks from analyze_case
    run before this accounting check. Here the measured impact list provides an
    independent way to reconstruct each reported sum. In the plate's own frame,
    the first coordinate is entirely normal and the other two are entirely shear.
    """
    summary = json.loads((directory / "wall-summary.json").read_text())
    path = directory / "PT/plots/force-components.jsonl"
    records = [json.loads(line) for line in path.read_text().splitlines()]
    if len(records) != 1:
        raise ValueError(f"Expected one plate force-component sample in {path}")
    record = records[0]
    if (record["schema"], record["output_number"], record["sample_length_iterations"]) != (
            "amps-orbiter-force-components/1", 0, 1):
        raise ValueError(f"Unexpected plate force-component sample in {path}")
    [species] = record["species"]
    if species["name"] != symbol or record["total"] != {k: v for k, v in species.items() if k != "name"}:
        raise ValueError(f"Invalid single-species total or symbol in {path}")
    incoming = np.array(summary["incoming_m_s"])
    events = np.fromfile(directory / "wall-events.f64", dtype="<f8").reshape(-1, 3)
    scale = SPECIES[symbol]*summary["impact_flux_m-2_s-1"]*summary["aperture_m2"]
    speed = np.linalg.norm(incoming)
    power_scale = scale*speed**2/2
    impulse = (incoming-events)/speed
    force_scale = scale*speed
    # Compute the projected velocities by selecting components in the analytically
    # defined plate frame, then rotate once to the mesh axes. This avoids the
    # production projection arithmetic and uses the raw beam events.
    normal = impulse[:, :1]*FRAME[0]
    tangential = impulse[:, 1:]@FRAME[1:]
    energy = np.einsum("ij,ij->i", events, events)/speed**2-1
    nu = len(events)*np.finfo(float).eps/2
    gamma_n = nu/(1-nu)
    for key, values in (("normal", normal), ("tangential", tangential)):
        measured = np.array(species[f"{key}_force_N"])/force_scale
        measured_abs = np.array(species[f"abs_{key}_force_N"])/force_scale
        mean = values.mean(axis=0)
        abs_mean = np.abs(values).mean(axis=0)
        for axis in range(3):
            # Both the solver and the raw-event audit sum many terms. The
            # factor of two includes their two independent accumulation bounds.
            error = 2*gamma_n*abs_mean[axis]
            metric(metrics, case, f"{key}_{axis}_accounting", measured[axis], mean[axis], roundoff=error)
            metric(metrics, case, f"{key}_{axis}_absolute_accounting", measured_abs[axis], abs_mean[axis],
                   roundoff=error)
    measured_power = species["gas_translational_power_W"]
    metric(metrics, case, "normalized_power_accounting", measured_power/power_scale, energy.mean(),
           roundoff=2*gamma_n*np.abs(energy).mean())
    metric(metrics, case, "normalized_wall_plus_gas_power",
           (species["wall_translational_power_W"]+measured_power)/power_scale, 0)


def verify(decks, results, output):
    """Apply the original plate criterion and emit every result, including failures."""
    rows = []
    for symbol, expected_mass in SPECIES.items():
        path = decks / f"{name_for(symbol)}.in"
        # Read only the sample size from the resolved template. The other settings
        # are checked against the matrix defined above, independently of the run.
        run = resolve_case(path, "dria-00").find("run")
        for case in all_cases(symbol, int(run.keys["wall_samples"])):
            parameters = case_parameters(path, case["name"], symbol)
            if (parameters["model"] != case["model"] or parameters["par"] != MODELS[case["model"]]
                    or parameters["wall_temperature"] != WALL_K
                    or parameters["density"] != DENSITY_M3
                    or parameters["velocity"].tolist() != [-SPEED_M_S, 0, 0]):
                raise ValueError(f"{path} violates the prescribed GOCE beam settings for {case['name']}")
            directory = results / symbol / case["name"]
            # An MPI failure after writing the outputs can leave a complete-looking
            # sample behind. The launcher must have completed successfully as well.
            if (directory / "run.status").read_text().strip() != "0":
                raise ValueError(f"{directory} did not complete its MPI run successfully")
            summary = json.loads((directory / "wall-summary.json").read_text())
            if (not math.isclose(summary["mass_kg"], expected_mass, rel_tol=2e-15)
                    or summary["boltzmann_j_k"] != KB):
                raise ValueError(f"{directory} reports mismatched compiled mass or Boltzmann constant")
            checks, _, _ = analyze_case(results / symbol, case, path, required_ranks=RANKS, species=symbol)
            check_components(directory, case, symbol, checks)
            rows.extend(dict(row, species=symbol) for row in checks)
    with output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    count = sum(row["pass"] for row in rows)
    print(f"{count}/{len(rows)} checks passed across {len(SPECIES)*len(MODELS)*len(ANGLES)} cases")
    return count == len(rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    subcommands = cli.add_subparsers(dest="command", required=True)
    prepare_cli = subcommands.add_parser("prepare")
    prepare_cli.add_argument("decks", type=Path)
    prepare_cli.add_argument("--samples", type=int, default=1_000_000)
    check_cli = subcommands.add_parser("check")
    check_cli.add_argument("decks", type=Path)
    check_cli.add_argument("results", type=Path)
    check_cli.add_argument("csv", type=Path)
    args = cli.parse_args()
    if args.command == "prepare":
        if args.samples < 2:
            cli.error("the beam check requires at least two impacts to estimate the standard error")
        prepare(args.decks, args.samples)
    else:
        raise SystemExit(0 if verify(args.decks, args.results, args.csv) else 1)
