#!/usr/bin/env python3
"""Prepare and summarize a controlled GOCE inflow sensitivity pilot."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
FLIGHT_DECK = ROOT / "input/goce-flight/flight-two-orbits-50.in"
RANKS = 6
SEED_BASE = 2014100000
PERTURBATIONS = ("direction", "speed", "mixture", "temperature")
CASES = ("baseline", *PERTURBATIONS, "joint")


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(dria, destination):
    """Select the two extrema of native projected area before testing any effect."""
    manifest = read_json(dria / "run-manifest.json")
    if (manifest["ranks_per_case"], manifest["threads_per_rank"]) != (RANKS, 1):
        raise ValueError("The archived DRIA run must have six ranks and one thread per rank")
    if digest(FLIGHT_DECK) != manifest["flight_input_sha256"]:
        raise ValueError("The archived DRIA input differs from the source deck")
    names = [f"two-orbits-{i:03d}" for i in range(1, 51)]
    recorded = {}
    for name in names:
        run = dria / name / name
        if (run / "run.status").read_text().strip() != "0":
            raise ValueError(f"Incomplete DRIA case {name}")
        path = run / "PT/plots/force.json"
        data = read_json(path)
        if (data["runtime_input"]["case"] != name
                or set(data["gas_surface_interaction"]["model"].values()) != {"dria"}
                or data["mpi_processes"] != RANKS
                or data["sample_length_iterations"] != 1000
                or not math.isfinite(data["projected_area_m2"])
                or data["projected_area_m2"] <= 0):
            raise ValueError(f"Invalid DRIA record {name}")
        recorded[name] = (path, data)
    low = min(names, key=lambda name: recorded[name][1]["projected_area_m2"])
    high = max(names, key=lambda name: recorded[name][1]["projected_area_m2"])
    path_a, ref_a = recorded[low]
    path_b, ref_b = recorded[high]
    a, b = ref_a["inflow"], ref_b["inflow"]
    ca = read_json(dria / low / "conditions.json")
    rho = a["mass_density_kg_m-3"]
    mix_scale = rho / b["mass_density_kg_m-3"]
    mixture_a = {row["name"]: row["number_density_m-3"] for row in a["species"]}
    mixture_b = {row["name"]: row["number_density_m-3"] * mix_scale for row in b["species"]}
    if mixture_a.keys() != mixture_b.keys():
        raise ValueError("Archived composition species differ")

    original = FLIGHT_DECK.read_text()
    head, _ = original.split("  ! 2013-", 1)
    original_cases = dict(re.findall(r"^  #begin case: (\S+)\n(.*?)^  #end case$", original, re.M | re.S))
    if set(original_cases) != set(names):
        raise ValueError("Unexpected DRIA case grid")
    time_step, = re.findall(r"characteristic_speed_m_s = (\S+)", original_cases[low])
    used = {ref["random_seed"]["run_seed"] + rank
            for _, ref in recorded.values() for rank in range(RANKS)}
    # The pilot always uses the same characteristic speed and sampling schedule.
    # The reference B mixture is scaled as a whole to preserve its mass fractions
    # and keep total injected mass density fixed in every counterfactual.
    entries, decks = [], []
    destination.mkdir()
    for index, name in enumerate(CASES):
        speed = b["speed_m_s"] if name in ("speed", "joint") else a["speed_m_s"]
        direction_source = b if name in ("direction", "joint") else a
        direction = [v / direction_source["speed_m_s"] for v in direction_source["velocity_m_s"]]
        velocity = [speed * u for u in direction]
        temperature = b["temperature_k"] if name in ("temperature", "joint") else a["temperature_k"]
        mixture = mixture_b if name in ("mixture", "joint") else mixture_a
        seed = SEED_BASE + RANKS * index
        ranks = set(range(seed, seed + RANKS))
        if ranks & used:
            raise ValueError("Pilot seeds overlap archived DRIA rank seeds")
        used.update(ranks)
        conditions = {
            "atmosphere": "Controlled substitution using archived GOCE DRIA inflows",
            "flow_grf_m_s": velocity, "msis_result": {"Tn": temperature},
            "species_number_density_m3": {key.split("_NRLMSIS")[0]: value
                                         for key, value in mixture.items()},
            "simulated_density_kg_m3": rho, "along_grf": ca["along_grf"],
            "mass_kg": ca["mass_kg"], "wall_K": ca["wall_K"], "alpha": ca["alpha"],
            "mesh_sha256": ca["mesh_sha256"], "cases": {name: seed},
        }
        folder = destination / name
        folder.mkdir()
        write_json(folder / "conditions.json", conditions)
        lines = [f"  #begin case: {name}", "    #begin upstream",
                 "      velocity_m_s = " + ", ".join(map(repr, velocity)),
                 f"      temperature_k = {temperature!r}"]
        for gas, density in mixture.items():
            lines.extend((f"      #begin species: {gas}",
                          f"        number_density_m-3 = {density!r}", "      #end species"))
        lines.extend(("    #end upstream", "    #begin time_step",
                      f"      characteristic_speed_m_s = {time_step}", "    #end time_step",
                      "    #begin run", f"      seed = {seed}", "    #end run", "  #end case"))
        decks.append("\n".join(lines))
        entries.append({"case": name, "seed": seed, "conditions_sha256": digest(folder / "conditions.json")})
    (destination / "flight.in").write_text(
        "! DRIA inflow sensitivity at fixed density, wall, mesh and numerical settings.\n"
        + head[head.index("#begin application"):].rstrip() + "\n\n"
        + "\n\n".join(decks) + "\n#end application\n")
    with (destination / "epochs.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case",))
        writer.writerows((name,) for name in CASES)
    write_json(destination / "pilot.json", {
        "reference_a": {"case": low, "force": str(path_a), "sha256": digest(path_a)},
        "reference_b": {"case": high, "force": str(path_b), "sha256": digest(path_b)},
        "fixed_mass_density_kg_m-3": rho, "reference_b_mixture_scale": mix_scale,
        "fixed_characteristic_speed_m_s": float(time_step),
        "deck_sha256": digest(destination / "flight.in"), "cases": entries,
    })


def report(root):
    """Project audited runs onto their respective relative-flow directions."""
    plan = read_json(root / "pilot.json")
    if digest(root / "flight.in") != plan["deck_sha256"]:
        raise ValueError("Pilot deck hash mismatch")
    results = {}
    for entry in plan["cases"]:
        name = entry["case"]
        point = root / name
        path = point / name
        if ((path / "run.status").read_text().strip() != "0"
                or digest(point / "conditions.json") != entry["conditions_sha256"]):
            raise ValueError(f"Unaudited pilot run {name}")
        f = read_json(path / "PT/plots/force.json")
        metrics = read_json(path / "metrics.json")
        if (metrics["seed"] != entry["seed"] or metrics["case"] != name
                or f["inflow"]["mass_density_kg_m-3"] <= 0
                or not math.isclose(f["inflow"]["mass_density_kg_m-3"],
                                    plan["fixed_mass_density_kg_m-3"], rel_tol=1e-12)):
            raise ValueError(f"Run audit mismatch for {name}")
        speed = f["inflow"]["speed_m_s"]
        direction = [v / speed for v in f["inflow"]["velocity_m_s"]]
        q = 0.5 * f["inflow"]["mass_density_kg_m-3"] * speed**2
        covariance = f["total"]["force_covariance_N2"]
        variance = math.fsum(direction[i] * covariance[i][j] * direction[j]
                             for i in range(3) for j in range(3))
        area = f["total"]["drag_N"] / q
        if variance < 0 or not math.isclose(area, metrics["drag_area_m2"], rel_tol=1e-12):
            raise ValueError(f"Unphysical covariance or drag area for {name}")
        results[name] = {
            "case": name, "drag_area_m2": area,
            "projected_area_m2": f["projected_area_m2"], "Cd": f["total"]["Cd"],
            "speed_m_s": speed, "temperature_k": f["inflow"]["temperature_k"],
            "drag_area_independent_hit_sigma_m2": math.sqrt(variance) / q,
        }
    base = results["baseline"]
    sigma = "drag_area_independent_hit_sigma_m2"
    for name, row in results.items():
        row["difference_from_baseline_m2"] = row["drag_area_m2"] - base["drag_area_m2"]
        row["difference_independent_hit_sigma_m2"] = (
            math.hypot(row[sigma], base[sigma]) if name != "baseline" else 0.0)
    with (root / "inflow-pilot.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(base))
        writer.writeheader()
        writer.writerows(results.values())
    # Each one-factor change reuses the baseline, so the difference of
    # their sum from the joint change has a coefficient of +3 on its noise.
    write_json(root / "inflow-pilot-interaction.json", {
        "joint_minus_sum_of_single_changes_m2": results["joint"]["difference_from_baseline_m2"]
        - math.fsum(results[name]["difference_from_baseline_m2"] for name in PERTURBATIONS),
        "independent_hit_sigma_m2": math.hypot(
            results["joint"][sigma], *(results[name][sigma] for name in PERTURBATIONS),
            3 * base[sigma]),
    })


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    make = commands.add_parser("prepare")
    make.add_argument("dria", type=Path)
    make.add_argument("destination", type=Path)
    summarize = commands.add_parser("report")
    summarize.add_argument("root", type=Path)
    args = cli.parse_args()
    if args.command == "prepare":
        prepare(args.dria.resolve(), args.destination.resolve())
    else:
        report(args.root.resolve())
