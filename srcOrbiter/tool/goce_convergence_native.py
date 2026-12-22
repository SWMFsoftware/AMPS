#!/usr/bin/env python3
"""Audit native GOCE outputs with an explicitly declared sample schedule."""

import json

import numpy as np

from goce_expanded_convergence import ITERATIONS, RANKS, WINDOWS, check_hash
from goce_snapshot_compare import check_wall, component_diagnostics, numeric_array, read_echo

RANK_SEED_RULE = "1+((run_seed-1+rank) mod 2147483647)"


def audit_native(point, conditions, *, wall, deck_path, deck_sha256, mesh_sha256,
                 characteristic_speed_m_s, iterations_requested=ITERATIONS, sample_windows=WINDOWS):
    """Check published totals, species, echoes and component records for one selection.

    The auxiliary discretization controls use extra complete windows to match
    elapsed time at a smaller step. Their input declares the exact window
    sequence. The expected schedule is independent of force or hit counts.
    """
    (case, seed), = conditions["cases"].items()
    native = point / case
    directory = native / "PT/plots"
    path = directory / "force.json"
    result = json.loads(path.read_text())
    echo = read_echo(directory / "drag-coefficient-test.dat")
    if (native / "run.status").read_text().strip() != "0":
        raise ValueError(f"AMPS run failed for {case}")
    check_hash(deck_path, deck_sha256)
    check_hash(native / "goce.bdf", mesh_sha256)
    if (conditions["mesh_sha256"] != mesh_sha256 or echo["case"] != case
            or (native / echo["input"]).resolve() != deck_path.resolve()
            or int(echo["seed"]) != seed or int(echo["mpi_processes"]) != RANKS
            or int(echo["iterations"]) != iterations_requested
            or int(echo["sample_length"]) != sample_windows[-1]
            or not np.isclose(float(echo["characteristic_speed_m_s"]), characteristic_speed_m_s, rtol=5.01e-10, atol=0)):
        raise ValueError(f"Selected input, time-step control or sample schedule disagrees in {path}")
    history = [json.loads(line) for line in (directory / "force-history.jsonl").read_text().splitlines()]
    if (not history or history[-1] != result
            or tuple(row["sample_length_iterations"] for row in history) != sample_windows):
        raise ValueError(f"Incomplete sample windows in {path}")

    mass = float(conditions["mass_kg"])
    along = numeric_array(conditions["along_grf"], (3,), "flight direction", point)
    flow = numeric_array(conditions["flow_grf_m_s"], (3,), "relative flow", point)
    rho = float(conditions["simulated_density_kg_m3"])
    temperature = float(conditions["msis_result"]["Tn"])
    densities = {f"{symbol}_NRLMSIS": value for symbol, value in conditions["species_number_density_m3"].items()}
    speed = np.linalg.norm(flow)
    if (any(not np.isfinite(x) or x <= 0 for x in (mass, rho, temperature, speed, *densities.values()))
            or not np.isclose(np.linalg.norm(along), 1.0, rtol=1e-12, atol=0)):
        raise ValueError(f"Invalid expected physical state in {path}")
    check_wall(path, result["gas_surface_interaction"], wall, densities.keys(), echo)
    for index, sample in enumerate(history):
        if (sample["schema"] != "amps-orbiter-force-record/1" or sample["output_number"] != index
                or sample["runtime_input"]["case"] != case or sample["runtime_input"]["path"] != echo["input"]
                or sample["random_seed"] != {"run_seed": seed, "rank_seed_rule": RANK_SEED_RULE}
                or sample["mpi_processes"] != RANKS or sample["openmp_threads_per_process"] != 1
                or sample["gas_surface_interaction"] != result["gas_surface_interaction"]):
            raise ValueError(f"Sample identity disagrees in {path}, output {index}")
        inflow = sample["inflow"]
        if not (np.allclose(numeric_array(inflow["velocity_m_s"], (3,), "inflow velocity", path), flow, rtol=1e-12, atol=0)
                and np.isclose(inflow["speed_m_s"], speed, rtol=1e-12, atol=0)
                and np.isclose(inflow["temperature_k"], temperature, rtol=1e-12, atol=0)
                and np.isclose(inflow["mass_density_kg_m-3"], rho, rtol=1e-10, atol=0)):
            raise ValueError(f"Inflow disagrees in {path}, output {index}")
        species = {entry["name"]: entry for entry in inflow["species"]}
        if len(species) != len(inflow["species"]) or species.keys() != densities.keys() or any(
                not np.isclose(species[name]["number_density_m-3"], densities[name], rtol=1e-12, atol=0) for name in species):
            raise ValueError(f"Inflow composition disagrees in {path}, output {index}")
        masses = numeric_array([entry["mass_kg"] for entry in species.values()], (len(species),), "species masses", path)
        counts = [entry["number_density_m-3"] for entry in species.values()]
        if np.any(masses <= 0) or not np.isclose(masses @ counts, inflow["mass_density_kg_m-3"], rtol=1e-12, atol=0):
            raise ValueError(f"Inflow mass does not close in {path}, output {index}")
        total = sample["total"]
        force = numeric_array(total["force_N"], (3,), "total force", path)
        covariance = numeric_array(total["force_covariance_N2"], (3, 3), "force covariance", path)
        tolerance = 64 * np.finfo(float).eps * np.abs(covariance).max()
        if (not np.allclose(covariance, covariance.T, rtol=0, atol=tolerance)
                or np.linalg.eigvalsh(covariance)[0] < -tolerance):
            raise ValueError(f"Invalid covariance in {path}, output {index}")
        forces = {row["name"]: numeric_array(row["force_N"], (3,), "species force", path) for row in sample["species"]}
        if (len(forces) != len(sample["species"]) or forces.keys() != species.keys()
                or not np.allclose(np.sum(list(forces.values()), axis=0), force, rtol=1e-9, atol=1e-14)
                or sum(row["hits"] for row in sample["species"]) != total["hits"] or total["hit_counter"] != total["hits"]):
            raise ValueError(f"Species force or hit count does not close in {path}, output {index}")
        area = float(sample["projected_area_m2"])
        if (not np.isfinite(area) or area <= 0 or not np.isclose(force @ flow / speed, total["drag_N"], rtol=1e-9, atol=1e-14)
                or not np.isclose(total["drag_N"] / (0.5 * rho * speed**2 * area), total["Cd"], rtol=1e-9, atol=1e-14)):
            raise ValueError(f"Drag projection or drag coefficient disagrees in {path}, output {index}")
    component_diagnostics(directory / "force-components.jsonl", history, along)
    return history
