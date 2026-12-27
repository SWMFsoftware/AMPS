#!/usr/bin/env python3
"""Round 5 GOCE aerodynamic mechanisms from the corrected 300-case archive.

Reopen the fixed 50 by 6 grid and pool the native, equal-exposure W1–W3
samples. This driver needs Python 3.8+, NumPy, Matplotlib and libgeos_c.
No solver, atmospheric model, accelerometer or candidate-arc inputs are used.
"""
import argparse
import csv
from datetime import datetime
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from goce_drag_area_decomposition import (
    CASES, MODELS, close, decompose, geos_silhouette_areas, mesh_triangles,
    midpoint_product_change, read_json, sha256, write_csv,
)


REPO = Path(__file__).resolve().parents[2]
ARCHIVE = REPO / "test_output/srcOrbiter/goce-publication-r4a-300-20261224"
# Lock this analysis to the particular completed corrected-inflow grid, not
# the earlier six-wall run with a different inlet and sampling schedule.
PLAN_SHA = "f2bf7e66012939a20a451ed2fdf0ea6db4ee509f62ca9de3d60058b0c8b81d14"
FORCES_SHA = "222c645d939f5c4a7fd4fb2dc56e1f2c3876f2738c4cf5959a2c401820e2e589"
GASES = ("N2", "O2", "O", "HE", "H", "AR", "N")
COMPONENTS = ("normal", "tangential")
ARC_FIELDS = ("deceleration_um_s2", "drag_area_m2", "normal_drag_area_m2",
              "tangential_drag_area_m2", "normal_deceleration_um_s2",
              "tangential_deceleration_um_s2", "drag_N", "drag_coefficient")


def verify(path, digest):
    if sha256(path) != digest:
        raise ValueError(f"Changed file {path}")


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def time_weights(times):
    """Return normalized trapezoid weights for the complete registered grid.

    Microsecond rounding can change a step by one microsecond. Reject a gap
    explicitly instead of integrating over a missing epoch. Relative time
    offsets keep the differences independent of system time zone.
    """
    if len(times) != len(CASES):
        raise ValueError("Incomplete fixed grid")
    elapsed = np.array([(t - times[0]).total_seconds() for t in times])
    dt = np.diff(elapsed)
    if np.any(dt <= 0) or np.max(np.abs(dt - elapsed[-1] / len(dt))) > 1.01e-6:
        raise ValueError("Missing, reordered or displaced epoch")
    return (np.pad(dt, (1, 0)) + np.pad(dt, (0, 1))) / (2 * elapsed[-1])


def projections(force, normal, tangential, direction, along, mass, q):
    """Project signed gas-on-body contributions onto two distinct GRF axes.

    Normal and tangential refer to the local facet at each collision, before
    vector accumulation. All force components are SI. Flow-axis drag and
    inertial along-track deceleration need different unit vectors and signs.
    """
    close(normal + tangential, force, "Cartesian facet contribution sum")
    output = {}
    for prefix, vector in (("", force), ("normal_", normal), ("tangential_", tangential)):
        output[prefix + "drag_area_m2"] = np.dot(vector, direction) / q
        output[prefix + "deceleration_um_s2"] = -1e6 * np.dot(vector, along) / mass
    return output


def read_history(root, job, receipt, state, exported):
    """Pool the audited force histories and retain each species and facet term."""
    native = root / receipt["attempt"] / job["case"] / "PT/plots"
    histories = []
    for name in ("force-history.jsonl", "force-components.jsonl"):
        path = native / name
        verify(path, receipt["native_sha256"][str(path.relative_to(root))])
        history = [json.loads(line) for line in path.read_text().splitlines()]
        if [r["sample_length_iterations"] for r in history] != [25, 50, 100, 200, 400, 800, 1000, 1000, 1000, 1000]:
            raise ValueError(f"Wrong exposure sequence in {path}")
        # The first 1,000-slot window is the tail of startup. The last
        # three windows cover moves 2575 through 5574 with equal durations.
        histories.append(history[-3:])
    force_rows, component_rows = histories
    inflow = force_rows[0]["inflow"]
    native_area = force_rows[0]["projected_area_m2"]
    for index, (sample, split) in enumerate(zip(force_rows, component_rows), start=7):
        if (sample["output_number"] != index or split["output_number"] != index
                or sample["inflow"] != inflow or sample["projected_area_m2"] != native_area
                or sample["random_seed"]["run_seed"] != job["seed"]
                or sample["runtime_input"]["case"] != job["case"]
                or sample["runtime_input"]["wall"] != job["wall"]):
            raise ValueError(f"Incorrect native sample in {native}")
    velocity = np.asarray(inflow["velocity_m_s"])
    speed = np.linalg.norm(velocity)
    direction = velocity / speed
    along = np.asarray(state["along_grf"])
    mass = state["mass_kg"]
    close(np.linalg.norm(along), 1., "flight direction")
    close(velocity, state["flow_grf_m_s"], "relative gas velocity")
    gas = {r["name"]: r for r in inflow["species"]}
    gas_names = [s + "_NRLMSIS" for s in GASES]
    if len(inflow["species"]) != len(GASES) or gas.keys() != set(gas_names):
        raise ValueError(f"Unexpected gas inventory in {native}")
    species_density = np.array([gas[k]["mass_kg"] * gas[k]["number_density_m-3"] for k in gas_names])
    density = species_density.sum()
    if np.any(species_density <= 0) or min(speed, mass, native_area) <= 0:
        raise ValueError(f"Nonpositive reference scale in {native}")
    close(density / inflow["mass_density_kg_m-3"], 1., "mass density")
    q = 0.5 * density * speed**2

    # Index by native labels for every window. A change in output ordering
    # must never make a species contribution migrate to another gas.
    def pooled(records, field):
        arrays = []
        for sample in records:
            species = {r["name"]: r[field] for r in sample["species"]}
            if len(sample["species"]) != len(GASES) or species.keys() != gas.keys():
                raise ValueError(f"Missing or duplicate force species in {native}")
            vectors = np.asarray([species[k] for k in gas_names])
            close(vectors.sum(axis=0), sample["total"][field], field)
            arrays.append(vectors)
        return np.mean(arrays, axis=0)

    total = pooled(force_rows, "force_N")
    normal, tangent = [pooled(component_rows, k + "_force_N") for k in COMPONENTS]
    force = np.array([float(exported[f"force_{axis}_N"]) for axis in "xyz"])
    close(total.sum(axis=0), force, "species sum vs. audited vector")
    quantities = projections(force, normal.sum(axis=0), tangent.sum(axis=0), direction, along, mass, q)
    close(quantities["drag_area_m2"], np.mean([r["total"]["Cd"] for r in force_rows]) * native_area,
          "native drag coefficient times native projected area")
    close(quantities["deceleration_um_s2"],
          np.mean([w["deceleration_um_s2"] for w in receipt["scored_windows"]]), "scored deceleration")

    identity = dict(model=job["wall"], case=job["case"], utc=job["utc"])
    rows = []
    for k, symbol in enumerate(GASES):
        terms = projections(total[k], normal[k], tangent[k], direction, along, mass, q)
        fraction = species_density[k] / density
        rows.append(dict(**identity, species=symbol, mass_fraction=fraction, **terms,
                         drag_area_per_mass_fraction_m2=terms["drag_area_m2"] / fraction))
    for key in quantities:
        close(sum(row[key] for row in rows), quantities[key], key)
    row = dict(**identity, **quantities, drag_N=force @ direction, dynamic_pressure_Pa=q,
               density_kg_m3=density, speed_m_s=speed, gas_temperature_K=inflow["temperature_k"],
               raster_area_m2=native_area)
    return row, rows, direction, (inflow, state["along_grf"], mass, native_area)


def read_campaign(root):
    """Require all 300 trajectories from the sealed plan and completed export."""
    table = root / "development-final/audited-model-forces.csv"
    verify(table, FORCES_SHA)
    verify(root / "plan.json", PLAN_SHA)
    plan = read_json(root / "plan.json")
    bdf = REPO / "input/goce-flight/goce.bdf"
    verify(bdf, plan["mesh_sha256"])
    exported = read_csv(table)
    expected = [(case, wall) for case in CASES for wall in MODELS]
    for collection in (plan["jobs"], exported):
        if [(r["case"], r["wall"]) for r in collection] != expected:
            raise ValueError("Missing, repeated or unordered selections")

    states, directions, records, gases, hashes = {}, {}, [], [], []
    for job, saved in zip(plan["jobs"], exported):
        case = job["case"]
        point = root / "jobs" / job["wall"] / case
        result = point / "result.json"
        verify(point / "conditions.json", job["conditions_sha256"])
        state = read_json(point / "conditions.json")
        receipt = read_json(result)
        if (receipt["status"] != "AUDITED" or receipt["job"] != job or receipt["plan_sha256"] != PLAN_SHA
                or state["utc"] != job["utc"] or saved["utc"] != state["utc"]
                or saved["force_frame"] != "GOCE body GRF" or saved["sample_first_move"] != "2575"
                or saved["sample_last_move"] != "5574"):
            raise ValueError(f"Wrong audit identity or exposure at {result}")
        row, species, direction, common = read_history(root, job, receipt, state, saved)
        if states.setdefault(case, common) != common:
            raise ValueError(f"Unmatched physical inputs at {case}")
        directions[case] = direction
        records.append(row)
        gases.extend(species)
        hashes.append(dict(case=case, model=job["wall"], receipt_sha256=sha256(result)))

    # Preserve the native raster for the Cd closure above. All geometric
    # splits below instead use the same planar triangle union for all walls.
    areas, geos = geos_silhouette_areas(mesh_triangles(bdf), directions)
    for row in records:
        area = areas[row["case"]]
        row["projected_area_m2"] = area
        row["drag_coefficient"] = row["drag_area_m2"] / area
        row["raster_bias_pct"] = 100 * (row["raster_area_m2"] / area - 1)
    return records, gases, hashes, geos


def changes(records, gases):
    """Account for changes of drag along the arc using exact midpoint splits."""
    rows = decompose(records, gases)
    index = {(row["model"], row["case"]): row for row in records}
    for row in rows:
        previous = index[row["model"], row["reference_case"]]
        current = index[row["model"], row["case"]]
        pressure, area = midpoint_product_change(
            previous["dynamic_pressure_Pa"], previous["drag_area_m2"],
            current["dynamic_pressure_Pa"], current["drag_area_m2"])
        drag_change = current["drag_N"] - previous["drag_N"]
        close(pressure + area, drag_change, "pressure and drag-area contributions")
        row.update(drag_change_N=drag_change, pressure_term_N=pressure, drag_area_term_N=area)
    return rows


def summarize(records, gases):
    """Compare walls at identical UTCs and integrate with elapsed-time weights."""
    series = {model: [r for r in records if r["model"] == model] for model in MODELS}
    times = [datetime.fromisoformat(r["utc"]) for r in series["dria"]]
    weights = time_weights(times)
    means, contrasts, gas_means = [], [], []
    for model, rows in series.items():
        if [r["case"] for r in rows] != list(CASES) or [datetime.fromisoformat(r["utc"]) for r in rows] != times:
            raise ValueError(f"Unmatched wall time grid for {model}")
        means.append(dict(model=model, **{field: weights @ np.array([r[field] for r in rows])
                                         for field in ARC_FIELDS}))
        for symbol in GASES:
            species = [r for r in gases if r["model"] == model and r["species"] == symbol]
            if [r["case"] for r in species] != list(CASES):
                raise ValueError(f"Species series for {model} and {symbol} is incomplete")
            quantities = ("mass_fraction", "drag_area_m2", "deceleration_um_s2",
                          "normal_drag_area_m2", "tangential_drag_area_m2")
            gas_means.append(dict(model=model, species=symbol,
                                  **{field: weights @ np.array([r[field] for r in species])
                                     for field in quantities}))
    for reference, model in combinations(MODELS, 2):
        # The relative contrast is a ratio of two weighted means, so the
        # magnitude of every endpoint contributes according to its exposure.
        # Minima and maxima describe pointwise differences across the grid.
        # One realization per wall-state pair cannot supply a seed variance.
        out = dict(model=model, reference=reference)
        for field in ARC_FIELDS:
            baseline = np.array([r[field] for r in series[reference]])
            difference = np.array([r[field] for r in series[model]]) - baseline
            out["delta_" + field] = weights @ difference
            if field in ("deceleration_um_s2", "drag_area_m2"):
                out["min_delta_" + field] = difference.min()
                out["max_delta_" + field] = difference.max()
                out["delta_pct_" + field] = 100 * (weights @ difference) / (weights @ baseline)
        contrasts.append(out)
    return means, contrasts, gas_means


def analyze(root, output):
    records, gases, digests, geos = read_campaign(root)
    means, contrasts, gas_means = summarize(records, gases)
    tables = {"epochs": records, "species": gases, "changes": changes(records, gases),
              "wall-means": means, "wall-contrasts": contrasts, "species-means": gas_means,
              "source-receipts": digests}
    output.mkdir(exist_ok=False)
    for name, rows in tables.items():
        write_csv(output / (name + ".csv"), rows)
    summary = dict(plan_sha256=PLAN_SHA, force_export_sha256=FORCES_SHA,
                   geos_version=geos, source_sha256=sha256(Path(__file__)),
                   decomposition_sha256=sha256(Path(__file__).with_name("goce_drag_area_decomposition.py")),
                   epochs=len(CASES), laws=len(MODELS), contrasts=len(contrasts),
                   weighted_means="Elapsed UTC trapezoid weights over the complete grid",
                   limitations="One trajectory per state and wall. Ranges describe the 50 sampled states.",
                   tables_sha256={path.name: sha256(path) for path in sorted(output.glob("*.csv"))})
    (output / "manifest.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for the mechanism tables")
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    analyze(args.archive, args.output)
