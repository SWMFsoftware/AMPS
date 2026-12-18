#!/usr/bin/env python3
"""Decompose the matched GOCE M3/D2 drag area from audited AMPS records.

Inputs are the M3 run root and the D2 root containing campaign/ and
comparison/. Python dependencies are NumPy and Matplotlib. The independent
silhouette calculation uses the system GEOS C library (libgeos_c).
"""

import argparse
import csv
import ctypes
import ctypes.util
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path

import numpy as np


MODELS = {
    "dria": ("DRIA", "#243e60", "-"),
    "diffuse": ("Diffuse", "#93613c", "--"),
    "maxwell": ("Maxwell", "#655691", "-."),
    "cll": ("CLL", "#a2405e", ":"),
    "folded-e0": ("Folded partial CLL, e=0", "#22725e", "--"),
    "folded-e05": ("Folded partial CLL, e=0.5", "#1f738f", "-."),
}
CASES = tuple(f"two-orbits-{i:03d}" for i in range(1, 51))
CAUTION = (
    "The decompositions are arithmetic identities for matched simulated states. "
    "They include any covariation and numerical sampling scatter in the inputs "
    "and forces. They do not identify causal effects of changing attitude, "
    "composition, temperature, speed or wind."
)


def close(value, reference, label):
    if not np.allclose(value, reference, rtol=2e-10, atol=1e-14):
        raise ValueError(f"{label} does not close: {value} versus {reference}")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def mesh_triangles(path):
    """Read the campaign's Gmsh long GRID*/CTRIA3 BDF in metres."""
    nodes, faces = {}, []
    lines = iter(path.read_text(encoding="ascii").splitlines())
    for line in lines:
        fields = line.split()
        if not fields or fields[0].startswith("$"):
            continue
        if fields[0] == "GRID*":
            continuation = next(lines).split()
            node = int(fields[1])
            if (len(fields) != 5 or fields[2] != "0" or len(continuation) != 2
                    or continuation[0] != "*" or node in nodes):
                raise ValueError(f"Unsupported GRID record in {path}")
            nodes[node] = [float(v) for v in (*fields[3:5], continuation[1])]
        elif fields[0] == "CTRIA3" and len(fields) == 6:
            faces.append([int(v) for v in fields[3:]])
        elif fields == ["ENDDATA"]:
            break
        else:
            raise ValueError(f"Unsupported BDF record in {path}: {line}")
    if len(nodes) != 152 or len(faces) != 300:
        raise ValueError(f"Unexpected GOCE mesh dimensions in {path}")
    triangles = np.array([[nodes[n] for n in face] for face in faces])
    if not np.isfinite(triangles).all():
        raise ValueError(f"Nonfinite mesh coordinate in {path}")
    return triangles


def geos_silhouette_areas(triangles, directions):
    """Take the union of all projected facets, counting overlap just once."""
    library = ctypes.util.find_library("geos_c")
    if not library:
        raise RuntimeError("Independent silhouette check requires libgeos_c")
    geos = ctypes.CDLL(library)
    pointer = ctypes.c_void_p
    signatures = {
        "GEOS_init_r": (pointer, []),
        "GEOS_finish_r": (None, [pointer]),
        "GEOSGeomFromWKT_r": (pointer, [pointer, ctypes.c_char_p]),
        "GEOSUnaryUnion_r": (pointer, [pointer, pointer]),
        "GEOSGeom_destroy_r": (None, [pointer, pointer]),
        "GEOSArea_r": (ctypes.c_int, [pointer, pointer, ctypes.POINTER(ctypes.c_double)]),
        "GEOSversion": (ctypes.c_char_p, []),
    }
    for name, (result_type, arguments) in signatures.items():
        function = getattr(geos, name)
        function.restype = result_type
        function.argtypes = arguments

    context = geos.GEOS_init_r()
    if not context:
        raise RuntimeError("Could not initialize GEOS")
    areas = {}
    try:
        for case, direction in directions.items():
            axis = np.eye(3)[np.argmin(np.abs(direction))]
            e1 = np.cross(direction, axis)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(direction, e1)
            projected = triangles @ np.array([e1, e2]).T
            polygons = []
            for polygon in projected:
                # Degenerate edge-on facets add zero polygon area. Keep
                # coordinates at binary64 round-trip precision for GEOS.
                a, b = polygon[1:] - polygon[0]
                if a[0] * b[1] == a[1] * b[0]:
                    continue
                ring = ", ".join(f"{x:.17g} {y:.17g}" for x, y in [*polygon, polygon[0]])
                polygons.append(f"POLYGON (({ring}))")
            wkt = f"GEOMETRYCOLLECTION ({', '.join(polygons)})".encode("ascii")
            collection = geos.GEOSGeomFromWKT_r(context, wkt)
            if not collection:
                raise RuntimeError(f"Could not construct projected triangles at {case}")
            union = None
            try:
                union = geos.GEOSUnaryUnion_r(context, collection)
                area = ctypes.c_double()
                if (not union or not geos.GEOSArea_r(context, union, ctypes.byref(area))
                        or not math.isfinite(area.value) or area.value <= 0):
                    raise RuntimeError(f"Invalid polygon union area at {case}")
                areas[case] = area.value
            finally:
                if union:
                    geos.GEOSGeom_destroy_r(context, union)
                geos.GEOSGeom_destroy_r(context, collection)
    finally:
        geos.GEOS_finish_r(context)
    return areas, geos.GEOSversion().decode("ascii")


def read_campaign(m3, d2):
    report = d2 / "comparison/wall-comparison.csv"
    with report.open(newline="") as stream:
        comparison = list(csv.DictReader(stream))
    indexed = {(row["model"], row["case"]): row for row in comparison}
    if (len(indexed) != len(comparison)
            or indexed.keys() != {(model, case) for model in MODELS for case in CASES}):
        raise ValueError(f"Expected six controls at all 50 unique epochs in {report}")

    model_rows, species_rows, provenance, directions, dria_conditions = [], [], [], {}, {}
    mesh = m3 / "dria/rep-1/two-orbits-001/two-orbits-001/goce.bdf"
    mesh_hash = sha256(mesh)
    for model in MODELS:
        for case in CASES:
            row = indexed[model, case]
            campaign = d2 / "campaign" if model.startswith("folded-") else m3
            point = campaign / model / "rep-1" / case
            run = point / case
            plots = run / "PT/plots"
            force_path = plots / "force.json"
            components_path = plots / "force-components.jsonl"
            conditions_path = point / "conditions.json"
            force, conditions = read_json(force_path), read_json(conditions_path)
            components = json.loads(components_path.read_text().splitlines()[-1])
            if (row["run_status"] != "audited" or row["replicate"] != "1"
                    or (run / "run.status").read_text().strip() != "0"
                    or force["schema"] != "amps-orbiter-force-record/1"
                    or components["schema"] != "amps-orbiter-force-components/1"
                    or force["runtime_input"]["case"] != case or force["mpi_processes"] != 6
                    or force["random_seed"]["run_seed"] != int(row["seed"])
                    or force["sample_length_iterations"] != 1000
                    or force["output_number"] != components["output_number"]
                    or components["sample_length_iterations"] != 1000
                    or conditions["utc"] != row["utc"] or conditions["mesh_sha256"] != mesh_hash
                    or sha256(run / "goce.bdf") != mesh_hash):
                raise ValueError(f"Native run or archived input mismatch: {run}")

            inflow = force["inflow"]
            velocity = np.array(inflow["velocity_m_s"])
            speed = float(np.linalg.norm(velocity))
            close(speed, inflow["speed_m_s"], f"{run} speed")
            direction = velocity / speed
            close(velocity, conditions["flow_grf_m_s"], f"{run} gas velocity")
            along = np.array(conditions["along_grf"])
            close(np.linalg.norm(along), 1.0, f"{run} inertial flight direction")

            rho = inflow["mass_density_kg_m-3"]
            q = 0.5 * rho * speed**2
            area = force["projected_area_m2"]
            cd = force["total"]["Cd"]
            drag = float(np.dot(force["total"]["force_N"], direction))
            drag_area = drag / q
            close(drag, force["total"]["drag_N"], f"{run} drag")
            close(drag_area, float(row["drag_area_m2"]), f"{run} audited drag area")
            close(drag_area, cd * area, f"{run} coefficient times projected area")
            close(force["total"]["sigma_drag_N"] / q,
                  float(row["drag_area_hit_sigma_m2"]), f"{run} conditional drag-area sigma")

            native_species = {entry["name"]: entry for entry in force["species"]}
            component_species = {entry["name"]: entry for entry in components["species"]}
            gas_species = {entry["name"]: entry for entry in inflow["species"]}
            expected_wall = "cll_partial_folded" if model.startswith("folded-") else model
            wall = force["gas_surface_interaction"]
            species_counts = tuple(map(len, (native_species, component_species, gas_species,
                                             force["species"], components["species"], inflow["species"])))
            if (species_counts != (7,) * 6
                    or native_species.keys() != component_species.keys()
                    or native_species.keys() != gas_species.keys()
                    or wall["model"] != dict.fromkeys(gas_species, expected_wall)
                    or wall["wall_temperature_k"] != 400 or min(q, area, drag) <= 0):
                raise ValueError(f"Unexpected species, wall law, or drag scale: {run}")
            # All wall controls use one common geometry, gas and flight state.
            shared = (conditions["utc"], inflow, area, along.tolist(), conditions["mass_kg"])
            if model == "dria":
                directions[case] = direction
                dria_conditions[case] = shared
            elif shared != dria_conditions[case]:
                raise ValueError(f"Wall controls differ in frozen physical inputs: {run}")

            # Relative gas motion vector in mesh coordinates. Azimuth is signed
            # from -x toward +y and elevation toward +z in the x-y reference plane.
            x, y, z = velocity
            model_rows.append(dict(model=model, case=case, utc=row["utc"],
                                   flow_x_m_s=x, flow_y_m_s=y, flow_z_m_s=z,
                                   flow_azimuth_deg=math.degrees(math.atan2(y, -x)),
                                   flow_elevation_deg=math.degrees(math.atan2(z, math.hypot(x, y))),
                                   flow_off_axis_deg=math.degrees(math.atan2(math.hypot(y, z), -x)),
                                   gas_temperature_K=inflow["temperature_k"], relative_speed_m_s=speed,
                                   mass_density_kg_m3=rho, dynamic_pressure_Pa=q, projected_area_m2=area,
                                   drag_coefficient=cd, drag_area_m2=drag_area,
                                   drag_area_independent_hit_sigma_m2=force["total"]["sigma_drag_N"] / q,
                                   flow_axis_drag_N=drag,
                                   signed_along_track_force_N=float(np.dot(force["total"]["force_N"], along))))
            close(-model_rows[-1]["signed_along_track_force_N"] / conditions["mass_kg"] * 1e6,
                  float(row["deceleration_um_s2"]), f"{run} along-track deceleration")

            point_species = []
            for name, gas in gas_species.items():
                fraction = gas["number_density_m-3"] * gas["mass_kg"] / rho
                total_force = native_species[name]["force_N"]
                species_area = float(np.dot(total_force, direction) / q)
                normal = float(np.dot(component_species[name]["normal_force_N"], direction) / q)
                tangential = float(np.dot(component_species[name]["tangential_force_N"], direction) / q)
                close(normal + tangential, species_area, f"{run} {name} normal plus tangential")
                close(species_area * q, native_species[name]["drag_N"], f"{run} {name} projected drag")
                if fraction <= 0:
                    raise ValueError(f"Nonpositive species mass fraction at {run}: {name}")
                point_species.append(dict(model=model, case=case, utc=row["utc"], species=name,
                                          mass_fraction=fraction, drag_area_share=species_area / drag_area,
                                          drag_area_m2=species_area, drag_area_per_mass_fraction_m2=species_area / fraction,
                                          normal_drag_area_m2=normal, tangential_drag_area_m2=tangential,
                                          signed_along_track_force_N=float(np.dot(total_force, along))))
            close(math.fsum(s["mass_fraction"] for s in point_species), 1.0, f"{run} mass fractions")
            close(math.fsum(s["drag_area_m2"] for s in point_species), drag_area, f"{run} species drag area")
            species_rows.extend(point_species)
            provenance.append(dict(model=model, case=case, force_json_sha256=sha256(force_path),
                                   force_components_jsonl_sha256=sha256(components_path),
                                   conditions_json_sha256=sha256(conditions_path)))

    areas, geos_version = geos_silhouette_areas(mesh_triangles(mesh), directions)
    for row in model_rows:
        union_area = areas[row["case"]]
        row["polygon_union_area_m2"] = union_area
        row["raster_minus_union_percent"] = 100 * (row["projected_area_m2"] / union_area - 1)
        row["drag_coefficient_polygon_union"] = row["drag_area_m2"] / union_area
    return model_rows, species_rows, provenance, mesh_hash, sha256(report), geos_version


def midpoint_product_change(a0, b0, a1, b1):
    """Split Δ(a b) exactly, assigning half the interaction to each factor."""
    return (a1 - a0) * (b1 + b0) / 2, (b1 - b0) * (a1 + a0) / 2


def decompose(rows, species_rows):
    """Split changes since the first sample and between adjacent samples."""
    species_by_case = {}
    for row in species_rows:
        species_by_case.setdefault((row["model"], row["case"]), {})[row["species"]] = row
    changes = []
    for model in MODELS:
        records = [row for row in rows if row["model"] == model]
        for k, current in enumerate(records):
            for baseline, previous in (("first_epoch", records[0]), ("previous_epoch", records[max(0, k - 1)])):
                a, c = midpoint_product_change(previous["projected_area_m2"], previous["drag_coefficient"],
                                               current["projected_area_m2"], current["drag_coefficient"])
                delta = current["drag_area_m2"] - previous["drag_area_m2"]
                close(a + c, delta, f"{model} {current['case']} geometry/coefficient split")
                before = species_by_case[model, previous["case"]]
                after = species_by_case[model, current["case"]]
                mixture, response = zip(*[
                    midpoint_product_change(before[name]["mass_fraction"], before[name]["drag_area_per_mass_fraction_m2"],
                                            after[name]["mass_fraction"], after[name]["drag_area_per_mass_fraction_m2"])
                    for name in after
                ])
                mixture_term, response_term = math.fsum(mixture), math.fsum(response)
                close(mixture_term + response_term, delta, f"{model} {current['case']} species split")
                changes.append(dict(model=model, case=current["case"], utc=current["utc"], reference=baseline,
                                    reference_case=previous["case"], drag_area_change_m2=delta,
                                    projected_area_term_m2=a, drag_coefficient_term_m2=c,
                                    mass_fraction_term_m2=mixture_term, species_response_term_m2=response_term))
    return changes


def plot(rows, species, changes, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.dates as dates
    import matplotlib.pyplot as plt

    def times(records):
        return [datetime.fromisoformat(r["utc"]) for r in records]

    def save(fig, axes, name):
        for axis in axes:
            axis.grid(axis="y", color="#dde4eb", linewidth=0.7)
            for spine in ("top", "right"):
                axis.spines[spine].set_visible(False)
        axes[-1].xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
        axes[-1].set_xlabel("UTC, 28–29 October 2013")
        for fmt in ("png", "pdf", "eps"):
            fig.savefig(output / f"{name}.{fmt}", dpi=300)
        plt.close(fig)

    dria = [r for r in rows if r["model"] == "dria"]
    utc = times(dria)
    fig, axes = plt.subplots(4, 1, figsize=(9, 10), sharex=True, constrained_layout=True)
    axes[0].plot(utc, [r["projected_area_m2"] for r in dria], color="#243e60", label="AMPS raster")
    axes[0].plot(utc, [r["polygon_union_area_m2"] for r in dria], "--", color="#92613b", label="Polygon union")
    axes[0].legend(frameon=False, ncol=2)
    axes[0].set_ylabel("Projected area (m²)")
    for key, name, color in (("flow_azimuth_deg", "Azimuth", "#243e60"),
                             ("flow_elevation_deg", "Elevation", "#92613b")):
        axes[1].plot(utc, [r[key] for r in dria], label=name, color=color)
    axes[1].set_ylabel("Mesh-frame flow angles (°)")
    axes[1].legend(frameon=False, ncol=2)
    for model, (label, color, style) in MODELS.items():
        records = [r for r in rows if r["model"] == model]
        for axis, key in ((axes[2], "drag_coefficient"), (axes[3], "drag_area_m2")):
            axis.plot(utc, [r[key] for r in records], style, color=color, label=label)
    axes[2].set_ylabel("Drag coefficient")
    axes[2].legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1), fontsize=9)
    axes[3].set_ylabel("Drag area (m²)")
    fig.suptitle("GOCE projected area and drag along the two-orbit arc")
    save(fig, axes, "drag-area-vs-time")

    fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True, constrained_layout=True)
    dria_changes = [r for r in changes if r["model"] == "dria" and r["reference"] == "first_epoch"]
    panels = [
        (("projected_area_term_m2", "Projected area"), ("drag_coefficient_term_m2", "Drag coefficient")),
        (("mass_fraction_term_m2", "Mass fractions"), ("species_response_term_m2", "Drag per mass fraction")),
    ]
    for axis, parts in zip(axes, panels):
        axis.plot(utc, [r["drag_area_change_m2"] for r in dria_changes],
                  color="#243e60", linewidth=1.8, label="Total drag-area change")
        for (key, name), color in zip(parts, ("#93613c", "#22725e")):
            axis.plot(utc, [r[key] for r in dria_changes], "--", color=color, label=name)
        axis.set_ylabel("Change from first epoch (m²)")
        axis.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1), fontsize=8)
    for name, color in (("O_NRLMSIS", "#243e60"), ("N2_NRLMSIS", "#93613c")):
        records = [r for r in species if r["model"] == "dria" and r["species"] == name]
        label = "O" if name == "O_NRLMSIS" else "N₂"
        axes[2].plot(utc, [r["drag_area_share"] * 100 for r in records], color=color, label=f"{label} drag share")
        axes[2].plot(utc, [r["mass_fraction"] * 100 for r in records], "--", color=color, label=f"{label} mass fraction")
    axes[2].set_ylabel("Share (%)")
    axes[2].legend(frameon=False, ncol=4, loc="lower left", bbox_to_anchor=(0, 1), fontsize=8)
    fig.suptitle("DRIA drag-area changes and species contributions")
    save(fig, axes, "dria-arithmetic-decomposition")


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m3", type=Path, help="M3 run root")
    parser.add_argument("d2", type=Path, help="D2 root containing campaign/ and comparison/")
    parser.add_argument("output", type=Path, help="fresh output directory")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False)
    rows, species, provenance, mesh_hash, report_hash, geos_version = read_campaign(args.m3, args.d2)
    changes = decompose(rows, species)
    for name, records in (("drag-area", rows), ("species-drag-area", species),
                          ("drag-area-changes", changes), ("source-sha256", provenance)):
        write_csv(args.output / f"{name}.csv", records)
    plot(rows, species, changes, args.output)
    controls = [row for row in rows if row["model"] == "dria"]
    low = min(controls, key=lambda row: row["projected_area_m2"])
    high = max(controls, key=lambda row: row["projected_area_m2"])
    area_term, cd_term = midpoint_product_change(low["projected_area_m2"], low["drag_coefficient"],
                                                 high["projected_area_m2"], high["drag_coefficient"])
    result = dict(
        schema="amps-goce-drag-area-decomposition/1",
        interpretation=CAUTION,
        force_axis="spacecraft-relative gas flow, expressed in AMPS mesh axes",
        observed_quantity="Measured acceleration does not enter the drag-area calculation.",
        models=list(MODELS), epochs=len(CASES), model_epoch_rows=len(rows), species_rows=len(species),
        difference_rows=len(changes), mesh_sha256=mesh_hash, input_report_sha256=report_hash,
        script_sha256=sha256(Path(__file__)), geos_version=geos_version,
        maximum_raster_minus_union_absolute_percent=max(abs(r["raster_minus_union_percent"]) for r in rows),
        maximum_product_closure_error_m2=max(abs(r["projected_area_m2"] * r["drag_coefficient"] - r["drag_area_m2"]) for r in rows),
        arc_start_utc=rows[0]["utc"], arc_end_utc=rows[len(CASES) - 1]["utc"],
        dria_projection_extrema=dict(
            minimum=low, maximum=high, drag_area_change_m2=high["drag_area_m2"] - low["drag_area_m2"],
            projected_area_term_m2=area_term, drag_coefficient_term_m2=cd_term,
        ),
    )
    (args.output / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
