#!/usr/bin/env python3
"""Summarize the signed drag carried by native Orbiter surface facets."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np


AXES = "xyz"
INCIDENCE_EDGES = (0, 30, 60, 90, 120, 150, 180)


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_sample(plots, output_number):
    """Use the native force record to recover the sample and flow direction."""
    path = plots / "force-history.jsonl"
    history = [json.loads(line) for line in path.read_text().splitlines()]
    if not history:
        raise ValueError(f"No force history in {path}")
    target = history[-1]["output_number"] if output_number is None else output_number
    selected = [row for row in history if row["output_number"] == target]
    if len(selected) != 1 or selected[0]["total"]["hits"] <= 0:
        raise ValueError(f"Expected one populated force sample for output {target}")
    return selected[0]


def read_facets(plots, sample):
    geometry_path = plots / "facet-geometry.csv"
    digest = hashlib.sha256(geometry_path.read_bytes()).hexdigest()
    with geometry_path.open(newline="") as stream:
        geometry = list(csv.DictReader(stream))
    facets = {int(row["face_index"]): row for row in geometry}
    if not facets or len(facets) != len(geometry):
        raise ValueError("Expected unique native facet IDs")

    gases = {row["name"] for row in sample["species"]}
    forces = {index: {} for index in facets}
    with (plots / "facet-forces.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["output_number"]) != sample["output_number"]:
                continue
            face, species = int(row["face_index"]), row["species"]
            if (int(row["sample_length_iterations"]) != sample["sample_length_iterations"]
                    or row["geometry_sha256"] != digest):
                raise ValueError("Facet force sample and native geometry do not match")
            if face not in forces or species not in gases or species in forces[face]:
                raise ValueError(f"Unexpected facet/species row {face}, {species}")
            forces[face][species] = row
    if any(set(group) != gases for group in forces.values()):
        raise ValueError("The selected sample does not contain every facet/species pair")
    return facets, forces, digest


def surface_summary(facets, forces, sample):
    """Project each additive force onto the same relative-flow unit vector."""
    velocity = np.array(sample["inflow"]["velocity_m_s"])
    speed = np.linalg.norm(velocity)
    if not math.isfinite(speed) or speed <= 0:
        raise ValueError("Force sample requires a finite nonzero relative flow")
    flow = velocity / speed
    surface, triangles = [], []
    for index in sorted(facets):
        facet = facets[index]
        normal = np.array([float(facet[f"n{a}"]) for a in AXES])
        area = float(facet["area_m2"])
        if (not math.isfinite(area) or area <= 0
                or not math.isclose(np.linalg.norm(normal), 1.0, abs_tol=1e-12)):
            raise ValueError(f"Invalid native area or normal on facet {index}")
        vertices = [[float(facet[f"{a}{i}_m"]) for a in AXES] for i in range(3)]
        if not np.isfinite(vertices).all():
            raise ValueError(f"Invalid vertex on facet {index}")
        triangles.append(vertices)
        rows = list(forces[index].values())
        hits = [int(row["hits"]) for row in rows]
        if min(hits) < 0:
            raise ValueError(f"Invalid wall hit count on facet {index}")

        def drag(prefix):
            mean_force = [math.fsum(float(row[f"{prefix}f{a}_N"]) for row in rows) for a in AXES]
            return float(flow @ mean_force)

        drag_force = drag("")
        # Incidence is relative to uniform upstream velocity. Actual impact
        # velocities can differ because of thermal motion and prior contacts.
        incidence = math.degrees(math.acos(float(np.clip(-(flow @ normal), -1.0, 1.0))))
        surface.append(dict(face_index=index, attribute=int(facet["attribute"]),
                            area_m2=area, nominal_incidence_deg=incidence, hits=sum(hits),
                            drag_N=drag_force, normal_drag_N=drag("normal_"),
                            tangential_drag_N=drag("tangential_"),
                            drag_force_per_area_Pa=drag_force / area))

    count = sum(row["hits"] for row in surface)
    total = math.fsum(row["drag_N"] for row in surface)
    if count != sample["total"]["hits"]:
        raise ValueError("Facet hit count differs from the native force record")
    # Different orders of floating-point addition can change the two
    # results slightly. Bound them by the count and absolute signed terms.
    scale = [math.fsum(r["abs_momentum_rate_sum_N"][i] for r in sample["species"])
             for i in range(3)]
    projected_scale = math.fsum(abs(a) * x for a, x in zip(flow, scale))
    projected_scale /= sample["sample_length_iterations"]
    error = abs(total - sample["total"]["drag_N"])
    tolerance = 8 * (count + len(surface)) * np.finfo(float).eps * projected_scale
    if not math.isfinite(error) or not math.isfinite(tolerance) or error > tolerance:
        raise ValueError(f"Facet drag residual {error} N exceeds {tolerance} N")
    return surface, np.array(triangles), flow, error


def incidence_summary(surface):
    bins = []
    for low, high in zip(INCIDENCE_EDGES, INCIDENCE_EDGES[1:]):
        selected = [r for r in surface if low <= r["nominal_incidence_deg"]
                    and (r["nominal_incidence_deg"] < high or high == 180)]
        row = dict(start_deg=low, end_deg=high, facets=len(selected))
        for field in ("area_m2", "hits", "drag_N", "normal_drag_N", "tangential_drag_N"):
            row[field] = sum(r[field] for r in selected) if field == "hits" else math.fsum(
                r[field] for r in selected)
        bins.append(row)
    return bins


def make_figures(output, surface, triangles, flow, bins, case):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize

    def save(fig, key):
        for suffix in ("png", "eps"):
            fig.savefig(output / f"{key}.{suffix}", dpi=300, bbox_inches="tight")
        plt.close(fig)

    values = np.array([row["drag_force_per_area_Pa"] for row in surface]) * 1e3
    limit = np.max(np.abs(values))
    if not math.isfinite(limit):
        raise ValueError("The facet drag map contains a nonfinite load")
    if limit == 0:
        limit = 1.0  # Display an all-zero field at the lower end of the color scale.
    cmap = plt.get_cmap("RdBu_r" if np.min(values) < 0 else "viridis")
    scale = Normalize(-limit if np.min(values) < 0 else 0, limit)
    points = triangles - (triangles.min(axis=(0, 1)) + triangles.max(axis=(0, 1))) / 2
    fig, plot_axes = plt.subplots(1, 2, figsize=(9.0, 3.5))
    fig.subplots_adjust(left=0.035, right=0.85, bottom=0.07, top=0.83, wspace=0.10)
    fig.suptitle(f"Facet drag per unit surface area — {case}")
    for panel, (ax, (elevation, azimuth)) in enumerate(zip(plot_axes, ((24, -66), (-24, 114)))):
        el, az = np.deg2rad([elevation, azimuth])
        outward = np.array([np.cos(el)*np.cos(az), np.cos(el)*np.sin(az), np.sin(el)])
        right = np.array([-np.sin(az), np.cos(az), 0])
        screen = np.stack((right, np.cross(outward, right)), axis=1)
        vertices = points @ screen
        # Draw more distant facets first in each orthographic view. The
        # CSV records every facet, including those hidden in both views.
        order = np.argsort(points.mean(axis=1) @ outward, kind="stable")
        ax.add_collection(PolyCollection(vertices[order], facecolors=cmap(scale(values[order])),
                                         edgecolors="0.38", linewidths=0.30))
        limits = np.max(np.abs(vertices), axis=(0, 1)) * [1.08, 1.38]
        limits = np.maximum(limits, 0.10 * np.max(limits))
        ax.set(xlim=(-limits[0], limits[0]), ylim=(-limits[1], limits[1]),
               aspect="equal", title="View A" if panel == 0 else "Opposite view")
        ax.set_axis_off()
        if panel == 0:
            # Positions in projected metres. The arrow only indicates the
            # screen-plane direction of gas motion. The scale is separate.
            start = limits * [-0.72, -0.85]
            direction = flow @ screen
            end = start + 0.18 * limits[0] * direction
            ax.annotate("", xy=end, xytext=start, arrowprops={"arrowstyle": "->", "color": "0.15"})
            ax.text(-0.90*limits[0], start[1]-0.09*limits[1], "Relative flow", fontsize=8)
            span = limits[0] / 2
            metres = 10**math.floor(math.log10(span))
            ax.plot([limits[0]-metres, limits[0]], [start[1]]*2, color="0.15", lw=1.1)
            ax.text(limits[0]-metres/2, start[1]-0.09*limits[1], f"{metres:g} m",
                    ha="center", fontsize=8)
    colors = ScalarMappable(norm=scale, cmap=cmap)
    colors.set_array(values)
    fig.colorbar(colors, cax=fig.add_axes([0.88, 0.24, 0.018, 0.45]), label="Signed drag / area (mPa)")
    save(fig, "facet-drag-map")

    fig, ax = plt.subplots(figsize=(7.0, 4.2), constrained_layout=True)
    lows = np.array(INCIDENCE_EDGES[:-1])
    for offset, key, label in ((7.5, "normal_drag_N", "Normal"),
                               (22.5, "tangential_drag_N", "Tangential")):
        ax.bar(lows + offset, [1e3 * r[key] for r in bins], width=13, label=label)
    ax.axhline(0, color="0.3", lw=0.7)
    ax.set(xticks=INCIDENCE_EDGES, xlim=(0, 180), xlabel="Nominal incidence (degrees from normal)",
           ylabel="Signed drag contribution (mN)", title=f"Facet force by upstream incidence — {case}")
    ax.legend(frameon=False)
    save(fig, "facet-drag-incidence")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plots", type=Path, help="AMPS PT/plots directory")
    parser.add_argument("output", type=Path, help="New report directory")
    parser.add_argument("--output-number", type=int, help="Use this sample instead of the final one")
    args = parser.parse_args()
    sample = read_sample(args.plots, args.output_number)
    facets, forces, digest = read_facets(args.plots, sample)
    surface, triangles, flow, error = surface_summary(facets, forces, sample)
    bins = incidence_summary(surface)
    args.output.mkdir()
    write_csv(args.output / "facet-drag.csv", surface)
    write_csv(args.output / "facet-drag-incidence.csv", bins)
    case = (sample["runtime_input"] or {}).get("case") or "Orbiter"
    receipt = dict(case=case, output_number=sample["output_number"],
                   sample_length_iterations=sample["sample_length_iterations"],
                   geometry_sha256=digest, upstream_unit_mesh=flow.tolist(),
                   hits=sample["total"]["hits"], total_drag_N=sample["total"]["drag_N"],
                   facet_sum_residual_N=error, incidence_edges_deg=INCIDENCE_EDGES)
    (args.output / "summary.json").write_text(json.dumps(receipt, indent=2) + "\n")
    make_figures(args.output, surface, triangles, flow, bins, case)


if __name__ == "__main__":
    main()
