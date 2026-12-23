#!/usr/bin/env python3
"""Create the exact finite closed V-groove fixtures used by V7."""

import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

import goce_drifting_slab as slab


def geometry(angle):
    if angle not in (60, 90):
        raise ValueError("The V7 protocol declares 60° and 90° grooves")
    s, c = math.sin(math.radians(angle / 2)), math.cos(math.radians(angle / 2))
    thickness = 0.1
    # Each inner panel is one metre wide. Offset the side wall normal by
    # the thickness and intersect those two planes at the lower miter.
    section = ((-s, c), (0, 0), (s, c), (s+thickness*c, c-thickness*s),
               (0, -thickness/s), (-s-thickness*c, c-thickness*s))
    xyz = [(x, y, z) for y in (-0.75, 0.75) for x, z in section]
    fields = [[f"{v:.12g}" for v in row] for row in xyz]
    xyz = np.array(fields, dtype=float)
    triangles = []
    labels = []

    def quad(vertices, label):
        a, b, c, d = vertices
        triangles.extend(((a, b, c), (a, c, d)))
        labels.extend((label, label))

    side_names = ("inner_left", "inner_right", "right_lip", "outer_right", "outer_left", "left_lip")
    for i, side in enumerate(side_names):
        j = (i+1) % 6
        quad((i, j, j+6, i+6), side)
    # The end polygon is concave. Split it at the line from the inner
    # valley to the outer miter and triangulate each convex end region.
    for end in ((0, 1, 4, 5), (1, 2, 3, 4)):
        quad(end[::-1], "negative_y_end")
        quad(tuple(v+6 for v in end), "positive_y_end")
    triangle_points = xyz[np.array(triangles)]
    normal_area2 = np.cross(triangle_points[:, 1] - triangle_points[:, 0], triangle_points[:, 2] - triangle_points[:, 0])
    norm = np.linalg.norm(normal_area2, axis=1)
    edge_use = Counter((a, b) for i, j, k in triangles for a, b in ((i, j), (j, k), (k, i)))
    if min(norm) <= 0 or any(n != 1 or edge_use[(b,a)] != 1 for (a,b), n in edge_use.items()):
        raise ValueError("Groove surface must be closed, consistently oriented and nondegenerate")
    volume = float(np.sum(np.einsum("ij,ij->i", triangle_points[:, 0], normal_area2))) / 6
    # Each miter adds half a triangle with thickness t and length t*c/s
    # beyond the square-cut panel. Include the two triangles in the volume.
    expected_volume = 1.5 * (2*thickness + thickness**2*c/s)
    if not math.isclose(volume, expected_volume, rel_tol=1e-10):
        raise ValueError("Triangulated volume differs from the two mitered finite slabs")
    normals = normal_area2 / norm[:, None]
    if not math.isclose(float(normals[0] @ normals[2]), -math.cos(math.radians(angle)), abs_tol=1e-11):
        raise ValueError("The inward-panel normals imply the wrong angle")
    cards = [f"$ Closed V7 groove, included angle {angle} degrees, metres"]
    for i, (x, y, z) in enumerate(fields, 1):
        cards.extend((f"GRID*   {i:<16}{0:<16}{x:<16}{y:<16}", f"*       {z:<16}"))
    for i, (a, b, c) in enumerate(triangles, 1):
        cards.append(f"CTRIA3  {i:<8}{1:<8}{a+1:<8}{b+1:<8}{c+1:<8}")
    fixture = dict(angle_deg=angle, points_m=xyz.tolist(), triangles_m=triangle_points.tolist(),
                   triangles_0based=triangles, face_roles=labels,
                   area_m2=(norm/2).tolist(), outward_normals=normals.tolist(), volume_m3=volume)
    return "\n".join(cards)+"\n", fixture


def write(output):
    output.mkdir(parents=True)
    for angle in (60, 90):
        cards, fixture = geometry(angle)
        path = output / f"groove-{angle}.bdf"
        path.write_text(cards)
        fixture["mesh_sha256"] = slab.digest(path)
        mass = slab.MASS["O_NRLMSIS"]
        fixture.update(temperature_k=slab.GAS_K, wall_temperature_k=slab.WALL_K,
                       number_density_m3=slab.DENSITY, species="O_NRLMSIS", mass_kg=mass,
                       boltzmann_j_k=slab.KB, velocity_m_s=[0,0,-5*math.sqrt(2*slab.KB*slab.GAS_K/mass)],
                       models=["specular", "diffuse"])
        slab.write_json(output / f"groove-{angle}.json", fixture)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("output", type=Path)
    write(arg.parse_args().output.resolve())
