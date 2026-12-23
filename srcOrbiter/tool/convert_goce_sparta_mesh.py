#!/usr/bin/env python3
"""Audit the released TU Delft GOCE STL and serialize the AMPS BDF subset."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from io import BytesIO
from itertools import combinations
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from audit_goce_sparta_reference import STL, digest, read_stl_facets
from goce_drag_area_decomposition import geos_silhouette_areas


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def edges(triangle):
    return zip(triangle, (*triangle[1:], triangle[0]))


def read_geometry(blob):
    """Deduplicate only identical decimal coordinates and keep source face order."""
    ids, faces = {}, []
    for supplied_normal, vertices in read_stl_facets(blob, Fraction):
        a, b, c = vertices
        nn = cross(subtract(b, a), subtract(c, a))
        if dot(nn, supplied_normal) <= 0:
            raise ValueError("Degenerate facet or STL normal opposed to winding")
        faces.append(tuple(ids.setdefault(point, len(ids)) for point in vertices))
    if not faces or len({frozenset(face) for face in faces}) != len(faces):
        raise ValueError("Empty mesh or duplicate facet")
    return tuple(ids), tuple(faces)


def components(graph):
    pending = set(graph)
    while pending:
        stack = [pending.pop()]
        part = []
        while stack:
            node = stack.pop()
            part.append(node)
            neighbors = graph[node] & pending
            pending.difference_update(neighbors)
            stack.extend(neighbors)
        yield part


def topology(points, triangles):
    """Report oriented edge manifoldness and the link of each vertex."""
    incidence = defaultdict(list)
    links = defaultdict(lambda: defaultdict(set))
    for i, face in enumerate(triangles):
        for a, b, c in (face, (*face[1:], face[0]), (face[2], *face[:2])):
            links[a][b].add(c)
            links[a][c].add(b)
            incidence[tuple(sorted((a, b)))].append((i, a < b))
    adjacency = {i: set() for i in range(len(triangles))}
    winding_conflicts = 0
    for items in incidence.values():
        if len(items) == 2:
            (i, forward), (j, other) = items
            adjacency[i].add(j)
            adjacency[j].add(i)
            winding_conflicts += forward == other
    # The link of each manifold vertex in a closed triangular surface is
    # one cycle. Edge counts alone would accept two shells joined at a point.
    bad_links = [node + 1 for node, graph in links.items()
                 if any(len(neighbors) != 2 for neighbors in graph.values())
                 or len(list(components(graph))) != 1]
    volume = [sum(dot(points[a], cross(points[b], points[c])) for a, b, c in (
        triangles[i] for i in part)) / 6 for part in components(adjacency)]
    return {
        "facets": len(triangles), "vertices": len(points), "edges": len(incidence),
        "edge_incidence": dict(sorted(Counter(len(items) for items in incidence.values()).items())),
        "two_face_winding_conflicts": winding_conflicts,
        "nonmanifold_vertices_1_based": sorted(bad_links),
        "component_signed_volume_native_cubed": list(map(float, volume)),
        "euler_characteristic": len(points) - len(incidence) + len(triangles),
    }


def boxes_overlap(a, b):
    return all(lo <= other_hi and other_lo <= hi
               for (lo, hi), (other_lo, other_hi) in zip(a, b))


def plane_cut(triangle, distances, axis):
    """Project the exact slice of a triangle by a plane onto one line coordinate."""
    values = [p[axis] for p, d in zip(triangle, distances) if d == 0]
    for (p, q), (u, v) in zip(edges(triangle), edges(distances)):
        if u * v < 0:
            values.append(Fraction(u * q[axis] - v * p[axis], u - v))
    return (min(values), max(values)) if values else None


def cross2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def on_segment(p, a, b):
    return cross2(subtract(p, a), subtract(b, a)) == 0 and all(
        min(x, y) <= z <= max(x, y) for x, y, z in zip(a, b, p)
    )


def inside(p, triangle):
    sides = [cross2(subtract(b, a), subtract(p, a)) for a, b in edges(triangle)]
    return min(sides) >= 0 or max(sides) <= 0


def edge_crossing(a, b, c, d):
    """Yield a nonparallel crossing; collinear overlaps have endpoint witnesses."""
    u, v, w = subtract(b, a), subtract(d, c), subtract(c, a)
    denominator = cross2(u, v)
    if denominator:
        t = Fraction(cross2(w, v), denominator)
        s = Fraction(cross2(w, u), denominator)
        if 0 <= t <= 1 and 0 <= s <= 1:
            yield tuple(x + t * dx for x, dx in zip(a, u))


def beyond_shared_contact(a, b, na, nb, common):
    """Identify exact intersections outside the allowed common simplex.

    A valid mesh pair may touch only at its shared indexed vertex or edge.
    For nonparallel planes the intersection lies on their common line. One
    coordinate along that line is injective, so interval overlap suffices.
    For coplanar planes, the intersection polygon has vertices among the
    in-triangle endpoints and edge crossings. Its convexity means checking
    these witnesses suffices even if some edges are exactly collinear.
    """
    line = cross(na, nb)
    qdist = [dot(na, subtract(q, a[0])) for q in b]
    if any(line):
        if min(qdist) > 0 or max(qdist) < 0:
            return False
        pdist = [dot(nb, subtract(p, b[0])) for p in a]
        axis = max(range(3), key=lambda i: abs(line[i]))
        qa, pa = plane_cut(b, qdist, axis), plane_cut(a, pdist, axis)
        if pa is None or qa is None:
            return False
        low, high = max(pa[0], qa[0]), min(pa[1], qa[1])
        if low > high:
            return False
        valid = [p[axis] for p in common]
        return not valid or low < min(valid) or high > max(valid)
    if qdist[0] != 0:
        return False  # parallel distinct planes
    drop = max(range(3), key=lambda i: abs(na[i]))

    def project(p):
        return tuple(x for i, x in enumerate(p) if i != drop)

    a, b, common = (tuple(map(project, vertices)) for vertices in (a, b, common))

    def allowed(p):
        if len(common) == 2:
            return on_segment(p, *common)
        return len(common) == 1 and p == common[0]

    return (any(inside(p, b) and not allowed(p) for p in a)
            or any(inside(p, a) and not allowed(p) for p in b)
            or any(not allowed(p) for x, y in edges(a) for z, w in edges(b)
                   for p in edge_crossing(x, y, z, w)))


def intersections(points, faces):
    """Check broad-phase boxes, then use exact integer/rational predicates.

    The finite decimal STL coordinates admit a common integer scale. Bounds
    are inclusive so zero-width contact also reaches the exact predicates.
    """
    denominator = 1
    for p in points:
        for v in p:
            denominator *= v.denominator // math.gcd(denominator, v.denominator)
    vertices = [tuple(int(x * denominator) for x in p) for p in points]
    triangles = [tuple(vertices[v] for v in f) for f in faces]
    boxes = [tuple((min(a), max(a)) for a in zip(*t)) for t in triangles]
    normals = [cross(subtract(b, a), subtract(c, a)) for a, b, c in triangles]
    order = sorted(range(len(faces)), key=lambda i: boxes[i][0][0])
    active = []
    candidates, bad = 0, []
    for i in order:
        active = [j for j in active if boxes[j][0][1] >= boxes[i][0][0]]
        for j in active:
            if boxes_overlap(boxes[i], boxes[j]):
                candidates += 1
                common = [vertices[v] for v in faces[i] if v in faces[j]]
                if beyond_shared_contact(triangles[i], triangles[j], normals[i], normals[j], common):
                    bad.append(tuple(sorted((i + 1, j + 1))))
        active.append(i)
    return {"aabb_candidate_pairs": candidates, "invalid_intersection_pairs_1_based": sorted(bad)}


def decimal_text(value):
    # Inputs are printed decimals and the permitted transform multiplies
    # or adds terminating decimals. Emit exact decimal coordinates.
    with localcontext() as context:
        context.prec = len(str(abs(value.numerator))) + value.denominator.bit_length() + 8
        number = Decimal(value.numerator) / Decimal(value.denominator)
        if Fraction(number) != value:
            raise ValueError("Coordinate is not a terminating decimal")
        return str(number)


def bdf_text(points, faces):
    """Emit the space-delimited subset written by the AMPS mesh library."""
    lines = ["$ March and TU Delft GOCE sag50, CC BY-NC-SA 4.0, see conversion receipt"]
    for i, p in enumerate(points, 1):
        x, y, z = map(decimal_text, p)
        lines.extend((f"GRID* {i} 0 {x} {y}", f"* {z}"))
    # No material assignment is distributed with the STL. PID 1 is the
    # placeholder for a uniform wall, not a physical coating identifier.
    lines.extend(f"CTRIA3 {i} 1 {a+1} {b+1} {c+1}" for i, (a, b, c) in enumerate(faces, 1))
    return "\n".join(lines + ["ENDDATA", ""])


def read_bdf(path):
    lines = iter(path.read_text(encoding="ascii").splitlines())
    if not next(lines).startswith("$"):
        raise ValueError("Missing BDF title")
    points, faces = [], []
    for line in lines:
        fields = line.split()
        if fields[0] == "GRID*" and not faces:
            cont = next(lines).split()
            if (len(fields) != 5 or fields[1:3] != [str(len(points) + 1), "0"]
                    or len(cont) != 2 or cont[0] != "*"):
                raise ValueError("Unexpected BDF node record")
            points.append(tuple(map(Fraction, (*fields[3:], cont[1]))))
        elif fields[0] == "CTRIA3":
            if len(fields) != 6 or fields[1:3] != [str(len(faces) + 1), "1"]:
                raise ValueError("Unexpected BDF face record")
            faces.append(tuple(int(v) - 1 for v in fields[3:]))
        elif fields == ["ENDDATA"] and not list(lines):
            return tuple(points), tuple(faces)
        else:
            raise ValueError("Unexpected AMPS BDF record")
    raise ValueError("Missing BDF ENDDATA")


def transform_points(points, metres, axes, origin):
    """Allow a documented right-handed signed permutation and explicit origin."""
    if len(axes) != 3 or any(axis not in {"x", "y", "z", "-x", "-y", "-z"} for axis in axes):
        raise ValueError("Expected three signed input axes")
    order = tuple("xyz".index(a[-1]) for a in axes)
    signs = tuple(-1 if a[0] == "-" else 1 for a in axes)
    inversions = sum(i > j for i, j in combinations(order, 2))
    if sorted(order) != [0, 1, 2] or (-1)**inversions * math.prod(signs) != 1:
        raise ValueError("Expected a right-handed axis permutation")
    if metres <= 0 or len(origin) != 3:
        raise ValueError("Expected a positive length scale and three origin coordinates")
    return tuple(tuple(metres * sign * (p[i] - origin[i])
                       for i, sign in zip(order, signs)) for p in points)


def projections(points, faces):
    mesh = np.asarray([[points[i] for i in face] for face in faces], dtype=float)
    directions = {axis: v for axis, v in zip("xyz", np.eye(3))}
    directions["diagonal"] = np.ones(3) / math.sqrt(3)
    areas, geos_version = geos_silhouette_areas(mesh, directions)
    return areas, geos_version


def shell_ready(mesh_topology, intersection_report):
    return (list(mesh_topology["edge_incidence"]) == [2]
            and not mesh_topology["two_face_winding_conflicts"]
            and not mesh_topology["nonmanifold_vertices_1_based"]
            and len(mesh_topology["component_signed_volume_native_cubed"]) == 1
            and mesh_topology["component_signed_volume_native_cubed"][0] > 0
            and not intersection_report["invalid_intersection_pairs_1_based"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Original GOCE geometry ZIP")
    parser.add_argument("output", type=Path, help="Fresh output directory")
    parser.add_argument("--metres-per-native-unit", type=Decimal)
    parser.add_argument("--body-axes", help="Signed native axes defining body X,Y,Z, comma separated")
    parser.add_argument("--native-origin", help="Native coordinates of body origin, comma separated")
    parser.add_argument("--transform-source", help="Reference identifying the supplied transform")
    args = parser.parse_args()
    transform = (args.metres_per_native_unit, args.body_axes, args.native_origin, args.transform_source)
    if any(v is not None for v in transform) and any(v is None for v in transform):
        parser.error("SI output requires scale, signed axes, native origin and source together")
    archive = args.archive.read_bytes()
    with ZipFile(BytesIO(archive)) as source:
        bad = source.testzip()
        if bad is not None:
            raise ValueError(f"Archive CRC failed for {bad}")
        stl = source.read(STL)
        license_text = source.read("GOCE_2019/License_CC_BY-NC-SA_4.txt")
        attribution = source.read("GOCE_2019/License.txt")
    points, faces = read_geometry(stl)
    metres = None
    if args.metres_per_native_unit is not None:
        if not args.transform_source.strip():
            parser.error("An SI conversion requires a nonempty source")
        scale = Fraction(args.metres_per_native_unit)
        axes = args.body_axes.split(",")
        origin = tuple(Fraction(Decimal(v)) for v in args.native_origin.split(","))
        metres = transform_points(points, scale, axes, origin)
    result = {
        "archive": str(args.archive.resolve()), "archive_sha256": digest(archive),
        "source_member": STL, "source_member_sha256": digest(stl),
        "topology": topology(points, faces), "intersections": intersections(points, faces),
        "bounds_native": [[float(min(a)), float(max(a))] for a in zip(*points)],
    }
    ready = shell_ready(result["topology"], result["intersections"])
    result["closed_oriented_embedded_shell"] = ready
    result["projection_area_native_squared"], result["geos_version"] = projections(points, faces)
    args.output.mkdir(parents=True)
    (args.output / "License_CC_BY-NC-SA_4.txt").write_bytes(license_text)
    (args.output / "License.txt").write_bytes(attribution)
    native = args.output / "goce-sag50-native.bdf"
    native.write_text(bdf_text(points, faces), encoding="ascii")
    if read_bdf(native) != (points, faces):
        raise ValueError("Native BDF conversion changed geometry or winding")
    result["native_bdf_sha256"] = digest(native.read_bytes())
    result["native_bdf_usage"] = "geometry audit only, STL frame and original units"
    if ready and metres is not None:
        si = args.output / "goce-sag50-metres.bdf"
        si.write_text(bdf_text(metres, faces), encoding="ascii")
        if read_bdf(si) != (metres, faces):
            raise ValueError("Metre BDF conversion changed transformed geometry or winding")
        result["supplied_transform"] = {
            "metres_per_native_unit": str(args.metres_per_native_unit), "body_axes": axes,
            "native_origin": list(map(decimal_text, origin)), "source": args.transform_source,
            "metre_bdf_sha256": digest(si.read_bytes()),
            "projected_area_m2": projections(metres, faces)[0],
        }
    (args.output / "mesh-audit.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return 0 if ready else 1


if __name__ == "__main__":
    raise SystemExit(main())
