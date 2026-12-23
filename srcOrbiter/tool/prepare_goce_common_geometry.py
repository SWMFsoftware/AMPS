#!/usr/bin/env python3
"""Prepare and check the common AMPS–SPARTA controlled GOCE geometry."""

import argparse
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import struct

from convert_goce_sparta_mesh import cross, dot, intersections, projections, shell_ready, subtract, topology


REPO = Path(__file__).resolve().parents[2]
SOURCE = Path("input/goce-flight/goce.bdf")
SOURCE_SHA256 = "9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277"
SOURCE_STL_SHA256 = "5ab7df1cae7a5018babf7d965b765111a7aca9427482433bc311a216cf70d536"
AMPS_BDF = "goce.bdf"
SPARTA_SURFACE = "goce.sparta"
SPARTA_DECK = "in.geometry"
SPARTA_BOX = (-4, 4, -2.25, 2.25, -2.25, 2.25)
SPARTA_GRID = (17, 9, 9)
# Absolute clearance above roundoff from accumulation over the smoke grid
# and the native log's 15-significant-digit output of the flow volumes.
SPARTA_VOLUME_TOLERANCE_M3 = 1e-9
AMPS_NORMAL_TOLERANCE = 1e-12

# No particle species, inflow or wall collision commands are used. The open
# box and grid only exercise SPARTA's surface-to-grid mapping and inside
# classification. Their extents enclose the pinned metre mesh.
SPARTA_SMOKE = f"""# Geometry-only GOCE import and readback
seed 12345
dimension 3
units si
boundary o o o
create_box {' '.join(map(str, SPARTA_BOX))}
create_grid {' '.join(map(str, SPARTA_GRID))}
read_surf {SPARTA_SURFACE}
write_surf sparta-readback.surf points yes
"""


@dataclass(frozen=True)
class Surface:
    # Coordinates are exact finite decimals in metres in the original BDF
    # frame. Triangles use zero-based indices into that coordinate array.
    points: tuple
    faces: tuple

    def ordered_facets(self):
        return tuple(tuple(self.points[i] for i in face) for face in self.faces)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def coordinates(fields):
    point = tuple(map(Decimal, fields))
    if not all(value.is_finite() for value in point):
        raise ValueError("Nonfinite vertex coordinate")
    return point


def read_bdf(data):
    """Read the project's long GRID*/CTRIA3 dialect, including sparse GRID IDs."""
    header, *body = data.decode("ascii").splitlines()
    if not header.startswith("$"):
        raise ValueError("Expected a BDF title comment")
    rows = iter(body)
    nodes, points, triangles, properties = {}, [], {}, []
    for row in rows:
        fields = row.split()
        if len(fields) == 5 and fields[0] == "GRID*" and not triangles:
            node = int(fields[1])
            continuation = next(rows, "").split()
            if (node <= 0 or node in nodes or fields[2] != "0"
                    or len(continuation) != 2 or continuation[0] != "*"):
                raise ValueError(f"Invalid BDF GRID record: {row}")
            nodes[node] = len(points)
            points.append(coordinates((*fields[3:], continuation[1])))
        elif len(fields) == 6 and fields[0] == "CTRIA3":
            element, pid, *vertices = map(int, fields[1:])
            if element <= 0 or element in triangles or not all(v in nodes for v in vertices):
                raise ValueError(f"Invalid BDF CTRIA3 record: {row}")
            triangles[element] = tuple(nodes[v] for v in vertices)
            properties.append(pid)
        elif fields == ["ENDDATA"] and not list(rows) and points and triangles:
            return Surface(tuple(points), tuple(triangles.values())), tuple(properties)
        else:
            raise ValueError(f"Unexpected BDF record: {row}")
    raise ValueError("Missing BDF ENDDATA")


def sparta_text(surface):
    """Renumber only indices. Never deduplicate or round the coordinates."""
    lines = [
        "# AMPS GOCE BDF geometry in metres in its original Cartesian frame",
        "", f"{len(surface.points)} points", f"{len(surface.faces)} triangles",
        "", "Points", "",
    ]
    lines.extend(f"{i} {x} {y} {z}" for i, (x, y, z) in enumerate(surface.points, 1))
    lines.extend(("", "Triangles", ""))
    lines.extend(f"{i} {a+1} {b+1} {c+1}" for i, (a, b, c) in enumerate(surface.faces, 1))
    return "\n".join(lines) + "\n"


def read_sparta(data):
    """Read indexed SPARTA surfaces, including native write_surf output."""
    lines = iter(line.split() for line in data.decode("ascii").splitlines()
                 if line.strip() and not line.lstrip().startswith("#"))
    def size(label):
        fields = next(lines, [])
        if len(fields) != 2 or fields[1] != label or int(fields[0]) <= 0:
            raise ValueError(f"Invalid SPARTA {label} count")
        return int(fields[0])

    point_count, face_count = size("points"), size("triangles")
    if next(lines, []) != ["Points"]:
        raise ValueError("Missing SPARTA Points section")

    def section(count, name):
        # Both the input and our native readback use consecutive IDs. Treat
        # IDs as keys so file order does not affect readback comparisons.
        records = {}
        for _ in range(count):
            fields = next(lines, [])
            if len(fields) != 4:
                raise ValueError(f"Malformed SPARTA {name} record")
            index = int(fields[0])
            if not 1 <= index <= count or index in records:
                raise ValueError(f"Invalid SPARTA {name} identifier")
            records[index] = fields[1:]
        return (records[index] for index in range(1, count + 1))

    points = tuple(map(coordinates, section(point_count, "point")))
    if next(lines, []) != ["Triangles"]:
        raise ValueError("Missing SPARTA Triangles section")
    faces = tuple(tuple(int(index) - 1 for index in row)
                  for row in section(face_count, "triangle"))
    if any(min(face) < 0 or max(face) >= len(points) for face in faces) or list(lines):
        raise ValueError("Invalid SPARTA connectivity or trailing records")
    return Surface(points, faces)


def binary64(point):
    # Hex strings compare the actual parsed double, including signed zero.
    return tuple(float(value).hex() for value in point)


def compare_facets(source, target, name):
    expected, actual = source.ordered_facets(), target.ordered_facets()
    if len(actual) != len(expected):
        raise ValueError(f"{name} changed the triangle count")
    for face_id, (before, after) in enumerate(zip(expected, actual), 1):
        if tuple(map(binary64, before)) != tuple(map(binary64, after)):
            raise ValueError(f"{name} changed coordinates or winding of triangle {face_id}")


def measure_surface(surface):
    """Require an outward, embedded shell at source and binary64 precision."""
    if (len(set(surface.points)) != len(surface.points)
            or {i for face in surface.faces for i in face} != set(range(len(surface.points)))
            or len({frozenset(face) for face in surface.faces}) != len(surface.faces)):
        raise ValueError("Duplicate or unused vertex or duplicate triangle")
    audits = {}
    for name, convert in (("decimal", Fraction), ("binary64", lambda value: Fraction(float(value)))):
        points = tuple(tuple(map(convert, p)) for p in surface.points)
        if (len(set(points)) != len(points)
                or any(not any(cross(subtract(points[b], points[a]), subtract(points[c], points[a])))
                       for a, b, c in surface.faces)):
            raise ValueError(f"Degenerate surface at {name} precision")
        mesh_topology = topology(points, surface.faces)
        intersection_report = intersections(points, surface.faces)
        if not shell_ready(mesh_topology, intersection_report):
            raise ValueError(f"Expected a closed outward embedded shell at {name} precision. "
                             f"{mesh_topology} {intersection_report}")
        mesh_topology["component_signed_volume_m3"] = mesh_topology.pop(
            "component_signed_volume_native_cubed")
        audits[name] = {"topology": mesh_topology, "intersections": intersection_report}

    points = tuple(tuple(map(float, point)) for point in surface.points)
    areas, outside_distances = [], []
    for a, b, c in surface.faces:
        normal = cross(subtract(points[b], points[a]), subtract(points[c], points[a]))
        norm = math.hypot(*normal)
        areas.append(norm / 2)
        # Every outward plane would support a convex solid. A positive
        # distance on the scale of the body records resolved concavity.
        outside_distances.append(max(dot(normal, subtract(p, points[a])) for p in points) / norm)
    silhouette, geos_version = projections(points, surface.faces)
    return {
        "exact_predicates": audits,
        "bounds_m": [[str(min(axis)), str(max(axis))] for axis in zip(*surface.points)],
        "surface_area_m2": math.fsum(areas),
        "minimum_facet_area_m2": min(areas),
        "max_vertex_distance_outside_outward_facet_plane_m": max(outside_distances),
        "silhouette_m2": silhouette,
        "silhouette_geos_version": geos_version.strip(),
    }


def canonical_source(data):
    if sha256(data) != SOURCE_SHA256:
        raise ValueError(f"Expected the pinned {SOURCE} SHA-256")
    return read_bdf(data)


def check_source_stl(surface, data):
    """Check the archived upstream binary STL without depending on its facet order."""
    if sha256(data) != SOURCE_STL_SHA256:
        raise ValueError("Expected Monteiro et al.'s pinned goce.STL SHA-256")
    count, = struct.unpack_from("<I", data, 80)
    records = struct.Struct("<12fH")
    if len(data) != 84 + count * records.size:
        raise ValueError("Inconsistent binary STL record count")

    def oriented(face):
        # A cyclic shift preserves winding. Do not admit reversed winding.
        return min(face[i:] + face[:i] for i in range(3))

    stl = Counter(oriented((row[3:6], row[6:9], row[9:12])) for row in records.iter_unpack(data[84:]))
    # STL coordinates were stored in binary32. Test comparison at that
    # source precision without rounding either exported solver geometry.
    point = struct.Struct("<3f")
    bdf = Counter(oriented(tuple(point.unpack(point.pack(*map(float, p))) for p in face))
                  for face in surface.ordered_facets())
    if stl != bdf:
        raise ValueError("Pinned BDF and upstream STL differ in vertices or winding at binary32")
    return {
        "published_source": "https://github.com/MatildeM611/Aerodynamic-Models/blob/main/goce.STL",
        "goce_stl_sha256": SOURCE_STL_SHA256,
        "oriented_facets_identical_at_stl_binary32": count,
    }


def check_sparta_grid(surface, stdout):
    """Check SPARTA's imported shell and its cut-cell gas volume."""
    volumes = re.findall(r"^\s*(\S+) (\S+) = cell-wise and global flow volume$", stdout, re.M)
    overlaps = re.findall(
        r"^\s*(\d+) (\d+) = cells overlapping surfs, overlap cells with unmarked corner pts$",
        stdout, re.M,
    )
    cells = re.findall(r"^\s*(\d+) (\d+) (\d+) = cells outside/inside/overlapping surfs$",
                       stdout, re.M)
    if len(volumes) != 1 or len(overlaps) != 1 or len(cells) != 1:
        raise ValueError("Expected a single SPARTA surface mapping report on stdout")
    outside, inside, overlap = map(int, cells[0])
    cut_cells, unmarked_corners = map(int, overlaps[0])
    if (min(outside, inside, overlap) <= 0 or outside + inside + overlap != math.prod(SPARTA_GRID)
            or cut_cells != overlap or unmarked_corners):
        raise ValueError("Incomplete SPARTA smoke grid classification")

    # The oracle integrates oriented tetrahedra against the origin using
    # the exact BDF decimals, independently of SPARTA's cut-cell algorithm.
    signed_solid_volume = sum(dot(a, cross(b, c)) for a, b, c in (
        tuple(tuple(map(Fraction, point)) for point in face)
        for face in surface.ordered_facets()
    )) / 6
    expected = math.prod(hi - lo for lo, hi in zip(SPARTA_BOX[::2], SPARTA_BOX[1::2]))
    expected = float(Fraction(expected) - signed_solid_volume)
    cellwise, global_flow = map(float, volumes[0])
    errors = [abs(volume - expected) for volume in (cellwise, global_flow)]
    if not all(error <= SPARTA_VOLUME_TOLERANCE_M3 for error in errors):
        raise ValueError(f"SPARTA flow volumes disagree with the independent shell volume: {errors}")
    tiny = re.findall(r"^\s*(\d+) tiny edges removed$", stdout, re.M)
    return {
        "outside_cells": outside, "inside_cells": inside, "overlap_cells": overlap,
        "overlap_cells_with_unmarked_corners": unmarked_corners,
        "tiny_edges_removed_during_cell_clipping": sum(map(int, tiny)),
        "expected_flow_volume_m3": expected,
        "cellwise_flow_volume_m3": cellwise,
        "global_flow_volume_m3": global_flow,
        "max_volume_error_m3": max(errors),
        "absolute_volume_tolerance_m3": SPARTA_VOLUME_TOLERANCE_M3,
    }


def check_amps_normals(surface, data):
    """Check the final normal cache written in fresh Orbiter startup."""
    # The host-native cache stores one triplet of doubles per indexed face.
    normals = list(struct.iter_unpack("=3d", data))
    if len(normals) != len(surface.faces):
        raise ValueError("AMPS normal cache has the wrong facet count")
    errors = []
    for face, normal in zip(surface.ordered_facets(), normals):
        a, b, c = (tuple(map(float, point)) for point in face)
        n = cross(subtract(b, a), subtract(c, a))
        length = math.hypot(*n)
        errors.extend(abs(component - expected / length) for component, expected in zip(normal, n))
    if not all(error <= AMPS_NORMAL_TOLERANCE for error in errors):
        raise ValueError("Initialized AMPS normals disagree with outward BDF winding")
    return {
        "outward_normals_compared": len(normals),
        "max_component_error": max(errors),
        "absolute_component_tolerance": AMPS_NORMAL_TOLERANCE,
        "normal_cache_sha256": sha256(data),
    }


def prepare(bdf, output, source_stl=None):
    source_bytes = bdf.read_bytes()
    source, properties = canonical_source(source_bytes)
    measurements = measure_surface(source)
    sparta_bytes = sparta_text(source).encode("ascii")
    exported = read_sparta(sparta_bytes)
    if exported != source:
        raise ValueError("SPARTA export changed exact decimal coordinates or connectivity")
    compare_facets(source, exported, "SPARTA export")
    deck = SPARTA_SMOKE.encode("ascii")
    receipt = {
        "status": "PASS",
        "scope": "controlled GOCE spacecraft benchmark geometry export",
        "geometry_source": str(SOURCE),
        "geometry_source_sha256": SOURCE_SHA256,
        "source_coordinate_system": "BDF basic Cartesian, original x/y/z order and origin",
        "coordinate_unit": "m",
        "metres_per_bdf_unit": 1,
        "bdf_to_sparta_rotation": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        "bdf_to_sparta_translation_m": [0, 0, 0],
        "physical_frame_registration": "No flight or TU Delft archive transformation used",
        "amps_ctria3_property_ids": sorted(set(properties)),
        "wall_properties": "Unassigned. The BDF property ID supplies no coating information.",
        **measurements,
        "sha256": {AMPS_BDF: SOURCE_SHA256, SPARTA_SURFACE: sha256(sparta_bytes),
                   SPARTA_DECK: sha256(deck)},
    }
    if source_stl is not None:
        receipt["upstream_stl_readback"] = check_source_stl(source, source_stl.read_bytes())
    output.mkdir(parents=True)
    (output / AMPS_BDF).write_bytes(source_bytes)
    (output / SPARTA_SURFACE).write_bytes(sparta_bytes)
    (output / SPARTA_DECK).write_bytes(deck)
    (output / "geometry.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")


def verify(package, amps, sparta, sparta_stdout, amps_normals=None):
    source, properties = canonical_source((package / AMPS_BDF).read_bytes())
    if (package / SPARTA_DECK).read_bytes() != SPARTA_SMOKE.encode("ascii"):
        raise ValueError("SPARTA smoke deck differs from the declared SI geometry test")
    sparta_input = (package / SPARTA_SURFACE).read_bytes()
    exported = read_sparta(sparta_input)
    if exported != source:
        raise ValueError("SPARTA input does not preserve the exact BDF coordinates and triangles")
    compare_facets(source, exported, "SPARTA input")

    amps_data, sparta_data = amps.read_bytes(), sparta.read_bytes()
    amps_native, native_properties = read_bdf(amps_data)
    if (tuple(map(binary64, amps_native.points)) != tuple(map(binary64, source.points))
            or amps_native.faces != source.faces or native_properties != properties):
        raise ValueError("Native AMPS readback changed coordinates, connectivity or property IDs")
    sparta_native = read_sparta(sparta_data)
    # Pinned SPARTA write_surf outputs three unshared points per element and
    # prints 15 significant digits. Compare the coordinates at their node
    # positions within each native face. All source coordinates fit in the
    # writer's precision, so equality can be required at binary64 precision.
    compare_facets(source, sparta_native, "Native SPARTA readback")
    sparta_log = sparta_stdout.read_bytes()
    receipt = {
        "status": "PASS",
        "scope": "native geometry readback",
        "coordinate_comparison": "binary64 exact, ordered coordinates of all triangles",
        "triangles_compared_per_solver": len(source.faces),
        "amps_pid_preserved": True,
        "source_bdf_sha256": SOURCE_SHA256,
        "sparta_input_sha256": sha256(sparta_input),
        "amps_native_readback_sha256": sha256(amps_data),
        "sparta_native_readback_sha256": sha256(sparta_data),
        "sparta_stdout_sha256": sha256(sparta_log),
        "sparta_grid": check_sparta_grid(source, sparta_log.decode("ascii")),
    }
    if amps_normals is not None:
        receipt["orbiter_initialized_normals"] = check_amps_normals(source, amps_normals.read_bytes())
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="action", required=True)
    export = subparsers.add_parser("prepare", help="Export the pinned geometry into a fresh directory")
    export.add_argument("output", type=Path)
    export.add_argument("--bdf", type=Path, default=REPO / SOURCE, help="Byte-identical BDF copy")
    export.add_argument("--source-stl", type=Path, help="Optional pinned Monteiro STL provenance check")
    native = subparsers.add_parser("verify", help="Compare native readbacks and print a JSON receipt")
    native.add_argument("package", type=Path, help="Prepared geometry directory")
    native.add_argument("amps_readback", type=Path)
    native.add_argument("sparta_readback", type=Path)
    native.add_argument("sparta_stdout", type=Path, help="Native stdout with the SPARTA grid report")
    native.add_argument("--amps-normals", type=Path, help="Fresh Orbiter startup's native normal cache")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.bdf, args.output, args.source_stl)
    else:
        receipt = verify(args.package, args.amps_readback, args.sparta_readback,
                         args.sparta_stdout, args.amps_normals)
        print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
