#!/usr/bin/env python3
"""Audit the TU Delft GOCE table and geometry without changing source data."""

import argparse
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
from zipfile import ZipFile


ARCHIVES = (
    "GOCE_energy_accommodation_082_2019.zip",
    "GOCE_geometry_version_01.zip",
    "GOCE_geometry_version_02.zip",
)
TABLE = "GOCE_082_March_Et_Al_2019.txt"
STL = "GOCE_2019/GOCE_sag50.stl"


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def read_table(blob):
    """Check the published Cartesian grid before selecting any comparisons."""
    rows = {}
    for lineno, line in enumerate(blob.decode("ascii").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        data = tuple(float(field) for field in line.split())
        if len(data) != 6 or not all(map(math.isfinite, data)):
            raise ValueError(f"Invalid table record on line {lineno}")
        key = data[:3]
        if key in rows:
            raise ValueError(f"Duplicate table coordinates on line {lineno}: {key}")
        rows[key] = data[3:]

    axes = (tuple(i / 2 for i in range(1, 29)),
            tuple(range(-10, 11)), tuple(range(-16, 17)))
    if rows.keys() != set(itertools.product(*axes)):
        raise ValueError("Expected every node of the documented S/alpha/beta grid once")
    return rows, axes


def read_stl_facets(blob, number=float):
    """Read one ASCII solid, preserving printed winding and number precision."""
    lines = iter(blob.decode("ascii").splitlines())
    if not next(lines, "").strip().startswith("solid "):
        raise ValueError("Expected the ASCII CATIA STL")
    for line in lines:
        line = line.strip()
        if line == "endsolid" or line.startswith("endsolid "):
            break
        fields = line.split()
        if len(fields) != 5 or fields[:2] != ["facet", "normal"]:
            raise ValueError(f"Invalid STL facet: {line}")
        normal = tuple(map(number, fields[2:]))
        if next(lines, "").strip() != "outer loop":
            raise ValueError("Missing STL outer loop")
        vertices = []
        for _ in range(3):
            fields = next(lines, "").split()
            if len(fields) != 4 or fields[0] != "vertex":
                raise ValueError(f"Invalid STL vertex: {fields}")
            vertices.append(tuple(map(number, fields[1:])))
        if (next(lines, "").strip(), next(lines, "").strip()) != ("endloop", "endfacet"):
            raise ValueError("Incomplete STL facet")
        if not all(map(math.isfinite, (*normal, *itertools.chain.from_iterable(vertices)))):
            raise ValueError("STL facet has a nonfinite coordinate or normal")
        yield normal, tuple(vertices)
    else:
        raise ValueError("Missing STL endsolid record")
    if any(line.strip() for line in lines):
        raise ValueError("Expected one ASCII STL solid")


def audit_stl(blob):
    """Check local topology in the coordinates and winding supplied by TU Delft.

    Exact coordinate equality is enough for the release STL. A tolerance-based
    weld could hide holes or otherwise change the comparison geometry.
    """
    points = set()
    edge_uses = Counter()
    edge_direction = Counter()
    faces = set()
    areas = []
    volume_terms = []
    for normal, vertices in read_stl_facets(blob):
        a, b, c = vertices
        v = tuple(y - x for x, y in zip(a, b))
        w = tuple(y - x for x, y in zip(a, c))
        cross = tuple(v[j] * w[k] - v[k] * w[j] for j, k in ((1, 2), (2, 0), (0, 1)))
        if math.hypot(*cross) == 0 or math.fsum(x * y for x, y in zip(cross, normal)) <= 0:
            raise ValueError("Degenerate STL facet or a normal opposed to its vertex winding")
        facet_key = frozenset(vertices)
        if facet_key in faces:
            raise ValueError("Duplicate STL facet")
        faces.add(facet_key)
        points.update(vertices)
        areas.append(math.hypot(*cross) / 2)
        volume_terms.append(math.fsum(x * y for x, y in zip(a, cross)) / 6)
        for edge in ((a, b), (b, c), (c, a)):
            key = tuple(sorted(edge))
            edge_uses[key] += 1
            edge_direction[key] += 1 if edge == key else -1
    if not faces:
        raise ValueError("Expected one non-empty ASCII STL solid")

    return {
        "facets": len(faces), "vertices": len(points),
        "bounds_native": [[min(axis), max(axis)] for axis in zip(*points)],
        "edge_incidence": dict(sorted(Counter(edge_uses.values()).items())),
        "two_face_winding_conflicts": sum(
            count == 2 and edge_direction[key] != 0 for key, count in edge_uses.items()
        ),
        "area_native_squared": math.fsum(areas),
        "signed_volume_native_cubed": math.fsum(volume_terms),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_root", type=Path, help="Directory containing the three original ZIPs")
    arguments = parser.parse_args()
    inventory = {}
    members = {}
    for name, member in zip(ARCHIVES, (TABLE, STL, STL)):
        path = arguments.archive_root / name
        inventory[name] = digest(path.read_bytes())
        with ZipFile(path) as archive:
            bad_member = archive.testzip()
            if bad_member is not None:
                raise ValueError(f"CRC check failed for {path}, member {bad_member}")
            members[name] = archive.read(member)
    table, stl_v1, stl_v2 = (members[name] for name in ARCHIVES)
    if stl_v1 != stl_v2:
        raise ValueError("GOCE STL differs between geometry release directories")
    rows, axes = read_table(table)

    # Preselect grid coordinates by coverage before comparing with any AMPS
    # output. Store native body coefficients without rotating or rescaling them.
    subset = [(s, a, b, *rows[s, a, b]) for s, a, b in itertools.product(
        (2, 7, 12), (-10, -5, 0, 5, 10), (-16, 0, 16),
    )]
    result = {
        "archive_sha256": inventory, "table_sha256": digest(table), "stl_sha256": digest(stl_v1),
        "table_rows": len(rows), "axes": dict(zip(("S", "ALPHA", "BETA"), axes)),
        "geometry": audit_stl(stl_v1), "comparison_columns": ["S", "ALPHA", "BETA", "CX", "CY", "CZ"],
        "comparison_subset": subset,
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
