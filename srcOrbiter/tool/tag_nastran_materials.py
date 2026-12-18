#!/usr/bin/env python3
"""Create a separate AMPS BDF with explicitly assigned triangle attributes.

This is an offline transformation for the fixed-width GOCE surface format.
The input mapping must describe the exact source mesh. No group is inferred
from element order, location, normal, or an existing property number.
"""

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path


def positive_id(value):
    """An AMPS small-field ID must fit in eight ASCII decimal columns."""
    if not value.isascii() or not value.isdecimal() or len(value) > 8 or int(value) == 0:
        raise ValueError(f"Expected a positive BDF ID of at most eight digits, got {value!r}")
    return int(value)


def read_mapping(data):
    """Check duplicate rows before constructing a one-to-one EID lookup."""
    rows = csv.reader(io.StringIO(data.decode("ascii")), strict=True)
    if next(rows, None) != ["element_id", "attribute_id"]:
        raise ValueError("CSV header must be element_id,attribute_id")
    assignments = {}
    for row in rows:
        if len(row) != 2:
            raise ValueError(f"Expected two columns at CSV line {rows.line_num}")
        eid, attribute = map(positive_id, row)
        if eid in assignments:
            raise ValueError(f"Duplicate mapping for element {eid}")
        assignments[eid] = attribute
    return assignments


def tag_mesh(source, assignments, protected=()):
    """Change only the eight PID columns of the supported CTRIA3 records.

    Coordinates, units, vertex ordering, triangle IDs, and line endings are
    preserved byte for byte. The native AMPS reader tokenizes on whitespace
    and consumes a single contiguous triangle block. Reject ambiguous cards
    and split blocks instead of creating a mesh it would silently misread.
    """
    lines = source.splitlines(keepends=True)
    seen = set()
    closed = False
    for index, line in enumerate(lines):
        if not line.strip().upper().startswith(b"CTRIA3"):
            if seen and line.strip():
                closed = True
            continue
        if closed or not line.startswith(b"CTRIA3  "):
            raise ValueError("Expected one contiguous fixed-width CTRIA3 block")
        fields = [line[start:start+8].strip() for start in range(8, 48, 8)]
        if line.split() != [b"CTRIA3", *fields]:
            raise ValueError(f"Unsupported CTRIA3 fields at line {index+1}")
        eid, old, *_ = [positive_id(field.decode("ascii")) for field in fields]
        if eid in seen:
            raise ValueError(f"Duplicate mesh element {eid}")
        seen.add(eid)
        if eid not in assignments:
            raise ValueError(f"No assignment for element {eid}")
        new = positive_id(str(assignments[eid]))
        # Both adding and removing a face would change an injection group's
        # area and the spatial distribution of the injected particles.
        if old != new and (old in protected or new in protected):
            raise ValueError(f"Element {eid} would change a protected injection group")
        if old != new:
            tag = str(new).encode("ascii")
            updated = line[:16] + tag.ljust(8) + line[24:]
            if updated.split() != [b"CTRIA3", fields[0], tag, *fields[2:]]:
                raise ValueError(f"Attribute {new} would merge fields on element {eid}")
            lines[index] = updated
    if not seen:
        raise ValueError("Missing CTRIA3 elements")
    unused = assignments.keys() - seen
    if unused:
        raise ValueError(f"Mapped element {min(unused)} is absent from the mesh")
    missing = set(protected) - set(assignments.values())
    if missing:
        raise ValueError(f"Protected injection group {min(missing)} is absent")
    return b"".join(lines)


def write_tagged(source, mapping, output, source_sha256, protected=()):
    """Require the reviewed source digest and refuse any existing destination."""
    data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != source_sha256:
        raise ValueError("Source BDF SHA-256 mismatch")
    csv_bytes = mapping.read_bytes()
    assignments = read_mapping(csv_bytes)
    tagged = tag_mesh(data, assignments, protected)
    # Exclusive creation also prevents overwrites through aliases or symlinks.
    with output.open("xb") as stream:
        stream.write(tagged)
    return {"source_sha256": source_sha256,
            "mapping_sha256": hashlib.sha256(csv_bytes).hexdigest(),
            "mesh_sha256": hashlib.sha256(tagged).hexdigest(),
            "facet_counts_by_attribute": dict(Counter(assignments.values())),
            "protected_attributes": sorted(set(protected))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original AMPS surface BDF")
    parser.add_argument("mapping", type=Path, help="Complete element_id,attribute_id CSV")
    parser.add_argument("output", type=Path, help="New tagged BDF path")
    parser.add_argument("--source-sha256", required=True, help="Digest used when authoring the map")
    parser.add_argument("--protect-attribute", action="append", type=positive_id, default=[],
                        help="Preserve membership of this injection group. Repeat per group.")
    args = parser.parse_args()
    try:
        receipt = write_tagged(args.source, args.mapping, args.output,
                               args.source_sha256, args.protect_attribute)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
    print(json.dumps(receipt, indent=2, sort_keys=True))
