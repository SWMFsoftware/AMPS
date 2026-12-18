#!/usr/bin/env python3
"""Export an AMPS lunar plasma sample as VTK voxels or a centreline CSV."""

import argparse
import csv
import math
from pathlib import Path
import re
from xml.sax.saxutils import quoteattr


GEOMETRY = ("x_m", "y_m", "z_m", "width_m")


def snapshot(directory, step, plane):
    prefix = "plane-z0" if plane else "plasma"
    pieces = sorted(directory.glob(f"{prefix}-{step}-r*.csv"))
    if not pieces:
        raise ValueError(f"no {prefix} pieces for step {step}")
    ranks = sorted(int(re.search(r"-r(\d+)\.csv$", piece.name).group(1)) for piece in pieces)
    if ranks != list(range(ranks[-1]+1)):
        raise ValueError(f"missing rank pieces for step {step}")
    fields = None
    rows = []
    for piece in pieces:
        with piece.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames is None or tuple(reader.fieldnames[:4]) != GEOMETRY:
                raise ValueError(f"invalid cell header in {piece}")
            if fields is not None and fields != reader.fieldnames:
                raise ValueError(f"inconsistent columns in {piece}")
            fields = reader.fieldnames
            rows.extend({key: float(row[key]) for key in fields} for row in reader)
    if not rows:
        raise ValueError("no cells in selected sample")
    keys = set()
    for row in rows:
        key = tuple(row[name] for name in GEOMETRY)
        if not all(math.isfinite(value) for value in key) or key[-1] <= 0 or key in keys:
            raise ValueError(f"invalid or repeated cell {key}")
        keys.add(key)
    return fields, rows


def data_array(stream, name, values, kind="Float64", components=1):
    stream.write(f'<DataArray type="{kind}" Name={quoteattr(name)} '
                 f'NumberOfComponents="{components}" format="ascii">\n')
    for value in values:
        stream.write(f"{value}\n")
    stream.write("</DataArray>\n")


def vertices(rows):
    # VTK_VOXEL numbers vertices by x bit, then y bit, then z bit.
    # Duplicate corners deliberately keep coarse and fine cell ownership
    # separate. Values live in CellData and are never interpolated in the
    # conversion. ParaView can slice the resulting unstructured grid.
    for row in rows:
        half = row["width_m"]/2
        for index in range(8):
            yield " ".join(str(row[name]+(half if index & (1 << axis) else -half))
                           for axis, name in enumerate(GEOMETRY[:3]))


def write_vtu(stream, fields, rows):
    cells = len(rows)
    stream.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" '
                 'byte_order="LittleEndian">\n<UnstructuredGrid>\n'
                 f'<Piece NumberOfPoints="{8*cells}" NumberOfCells="{cells}">\n<Points>\n')
    data_array(stream, "Points", vertices(rows), components=3)
    stream.write("</Points>\n<Cells>\n")
    data_array(stream, "connectivity", range(8*cells), "Int64")
    data_array(stream, "offsets", range(8, 8*cells+1, 8), "Int64")
    data_array(stream, "types", (11 for _ in rows), "UInt8")
    stream.write("</Cells>\n<CellData>\n")
    for field in fields[3:]:
        data_array(stream, field, (row[field] for row in rows))
    for label, keys in (("B_T", ("bx_T", "by_T", "bz_T")),
                        ("E_V_m", ("ex_V_m", "ey_V_m", "ez_V_m")),
                        ("Ue_m_s", ("e_ux_m_s", "e_uy_m_s", "e_uz_m_s")),
                        ("Ui_m_s", ("i_ux_m_s", "i_uy_m_s", "i_uz_m_s"))):
        data_array(stream, label, (" ".join(str(row[key]) for key in keys) for row in rows), components=3)
    stream.write("</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n")


def write_centreline(stream, fields, rows, y_m, z_m):
    def intersects(row, axis, value):
        centre, half = row[axis], row["width_m"]/2
        return centre-half <= value < centre+half

    line = [row for row in rows if intersects(row, "y_m", y_m) and intersects(row, "z_m", z_m)]
    if not line:
        raise ValueError("no cells intersect the requested line")
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    writer.writerows(sorted(line, key=lambda row: row["x_m"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("step", type=int)
    parser.add_argument("output", type=Path, help=".vtu for the mesh, .csv for the sampled line")
    parser.add_argument("--plane", action="store_true", help="read the saved z=0 slice")
    parser.add_argument("--y-m", type=float, default=0.)
    parser.add_argument("--z-m", type=float, default=0.)
    args = parser.parse_args()
    try:
        fields, rows = snapshot(args.directory, args.step, args.plane)
        suffix = args.output.suffix.lower()
        if suffix not in (".csv", ".vtu") or args.step < 0:
            raise ValueError("expected a nonnegative step and a .csv or .vtu destination")
        with args.output.open("x", newline="") as stream:
            if suffix == ".vtu":
                write_vtu(stream, fields, rows)
            else:
                write_centreline(stream, fields, rows, args.y_m, args.z_m)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"{error}\n")


if __name__ == "__main__":
    main()
