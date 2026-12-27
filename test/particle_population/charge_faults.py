#!/usr/bin/env python3
"""Negative tests on a recorded observation window. Original data are read-only.

Each variant links the unmodified files into its own private scratch folder
and creates exactly one new file where a mutation is needed. Never open a
symlink for writing. An input that was never captured is SKIPPED, while an
internally inconsistent record is ERROR. A numerically wrong but structurally
valid current is a FAIL. The control requires the actual exit and reason.
"""
import argparse
from pathlib import Path
import struct
import subprocess
import tempfile


def execute(binary, tape, method):
    def changed(path, kind):
        if kind == "lineage":
            raw = bytearray(path.read_bytes())
            # Change a post-launch ID to a foreign value without changing
            # a single position, weight, slot or current on the tape.
            struct.pack_into("<Q", raw, 0, (1 << 64) - 1)
            return raw
        if kind == "mask":
            header, *body = path.read_text().splitlines()
            index = header.split("\t").index("downstream")
            row = body[0].split("\t")
            row[index] = "1" if row[index] == "0" else "0"
            body[0] = "\t".join(row)
            return "\n".join([header, *body]) + "\n"
        if kind == "current":
            # Replacing the laboratory moment by the relative moment is
            # the precise omitted-drift fault the two ledgers must separate.
            raw = path.read_text().splitlines(keepends=True)
            names = raw[0].strip().split("\t")
            j, gap = names.index("jx"), names.index("gx")
            for i, line in enumerate(raw[1:], 1):
                row = line.rstrip().split("\t")
                if abs(float(row[gap])) > 0:
                    row[j] = str(float(row[j]) - float(row[gap]))
                    raw[i] = "\t".join(row)+"\n"
                    return "".join(raw)
            raise ValueError("missing nonzero drift in fault fixture")
        with path.open() as stream:
            header, first = next(stream), next(stream)
            return header+first+first+stream.read()

    variants = [
        ("ids_v1-r0-s0.bin", "missing", 77, "SKIPPED missing"),
        ("current_v1-r0.tsv", "missing", 77, "SKIPPED missing"),
        ("trace_v1-r0.tsv", "duplicate", 2, "ERROR duplicate trace"),
        ("transport_v1-r0.tsv", "duplicate", 2, "ERROR event order or contact clock"),
        ("current_v1-r0.tsv", "current", 1, "FAIL laboratory current mismatch"),
        ("ids_v1-r0-s1.bin", "lineage", 2, "ERROR missing predecessor"),
        ("cells_v1-r0-s1.tsv", "mask", 2, "ERROR scope differs from recorded scope"),
    ]
    for suffix, kind, code, expected in variants:
        target = "population_" + suffix
        if not (tape / target).is_file():
            raise ValueError("fault fixture requires " + target)
        with tempfile.TemporaryDirectory(prefix="charge-test-") as tmp:
            work = Path(tmp)
            for source in tape.glob("population_*_v1-r*"):
                dest = work / source.name
                if source.name != target:
                    dest.symlink_to(source.resolve())
                elif kind != "missing":
                    data = changed(source, kind)
                    payload = data.encode() if isinstance(data, str) else data
                    with dest.open("xb") as out:
                        out.write(payload)
            check = subprocess.run([str(binary), str(work), str(work / "report"), "1", method],
                                   text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if check.returncode != code or expected not in check.stdout:
                raise RuntimeError(f"{kind} {target}: exit {check.returncode}, {check.stdout}")
            print(f"PASS {kind} {target} rejected as {expected}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("tape", type=Path)
    parser.add_argument("--method", default="fast", choices=("fast", "charge", "diagonal"))
    args = parser.parse_args()
    execute(args.binary.resolve(), args.tape.resolve(), args.method)
