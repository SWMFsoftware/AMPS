#!/usr/bin/env python3
"""Prove that the Phase 5 reader rejects damaged linked receipts.

Run against a completed, passing case. Every mutation is a private copy
with the other inputs linked read-only. These controls test receipt scoring.
The linked C++ observer supplies the independent redeposition comparison.
"""

import argparse
import json
from pathlib import Path
import tempfile

from phase5_response import score


RESPONSE = "population_next_response_v1-r0.tsv"


def column(lines, name, value, index):
    names = lines[0].split("\t")
    fields = lines[index].split("\t")
    position = names.index(name)
    if fields[position] == value:
        raise RuntimeError(f"control leaves {name} unchanged")
    fields[position] = value
    lines[index] = "\t".join(fields)
    return lines


def solve(lines, index, value):
    for row, line in enumerate(lines):
        if line.startswith(("WIND_NATIVE_AMR_SOLVE ", "WIND_NODAL_SOLVE ")):
            fields = line.split()
            if fields[index] == value:
                raise RuntimeError("control leaves solve value unchanged")
            fields[index] = value
            lines[row] = " ".join(fields)
            return lines
    raise RuntimeError("missing solve record")


def extra_preparation(lines):
    row = lines[-1].split("\t")
    row[0] = str(int(row[0]) + 1)
    row[1] = str(int(row[1]) + 1)
    return lines + ["\t".join(row)]


def reject(directory, files, name, change, exception, message):
    with tempfile.TemporaryDirectory() as scratch:
        work = Path(scratch)
        for item in files:
            if item.name != name:
                (work / item.name).symlink_to(item)
        if change is not None:
            source = directory / name
            old = source.read_text().splitlines()
            new = change(old.copy())
            if new == old:
                raise RuntimeError(f"control leaves {name} unchanged")
            (work / name).write_text("\n".join(new) + "\n")
        try:
            score(work)
        except exception as error:
            if message in str(error):
                return dict(status="PASS", detected=str(error))
            raise
        raise RuntimeError(f"accepted damaged receipt {name} ({message})")


def controls(directory):
    baseline = score(directory)
    files = [directory / name for name in ("run.in", "exit.json", "stdout.log", "population_wind_v1.tsv")]
    files.extend(directory.glob("population_next_response_v1-r*.tsv"))
    next_row = min(2, baseline["prepared"])
    action = "csr_alternating" if baseline["solver"] == "native" else "alternating"
    last_rank = baseline["ranks"] - 1
    experiments = [
        ("stale_generation", RESPONSE, lambda lines: column(lines, "generation", "1000000", next_row),
         ValueError, "stale generation"),
        ("stale_response", RESPONSE, lambda lines: column(lines, action, "1e-6", next_row),
         ArithmeticError, f"{action} 9.9999999999999995e-07 exceeds"),
        ("stale_census", RESPONSE, lambda lines: column(lines, "markers", "0", 1)
         if lines[1].split("\t")[4] != "0" else column(lines, "markers", "1", 1),
         ArithmeticError, "prepared and moved census differ"),
        ("missing_rank", f"population_next_response_v1-r{last_rank}.tsv", None,
         ValueError, "incomplete or extra response rank set"),
        ("residual_limit", "stdout.log", lambda lines: solve(lines, 2, "1e-6"),
         ArithmeticError, "residual 9.9999999999999995e-07 exceeds"),
        ("field_work_limit", "stdout.log", lambda lines: solve(lines, 4, "-1e-6"),
         ArithmeticError, "field_work -9.9999999999999995e-07 exceeds"),
        ("source_work_limit", "stdout.log", lambda lines: solve(lines, 5, "-1e-6"),
         ArithmeticError, "source_work -9.9999999999999995e-07 exceeds"),
    ]
    if baseline["solver"] == "native":
        experiments.append(("missing_terminal_preparation", RESPONSE, lambda lines: lines[:-1],
                            ValueError, "preparations on rank 0"))
    else:
        experiments.append(("false_terminal_preparation", RESPONSE, extra_preparation,
                            ValueError, "extra preparation"))
    return {key: reject(directory, files, name, change, exception, message)
            for key, name, change, exception, message in experiments}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory.resolve(strict=True)
    results = controls(directory)
    print(json.dumps(dict(status="PASS", path=str(directory), controls=results), indent=2, sort_keys=True))
