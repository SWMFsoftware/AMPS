#!/usr/bin/env python3
"""Negative tests on private, read-only views of a scored owner snapshot.

A stale generation is an input ERROR. Numerical field mismatches must
cause FAIL even if the solver reported a small residual. Each mutation
below is isolated to the first affected record. The unchanged tables are
symlinks, the modified table is a new file and the source is never opened
in write mode. The script requires a separately scored native baseline.
"""
import argparse
from pathlib import Path
import shutil
import tempfile

from check_response import score


def reject(path, name, column, value, exception, message):
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        source = path / f"population_{name}_v1-r0.tsv"
        for item in path.glob("population_*"):
            if item != source:
                (directory/item.name).symlink_to(item)
        with source.open() as old, (directory/source.name).open("x") as new:
            header = old.readline()
            index = header.rstrip("\n").split("\t").index(column)
            line = old.readline().rstrip("\n").split("\t")
            if float(line[index]) == float(value):
                raise RuntimeError("no fault applied")
            line[index] = value
            new.write(header + "\t".join(line) + "\n")
            shutil.copyfileobj(old, new)
        try:
            score(directory)
        except exception as error:
            if message not in str(error):
                raise
            print(f"PASS detected {name}.{column} fault with {error}")
            return
        raise RuntimeError(f"accepted damaged {name}.{column}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observer", type=Path)
    path = parser.parse_args().observer.resolve(strict=True)
    reject(path, "response", "state", "1", ValueError, "inconsistent response clock")
    reject(path, "response", "csr_affine", "1e-6", ArithmeticError, "csr_affine failed")
    reject(path, "trace", "factor", "0.3", ArithmeticError, "partition of unity")
    reject(path, "current", "jx", "1", ArithmeticError, "lab exceeds")
    reject(path, "current", "gx", "1", ArithmeticError, "gap exceeds")
