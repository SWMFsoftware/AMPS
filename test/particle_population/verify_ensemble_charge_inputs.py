#!/usr/bin/env python3
"""Verify every common Phase 3 source bank against the exact Phase 2 arrays."""
import argparse
import gzip
import hashlib
from itertools import islice
import json
from pathlib import Path
import subprocess

from run_ensemble import digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("phase2_banks", type=Path)
    args = parser.parse_args()
    banks = []
    for n in (41, 48, 64, 96):
        shapes = ["isotropic", "anisotropic", "beams", "correlated"]
        if n == 64:
            shapes.append("stratified")
        for shape in shapes:
            for species in (0, 1):
                archive = args.phase2_banks / ("%d-%s-%d-8054.tsv.gz" % (n, shape, species))
                command = [str(args.executable), "sources", str(n), shape, str(species), "400", "8054"]
                current = subprocess.check_output(command)
                # The archived isotropic 64-marker banks include a later
                # extension. Compare the prefix used by the primary test.
                with gzip.open(archive, "rb") as source:
                    prefix = b"".join(islice(source, 1 + 400 * n))
                if current.count(b"\n") != 1 + 400 * n or current != prefix:
                    raise ValueError("Phase 2 initial array mismatch: " + archive.name)
                banks.append(dict(command=command, archive=str(archive), archive_sha256=digest(archive),
                                  rows=400 * n, prefix_sha256=hashlib.sha256(prefix).hexdigest()))
    print(json.dumps(dict(status="PASS", banks=banks, executable_sha256=digest(args.executable)), indent=2))


if __name__ == "__main__":
    main()
