#!/usr/bin/env python3
"""Replay full FWE27 on the same executable with one and two MPI ranks."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", required=True, type=Path)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    executable, source, output = (path.resolve() for path in (args.amps, args.source, args.output))
    initial_digest = sha256(executable)
    # The standalone suite verifies the exact report sets and the original
    # strict/sanitizer bytes. The native run later checks every source and
    # rank CSV again, including the five controls and keyed histories.
    if not (source / "control-replay.json").is_file():
        parser.error("run the strict and sanitizer FWE27 suite first")
    output.mkdir(parents=True)
    source_receipts = [source / "control-replay.json"]
    for mode in ("strict", "sanitized"):
        source_receipts.extend(source / mode / name for name in ("g4", "build.argv", "run.log"))
    source_digests = {str(path): sha256(path) for path in source_receipts}
    reports = []
    for ranks in (1, 2):
        directory = output / f"mpi-{ranks}"
        command = [sys.executable, "-B", str(HERE / "run_tests.py"),
                   "--amps", str(executable), "--test", "FWE27", "--mpi-np", str(ranks),
                   "--output-dir", str(directory), "--timeout", "3600"]
        subprocess.run(command, env=dict(os.environ, OMP_NUM_THREADS="1"), check=True)
        manifests = list(directory.glob("routine-*/cases/run_manifest.json"))
        if len(manifests) != 1:
            raise ValueError("missing unique native FWE27 run manifest")
        manifest = json.loads(manifests[0].read_text())
        cases = manifests[0].parent
        # Every rank layout must run the full ensemble after its own
        # continuum prerequisite. A historical report or bounded run
        # from another executable cannot satisfy this qualified route.
        if (manifest["execution_order"] != ["FWE24", "FWE27"]
                or manifest["nightly_bounded_predecessors"]
                or manifest["executable_sha256"] != initial_digest):
            raise ValueError(f"MPI-{ranks} executed a different predecessor layout")
        predecessor = json.loads((cases / "FWE24/normalized.json").read_text())
        if [(r["id"], r["status"]) for r in predecessor["results"]] != [("FWE24", "PASS")]:
            raise ValueError(f"MPI-{ranks} lacks a passing same-build FWE24")
        reports.append(str(cases / "FWE27/native.json"))
    if sha256(executable) != initial_digest:
        raise ValueError("native FWE27 executable changed during replay")
    if any(sha256(Path(path)) != expected for path, expected in source_digests.items()):
        raise ValueError("standalone FWE27 evidence changed during replay")
    # Keep the build identity and both source compiler invocations alongside
    # the scientific receipts. The CSV comparator remains the final verdict.
    with (output / "build-identity.json").open("x") as stream:
        json.dump({"revision": args.build_revision, "executable": str(executable),
                   "executable_sha256": initial_digest, "source_receipts_sha256": source_digests},
                  stream, indent=2)
        stream.write("\n")
    subprocess.run([sys.executable, "-B", str(HERE / "compare_fwe24_layouts.py"),
                    "--case", "FWE27", "--native", *reports, "--source",
                    str(source / "strict"), str(source / "sanitized"),
                    "--output", str(output / "qualification.json")], check=True)


if __name__ == "__main__":
    main()
