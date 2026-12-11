#!/usr/bin/env python3
"""Check Mars runtime input through the linked executable before mesh setup."""

import argparse
import os
from pathlib import Path
import subprocess

from run_merged_regression import inputs


# Each fixture changes one value or declaration in the accepted O input.
# Assert the specific Mars diagnostic so this test cannot pass because MPI,
# a dependency, or an unrelated part of the configuration failed.
REJECTIONS = (
    ("radius", "mars.in", "radius_m = 3396000", "radius_m = 3388250",
     "disagrees with the compiled radius"),
    ("clock", "mars.in", "time_step_mode = species-local", "time_step_mode = single-global",
     "expected time_step_mode"),
    ("inactive", "mars.in", "  case.O = ", "  case.C = pdco\n  case.O = ",
     "Selector for an inactive species"),
    ("unavailable-species", "mars.in", "active_species = O", "active_species = C",
     "Requested species is not compiled"),
    ("missing-asset", "environment.in", "MGITM_PERMAX2.dat", "missing.dat",
     "Missing atmosphere"),
    ("hash", "environment.in", "74d6157e", "64d6157e",
     "Atmosphere SHA-256 mismatch"),
    ("role", "environment.in", "source.O,collisions", "source.C,collisions",
     "expected roles"),
    ("collision-dataset", "environment.in", "collision_dataset = PERMAX2",
     "collision_dataset = AEQMAX", "expected collision_dataset"),
    ("longitude-transform", "environment.in", "longitude_offset_deg = 0",
     "longitude_offset_deg = 180", "expected longitude_offset_deg"),
    ("joint", "mars.in", "active_species = O", "active_species = O,C",
     "qualified environment and transport gates"),
    ("unknown-key", "mars.in", "  maximum_time_steps", "  typo = 100\n  maximum_time_steps",
     "unsupported key typo"),
)


def check(executable, directory, ranks, expected_error=None):
    """Preserve stdout/stderr and require the early input-only exit."""
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none")
    command = ["mpirun", "-np", str(ranks), executable, "-i", "mars.in", "--check-input"]
    result = subprocess.run(command, cwd=directory, env=env, capture_output=True)
    (directory / "run.log").write_bytes(result.stdout + result.stderr)
    resolved = (directory / "mars.resolved.in").is_file()
    if expected_error is None:
        # The loader broadcasts the canonical input digest and the two-rank
        # check can only exit successfully if both ranks verify it.
        passed = result.returncode == 0 and resolved
    else:
        passed = (result.returncode != 0 and expected_error.encode() in result.stderr
                  and not resolved)
    if not passed or (directory / "mesh.msh").exists():
        raise RuntimeError(f"Mars input check failed. See {directory / 'run.log'}")
    name = "matched two-rank input" if expected_error is None else directory.name
    print(f"PASS {name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="3,396 km Oxygen-only executable")
    parser.add_argument("directory", type=Path, help="new directory for test evidence")
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    work = args.directory.resolve()
    work.mkdir(parents=True)
    deck, _, _ = inputs("oxygen", work / "matched")

    # The accepted snapshot uses absolute native atmosphere paths, so it
    # can be copied into each fixture without changing input-file resolution.
    # Capture it before the positive run writes its resolved-input receipt.
    originals = {path.name: path.read_text() for path in deck.parent.glob("*.in")}
    check(executable, deck.parent, 2)
    for name, filename, old, new, diagnostic in REJECTIONS:
        directory = work / name
        directory.mkdir()
        if old not in originals[filename]:
            raise ValueError(f"Expected fixture text is missing from {filename}: {old!r}")
        for key, value in originals.items():
            (directory / key).write_text(value.replace(old, new, 1) if key == filename else value)
        check(executable, directory, 1, diagnostic)


if __name__ == "__main__":
    main()
