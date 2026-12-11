#!/usr/bin/env python3
"""Check Mars runtime input through the linked executable before mesh setup."""

import argparse
import os
from pathlib import Path
import subprocess

from run_merged_regression import OXYGEN_CASE, REGISTRY, TEST_INPUT, inputs


# Each fixture changes one value or declaration in the accepted O input.
# Assert the specific Mars diagnostic so this test cannot pass because MPI,
# a dependency, or an unrelated part of the configuration failed.
REJECTIONS = (
    ("radius", "mars.in", "radius_m = 3396000", "radius_m = 3388250",
     "disagrees with the compiled radius"),
    ("clock", "mars.in", "time_step_mode = species-local", "time_step_mode = single-global",
     "expected time_step_mode"),
    ("inline-selector", "mars.in", "  active_species = O", "  active_species = O\n  case.O = o2p-dr-permax2",
     "unsupported key case.O"),
    ("unavailable-species", "mars.in", "active_species = O", "active_species = C",
     "Requested species is not compiled"),
    ("missing-asset", "mars.in", "MGITM_PERMAX2.dat", "missing.dat",
     "Missing atmosphere"),
    ("hash", "mars.in", "74d6157e", "64d6157e",
     "Atmosphere SHA-256 mismatch"),
    ("role", "mars.in", "source.O,collisions", "source.C,collisions",
     "expected roles"),
    ("collision-dataset", "mars.in", "collision_dataset = PERMAX2",
     "collision_dataset = AEQMAX", "expected collision_dataset"),
    ("longitude-transform", "mars.in", "longitude_offset_deg = 0",
     "longitude_offset_deg = 180", "expected longitude_offset_deg"),
    ("joint", "mars.in", "active_species = O", "active_species = O,C",
     "qualified environment and transport gates"),
    ("unknown-key", "mars.in", "  maximum_time_steps", "  typo = 100\n  maximum_time_steps",
     "unsupported key typo"),
)


def check(executable, directory, ranks, expected_error=None, *,
          deck="mars.in", case_options=("-case", OXYGEN_CASE)):
    """Preserve stdout/stderr and require the early input-only exit."""
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none")
    command = ["mpirun", "-np", str(ranks), executable, "-i", deck, *case_options, "--check-input"]
    result = subprocess.run(command, cwd=directory, env=env, capture_output=True)
    (directory / "run.log").write_bytes(result.stdout + result.stderr)
    receipt = directory / "mars.resolved.in"
    if expected_error is None:
        # The loader broadcasts the canonical input digest and the two-rank
        # check can only exit successfully if both ranks verify it.
        passed = (result.returncode == 0 and receipt.is_file()
                  and f"  case = {case_options[1]}\n" in receipt.read_text())
    else:
        passed = (result.returncode != 0 and expected_error.encode() in result.stderr
                  and not receipt.exists())
    if not passed or (directory / "mesh.msh").exists():
        raise RuntimeError(f"Mars input check failed. See {directory / 'run.log'}")
    print(f"PASS {directory.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="3,396 km Oxygen-only executable")
    parser.add_argument("directory", type=Path, help="new directory for test evidence")
    parser.add_argument("--carbon-executable", type=Path, help="also resolve all six cases from one Carbon input")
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

    # Exercise the CLI contract without changing the accepted species deck.
    for name, options, diagnostic in (
        ("missing-cli-case", (), "Specify the Mars reaction with -case NAME"),
        ("unknown-cli-case", ("-case", "pdco"), f"available: {OXYGEN_CASE}"),
        ("duplicate-cli-case", ("-case", OXYGEN_CASE, "-case", OXYGEN_CASE), "Usage: amps"),
    ):
        directory = work / name
        directory.mkdir()
        check(executable, directory, 1, diagnostic, deck=deck, case_options=options)

    if args.carbon_executable:
        carbon = args.carbon_executable.resolve(strict=True)
        # The deck path stays fixed across these runs. Only the CLI case
        # changes, and the receipt must identify the selected case.
        for case in REGISTRY["cases"]:
            directory = work / case
            directory.mkdir()
            check(carbon, directory, 1, deck=TEST_INPUT / "mars-hot-carbon.in",
                  case_options=("-case", case))


if __name__ == "__main__":
    main()
