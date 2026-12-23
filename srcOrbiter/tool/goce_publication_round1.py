#!/usr/bin/env python3
"""Reproduce Round 1 GOCE tables and figures from existing native runs.

This entry point never launches a simulation or reads flight residuals.
Each component retains its own input audits, physical units and scope.
Creating a final manifest means the analysis completed, independently of
whether the original numerical criteria passed or failed.
"""

import argparse
from pathlib import Path
import subprocess
import sys

from goce_sampling_convergence import REPO, RUN_ROOT, sha256, write_json
from prepare_goce_common_geometry import SOURCE, prepare, verify


# Identify the exact executions in the December 23 study. Searching for
# the newest directory could silently mix seeds, meshes or force histories
# from other campaigns. The geometry probe ran in geometry/, and its raw
# readbacks are deliberately independent of the regenerated input files.
PILOT = RUN_ROOT / "goce-round1a-startup-pilot-20261223-6ac1bb5"
CLOCK = RUN_ROOT / "goce-publication-round1-mZFHOOae/impact-clock-replay"
SLAB_REPEATS = RUN_ROOT / "goce-workstreams-20261223-KMal3kNt/slab-v4"
GEOMETRY = RUN_ROOT / "goce-common-geometry-20261223-THlNv76v"
STL = Path("/data/vtenishe/goce/raw/aerodynamics-geometry/goce.STL")


def regenerate(output):
    """Write a fresh report, preserving partial evidence on any failure."""
    output.mkdir()
    # Keep the slab and spacecraft analysis environments separate. Some
    # of the archived job manifests have paths relative to the AMPS root.
    # Capture each log locally so a failed readback identifies its stage.
    tasks = (
        ("startup", "tool/goce_startup_statistics.py", ()),
        ("direct", "tool/goce_direct_startup.py", ()),
        ("slab", "test/goce_slab_discrepancies.py", (RUN_ROOT, SLAB_REPEATS)),
        ("pilot", "tool/goce_startup_pilot.py", ("report", PILOT)),
        ("delay", "tool/goce_impact_delay.py", ("report", CLOCK, "--output")),
    )
    for name, tool, arguments in tasks:
        print(f"Regenerating {name}", flush=True)
        command = [sys.executable, "-B", REPO / "srcOrbiter" / tool, *arguments, output / name]
        with (output / (name + ".log")).open("x") as log:
            subprocess.run(command, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)

    # Repeat the exact-intersection and original-source checks. Requiring
    # one normal cache prevents accidentally comparing a different start.
    print("Verifying native geometry", flush=True)
    package = output / "geometry"
    prepare(REPO / SOURCE, package, STL)
    normals, = (GEOMETRY / "orbiter").glob("amr.sig=*.TriangulationExternalNormalVector.bin")
    native = verify(package, GEOMETRY / "amps-readback.bdf", GEOMETRY / "geometry/sparta-readback.surf",
                    GEOMETRY / "sparta.log", normals)
    write_json(package / "native.json", native)

    # A missing partner in a PNG/EPS pair is an incomplete regeneration.
    # File hashes identify this execution. Vector metadata can contain a
    # creation date, so compare plotted values when comparing new reports.
    for stem in ("startup/startup-and-seed-scatter", "slab/slab-discrepancies", "delay/impact-delays"):
        for extension in (".png", ".eps"):
            if (output / (stem + extension)).stat().st_size == 0:
                raise ValueError(f"Empty plot {stem}{extension}")
    write_json(output / "manifest.json", dict(
        scope="Round 1 diagnostic regeneration, no new solver runs or qualification",
        script_sha256=sha256(Path(__file__)),
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
        artifacts_sha256={str(p.relative_to(output)): sha256(p) for p in sorted(output.rglob("*")) if p.is_file()},
    ))
    print(output / "manifest.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="A new directory for this regeneration")
    regenerate(parser.parse_args().output.resolve())
