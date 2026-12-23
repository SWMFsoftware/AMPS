#!/usr/bin/env python3
"""Run the two experimental wall laws through AMPS on the inclined CEA plate.

Each job gets its own output directory, native velocity events, configuration,
component forces and log. A failed launch invalidates the experiment.
Every recorded velocity must belong to a completed physical trajectory.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
DECK = ROOT / "input/test/beam-oxygen.in"
RANKS = 4
ANGLES = (0, 15, 30, 45, 60)


def matrix():
    """Keep disjoint rank seeds and all Figure 14 angles, including normal incidence."""
    for i, angle in enumerate(ANGLES):
        for material, base in (("fep", 2016100000), ("alodine", 2016100100)):
            yield f"raw-{material}-{angle:02}", f"raw-{material}", angle, base + 10*i, 4096
    yield "raw-smooth", "raw-smooth", 45, 2016100200, 4096
    yield "dcll-silica", "dcll-silica", 60, 2016100300, 1_000_000


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_inputs(executable, output, flight):
    """Check expected diagnostics, so an MPI or parser crash cannot pass.

    Keep the original decks intact. The malformed inputs are local copies
    and --check-input exercises the production validator before injection.
    """
    output.mkdir(parents=True, exist_ok=False)

    def probe(name, program, text, case, expected=None, extra=()):
        deck = output / (name+".in")
        deck.write_text(text)
        cmd = ["mpiexec", "-n", str(RANKS), str(program), "-i", str(deck),
               "-case", case, "--check-input", *extra]
        p = subprocess.run(cmd, cwd=output, stderr=subprocess.STDOUT, stdout=subprocess.PIPE,
                           env=dict(os.environ, OMP_NUM_THREADS="1"), text=True, timeout=60)
        (output / (name+".log")).write_text(p.stdout)
        if expected is None:
            ok = p.returncode == 0 and "! resolved_sha256=" in p.stdout
        else:
            ok = p.returncode != 0 and expected in p.stdout
        if not ok:
            raise ValueError(f"Unexpected exit or diagnostic for {name}. Check {name}.log")
        print("PASS", name, flush=True)

    source = DECK.read_text()
    for case in ("raw-fep", "raw-alodine", "raw-smooth", "dcll-silica"):
        probe(case, executable, source, case)
    for name, old, new, expected in (
        ("budget", "134217728", "2.5", "max_collisions must be an integer"),
        ("axis", "principal_x = -0.6", "principal_x = 0.6", "must be tangent"),
        ("anisotropy", "anisotropy = 0.60", "anisotropy = 0", "B > 0"),
        ("depth", "well_depth_kj_mol = 45.0", "well_depth_kj_mol = -1", "well depth"),
    ):
        probe(name, executable, source.replace(old, new, 1), "raw-fep", expected)
    for name, old, new, expected in (
        ("energy", "beam_energy_ev = 5", "beam_energy_ev = 4", "differs from the declared beam"),
        ("phase-scale", "s_normal = 8", "s_normal = 0", "positive velocity scales"),
        ("alpha", "accommodation = 0.72", "accommodation = 1.2", "energy coefficients"),
        ("missing", "d_normal = 4", "", "requires 'species.O_NRLMSIS.d_normal'"),
    ):
        probe(name, executable, source.replace(old, new, 1), "dcll-silica", expected)
    probe("angle-override", executable, source, "dcll-silica", "differs from the declared beam",
          ("-wall-angle", "45"))
    if flight:
        original = (ROOT / "input/goce-flight/flight.in").read_text()
        probe("flight-control", flight, original, "epoch-042")
        for name in ("raw3d_experimental", "dcll_beam_experimental"):
            probe("flight-"+name, flight, original.replace("model = dria", "model = "+name, 1),
                  "epoch-042", "requires the single-species monoenergetic plate test")


def run(executable, output, jobs):
    """Retain exit status even when the solver aborts or omits a required file."""
    output.mkdir(parents=True, exist_ok=False)
    deck = output / DECK.name
    shutil.copyfile(DECK, deck)
    plan = dict(deck_sha256=sha(deck), executable_sha256=sha(executable),
                geometry_sha256=sha(ROOT / "srcOrbiter/test/flat-plate/plate.mail"),
                mpi_ranks=RANKS, threads=1, matrix=list(matrix()))
    (output / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")

    def launch(row):
        label, case, angle, seed, count = row
        directory = output / label
        directory.mkdir()
        command = ["mpiexec", "-n", str(RANKS), str(executable), "-i", str(deck),
                   "-case", case, "-wall-angle", str(angle), "-wall-seed", str(seed)]
        start = time.monotonic()
        with (directory / "amps.log").open("x") as log:
            proc = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none"))
        expected = ["wall-events.f64", "wall-summary.json", "wall-parameters.txt",
                    "PT/plots/force-components.jsonl"]
        files = {name: sha(directory / name) for name in expected if (directory / name).is_file()}
        receipt = dict(command=command, seconds=time.monotonic()-start, exit_status=proc.returncode,
                       seed=seed, samples=count, sha256=files)
        (directory / "run.json").write_text(json.dumps(receipt, indent=2) + "\n")
        ok = proc.returncode == 0 and len(files) == len(expected)
        print(label, "completed" if ok else "ERROR", round(receipt["seconds"], 1), flush=True)
        return ok

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(launch, matrix()))
    if not all(results):
        raise SystemExit("Incomplete beam campaign. See the affected amps.log and run.json files.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=1, help="concurrent four-rank jobs")
    parser.add_argument("--check-inputs", action="store_true", help="only test positive and negative preflights")
    parser.add_argument("--flight", type=Path, help="also test rejection in the standard GOCE build")
    args = parser.parse_args()
    if args.check_inputs:
        check_inputs(args.executable.resolve(strict=True), args.output.resolve(),
                     args.flight.resolve(strict=True) if args.flight else None)
    elif args.flight or args.jobs < 1:
        parser.error("Use --flight only with --check-inputs and specify at least one job")
    else:
        run(args.executable.resolve(strict=True), args.output.resolve(), args.jobs)
