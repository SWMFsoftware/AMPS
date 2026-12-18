"""Run the bounded lunar qualification on one four-rank queue per stream."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

CASES = {
    "A": [("nodal-endpoint", "nodal", "mixed-body", 1000, 8054, "fine", "endpoint", "prescribed", 1),
          ("nodal-empty", "nodal", "mixed-wind", 1000, 8054, "fine", None, "prescribed", 1)],
    "B": [("native-trajectory", "native", "mixed-body", 1000, 8054, "fine", "trajectory", "prescribed", 1),
          ("nodal-trajectory", "nodal", "mixed-body", 1000, 8054, "fine", "trajectory", "prescribed", 1)],
    "C": [("native-outlet", "native", "mixed-body", 1000, 8054, "fine", "endpoint", "x-min", 1),
          ("native-box-1", "native", "mixed-wind", 20, 8054, "original", None, "prescribed", 1),
          ("native-box-2", "native", "mixed-wind", 20, 8054, "original", None, "prescribed", 2)],
    "D": [(f"native-ppc-{ppc}-{seed}", "native", "mixed-body", 1000, seed,
           "fine", "endpoint", "prescribed", 1)
          for ppc in (8, 16) for seed in range(8054 if ppc == 16 else 8055, 8058)],
}
METHODS = {"native": "native-constrained-amr", "nodal": "composite-nodal"}

def execute(campaign, case, cores):
    name, solver, kind, nstep, seed, population, geometry, boundary, scale = case
    run = campaign / name
    content = (campaign / (METHODS[solver] + "-bounded-magnetic.in")).read_text()
    if geometry is None:
        content = re.sub(r"(?ms)^#begin material: sphere\n.*?^#end material\n", "", content)
    else:
        content = content.replace("particle_geometry = endpoint", "particle_geometry = " + geometry)
    content = content.replace("boundary = prescribed", "boundary = " + boundary)
    high = name.startswith("native-ppc-16-")
    exe = campaign / "bin" / ("amps-fine16" if high else "amps")
    revision = (campaign / "revision").read_text().strip()
    if not exe.is_file():
        raise FileNotFoundError(exe)
    (run / "PT/plots").mkdir(parents=True)
    deck = run / "wind.in"
    deck.write_text(content)
    command = ["taskset", "-c", cores, "mpiexec", "--bind-to", "none", "-n", "4",
               str(exe), "--bounded-wind", "-i", "wind.in", kind, str(16*scale),
               str(nstep), ".1", population, str(seed)]
    if name.startswith("native-box-"):
        command.append(str(scale))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    manifest = {"revision": revision, "command": command,
                "executable_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
                "input_sha256": hashlib.sha256(deck.read_bytes()).hexdigest(),
                "mpi_ranks": 4, "omp_threads": 1, "seed": seed, "steps": nstep,
                "markers_per_fine_cell": 16 if high else 8, "surface": geometry,
                "boundary": boundary, "start_unix": time.time()}
    (run / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("START", name, flush=True)
    with (run / "run.log").open("wb") as log:
        result = subprocess.run(command, cwd=run, env=env, stdout=log,
                                stderr=subprocess.STDOUT, check=False)
    (run / "exit.status").write_text(str(result.returncode) + "\n")
    print("EXIT", name, result.returncode, flush=True)
    return result.returncode

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("stream", choices=CASES)
    parser.add_argument("cores")
    parser.add_argument("--population", choices=("8", "16"), default="8")
    args = parser.parse_args()
    cases = CASES[args.stream]
    if args.stream == "D":
        cases = [c for c in cases if c[0].startswith("native-ppc-" + args.population + "-")]
    failed = False
    for case in cases:
        failed |= execute(args.campaign.resolve(), case, args.cores) != 0
    raise SystemExit(int(failed))
