#!/usr/bin/env python3
"""Run the two-step bounded, sphere-aware SW-1 coupling check on a supplied AMPS build."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

# Identical physical case and flight margin to the existing two-step bounded
# SW-1 comparison. AS_PERIODIC_1 is the historical packet schema name. The
# executable's compiled external boundary and runtime filter determine topology.
PACKET = Path(__file__).resolve().parents[1] / "filters/application-screen.params"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def launch(exe, root, ranks, sphere, launcher):
    run = root / (f"sphere-{ranks}r" if sphere else f"empty-{ranks}r")
    (run / "PT/plots").mkdir(parents=True)
    (run / "application-screen.params").write_bytes(PACKET.read_bytes())
    config = Path(__file__).resolve().parents[1] / "filters/bounded-body.in"
    (run / "filter.in").write_bytes(config.read_bytes())
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               AMPS_SCREEN_ABSORBING_SPHERE=str(int(sphere)), AMPS_SCREEN_FILTER_AUDIT_RHS="1")
    cmd = [launcher, "-n", str(ranks), str(exe), "-input", "filter.in"]
    with (run / "stdout.log").open("w") as out, (run / "stderr.log").open("w") as err:
        proc = subprocess.run(cmd, cwd=run, env=env, stdout=out, stderr=err)
    check(proc.returncode == 0, f"launch exited {proc.returncode} in {run}")
    lines = (run / "stdout.log").read_text().splitlines()

    def records(name):
        return [line.split()[1:] for line in lines if line.startswith(name + " ")]

    check(records("APP_COMPLETE") == [["2"]], f"incomplete run in {run}")
    check(records("APP_CLOSURE_FILTER") == [["bounded-body"]], "missing runtime selection")
    errors = {}
    for tag in ("APP_RESIDUAL", "APP_FILTER_RHS", "APP_FILTER_WORK"):
        rows = records(tag)
        check([int(row[0]) for row in rows] == [1, 2], f"missing {tag} samples")
        for _, *values in rows:
            value = float(values[0])
            bound = 1e-12 if tag == "APP_RESIDUAL" else float(values[1])
            check(math.isfinite(bound) and 0 <= value <= bound, f"{tag} exceeds its bound")
            if tag == "APP_FILTER_RHS":
                check(float(values[2]) > 100 * bound, "wrong-order magnetic current not resolved")
        errors[tag] = max(float(row[1]) for row in rows)
    hits = [[int(v) for v in row] for row in records("APP_SPHERE")]
    if sphere:
        check([row[0] for row in hits] == [0, 1, 2] and min(hits[-1][2:4]) > 0, "missing sphere contacts")
    else:
        check(not hits, "unexpected body in empty-box control")
    return {"ranks": ranks, "sphere": sphere, "maxima": errors, "particle_counts": hits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    exe, root = args.executable.resolve(), args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    result = {"executable_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(), "runs": []}
    try:
        for ranks, sphere in ((1, True), (4, True), (4, False)):
            result["runs"].append(launch(exe, root, ranks, sphere, args.launcher))
        check(result["runs"][0]["particle_counts"] == result["runs"][1]["particle_counts"],
              "layout-dependent contact or survivor history")
        result["status"] = "PASS"
    except (ValueError, OSError) as exc:
        result.update(status="ERROR" if "launch exited" in str(exc) or isinstance(exc, OSError) else "FAIL",
                      reason=str(exc))
        raise
    finally:
        (root / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        # This row belongs to the bounded-build runner in the GC+ECSIM
        # family. The detailed file retains each MPI layout's actual metrics.
        row = dict(test="SW-1 bounded-body geometry and coupled solve",
                   status=result["status"], reason=result.get("reason", "sphere on 1/4 ranks and empty box on 4"),
                   stage="check", log=str(root / "result.json"))
        (root / "results.jsonl").write_text(json.dumps(row) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
