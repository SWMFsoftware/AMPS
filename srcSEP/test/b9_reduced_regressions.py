"""Finish the certified B9 campaign on its pinned native build and eight-slot host."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

from b11_benchmark_contract import digest
from run_b9_feedback_qualification import publish

ROOT = Path(__file__).resolve().parents[2]
PYTHON = "/usr/bin/python3"
STAGES = ("b6-native-witness", "b6-native-guards", "b7-native-transport",
          "b8-native-rates", "b9-native-exchange", "b10-native-restart")


def run(d, writer, wait_for_census):
    d = d.resolve(strict=True)
    tree = d / "build-tree"
    exe = tree / "amps"
    freeze = json.loads((d / "freeze.json").read_text())
    if digest(exe) != freeze["executable_sha256"]:
        raise ValueError("regression binary differs from frozen build")
    epoch = (d / "base-revision").stat().st_mtime
    while True:
        state = json.loads((d / "census/results.json").read_text())["status"]
        if state == "PASS":
            break
        if state != "RUNNING" or not wait_for_census or time.time() > epoch + 12*3600:
            raise ValueError(f"census gate {state}")
        time.sleep(30)
    scratch = d / "scratch"
    scratch.mkdir(exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               B11_PYTHON=PYTHON, TMPDIR=str(scratch))
    stages = [
        ("layout", ROOT, [ROOT/"srcSEP/test/b9_reduced_score.py", "--campaign", d,
                          "--amps", exe, "--suite", "layout"]),
        ("predecessors", tree, [tree/"tools/sep_test_orchestrator.py", "--app", "srcsep", "--skip-build",
                                *[v for s in STAGES for v in ("--only", s)], "--output-dir", d/"predecessors"]),
        ("cv-fixtures", tree, [tree/"srcSEP/test/run_tests.py", "--amps", exe, "--plot", "none",
                               *[v for i in range(6, 13) for v in ("--validation-case", f"CV{i:02d}")],
                               "--output-dir", d/"cv-fixtures"]),
        ("controls", tree, [tree/"srcSEP/test/run_legacy_native_controls.py", "--amps", exe,
                            "--build-revision", freeze["base_revision"], "--output-dir", d/"controls",
                            "--jobs", "2", "--make-jobs", "4", "--schema5-writer", writer.resolve(strict=True)]),
        ("reduced-faults", ROOT, [ROOT/"srcSEP/test/b9_reduced_faults.py", "--campaign", d]),
    ]
    result = d / "regression-phases.json"
    previous = json.loads(result.read_text())["phases"] if result.exists() else []
    passed = {r["name"] for r in previous if r["status"] == "PASS"}
    for name, cwd, args in stages:
        if name in passed:
            continue
        start = time.monotonic()
        # timeout's process group includes mpiexec and its local children. Reserve
        # time to collect and verify the evidence after workers have drained.
        remaining = int(epoch + 12*3600 - time.time() - 900)
        if remaining <= 0:
            raise TimeoutError("insufficient campaign time for regression and archive")
        cmd = ["timeout", "--kill-after=10s", f"{remaining}s", PYTHON, "-B", *map(str, args)]
        log = d / f"followup-{name}-{len(previous)}.log"
        print(f"starting {name}", flush=True)
        with log.open("x") as output:
            code = subprocess.run(cmd, cwd=cwd, stdout=output, stderr=subprocess.STDOUT, env=env).returncode
        previous.append(dict(name=name, status="PASS" if not code else "ERROR", exit_code=code,
                             elapsed_s=time.monotonic()-start, command=cmd, log=log.name,
                             log_sha256=digest(log)))
        publish(result, dict(phases=previous, executable_sha256=digest(exe)))
        print(name, previous[-1]["status"], flush=True)
        # A failed control cannot qualify the run. Preserve the report and
        # finish independent controls while the failed phase is investigated.
    return int(any(not any(r["name"]==s and r["status"]=="PASS" for r in previous)
                   for s, _, _ in stages))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--schema5-writer", type=Path, required=True)
    parser.add_argument("--after-census", action="store_true")
    args = parser.parse_args()
    raise SystemExit(run(args.campaign,args.schema5_writer,args.after_census))
