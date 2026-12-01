#!/usr/bin/env python3
"""Launch one GCV-24 layout and record its inputs, logs and oracle verdict."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def now():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("boundary", choices=("bounded", "periodic"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    parser.add_argument("executable", type=Path)
    parser.add_argument("compile_input", type=Path)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--mpiexec", default="mpiexec")
    args = parser.parse_args()

    exe = args.executable.resolve()
    config = args.compile_input.resolve()
    output = args.run_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    result_path = output / "result.json"
    manifest_path = output / "run_manifest.json"

    app_dir = Path(__file__).resolve().parent
    root = app_dir.parents[1]
    command = [args.mpiexec, "-n", str(args.ranks), str(exe)]
    manifest = {
        "test": "GCV-24",
        "started_utc": now(),
        "compile_input": config.name,
        "boundary": args.boundary,
        "mpi_ranks": args.ranks,
        "omp_threads": 1,
        "random_seed": 100,
        "external_data": "none",
        "command": command,
    }
    try:
        if not exe.is_file() or not os.access(exe, os.X_OK):
            raise OSError(f"missing or non-executable AMPS binary: {exe}")
        shutil.copy(config, output / config.name)
        (output / "PT" / "plots").mkdir(parents=True)
        revision = subprocess.check_output(("git", "-C", root, "rev-parse", "HEAD"), text=True).strip()
        manifest.update(source_revision=revision, fixture_driver_sha256=sha256(app_dir / "main.cpp"),
                        runner_sha256=sha256(Path(__file__)), oracle_sha256=sha256(app_dir / "check_gcv24.py"),
                        executable_sha256=sha256(exe), compile_input_sha256=sha256(output / config.name))
        with (output / "stdout.log").open("w") as stdout, (output / "stderr.log").open("w") as stderr:
            return_code = subprocess.run(command, cwd=output, stdout=stdout, stderr=stderr,
                                         env={**os.environ, "OMP_NUM_THREADS": "1"}).returncode
    except (OSError, subprocess.CalledProcessError) as error:
        manifest.update(finished_utc=now(), exit_code=None, infrastructure_error=str(error))
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        result_path.write_text(json.dumps({"status": "ERROR", "reason": str(error)}, indent=2) + "\n")
        return 2
    manifest.update(finished_utc=now(), exit_code=return_code)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    if return_code:
        result = {"status": "ERROR", "reason": "MPI/application failed, see stderr.log",
                  "exit_code": return_code}
        result_path.write_text(json.dumps(result, indent=2) + "\n")
        print(result["reason"], file=sys.stderr)
        return 2
    # Preserve oracle output even if an interpreter failure leaves no JSON.
    # A verdict is usable only when the process and its result agree.
    try:
        with (output / "checker.log").open("w") as log:
            scored = subprocess.run(
                [sys.executable, "-I", app_dir / "check_gcv24.py", output, args.boundary, str(args.ranks)],
                stdout=log, stderr=subprocess.STDOUT)
        result = json.loads(result_path.read_text())
        if {0: "PASS", 1: "FAIL", 2: "ERROR"}.get(scored.returncode) != result["status"]:
            raise ValueError(f"checker exit {scored.returncode} disagrees with its result")
        return scored.returncode
    except (OSError, ValueError, TypeError, KeyError) as error:
        result = {"status": "ERROR", "reason": f"checker infrastructure: {error}", "log": "checker.log"}
        result_path.write_text(json.dumps(result, indent=2) + "\n")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
