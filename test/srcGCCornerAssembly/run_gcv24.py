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

    exe = args.executable.resolve(strict=True)
    config = args.compile_input.resolve(strict=True)
    assert exe.is_file() and os.access(exe, os.X_OK), exe
    output = args.run_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    shutil.copy(config, output / config.name)
    (output / "PT" / "plots").mkdir(parents=True)

    app_dir = Path(__file__).resolve().parent
    root = app_dir.parents[1]
    revision = subprocess.check_output(("git", "-C", root, "rev-parse", "HEAD"), text=True).strip()
    command = [args.mpiexec, "-n", str(args.ranks), str(exe)]
    manifest = {
        "test": "GCV-24",
        "started_utc": now(),
        "source_revision": revision,
        "fixture_driver_sha256": sha256(app_dir / "main.cpp"),
        "oracle_sha256": sha256(app_dir / "check_gcv24.py"),
        "executable_sha256": sha256(exe),
        "compile_input_sha256": sha256(config),
        "compile_input": config.name,
        "boundary": args.boundary,
        "mpi_ranks": args.ranks,
        "omp_threads": 1,
        "random_seed": 100,
        "external_data": "none",
        "command": command,
    }
    with (output / "stdout.log").open("w") as stdout, (output / "stderr.log").open("w") as stderr:
        try:
            return_code = subprocess.run(command, cwd=output, stdout=stdout, stderr=stderr,
                                         env={**os.environ, "OMP_NUM_THREADS": "1"}).returncode
        except OSError as error:
            return_code = 127
            print(error, file=stderr)
    manifest.update(finished_utc=now(), exit_code=return_code)
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if return_code:
        result = {"status": "ERROR", "reason": "MPI/application failed, see stderr.log",
                  "exit_code": return_code}
        (output / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(result["reason"], file=sys.stderr)
        return 2
    return subprocess.run(
        [sys.executable, "-I", app_dir / "check_gcv24.py", output, args.boundary, str(args.ranks)],
        check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
