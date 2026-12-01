#!/usr/bin/env python3
"""Run a linked GCV-19 fixture and write a manifest and result."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys


def sha256(path):
    with path.open("rb") as source:
        checksum = hashlib.sha256()
        for block in iter(lambda: source.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def now():
    return datetime.now(timezone.utc).isoformat()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("parameters", type=Path, help="GCV-05 v3 parameter file")
    parser.add_argument("output", type=Path, help="new run directory")
    parser.add_argument("--theta", type=float, default=0.5)
    parser.add_argument("--faces", choices=["FD", "FN", "FM"], default="FD")
    parser.add_argument("--model", choices=["B0", "B1", "B2", "N1"], default="B0")
    parser.add_argument("--steps", type=int, default=20)
    parser.add_argument("--drive-amplitude", type=float, default=0)
    parser.add_argument("--polarization", choices=["on", "off"], default="on")
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--ranks", choices=[1, 4], type=int, default=1)
    parser.add_argument("--magnetic-pair", choices=["l1", "s2"], default="l1")
    parser.add_argument("--expect-theta-rejection", action="store_true")
    parser.add_argument("--build-identity", type=Path, required=True,
                        help="build log or manifest with revision, diff, compiler and AMPS configuration")
    args = parser.parse_args()
    if not math.isfinite(args.theta) or not math.isfinite(args.drive_amplitude):
        parser.error("finite theta and drive amplitude required")
    if args.expect_theta_rejection == (0.5 <= args.theta <= 1.0):
        parser.error("theta outside [0.5,1] requires the negative control")
    if args.model == "B1" and args.drive_amplitude <= 0:
        parser.error("B1 requires the independently declared electric drive amplitude")
    exe = args.executable.resolve(strict=True)
    parameters = args.parameters.resolve(strict=True)
    build = args.build_identity.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir(parents=True)
    (output/"PT"/"plots").mkdir(parents=True)
    shutil.copyfile(parameters, output/"gcv19.params")
    shutil.copyfile(build, output/"build-identity.txt")

    overrides = {
        "GCV19_THETA": str(args.theta), "GCV19_STEPS": str(args.steps),
        "GCV19_FACES": args.faces, "GCV19_MODEL": args.model,
        "GCV19_POLARIZATION": args.polarization,
        "GCV19_DRIVE_AMPLITUDE": str(args.drive_amplitude),
        "GCV19_PARAMS": "gcv19.params", "OMP_NUM_THREADS": "1",
    }
    if args.magnetic_pair == "s2":
        overrides["GCV19_MAGNETIC_PAIR"] = "s2"
    environment = {**os.environ, **overrides, "GCV19_MAGNETIC_PAIR": args.magnetic_pair}
    command = [args.launcher, "-n", str(args.ranks), str(exe)]
    manifest = dict(test="GCV-19", executable=str(exe), executable_sha256=sha256(exe),
                    input_sha256=sha256(parameters), build_identity_sha256=sha256(build),
                    environment=overrides, mpi_ranks=args.ranks, random_seed=100, external_data=[],
                    start_utc=now(), command=command)
    try:
        with (output/"stdout.log").open("w") as out, (output/"stderr.log").open("w") as err:
            process = subprocess.run(command, cwd=output,
                                     env=environment, stdout=out, stderr=err)
    except OSError as exc:
        manifest.update(end_utc=now(), exit_code=None, launcher_error=str(exc))
        dump(output/"run_manifest.json", manifest)
        dump(output/"result.json", {"status": "ERROR", "reason": str(exc)})
        return 2
    manifest.update(end_utc=now(), exit_code=process.returncode)
    dump(output/"run_manifest.json", manifest)
    traces = [output/"gcv19.trace"] if args.ranks == 1 else [
        output/f"gcv19-rank-{rank:03d}.trace" for rank in range(args.ranks)]
    if args.expect_theta_rejection:
        if args.magnetic_pair == "s2":
            for trace in traces:
                if trace.is_file():
                    with trace.open() as data:
                        header = next((line.split() for line in data if line.startswith("H ")), [])
                else:
                    header = []
                if len(header) != 20 or header[-1] != "s2":
                    dump(output/"result.json", {"status": "ERROR", "reason": "missing S2 driver header"})
                    return 2
        combined = (output/"stdout.log").read_text() + (output/"stderr.log").read_text()
        error_log = output/"PT"/"amps_error.log"
        if error_log.is_file():
            combined += error_log.read_text()
        passed = (process.returncode != 0 and "outside the supported range 1/2 <= theta <= 1" in combined)
        status = "PASS" if passed else ("FAIL" if process.returncode == 0 else "ERROR")
        dump(output/"result.json", dict(status=status, typed_theta_rejection=passed))
        return 0 if passed else (1 if status == "FAIL" else 2)
    if process.returncode:
        dump(output/"result.json", dict(status="ERROR", reason="linked run failed", exit_code=process.returncode))
        return 2
    checker = Path(__file__).with_name("check.py")
    command = [sys.executable, "-I", str(checker), *map(str, traces), str(output/"result.json")]
    if args.magnetic_pair == "s2":
        command += ["--magnetic-pair", "s2"]
    return subprocess.run(command).returncode


if __name__ == "__main__":
    sys.exit(main())
