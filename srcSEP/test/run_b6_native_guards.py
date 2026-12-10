#!/usr/bin/env python3
"""Check native legacy admission and ownership guards required by B6."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import time


def run_case(results, output, env, name, command, score, timeout=120):
    log = output / (name + ".log")
    status = "ERROR"
    code = None
    # Elapsed seconds include MPI startup, waiting, log I/O and the case
    # scorer. Keep failures in the same accounting as successful launches.
    started = time.monotonic()
    try:
        with log.open("x", encoding="utf-8") as stream:
            child = subprocess.run(command, cwd=output, env=env, stdout=stream,
                                   stderr=subprocess.STDOUT, timeout=timeout)
        code = child.returncode
        text = log.read_text(encoding="utf-8", errors="replace")
        # An MPI bootstrap error carries no verdict on model admission.
        if any(message in text for message in (
            "No network interfaces were found", "MPI_INIT failed", "socket() failed",
            "not enough slots available",
        )):
            reason = "MPI could not start the production application"
        else:
            status, reason = score(code, text)
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        reason = str(error)
    results.append({
        "check": name, "status": status, "exit_code": code,
        "reason": reason, "command": command, "log": log.name,
        "process_wall_s": time.monotonic() - started,
    })
    print(f"{status} {name} {reason}")


def production_score(code, text):
    # An arbitrary nonzero exit such as a bad option does not exercise
    # the production closure guard. Require its own message and status.
    marker = "approved polarized weak-Alfven production closure is unavailable"
    if code == 1 and marker in text:
        return "PASS", "production closure rejected active legacy evolution"
    return "FAIL", "missing expected production closure refusal"


def owner_score(report_path):
    def score(code, _text):
        # PNW02 reads authoritative native arrays before and after rejection.
        # It covers an active private four-spectrum owner and invalid legacy
        # bin count and k range. Reuse its native result and preserve SKIP.
        entries = json.loads(report_path.read_text())["results"]
        if len(entries) != 1 or entries[0]["id"] != "PNW02":
            return "ERROR", "PNW02 report has an unexpected result set"
        case = entries[0]
        status = case["status"]
        if (status == "PASS" and code != 0) or status not in ("PASS", "FAIL", "SKIP", "ERROR"):
            return "ERROR", "PNW02 report conflicts with the process outcome"
        return status, case["message"]
    return score


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", required=True, type=Path, help="linked srcSEP/AMPS executable")
    parser.add_argument("--build-revision", required=True, help="source revision recorded by the build")
    parser.add_argument("--output-dir", required=True, type=Path, help="fresh directory for native evidence")
    parser.add_argument("--mpiexec", default="mpiexec")
    args = parser.parse_args()
    executable = args.amps.resolve(strict=True)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    results = []
    for model, source in (
        ("integrated", "self-consistent-integrated"),
        ("wave-number-resolved", "self-consistent-spectral"),
    ):
        command = [args.mpiexec, "-n", "1", str(executable),
                   "--turbulence-model", model, "--turbulence-source", source, "--coupling", "on"]
        run_case(results, output, env, model + "-preflight", command, production_score)
    for ranks in (1, 2):
        report = output / f"pnw02-n{ranks}"
        # Match the existing native-storage fixture in the SEP orchestrator.
        # SWCME provides the declared diagnostic snapshot, while the source
        # selector allocates exactly the legacy fixed grid for the guard.
        command = [args.mpiexec, "-n", str(ranks), str(executable), "--test", "PNW02",
                   "--test-output", str(report), "--shock-model", "swcme1d",
                   "--turbulence-model", "wave-number-resolved",
                   "--turbulence-source", "self-consistent-spectral",
                   "--coupling", "off", "--cascade", "off", "--reflection", "off"]
        run_case(results, output, env, f"owner-grid-n{ranks}", command, owner_score(report / "results.json"))
    receipt = {
        "schema": 1, "scope": "admission-and-ownership-guards", "build_revision": args.build_revision,
        "executable": str(executable), "executable_sha256": sha256(executable.read_bytes()).hexdigest(),
        "omp_threads": 1, "results": results,
    }
    (output / "results.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return int(any(case["status"] != "PASS" for case in results))


if __name__ == "__main__":
    raise SystemExit(main())
