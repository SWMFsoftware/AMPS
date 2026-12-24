#!/usr/bin/env python3
"""Render the registered V4 report with Matplotlib 3.1 layout compatibility."""

import argparse
from datetime import datetime, timezone
import hashlib
import importlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import time


# Only the presentation call differed between the registered source and the
# available Matplotlib. Keep the frozen code and compare the whole file
# before using the compatibility copy. No scientific code is amended.
FROZEN_LAYOUT = b'figsize=(11, 4.8), layout="constrained"'
COMPATIBLE_LAYOUT = b'figsize=(11, 4.8), constrained_layout=True'
REPORTER = "goce_publication_r2b_analysis.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def save(path, record):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def load(path):
    return json.loads(path.read_text())


def verify_compatible(frozen, compatible):
    original = frozen.read_bytes()
    if original.count(FROZEN_LAYOUT) != 1 or compatible.read_bytes() != original.replace(FROZEN_LAYOUT, COMPATIBLE_LAYOUT):
        raise ValueError("Reporter must differ from registration only in the Matplotlib layout keyword")


def audit(output, destination, compatible):
    import sys
    frozen = output / "source/srcOrbiter/test"
    sys.path.insert(0, str(frozen))
    registered = importlib.import_module("goce_publication_r2b")
    plan, _ = registered.verify_plan(output)
    verify_compatible(frozen / REPORTER, compatible)
    spec = importlib.util.spec_from_file_location("goce_r2b_compatible", compatible)
    renderer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(renderer)
    return renderer.report(output, plan, destination)


def worker_alive(pid):
    try:
        status = Path(f"/proc/{pid}/stat").read_text()
    except FileNotFoundError:
        return False
    return status.rsplit(")", 1)[1].split()[0] != "Z"


def wait_and_audit(output, native_worker, report_directory):
    manifest = load(report_directory / "launch.json")
    for name, key in ((Path(__file__).name, "launcher_sha256"), (REPORTER, "compatible_reporter_sha256")):
        if digest(report_directory / name) != manifest[key]:
            raise ValueError(f"Deferred reporter input changed at {report_directory / name}")
    worker = output / "workers" / native_worker
    receipt = worker / "exit.json"
    pid = load(worker / "pid.json")["pid"]
    while not receipt.exists() and worker_alive(pid):
        time.sleep(30)
    destination = report_directory / "audit"
    result = dict(plan_sha256=manifest["plan_sha256"], recorded_at_utc=timestamp(),
                  native_worker_exit=load(receipt) if receipt.exists() else "NO_EXIT_RECEIPT")
    code = 1
    try:
        document = audit(output, destination, report_directory / REPORTER)
        relative = str((destination / "report.json").relative_to(output))
        result.update(status=document["inference_status"], native_counts=document["native_counts"],
                      report=relative, report_sha256=digest(destination / "report.json"))
        code = int(result["status"] != "EVALUATED")
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        result.update(status="ERROR", reason=str(exc))
        raise
    finally:
        save(report_directory / "exit.json", dict(result, exit_code=code))
        if code == 0:
            save(output / "final-report.json", result)
    return code


def detach(output, native_worker):
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    directory = output / "finalizer" / stamp
    directory.mkdir(parents=True)
    launcher = directory / Path(__file__).name
    source_directory = Path(__file__).resolve().parent
    shutil.copyfile(Path(__file__), launcher)
    reporter = directory / REPORTER
    shutil.copyfile(source_directory / REPORTER, reporter)
    verify_compatible(output / "source/srcOrbiter/test" / REPORTER, reporter)
    command = ["/usr/bin/taskset", "--cpu-list", "12", "/usr/bin/python3", "-B",
               str(launcher), "wait", str(output), native_worker, str(directory)]
    plan_digest = (output / "plan.sha256").read_text().strip()
    save(directory / "launch.json", dict(command=command, requested_at_utc=timestamp(), plan_sha256=plan_digest,
                                         launcher_sha256=digest(launcher), compatible_reporter_sha256=digest(reporter)))
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg", MPLCONFIGDIR=str(directory / "matplotlib"))
    with (directory / "finalizer.log").open("x") as log:
        process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                   start_new_session=True, env=env)
    save(directory / "pid.json", dict(pid=process.pid, session_id=process.pid))
    print(f"Detached reporting process {process.pid}, log {directory / 'finalizer.log'}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    for action in ("start", "wait", "audit"):
        phase = actions.add_parser(action)
        phase.add_argument("output", type=Path)
        if action != "audit":
            phase.add_argument("native_worker")
        if action != "start":
            phase.add_argument("destination", type=Path)
    args = parser.parse_args()
    output = args.output.resolve(strict=True)
    if args.action == "start":
        detach(output, args.native_worker)
    elif args.action == "wait":
        raise SystemExit(wait_and_audit(output, args.native_worker, args.destination.resolve(strict=True)))
    else:
        compatible = Path(__file__).resolve().with_name(REPORTER)
        result = audit(output, args.destination.resolve(), compatible)
        print(json.dumps({k: result[k] for k in ("inference_status", "native_counts")}), flush=True)


if __name__ == "__main__":
    main()
