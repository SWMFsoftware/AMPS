#!/usr/bin/env python3
"""Run the two existing GOCE Table regressions from a fresh, built checkout."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess


FLIGHT = "GOCE-flight-epoch-042"
WALL = "GOCE-wall-selection"
FLIGHT_OUTPUTS = (
    "drag-coefficient-test.dat",
    "test_Orbiter_Drag_Coefficient.dat",
    "test_Orbiter.dat",
    "amps.cut-cell.surface-data.out=6.dat",
)
WALL_CASES = tuple(
    f"{wall}-two-orbits-{epoch}"
    for wall in ("dria", "folded-e05")
    for epoch in ("001", "050")
)
RANKS = 4


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    serialized = json.dumps(value, indent=2, allow_nan=False) + "\n"
    with path.open("x") as output:
        output.write(serialized)


def digest(path):
    """Return the digest of a specific artifact without retaining its contents."""
    sha = hashlib.sha256()
    with path.open("rb") as content:
        for block in iter(lambda: content.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def referenced_files():
    for name in FLIGHT_OUTPUTS:
        extension = ".gz" if name.startswith("amps.cut-cell.") else ""
        yield f"output/test_GOCE/{name}.ref_np{RANKS}{extension}"
    for case in WALL_CASES:
        yield f"srcOrbiter/test/goce-wall-selection/{case}.dat.ref_np{RANKS}"


def capture(command, directory):
    return subprocess.check_output(command, cwd=directory, text=True).strip()


def build(directory, source, cpus, jobs):
    """Configure and build the Table application from a clean source snapshot."""
    directory.mkdir()
    tree = directory / "nightly-tree"
    tree.mkdir()
    revision = capture(["git", "rev-parse", "HEAD"], source)
    with subprocess.Popen(["git", "archive", revision], cwd=source, stdout=subprocess.PIPE) as archive:
        subprocess.run(["tar", "-xf", "-", "-C", tree], stdin=archive.stdout, check=True)
        if archive.wait():
            raise ValueError("Could not export the selected AMPS revision")

    # Use the installed local SHARE and util sources and library without
    # rebuilding or writing to the user's active dependency checkout.
    dependencies = {}
    for component in ("share", "util"):
        dependency = source / component
        dependencies[component] = capture(["git", "rev-parse", "HEAD"], dependency)
        shutil.copytree(dependency, tree / component, symlinks=True)
    for name in ("data", "SWMF_data"):
        (tree / name).symlink_to((source / name).resolve(strict=True), target_is_directory=True)

    commands = {
        "configure": ["./Config.pl", "-install", "-compiler=gfortran", "-mpi", "-openmp=off"],
        "compile": ["taskset", "-c", cpus, "make", f"test_{FLIGHT}_compile", f"TESTCOMPILEJOBS={jobs}"],
    }
    tool_commands = {
        "cxx": ["g++", "--version"], "fortran": ["gfortran", "--version"],
        "mpi": ["mpiexec", "--version"],
    }
    receipt = dict(
        source_revision=revision, source_type="git archive", dependencies=dependencies,
        installed_share_library_sha256=digest(tree / "share/lib/libSHARE.a"),
        commands=commands, started_utc=datetime.now(timezone.utc).isoformat(),
        tools={name: capture(command, tree).splitlines()[0] for name, command in tool_commands.items()},
    )
    write_json(directory / "nightly-build-plan.json", receipt)
    for name, command in commands.items():
        with (directory / f"nightly-{name}.log").open("x") as log:
            proc = subprocess.run(command, cwd=tree, stdout=log, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, OMP_NUM_THREADS="1"), check=False)
        (directory / f"nightly-{name}.exit").write_text(f"{proc.returncode}\n")
        proc.check_returncode()
    write_json(directory / "nightly-build.json", dict(
        receipt, executable_sha256=digest(tree / "amps"), table_sha256=digest(tree / "MakefileTest/Table")
    ))


def stage(directory, tree, test, step, launcher):
    command = ["make", f"test_{test}_{step}", f"MPIRUN={launcher}"]
    log = directory / f"{test}-{step}.log"
    with log.open("x") as output:
        proc = subprocess.run(command, cwd=tree, stdout=output, stderr=subprocess.STDOUT,
                              env=dict(os.environ, OMP_NUM_THREADS="1"), check=False)
    return dict(command=command, log=log.name, exit_status=proc.returncode, log_sha256=digest(log))


def native_case(tree, run_tree, case):
    work = run_tree / case
    plots = work / "PT/plots"
    log = work / "amps.log"
    expected = "End of the run:7"
    if log.read_text(errors="replace").splitlines().count(expected) != RANKS:
        raise ValueError(f"{case} did not record normal seven-species termination on every rank")
    force = read_json(plots / "force.json")
    if (force["mpi_processes"] != RANKS or force["openmp_threads_per_process"] != 1 or
            len(list((work / "PT").glob("thread=*.log"))) != RANKS):
        raise ValueError(f"{case} did not use {RANKS} single-threaded MPI ranks")
    # The Table names for schema 2 also identify the wall. The native case
    # identifier is just the epoch because wall and epoch select different axes.
    selection = force["runtime_input"]
    wall, separator, epoch = case.partition("-two-orbits-")
    if separator:
        epoch = "two-orbits-" + epoch
        if selection["wall"] != wall:
            raise ValueError(f"{case} ran a different wall")
    else:
        epoch = case
    if selection["case"] != epoch:
        raise ValueError(f"{case} ran a different epoch")
    outputs = FLIGHT_OUTPUTS if case == "epoch-042" else ("test_Orbiter_Drag_Coefficient.dat",)
    return dict(case=case, mpi_ranks=RANKS, run_seed=force["random_seed"]["run_seed"],
                runtime_input=selection, output_sha256={
                    str(path.relative_to(tree)): digest(path)
                    for path in (log, plots / "force.json", *(plots / name for name in outputs))
                })


def run(directory, cpus):
    tree = directory / "nightly-tree"
    build_path = directory / "nightly-build.json"
    build = read_json(build_path)
    if any((tree / f"run_test_{name}").exists() for name in (FLIGHT, WALL)):
        raise ValueError("Use a fresh checkout with no GOCE integration run directories")
    if digest(tree / "amps") != build["executable_sha256"]:
        raise ValueError("Executable changed after the normal Table build")
    if digest(tree / "MakefileTest/Table") != build["table_sha256"]:
        raise ValueError("The Table changed after the normal Table build")
    launcher = f"taskset -c {cpus} mpiexec -n {RANKS}"
    inputs = ["MakefileTest/Table", "Makefile.test", "input/goce-flight/flight.in",
              "input/goce-flight/goce.bdf", "input/test/goce-wall-selection.in",
              *referenced_files()]
    plan = dict(schema="goce-nightly-integration/1", build_sha256=digest(build_path),
                source_revision=build["source_revision"], ranks=RANKS,
                input_sha256={name: digest(tree / name) for name in inputs},
                executable_sha256=build["executable_sha256"], launcher=launcher)
    write_json(directory / "nightly-run-plan.json", plan)

    # The wall-selection Table recipe copies amps. Set it up first because
    # the legacy flight recipe moves the identical executable into its rundir.
    results = {}
    for name in (WALL, FLIGHT):
        setup = stage(directory, tree, name, "rundir", launcher)
        results[name] = dict(stages={"rundir": setup})
    for name, cases in ((FLIGHT, ("epoch-042",)), (WALL, WALL_CASES)):
        result = results[name]
        stages = result["stages"]
        try:
            run_tree = tree / f"run_test_{name}"
            if stages["rundir"]["exit_status"] or digest(run_tree / "amps") != plan["executable_sha256"]:
                raise ValueError("Table setup failed or the executable differs from the built binary")
            stages["run"] = stage(directory, tree, name, "run", launcher)
            stages["check"] = stage(directory, tree, name, "check", launcher)
            if stages["run"]["exit_status"]:
                raise ValueError("Table run target failed")
            # Legacy flight can also return success after an MPI failure.
            # Check the native finish marker, case selection and process
            # layout before accepting a numeric DiffNum comparison.
            result["native_cases"] = [native_case(tree, run_tree, case) for case in cases]
            difference = tree / f"test_{name}.diff"
            result["difference_file"] = str(difference.relative_to(directory))
            result["difference_sha256"] = digest(difference)
            if "ERROR in DiffNum.pl" in difference.read_text():
                raise ValueError("DiffNum could not read or compare its inputs")
            if difference.stat().st_size:
                result["status"] = "FAIL"
            elif stages["check"]["exit_status"]:
                raise ValueError("Table check target failed without a numeric comparison")
            else:
                result["status"] = "PASS"
        except (OSError, ValueError, KeyError) as exc:
            result.update(status="ERROR", reason=str(exc))

    if any(digest(tree / name) != value for name, value in plan["input_sha256"].items()):
        raise ValueError("A Table input or stored reference changed while the cases ran")
    status = "ERROR" if any(row["status"] == "ERROR" for row in results.values()) else (
        "FAIL" if any(row["status"] == "FAIL" for row in results.values()) else "PASS"
    )
    write_json(directory / "nightly-results.json", dict(plan, status=status, tests=results))
    print({name: result["status"] for name, result in results.items()})
    return status


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Isolated GOCE nightly integration root")
    parser.add_argument("--cpus", required=True, help="Allowed taskset CPU list for the four-rank launch")
    parser.add_argument("--build-only", action="store_true", help="Export HEAD and configure and build the Table application")
    parser.add_argument("--jobs", type=int, default=4, help="Make compile jobs with --build-only")
    args = parser.parse_args()
    # Make passes MPIRUN through a shell. Accept only Linux CPU-list syntax.
    if not re.fullmatch(r"\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*", args.cpus) or args.jobs < 1:
        parser.error("Provide a taskset CPU list and a positive job count")
    try:
        if args.build_only:
            build(args.directory.resolve(), Path(__file__).resolve().parents[2], args.cpus, args.jobs)
        else:
            raise SystemExit(0 if run(args.directory.resolve(), args.cpus) == "PASS" else 1)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"GOCE nightly integration error: {exc}\n")
