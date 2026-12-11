#!/usr/bin/env python3
"""Build stand-alone Hot C handoffs and check Mars nightly statistics."""

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from handoff import adapt_handoff

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REGISTRY = json.loads((HERE / "cases.json").read_text())
STATS = Path("PT/plots/test_Mars.dat")
STEPS = 100


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def run(command, cwd, logfile, env=None):
    print(f"{cwd}$ {shlex.join(str(arg) for arg in command)}", flush=True)
    with logfile.open("xb") as output:
        subprocess.run(command, cwd=cwd, stdout=output, stderr=subprocess.STDOUT,
                       env=env, check=True)


def stage_repository(repo, destination):
    for name in os.fsdecode(git(repo, "ls-files", "-z")).split("\0"):
        if not name:
            continue
        source = repo / name
        if not source.exists() and not source.is_symlink():
            raise ValueError(f"Tracked path is missing: {source}")
        if source.is_file() or source.is_symlink():
            target = destination / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target, follow_symlinks=False)
    return git(repo, "rev-parse", "HEAD").decode().strip()


def verify_hash(path, expected):
    if sha256(path) != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")


def build(args):
    case = REGISTRY["cases"][args.case]
    atmosphere, expected = REGISTRY["atmospheres"][case["atmosphere"]]
    native_data = args.handoff / "New_MGITM_HotC" / atmosphere
    verify_hash(native_data, expected)
    native_app = args.handoff / case["application"]
    for name, checksum in case.get("tables", {}).items():
        verify_hash(native_app / name, checksum)

    work = args.directory
    if not re.fullmatch(r"[\w./-]+", str(work), re.ASCII):
        raise ValueError("AMPS build path contains characters its configurator cannot quote safely")
    work.mkdir(parents=True)
    grid_check_source = work / "check_atmosphere.cpp"
    shutil.copyfile(HERE / "check_atmosphere.cpp", grid_check_source)
    revisions = {
        "AMPS": stage_repository(ROOT, work),
        "share": stage_repository(ROOT / "share", work / "share"),
        "util": stage_repository(ROOT / "util", work / "util"),
    }
    (work / "AMPS-working-tree.patch").write_bytes(git(ROOT, "diff", "--binary", "HEAD"))

    # Stage source files before invoking the usual AMPS source-tree generator.
    staged_app = work / case["application"]
    staged_app.mkdir()
    # The EID build uses a named table pair copied to the native include names.
    frequency_pair = case.get("frequency_pair")
    native_files = sorted(
        path for path in native_app.iterdir() if not path.name.startswith(".")
        and (path.suffix in {".h", ".cpp", ".dfn"} or path.name == "makefile")
        and (not frequency_pair or not path.name.startswith("freq_data")
             or path.stem == frequency_pair)
    )
    for path in native_files:
        name = path.name if path.stem != frequency_pair else "freq_data" + path.suffix
        shutil.copy2(path, staged_app / name)

    model_data = work / "forcing"
    atmosphere_path = model_data / "MTGCM_equinox_SL" / atmosphere
    atmosphere_path.parent.mkdir(parents=True)
    shutil.copy2(native_data, atmosphere_path)
    atmospheres = {str(atmosphere_path.relative_to(work)): expected}
    pdco2_diagnostic = "diagnostic_atmosphere_sha256" in case
    if pdco2_diagnostic:
        diagnostic = atmosphere_path.with_name("MGITM_PERMAX2.dat")
        with gzip.open(args.permax2_gzip, "rb") as archive, diagnostic.open("xb") as data:
            shutil.copyfileobj(archive, data)
        verify_hash(diagnostic, case["diagnostic_atmosphere_sha256"])
        atmospheres[str(diagnostic.relative_to(work))] = case["diagnostic_atmosphere_sha256"]

    adapt_handoff(staged_app, pdco2_diagnostic)
    deck = work / "input" / "test" / f"hot-carbon-{args.case}.conf"
    reaction = case.get("reaction", "Photodissociation_CO")
    deck.write_text((HERE / "compile.conf").read_text()
                    .replace("__CARBON_SOURCE_DIRECTORY__", staged_app.name)
                    .replace("__CARBON_RADIUS_M__", str(REGISTRY["planet_radius_m"]) + ".0")
                    .replace("__CARBON_SOURCE_REACTION__", f"_HotCarbon_Source_Reaction__{reaction}_"))

    manifest = {
        "case": args.case, "revisions": revisions, "atmospheres": atmospheres,
        "planet_radius_m": REGISTRY["planet_radius_m"],
        "grid_check_sha256": sha256(grid_check_source),
        "inputs": {str(p.relative_to(args.handoff)): sha256(p) for p in native_files},
        "staged_sources": {p.name: sha256(p) for p in staged_app.iterdir()},
        "deck_sha256": sha256(deck), "iterations": STEPS, "openmp": "off",
        "seed": "1 + MPI rank",
    }
    write_json(work / "build_manifest.json", manifest)
    for command in (["g++", "--version"], ["mpirun", "--version"]):
        run(command, work, work / f"{command[0]}-version.log")
    run(["./Config.pl", "-install", "-compiler=gfortran,gcc_mpicc", "-f-link-option=-lmpi_cxx"],
        work, work / "install.log")
    run(["./Config.pl", f"-application=test/{deck.stem}", "-spice-path=nospice",
         "-spice-kernels=nospice", "-amps-test=on", "-openmp=off", f"-model-data-path={model_data}"],
        work, work / "configure.log")
    run(["make", "share_lib"], work, work / "share-build.log")
    run(["make", f"-j{args.jobs}", "amps"], work, work / "build.log")
    check_atmospheres(work, atmospheres)
    manifest["executable_sha256"] = sha256(work / "amps")
    write_json(work / "build_manifest.json", manifest)


def check_atmospheres(work, atmospheres):
    # Exercise this build's reader directly against the pinned native files.
    reader = work / "check_atmosphere"
    run(["mpicxx", "-std=c++17", "-O2", "-Ibuild/main", "-Ibuild/general",
         f"-DEXPECTED_MARS_RADIUS_M={REGISTRY['planet_radius_m']}",
         work / "check_atmosphere.cpp", "build/libAMPS.a", "-o", reader],
        work, work / "grid-check-build.log")
    for name in atmospheres:
        path = work / name
        layout = "PERMAX2" if path.name == "MGITM_PERMAX2.dat" else "HotC"
        run([reader, layout, path], work, work / f"grid-check-{path.stem}.log")


def measure(directory, ranks):
    rank_files = {path.name for path in (directory / "PT").glob("thread*.log") if path.is_file()}
    if rank_files != {f"thread={rank}.log" for rank in range(ranks)}:
        raise ValueError(f"Expected {ranks} MPI rank files")

    # Scan the log by line so long AMPS diagnostics need not be loaded at once.
    finished = None
    steps = []
    rate = None
    with (directory / "run.log").open(errors="replace") as log:
        for line in log:
            if match := re.search(r"^AMPS: \([^)]*\), Iteration: (\d+)\s", line):
                steps.append(int(match[1]))
            if match := re.search(r"AMPS: Mars nightly test completed (\d+) iterations", line):
                finished = int(match[1])
            if match := re.search(r"Total theoretical injection rate of hot C:\s+(\S+)", line):
                rate = float(match[1])
    if finished != STEPS or steps != list(range(STEPS)):
        raise ValueError(f"Expected iterations 0 through {STEPS-1} and a {STEPS}-step completion")
    if rate is None or not math.isfinite(rate) or rate <= 0:
        raise ValueError(f"Invalid hot C injection rate: {rate}")

    rows = [line.split() for line in (directory / STATS).read_text().splitlines()
            if re.match(r"^AMPS:\s+\d+\s", line)]
    if len(rows) != 1 or len(rows[0]) != 6 or rows[0][1] != "0":
        raise ValueError("Expected one carbon-only species row in test_Mars.dat")
    values = [float(value) for value in rows[0][2:]]
    if not all(math.isfinite(value) for value in values) or values[0] <= 0:
        raise ValueError("Expected a finite nonzero carbon particle population")
    return dict(zip(("speed_m_s", "vx_m_s", "vy_m_s", "vz_m_s"), values),
                theoretical_injection_s_1=rate)


def source_profile(directory, case):
    """Collect production diagnostics for spectral sources and the PDCO2 startup map."""
    if "spectrum_bins" in case:
        name, rows, columns = "PDfrequency.profile.dat", case["spectrum_bins"], 3
    elif "frequency_pair" in case:
        name, rows, columns = "total_freq_0_1000km_all_sza.dat", 501, 19
    else:
        return b""
    lines = (directory / name).read_text(encoding="ascii").splitlines()
    if len(lines) != rows + 1:
        raise ValueError(f"Expected {rows} data rows in {name}")
    for line in lines[1:]:
        values = [float(value) for value in line.split()]
        if len(values) != columns or not all(math.isfinite(value) for value in values):
            raise ValueError(f"Invalid row in {name}: {line}")

    if "diagnostic_atmosphere_sha256" in case:
        # The separate PERMAX2 map is 45 million rows. Select three fixed
        # grid locations in its first altitude layer, including the equator's
        # nearest positive latitude. Preserve coordinates and production units.
        with (directory / "interpolation.dat").open(encoding="ascii") as diagnostic:
            lines.append(diagnostic.readline().strip())
            if diagnostic.readline().strip() != "ZONE I=300, J=300, DATAPACKING=POINT":
                raise ValueError("Unexpected PDCO2 startup grid")
            probes = (0, 150 * 300 + 150, 299 * 300 + 299)
            for index, line in enumerate(diagnostic):
                if index in probes:
                    values = [float(value) for value in line.split()]
                    if len(values) != 4 or not all(math.isfinite(value) for value in values):
                        raise ValueError("Invalid PDCO2 startup diagnostic row")
                    lines.append(line.strip())
                    if index == probes[-1]:
                        break
            else:
                raise ValueError("Incomplete first layer of the PDCO2 startup diagnostic")
    return ("\n".join(lines) + "\n").encode("ascii")


def simulate(args):
    manifest = json.loads((args.build / "build_manifest.json").read_text())
    # The standard Table rundir stage moves its copy of amps into the run directory.
    prepared = args.command == "table-run"
    executable = (args.directory if prepared else args.build) / "amps"
    verify_hash(executable, manifest["executable_sha256"])
    for name, checksum in manifest["atmospheres"].items():
        verify_hash(args.build / name, checksum)
    # Older standalone candidates use their compiled case. A merged binary
    # instead receives the same runtime input from both runner entry points.
    arguments = ()
    if "mars_input" in manifest:
        input_path = Path(manifest["mars_input"])
        verify_hash(input_path, manifest["mars_input_sha256"])
        arguments = ("-i", input_path, "-case", manifest["case"])
    if prepared:
        if not args.launcher:
            raise ValueError("A Table MPI launcher is required")
        run_model(executable, args.directory, None, manifest, args.launcher, arguments)
    else:
        run_model(executable, args.directory, args.ranks, manifest, arguments=arguments)


def stage_candidate(args):
    source = args.executable.resolve(strict=True)
    if not source.is_file() or not os.access(source, os.X_OK):
        raise ValueError(f"Expected an executable file: {source}")
    args.directory.mkdir(parents=True)
    executable = args.directory / "amps"
    shutil.copy2(source, executable)
    manifest = {
        "case": args.case, "source_executable": str(source),
        "executable_sha256": sha256(executable), "atmospheres": {},
    }
    if args.mars_input:
        input_path = args.mars_input.resolve(strict=True)
        manifest.update(mars_input=str(input_path), mars_input_sha256=sha256(input_path))
    write_json(args.directory / "build_manifest.json", manifest)


def run_model(executable, directory, ranks, manifest, table_launcher=None, arguments=()):
    # Create fresh rank logs and statistics for every invocation.
    if table_launcher is None:
        directory.mkdir(parents=True)
    elif (directory / "run.log").exists() or any((directory / "PT").glob("thread*.log")):
        raise ValueError(f"Table run directory already contains results: {directory}")
    (directory / "PT" / "plots").mkdir(parents=True, exist_ok=True)
    write_json(directory / "run_manifest.json", dict(manifest, mpi_ranks=ranks))
    try:
        launcher = table_launcher or ["mpirun", "-np", str(ranks)]
        run([*launcher, executable, *arguments], directory, directory / "run.log",
            env=dict(os.environ, OMP_NUM_THREADS="1"))
        if table_launcher is not None:
            ranks = len(list((directory / "PT").glob("thread=*.log")))
            if ranks not in (4, 8):
                raise ValueError(f"Table launcher used {ranks} ranks, expected four or eight")
            write_json(directory / "run_manifest.json", dict(manifest, mpi_ranks=ranks))
        metrics = measure(directory, ranks)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        write_json(directory / "result.json", {"status": "ERROR", "error": str(error)})
        raise
    write_json(directory / "result.json", {"status": "COMPLETE", "metrics": metrics})


def check(args):
    try:
        return compare_reference(args)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        if args.directory.is_dir():
            write_json(args.directory / "check_result.json", {"status": "ERROR", "error": str(error)})
        raise


def compare_reference(args):
    manifest_path = args.directory / "run_manifest.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text())
        if (manifest["case"], manifest["mpi_ranks"]) != (args.case, args.ranks):
            raise ValueError("The requested case or rank count differs from the run manifest")
        if "planet_radius_m" in manifest and manifest["planet_radius_m"] != REGISTRY["planet_radius_m"]:
            raise ValueError("The build used a different Mars radius from the carbon reference")
    metrics = measure(args.directory, args.ranks)
    # Frozen products live with the other nightly references in the data
    # checkout: output -> data/output.
    refs = ROOT / "output/test_Mars-HotC" / args.case
    reference = refs / f"test_Mars.ref_np{args.ranks}"
    if not reference.is_file():
        raise ValueError(f"No frozen reference for {args.case} on {args.ranks} ranks")
    reference_data = json.loads((refs / "reference.json").read_text())
    if reference_data["case"] != args.case:
        raise ValueError("The reference identifies a different carbon case")
    if reference_data["planet_radius_m"] != REGISTRY["planet_radius_m"]:
        raise ValueError("The reference uses a different Mars radius from the case registry")
    frozen = reference_data["ranks"][str(args.ranks)]
    verify_hash(reference, frozen["statistics_sha256"])
    profile = source_profile(args.directory, REGISTRY["cases"][args.case])
    expected_profile = b""
    if profile:
        profile_reference = refs / "source-profile.ref"
        verify_hash(profile_reference, reference_data["source_profile_sha256"])
        expected_profile = profile_reference.read_bytes()
    # The native velocity file contains normalized means. Compare the absolute
    # production rate too, so a source normalization error can fail the test.
    log = args.directory / "check.diff"
    if not (ROOT / "share/Scripts/DiffNum.pl").is_file():
        raise ValueError("Install the AMPS share repository to use DiffNum.pl")
    with tempfile.TemporaryDirectory(prefix="diffnum-", dir=args.directory) as scratch:
        # DiffNum shells out to compare these paths and uses temporary files
        # in its working directory. Use local filenames and isolate each check.
        directory = Path(scratch)
        for source, name, rate, diagnostic in (
            (args.directory / STATS, "test_Mars.dat", metrics["theoretical_injection_s_1"], profile),
            (reference, reference.name, frozen["theoretical_injection_s_1"], expected_profile),
        ):
            with (directory / name).open("wb") as output:
                output.write(source.read_bytes())
                output.write(f"\nC production [s^-1] {rate:.16e}\n".encode("ascii"))
                output.write(diagnostic)
        diff = directory / "compare.diff"
        try:
            run([ROOT / "share/Scripts/DiffNum.pl", "test_Mars.dat", reference.name],
                directory, diff)
        except subprocess.CalledProcessError:
            report = diff.read_text()
            if ("number of significant numerical differences" not in report
                    and "number of differences in the text" not in report):
                raise
        finally:
            if diff.exists():
                diff.replace(log)
    status = "FAIL" if log.stat().st_size else "PASS"
    write_json(args.directory / "check_result.json", {"status": status, "metrics": metrics})
    if status == "FAIL":
        print(f"FAIL {args.case} np{args.ranks}: {log}", file=sys.stderr)
        return 1
    print(f"PASS {args.case} np{args.ranks}: {metrics}")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("build", help="stage and build a stand-alone handoff")
    prepare.add_argument("case", choices=REGISTRY["cases"])
    prepare.add_argument("directory", type=Path)
    stage = commands.add_parser("stage-candidate", help="stage a case-configured candidate for the Table run")
    stage.add_argument("case", choices=REGISTRY["cases"])
    stage.add_argument("directory", type=Path)
    stage.add_argument("executable", type=Path)
    stage.add_argument("--mars-input", type=Path, help="runtime input for a merged executable")
    launch = commands.add_parser("run", help="run a staged executable in a fresh directory")
    launch.add_argument("build", type=Path)
    table_run = commands.add_parser("table-run", help="run the executable prepared by the Table rundir stage")
    table_run.add_argument("build", type=Path)
    table_run.add_argument("directory", type=Path)
    table_run.add_argument("launcher", nargs=argparse.REMAINDER)
    compare = commands.add_parser("check", help="compare a completed run with the frozen reference")
    compare.add_argument("case", choices=REGISTRY["cases"])
    test = commands.add_parser("test", help="build and compare the handoff, or run a case-configured candidate")
    test.add_argument("case", choices=REGISTRY["cases"])
    test.add_argument("--executable", type=Path, help="use this case-configured executable")
    test.add_argument("--mars-input", type=Path, help="runtime input for a merged executable")
    test.add_argument("--ranks", type=int, choices=(4, 8), required=True)
    for command in (prepare, test):
        command.add_argument("--jobs", type=int, default=8)
        command.add_argument("--handoff", type=Path, default=ROOT / "HotC_handoff")
        command.add_argument("--permax2-gzip", type=Path, default=ROOT / "data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat.gz")
    for command in (launch, compare):
        command.add_argument("directory", type=Path)
        command.add_argument("--ranks", type=int, choices=(4, 8), required=True)
    args = parser.parse_args()
    try:
        if args.command == "test":
            parent = ROOT / "test_output" / "srcMars"
            parent.mkdir(parents=True, exist_ok=True)
            campaign = Path(tempfile.mkdtemp(dir=parent, prefix=f"hot-carbon-{args.case}-"))
            run_directory = campaign / f"np{args.ranks}"
            if args.executable:
                executable = args.executable.resolve(strict=True)
                manifest = {"case": args.case, "executable": str(executable),
                            "executable_sha256": sha256(executable)}
                arguments = ()
                if args.mars_input:
                    input_path = args.mars_input.resolve(strict=True)
                    arguments = ("-i", input_path, "-case", args.case)
                    manifest.update(mars_input=str(input_path), mars_input_sha256=sha256(input_path))
                run_model(executable, run_directory, args.ranks, manifest, arguments=arguments)
            else:
                if args.mars_input:
                    parser.error("--mars-input requires --executable")
                args.handoff = args.handoff.resolve()
                args.directory = campaign / "build"
                build(args)
                args.build = args.directory
                args.directory = run_directory
                simulate(args)
            args.directory = run_directory
            return check(args)
        args.directory = args.directory.resolve()
        if args.command == "build":
            args.handoff = args.handoff.resolve()
            build(args)
        elif args.command == "stage-candidate":
            stage_candidate(args)
        elif args.command in ("run", "table-run"):
            args.build = args.build.resolve()
            simulate(args)
        else:
            return check(args)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
