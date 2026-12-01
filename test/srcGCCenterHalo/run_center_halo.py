#!/usr/bin/env python3
"""Run one linked centre-halo layout and retain inputs, provenance and score."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("boundary", choices=("periodic", "bounded"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8))
    parser.add_argument("executable", type=Path)
    parser.add_argument("compile_input", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--mpiexec", default="mpiexec")
    test = parser.add_mutually_exclusive_group()
    test.add_argument("--production", action="store_true")
    test.add_argument("--faraday", action="store_true")
    test.add_argument("--quiet", action="store_true")
    test.add_argument("--field-refresh", action="store_true")
    parser.add_argument("--physical-unit", choices=("norm", "si"))
    test.add_argument("--amr-probe", action="store_true")
    test.add_argument("--amr-rebuild-probe", action="store_true")
    parser.add_argument("--baseline", type=Path, help="matching unscaled --faraday run for bitwise weight doubling")
    parser.add_argument("--build-source-tree", type=Path,
                        help="AMPS source checkout used to build the supplied executable")
    args = parser.parse_args()
    amr = args.amr_probe or args.amr_rebuild_probe
    if args.physical_unit and (amr or args.production):
        parser.error("--physical-unit selects the equivalent smoke or accompanies --faraday/--quiet")
    if args.baseline is not None and not args.faraday:
        parser.error("--baseline requires --faraday")
    if args.field_refresh and (args.boundary != "periodic" or args.physical_unit):
        parser.error("--field-refresh requires the periodic NORM executable")

    exe = args.executable.resolve(strict=True)
    config = args.compile_input.resolve(strict=True)
    directory = args.run_directory.resolve()
    directory.mkdir(parents=True)
    (directory / "PT" / "plots").mkdir(parents=True)
    shutil.copyfile(config, directory / config.name)

    app = Path(__file__).resolve().parent
    root = app.parents[1]
    build_root = args.build_source_tree or root
    command = [args.mpiexec, "-n", str(args.ranks), str(exe)]
    if args.field_refresh:
        command.append("--field-refresh")
        scorer = app / "check_field_refresh.py"
        scope = "GCV-02 periodic field-only refresh witness"
    elif args.faraday or args.quiet:
        command.append("--quiet" if args.quiet else "--faraday-double" if args.baseline else "--faraday")
        scorer = app / "check_faraday.py"
        scope = "GCV-02 quiet D25 fold" if args.quiet else "GCV-02 periodic Faraday"
    elif args.production or args.physical_unit:
        command.append("--physical-production" if args.physical_unit else "--production")
        scorer = app / "check_production.py"
        scope = "GCV-02 physically equivalent unit smoke" if args.physical_unit else "GCV-02 production S2 smoke"
    elif amr:
        command.append("--amr-rebuild-probe" if args.amr_rebuild_probe else "--amr-probe")
        scorer = None
        scope = "GCV-02 N-AMR topology guard"
    else:
        scorer = app / "check_center_halo.py"
        scope = "GCV-02 centre halo component"
    manifest = {
        "scope": scope,
        "command": command,
        "source_revision": subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip(),
        "fixture_driver_sha256": sha256(build_root / "test/srcGCCenterHalo/main.cpp"),
        "halo_header_sha256": sha256(build_root / "src/pic/ecsim/gc_center_halo.h"),
        "oracle_sha256": sha256(scorer if scorer else Path(__file__)),
        "compile_input": config.name,
        "compile_input_sha256": sha256(config),
        "executable_sha256": sha256(exe),
        "boundary": args.boundary,
        "mpi_ranks": args.ranks,
        "omp_threads": 1,
        "external_data": "none",
        "particle_source": "none (vacuum field fixture)" if args.field_refresh else "deterministic dyadic vectors",
        "started_utc": datetime.now(timezone.utc).isoformat(),
    }
    if args.production or args.quiet or args.faraday or args.field_refresh or args.physical_unit or amr:
        manifest["production_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/production_smoke.h")
        manifest["magnetization_source_sha256"] = sha256(build_root / "src/pic/ecsim/gc_magnetization.h")
        manifest["ecsim_solver_sha256"] = sha256(build_root / "src/pic/pic_field_solver_ecsim.cpp")
    if args.quiet or args.faraday or amr:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/production_faraday.h")
    if args.field_refresh:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/field_refresh.h")
    if args.faraday:
        manifest["random_seed"] = hex(0x8b972c40d63f2985)
    if args.physical_unit:
        manifest["input_unit_system"] = args.physical_unit
    with (directory / "stdout.log").open("w") as stdout, (directory / "stderr.log").open("w") as stderr:
        try:
            code = subprocess.run(command, cwd=directory, env={**os.environ, "OMP_NUM_THREADS": "1"},
                                  stdout=stdout, stderr=stderr).returncode
        except OSError as error:
            print(error, file=stderr)
            code = 127
    manifest.update(exit_code=code, finished_utc=datetime.now(timezone.utc).isoformat())
    (directory / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if amr:
        log = (directory / "stdout.log").read_text() + (directory / "stderr.log").read_text()
        ranks = list(directory.glob("center-production-rank-*.txt"))
        records = [line.split() for file in ranks for line in file.read_text().splitlines() if line.strip()]
        mesh_records = [tuple(record[1:]) for record in records if record[0] == "A"]
        layouts = set(mesh_records)
        count = sum(record[0] == "P" for record in records)
        geometry = len(layouts) == 1 and len(ranks) == len(mesh_records) == args.ranks and count == 1
        typed = (code != 0 and "NonUniformResolution" in log and "sigsegv" not in log.lower()
                 and "segmentation fault" not in log.lower())
        status = "PASS" if typed and geometry else "FAIL" if geometry else "ERROR"
        result = {"scope": scope, "status": status, "exit_code": code, "typed_guard": typed,
                  "entry_point": "UpdateBlockTable" if args.amr_rebuild_probe else "ECSIM::BuildMatrix",
                  "recorded_marker_count": count, "level_pairs_and_marker_position": sorted(layouts)}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(f"N-AMR np{args.ranks}: {status}")
        return {"PASS": 0, "FAIL": 1, "ERROR": 2}[status]
    if code:
        result = {"status": "ERROR", "reason": "MPI/application failure", "exit_code": code}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(f"{args.boundary} np{args.ranks}: ERROR (see {directory / 'stderr.log'})", file=sys.stderr)
        return 2

    verify = [sys.executable, "-B", scorer, directory]
    if not args.field_refresh:
        verify.append(args.boundary)
    verify.append(str(args.ranks))
    if args.baseline:
        verify += ["--baseline", args.baseline.resolve(strict=True)]
    if args.physical_unit:
        verify += ["--physical-unit", args.physical_unit]
    return subprocess.run(verify).returncode


if __name__ == "__main__":
    raise SystemExit(main())
