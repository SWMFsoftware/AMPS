#!/usr/bin/env python3
"""Run one linked centre-halo layout and retain inputs, provenance and score."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("boundary", choices=("periodic", "bounded"))
    parser.add_argument("ranks", type=int, choices=(1, 2, 4, 8, 9))
    parser.add_argument("executable", type=Path)
    parser.add_argument("compile_input", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--mpiexec", default="mpiexec")
    test = parser.add_mutually_exclusive_group()
    test.add_argument("--production", action="store_true")
    test.add_argument("--faraday", action="store_true")
    test.add_argument("--quiet", action="store_true")
    test.add_argument("--field-refresh", action="store_true")
    test.add_argument("--workspace", action="store_true",
                      help="compare retained/fresh packing storage for 3-, 4-, 6- and 8-double exchanges")
    test.add_argument("--case-l", action="store_true")
    test.add_argument("--case-s", action="store_true")
    test.add_argument("--folded-work", action="store_true")
    parser.add_argument("--physical-unit", choices=("norm", "si"))
    test.add_argument("--amr-probe", action="store_true")
    test.add_argument("--amr-rebuild-probe", action="store_true")
    test.add_argument("--amr-direct-probe", action="store_true")
    test.add_argument("--wall-probe", choices=("decimal", "translated"))
    parser.add_argument("--baseline", type=Path, help="matching unscaled --faraday or --case-l run")
    parser.add_argument("--compare-np1", type=Path, help="matching one-rank case L or S run")
    parser.add_argument("--build-source-tree", type=Path,
                        help="AMPS source checkout used to build the supplied executable")
    args = parser.parse_args()
    if args.ranks == 9 and not args.workspace:
        parser.error("nine ranks select the empty-owner --workspace control on eight physical blocks")
    amr = args.amr_probe or args.amr_rebuild_probe or args.amr_direct_probe
    if args.physical_unit and (amr or args.production):
        parser.error("--physical-unit selects the equivalent smoke or accompanies --faraday/--quiet")
    if args.baseline is not None and not (args.faraday or args.case_l):
        parser.error("--baseline requires --faraday or --case-l")
    if args.case_l and (args.boundary != "periodic" or args.ranks not in (1, 2) or not args.physical_unit):
        parser.error("--case-l requires periodic NORM or SI, one or two ranks, and --physical-unit")
    if args.case_l and args.ranks == 2 and args.compare_np1 is None:
        parser.error("two-rank --case-l requires --compare-np1")
    if args.case_s and (args.boundary != "bounded" or args.ranks not in (1, 2, 4) or not args.physical_unit):
        parser.error("--case-s requires bounded NORM or SI, one, two or four ranks, and --physical-unit")
    if args.case_s and args.ranks != 1 and not args.compare_np1:
        parser.error("multi-rank --case-s requires --compare-np1")
    if args.folded_work and (args.boundary != "bounded" or not args.physical_unit):
        parser.error("--folded-work needs a bounded build and --physical-unit")
    if args.compare_np1 is not None and not (args.case_l and args.ranks == 2 or args.case_s and args.ranks != 1):
        parser.error("--compare-np1 requires a multi-rank case L or S run")
    if args.field_refresh and (args.boundary != "periodic" or args.physical_unit):
        parser.error("--field-refresh requires the periodic NORM executable")
    if args.wall_probe and args.boundary != "bounded":
        parser.error("--wall-probe requires a bounded executable")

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
    if args.workspace:
        command.append("--workspace")
        scorer = None
        scope = "full-orbit current halo packing and independent owner/replica sums"
    elif args.wall_probe:
        command.append(f"--{args.wall_probe}-wall-probe")
        scorer = None
        scope = "GCV-02 decimal wall topology and affine gather witness"
    elif args.field_refresh:
        command.append("--field-refresh")
        scorer = app / "check_field_refresh.py"
        scope = "GCV-02 periodic field-only refresh witness"
    elif args.case_l:
        command.append("--case-l-double" if args.baseline else "--case-l")
        scorer = app / "check_case_l.py"
        scope = "GCV-02 case L periodic LAGGED deposit and current"
    elif args.case_s:
        command.append("--case-s")
        scorer = app / "check_case_s.py"
        scope = "GCV-02 case S bounded shared corner storage"
    elif args.folded_work:
        command.append("--folded-work")
        scorer = app / "check_folded_work.py"
        scope = "GCV-02 case B folded virtual work"
    elif args.faraday or args.quiet:
        command.append("--quiet" if args.quiet else "--faraday-double" if args.baseline else "--faraday")
        scorer = app / "check_faraday.py"
        scope = "GCV-02 quiet D25 fold" if args.quiet else "GCV-02 periodic Faraday"
    elif args.production or args.physical_unit:
        command.append("--physical-production" if args.physical_unit else "--production")
        scorer = app / "check_production.py"
        scope = "GCV-02 physically equivalent unit smoke" if args.physical_unit else "GCV-02 production S2 smoke"
    elif amr:
        if args.amr_direct_probe:
            command.append("--amr-direct-probe")
        else:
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
    if args.production or args.quiet or args.faraday or args.field_refresh or args.physical_unit or amr or args.wall_probe:
        manifest["production_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/production_smoke.h")
        manifest["magnetization_source_sha256"] = sha256(build_root / "src/pic/ecsim/gc_magnetization.h")
        manifest["ecsim_solver_sha256"] = sha256(build_root / "src/pic/pic_field_solver_ecsim.cpp")
    if args.quiet or args.faraday or amr:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/production_faraday.h")
    if args.field_refresh:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/field_refresh.h")
    if args.case_l:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/case_l.h")
        manifest["particle_source"] = "one electron per cell centre with deterministic parallel sine profile"
        manifest["magnetic_history_source"] = "prescribed identical old and current B buffers"
    if args.case_s:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/case_s.h")
        manifest["particle_source"] = "quiet lattice of eight equal-weight markers per cell with sinusoidal moment"
    if args.folded_work:
        manifest["additional_driver_sha256"] = sha256(build_root / "test/srcGCCenterHalo/folded_work.h")
        manifest["particle_source"] = "one equal-weight marker h/4 inside each box vertex"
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
    if args.workspace:
        # Every rank must finish both passes at each width, twice. Missing
        # rank receipts (including a lost MPI process) cannot certify a run.
        log = (directory / "stdout.log").read_text() + (directory / "stderr.log").read_text()
        rows = [tuple(map(int, m)) for m in re.findall(
            r"^HALO_WORKSPACE_V1 rank=(\d+) objects=(\d+) exchanges=(\d+) retained_bytes=(\d+)$",
            log, re.MULTILINE)]
        complete = (code == 0 and sorted(row[0] for row in rows) == list(range(args.ranks))
                    and all(row[2] == 16 for row in rows) and any(row[1] for row in rows))
        if args.ranks == 9:
            complete = complete and any(row[1] == row[3] == 0 for row in rows)
        status = "PASS" if complete else "FAIL" if "workspace witness:" in log else "ERROR"
        result = {"scope": scope, "status": status, "rank_records": sorted(rows),
                  "columns": ["rank", "distinct_objects", "exchanges_each_way_tested", "retained_bytes"]}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        return {"PASS": 0, "FAIL": 1, "ERROR": 2}[status]
    if args.case_l:
        (directory / "exit_code").write_text(f"{code}\n")
    if amr:
        log = (directory / "stdout.log").read_text() + (directory / "stderr.log").read_text()
        ranks = list(directory.glob("center-production-rank-*.txt"))
        records = [line.split() for file in ranks for line in file.read_text().splitlines() if line.strip()]
        mesh_records = [tuple(record[1:]) for record in records if record[0] == "A"]
        layouts = set(mesh_records)
        count = sum(record[0] == "P" for record in records)
        geometry = len(layouts) == 1 and len(ranks) == len(mesh_records) == args.ranks and count == 1
        if args.amr_direct_probe:
            controls = [record for record in records if record[0] == "C"]
            geometry = geometry and controls == [["C", "2"]] * args.ranks
        typed = (code != 0 and "NonUniformResolution" in log and "sigsegv" not in log.lower()
                 and "segmentation fault" not in log.lower())
        status = "PASS" if typed and geometry else "FAIL" if geometry else "ERROR"
        entry = "UpdateBlockTable" if args.amr_rebuild_probe else "ECSIM::BuildMatrix"
        if args.amr_direct_probe:
            entry = "ECSIM::GetGCMagneticFieldAndGradient"
        result = {"scope": scope, "status": status, "exit_code": code, "typed_guard": typed,
                  "entry_point": entry,
                  "recorded_marker_count": count, "level_pairs_and_marker_position": sorted(layouts)}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(f"N-AMR np{args.ranks}: {status}")
        return {"PASS": 0, "FAIL": 1, "ERROR": 2}[status]
    if code:
        result = {"status": "ERROR", "reason": "MPI/application failure", "exit_code": code}
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(f"{args.boundary} np{args.ranks}: ERROR (see {directory / 'stderr.log'})", file=sys.stderr)
        return 2

    if args.wall_probe:
        traces = sorted(directory.glob("center-production-rank-*.txt"))
        records = [line.split() for trace in traces for line in trace.read_text().splitlines()]
        metrics = [tuple(map(float, row[1:])) for row in records if row[0] == "T"]
        gathers = sum(row[0] == "F" for row in records)
        complete = len(traces) == len(metrics) == args.ranks and gathers == 360
        complete = complete and all(len(row) == 4 and row[:2] == (4, 4) for row in metrics)
        result = {"scope": scope, "status": "PASS" if complete else "ERROR", "gathers": gathers}
        if complete:
            result.update(max_field_error=max(row[2] for row in metrics),
                          max_derivative_error=max(row[3] for row in metrics))
        (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        return 0 if complete else 2

    verify = [sys.executable, "-B", scorer, directory]
    if args.case_l:
        verify += ["--physical-unit", args.physical_unit, "--out", directory / "result.json"]
        if args.baseline:
            verify += ["--baseline", args.baseline.resolve(strict=True)]
        if args.compare_np1:
            verify += ["--layout", args.compare_np1.resolve(strict=True)]
        return subprocess.run(verify).returncode
    if args.case_s:
        verify += [str(args.ranks), "--physical-unit", args.physical_unit, "--out", directory / "result.json"]
        if args.compare_np1:
            verify += ["--compare-np1", args.compare_np1.resolve(strict=True)]
        return subprocess.run(verify).returncode
    if args.folded_work:
        verify += [str(args.ranks), args.physical_unit, "--out", directory / "result.json"]
        return subprocess.run(verify).returncode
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
