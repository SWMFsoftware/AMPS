#!/usr/bin/env python3
"""Build a private GOCE mover observer and replay one archived low-count case."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess

from goce_convergence_compile import GENERATED_DATE, copy_source_tree
from goce_expanded_convergence import CASES, RANKS, check_hash
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json
from goce_convergence_report import MESH
from run_goce_interval import PILOT as CACHE_ROOT, verify_mpi_group
from run_gracefo_sample import physical_cpus, run_case

CONTROL = RUN_ROOT / "goce-convergence-normal-mt-builds-20261221/build-N31.25.json"
ARCHIVE = RUN_ROOT / "goce-convergence-mt-20261221/two-orbits-025/N31.25-rep1"
MOVER = Path("src/pic/pic_mover_force_free_cut_surface.cpp")
MAIN = Path("srcOrbiter/main.cpp")
CASE = CASES[2]
TEST = REPO / "srcOrbiter/test"


def replace_once(text, before, after):
    if text.count(before) != 1:
        raise ValueError(f"Could not locate exactly one observer insertion at {before!r}")
    return text.replace(before, after)


def instrument_mover(original):
    text = replace_once(original, '#include <cstdio>\n',
                        '#include <cstdio>\n#include "GoceTransportObserver.inc"\n')
    text = replace_once(text, '  Count(Diag::Counters.Moves);',
                        '  Count(Diag::Counters.Moves);\n'
                        '  const bool observePoint=GoceTransportObserver::beginMove(x);')
    text = replace_once(text, '    lastFace=NULL;\n\n    if (event==EventNone)',
                        '    GoceTransportObserver::compare(x,D,event==EventFace,hit.t,'
                        'event==EventError,nInteractions>0);\n'
                        '    lastFace=NULL;\n\n    if (event==EventNone)')
    return replace_once(text, '  int i,j,k;\n  if (PIC::Mesh::mesh->FindCellIndex',
                        '  GoceTransportObserver::endMove(observePoint,x);\n'
                        '  int i,j,k;\n  if (PIC::Mesh::mesh->FindCellIndex')


def instrument_main(original):
    # A final reduction only. Leave the time-step loop and solver output unchanged.
    text = replace_once(original, 'namespace DragCoefficientTest {',
                        'namespace GoceTransportObserver { void report(); }\n'
                        'namespace DragCoefficientTest {')
    return replace_once(text, '    //output the particle statistics for the nightly tests',
                        '    GoceTransportObserver::report();\n'
                        '    //output the particle statistics for the nightly tests')


def build(root, make_jobs):
    receipt = read_json(CONTROL)
    source = Path(receipt["executable"]).parent
    check_hash(Path(receipt["executable"]), receipt["executable_sha256"])
    for file in (MOVER, *map(Path, receipt["flux_overlay_sha256"])):
        check_hash(source / file, sha256(REPO / file))
    root.mkdir()
    tree = root / "instrumented"
    copy_source_tree(source, tree)
    inputs = ("GoceTransportGeometry.h", "GoceTransportObserver.inc")
    for name in inputs:
        shutil.copyfile(TEST / name, tree / "src/pic" / name)
    for relative, transform in ((MOVER, instrument_mover), (MAIN, instrument_main)):
        path = tree / relative
        path.write_text(transform(path.read_text()))
    command = ["make", f"-j{make_jobs}", "amps", "LINK_SWMF_SHARED_LIB=on"]
    with (root / "build.log").open("x") as log:
        subprocess.run(command, check=True, cwd=tree, stdout=log, stderr=subprocess.STDOUT)
    copies = {
        Path("build/pic") / MOVER.name: instrument_mover,
        Path("build/main/main.cpp"): instrument_main,
    }
    # Preprocessor date comments can differ between the two build dates.
    # Verify the translated mover and entry point before using either binary.
    for relative, transform in copies.items():
        before = GENERATED_DATE.sub(b"[DATE]", (source / relative).read_bytes()).decode()
        after = GENERATED_DATE.sub(b"[DATE]", (tree / relative).read_bytes()).decode()
        if transform(before) != after:
            raise ValueError(f"Unexpected generated change at {relative}")
    for check in ("build/general/rnd.h", "build/pic/pic_weight_time.cpp"):
        check_hash(tree / check, sha256(source / check))
    write_json(root / "build.json", {
        "reference_build": str(CONTROL), "reference_build_sha256": sha256(CONTROL),
        "command": command, "diagnostic_executable": str(tree / "amps"),
        "diagnostic_executable_sha256": sha256(tree / "amps"),
        "production_mover_sha256": sha256(REPO / MOVER),
        "observer_inputs": {name: sha256(TEST / name) for name in inputs},
    })


def replay(root, use_reference_cache=False):
    receipt = read_json(root / "build.json")
    exe = Path(receipt["diagnostic_executable"])
    check_hash(exe, receipt["diagnostic_executable_sha256"])
    reference = ARCHIVE / CASE / CASE
    variant = "replay-matched-cache" if use_reference_cache else "replay"
    run = root / variant
    run.mkdir()
    point = run / CASE
    native = point / CASE
    native.mkdir(parents=True)
    (point / "amps").symlink_to(exe)
    shutil.copyfile(MESH, native / MESH.name)
    shutil.copyfile(ARCHIVE / "flight.in", run / "flight.in")
    cache_inputs = {}
    if use_reference_cache:
        # The original launcher copied these pilot caches before the solve.
        # Reading regenerated values in one run and cached values in another
        # can affect mesh initialization and prevent an exact seed replay.
        for file in sorted((CACHE_ROOT / "dria-1").glob("amr.sig=*.bin")):
            digest = sha256(file)
            shutil.copyfile(file, native / file.name)
            check_hash(native / file.name, digest)
            cache_inputs[file.name] = digest
        if len(cache_inputs)!=3:
            raise ValueError("Expected the three archived GOCE initialization cache files")
    cores = physical_cpus()
    if len(cores)!=RANKS:
        raise ValueError("Run the replay on six distinct physical cores")
    verify_mpi_group(cores)
    if run_case(point, CASE, RANKS, cores, input_path="../../flight.in"):
        raise ValueError(f"Transport replay solver failed at {native}")
    prefix = "GOCE_TRANSPORT_OBSERVER "
    (row,) = [line for line in (native / "amps.log").read_text().splitlines() if line.startswith(prefix)]
    values = json.loads(row[len(prefix):])
    files = ("force.json", "force-history.jsonl", "force-components.jsonl")
    differences = [name for name in files if sha256(native / "PT/plots" / name)!=sha256(reference / "PT/plots" / name)]
    failures = ("strict_inside", "clear_missed", "clear_unexpected", "clear_wrong_distance", "mover_errors")
    counters_close = (values["segment_checks"] == sum(values[name] for name in (
        "ambiguous_crossings", "clear_agreements", "clear_missed", "clear_unexpected", "clear_wrong_distance")))
    report = {"same_seed_replay_differences": differences, "observer_counters": values,
              "reference_initialization_cache_sha256": cache_inputs,
              "counter_partition_closes": counters_close,
              "scope": "Deterministic sample of endpoints and non-hit segments, all native hits",
              "screen": "PASS" if not differences and counters_close and values["geometry_valid"]==RANKS
              and all(values[k]>0 for k in ("endpoints", "segments", "all_face_checks", "clear_agreements", "same_move_repeat"))
              and all(values[k]==0 for k in failures) else "FAIL"}
    write_json(root / f"{variant}-audit.json", report)
    print(json.dumps(report, indent=2))
    return int(report["screen"]!="PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="command", required=True)
    setup = modes.add_parser("build")
    setup.add_argument("root", type=Path)
    setup.add_argument("--make-jobs", type=int, default=6)
    trial = modes.add_parser("replay")
    trial.add_argument("root", type=Path)
    trial.add_argument("--use-reference-cache", action="store_true")
    args = parser.parse_args()
    if args.command == "build":
        build(args.root.resolve(), args.make_jobs)
    else:
        raise SystemExit(replay(args.root.resolve(), args.use_reference_cache))


if __name__=="__main__":
    main()
