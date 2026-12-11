#!/usr/bin/env python3
"""Exercise a runtime-selected Mars case and compare with its frozen baseline."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).parent / "hot_carbon"))
from run_regression import REGISTRY, ROOT, check, run_model, sha256, verify_hash, write_json

TEST_INPUT = ROOT / "input/test"
OXYGEN_CASE = "o2p-dr-permax2"
PERMAX2 = ROOT / "data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat"
PERMAX2_HASH = "74d6157e8a1a849e0ab515971347080209826f228a914b321b9cf8c4635250ee"


def inputs(case, directory):
    """Snapshot the species deck and independently verify the selected forcing."""

    oxygen = case == "oxygen"
    radius = 3396000 if oxygen else REGISTRY["planet_radius_m"]
    forcing = {}
    if oxygen or case == "pdco2":
        forcing[PERMAX2.resolve(strict=True)] = PERMAX2_HASH
    if not oxygen:
        filename, digest = REGISTRY["atmospheres"][REGISTRY["cases"][case]["atmosphere"]]
        # The nightly model data path. The executable resolves the same name
        # against its compiled -model-data-path and checks the hash itself.
        atmosphere = ROOT / "data/input/Mars/MGITM_HotC" / filename
        forcing[atmosphere.resolve(strict=True)] = digest
    for path, digest in forcing.items():
        verify_hash(path, digest)

    config = directory / "input"
    config.mkdir(parents=True)
    template = "mars-hot-oxygen" if oxygen else "mars-hot-carbon"
    # Anchor the staged deck to the verified checkout so it can also run
    # from an evidence directory outside the source tree.
    root = (TEST_INPUT / f"{template}.in").read_text().replace("data_root = checkout", f"data_root = {ROOT}")
    # The existing PDCO2 comparison includes three probes from the first
    # layer of this historical map; first-layer writes only that layer.
    if case == "pdco2":
        root = root.replace("startup_maps = off", "startup_maps = first-layer")
    deck = config / "mars.in"
    deck.write_text(root)
    return deck, radius, {str(path): digest for path, digest in forcing.items()}


def compare_oxygen(args, run_directory, manifest, arguments):
    """Run the normal Mars callback chain and apply the Hot O Table comparison."""
    run_directory.mkdir()
    (run_directory / "PT/plots").mkdir(parents=True)
    write_json(run_directory / "run_manifest.json", dict(manifest, mpi_ranks=args.ranks))
    with (run_directory / "run.log").open("wb") as output:
        subprocess.run(["mpirun", "-np", str(args.ranks), args.executable, *arguments],
                       cwd=run_directory, stdout=output, stderr=subprocess.STDOUT, check=True)
    if "Mars nightly test completed 100 iterations" not in (run_directory / "run.log").read_text():
        raise ValueError("Mars did not report completion of the 100 Oxygen test iterations")
    reference = ROOT / f"output/test_Mars-HotO/test_Mars-HotO[3].ref_np{args.ranks}"
    if not reference.is_file():
        raise ValueError(f"Missing Oxygen reference {reference}")
    shutil.copyfile(reference, run_directory / "test_Mars.ref")
    with (run_directory / "check.diff").open("wb") as output:
        subprocess.run([ROOT / "share/Scripts/DiffNum.pl", "PT/plots/test_Mars.dat", "test_Mars.ref"],
                       cwd=run_directory, stdout=output, stderr=subprocess.STDOUT)
    passed = (run_directory / "check.diff").stat().st_size == 0
    write_json(run_directory / "check_result.json",
               {"status": "PASS" if passed else "FAIL", "reference_sha256": sha256(reference)})
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("oxygen", *REGISTRY["cases"]))
    parser.add_argument("executable", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--ranks", type=int, choices=(4, 8), default=4)
    parser.add_argument("--check-input", action="store_true")
    parser.add_argument("--source-cache", type=Path, help="directory for cached cell rates and bounds")
    args = parser.parse_args()
    args.directory = args.directory.resolve()
    args.executable = args.executable.resolve(strict=True)
    args.input, radius, hashes = inputs(args.case, args.directory)
    reaction = OXYGEN_CASE if args.case == "oxygen" else args.case
    arguments = ("-i", args.input, "-case", reaction)
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OMPI_MCA_hwloc_base_binding_policy"] = "none"
    run_directory = args.directory / f"np{args.ranks}"
    manifest = {"case": reaction, "planet_radius_m": radius, "atmospheres": hashes,
                "executable_sha256": sha256(args.executable),
                "inputs": {p.name: sha256(p) for p in args.input.parent.glob("*.in")}}
    if args.source_cache:
        # Use one absolute directory across independently staged run
        # directories so cold and warm runs can share the same cache.
        directory = args.source_cache.resolve()
        arguments += ("--source-cache", directory)
        manifest["source_cache_directory"] = str(directory)
    # Configuration-only runs let us exercise COpDR's case resolution without
    # forcing the full-order source initialization or creating a baseline.
    if args.check_input:
        with (args.directory / "preflight.log").open("wb") as output:
            subprocess.run(["mpirun", "-np", "1", args.executable, *arguments, "--check-input"],
                           cwd=args.directory, stdout=output, stderr=subprocess.STDOUT, check=True)
        return 0
    if args.case == "oxygen":
        return 0 if compare_oxygen(args, run_directory, manifest, arguments) else 1

    reference = ROOT / "output/test_Mars-HotC" / args.case / f"test_Mars.ref_np{args.ranks}"
    if not reference.is_file():
        parser.error("No frozen reference for the requested Carbon case and rank count")
    run_model(args.executable, run_directory, args.ranks, manifest, arguments=arguments)
    return check(argparse.Namespace(case=args.case, directory=run_directory, ranks=args.ranks))


if __name__ == "__main__":
    raise SystemExit(main())
