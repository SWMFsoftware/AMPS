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

MARS = ROOT / "srcMars"
PERMAX2 = ROOT / "data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat"
PERMAX2_HASH = "74d6157e8a1a849e0ab515971347080209826f228a914b321b9cf8c4635250ee"


def inputs(case, directory):
    """Snapshot the root, selected catalog and environment with verified input paths."""

    oxygen = case == "oxygen"
    radius = 3396000 if oxygen else REGISTRY["planet_radius_m"]
    name = "legacy-o-permax2" if oxygen else f"legacy-c-{case}"
    env = (MARS / "environments" / (name + ".in")).read_text()
    hashes = {}
    for line in env.splitlines():
        if not line.strip().startswith("file ="):
            continue
        declaration = line.split("=", 1)[1].strip()
        path = (MARS / "environments" / declaration).resolve(strict=True)
        digest = (PERMAX2_HASH if path.name == PERMAX2.name else
                  next(value for filename, value in REGISTRY["atmospheres"].values()
                       if path.name == filename))
        verify_hash(path, digest)
        hashes[str(path)] = digest
        env = env.replace(declaration, str(path))

    config = directory / "input"
    config.mkdir(parents=True)
    (config / "environment.in").write_text(env)
    symbol = "O" if oxygen else "C"
    catalog = f"{symbol}.in"
    shutil.copyfile(MARS / symbol / catalog, config / catalog)
    root = (MARS / "mars.in").read_text().replace("3396000", str(radius))
    root = (root.replace("active_species = O", f"active_species = {symbol}")
            .replace("case.O = o2p-dr-permax2",
                     f"case.{symbol} = {case if not oxygen else 'o2p-dr-permax2'}")
            .replace("environment = legacy-o-permax2", f"environment = {name}")
            .replace("environments/legacy-o-permax2.in", "environment.in")
            .replace("O/O.in", catalog))
    # The existing PDCO2 comparison includes three probes from this historical map.
    if case == "pdco2":
        root = root.replace("startup_maps = off", "startup_maps = on")
    deck = config / "mars.in"
    deck.write_text(root)
    return deck, radius, hashes


def compare_oxygen(args, run_directory, manifest):
    """Run the normal Mars callback chain and apply the Hot O Table comparison."""
    run_directory.mkdir()
    (run_directory / "PT/plots").mkdir(parents=True)
    write_json(run_directory / "run_manifest.json", dict(manifest, mpi_ranks=args.ranks))
    with (run_directory / "run.log").open("wb") as output:
        subprocess.run(["mpirun", "-np", str(args.ranks), args.executable, "-i", args.input],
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
    args = parser.parse_args()
    args.directory = args.directory.resolve()
    args.executable = args.executable.resolve(strict=True)
    args.input, radius, hashes = inputs(args.case, args.directory)
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OMPI_MCA_hwloc_base_binding_policy"] = "none"
    run_directory = args.directory / f"np{args.ranks}"
    manifest = {"case": args.case, "planet_radius_m": radius, "atmospheres": hashes,
                "executable_sha256": sha256(args.executable),
                "inputs": {p.name: sha256(p) for p in args.input.parent.glob("*.in")}}
    # Configuration-only runs let us exercise COpDR's case resolution without
    # forcing the full-order source initialization or creating a baseline.
    if args.check_input:
        with (args.directory / "preflight.log").open("wb") as output:
            subprocess.run(["mpirun", "-np", "1", args.executable, "-i", args.input, "--check-input"],
                           cwd=args.directory, stdout=output, stderr=subprocess.STDOUT, check=True)
        return 0
    if args.case == "oxygen":
        return 0 if compare_oxygen(args, run_directory, manifest) else 1

    reference = MARS / "test/hot_carbon/references" / args.case / f"test_Mars.ref_np{args.ranks}"
    if not reference.is_file():
        parser.error("No frozen reference for the requested Carbon case and rank count")
    run_model(args.executable, run_directory, args.ranks, manifest, arguments=("-i", args.input))
    return check(argparse.Namespace(case=args.case, directory=run_directory, ranks=args.ranks))


if __name__ == "__main__":
    raise SystemExit(main())
