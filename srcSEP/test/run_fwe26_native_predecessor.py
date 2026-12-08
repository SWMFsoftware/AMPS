"""Run FWE24 on the exact MPI binary and layout to be admitted to FWE26."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from run_fwe26_engine import digest, save
from run_fwe26_native import predecessor


def run(binary, ranks, directory):
    # A successful report imported from another AMPS build has the same test
    # ID and can even have identical science tables. Bind execution itself to
    # the file checked here and refuse to reuse another launch's destination.
    directory.mkdir(parents=True, exist_ok=False)
    binary_sha = digest(binary)
    report = directory/"results.json"
    argv = ["mpiexec", "-n", str(ranks), str(binary), "--test", "FWE24",
            "--test-output", str(directory/"artifacts"), "--test-json", str(report),
            "--test-junit", str(directory/"results.xml")]
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none")
    save(directory/"launch.json", dict(argv=argv, binary_sha256=binary_sha, mpi_ranks=ranks,
                                        omp_threads=1, mpi_binding_policy="none"))
    with (directory/"stdout.log").open("w") as log:
        subprocess.run(argv, cwd=directory, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
    if digest(binary) != binary_sha:
        raise ValueError("FWE24 executable changed during MPI execution")
    destination = directory/"FWE24.json"
    predecessor(binary, ranks, report, destination)
    receipt = json.loads(destination.read_text())
    if receipt["binary_sha256"] != binary_sha:
        raise ValueError("FWE24 report binding changed")
    receipt["launch_sha256"] = digest(directory/"launch.json")
    save(destination, receipt)
    print("PASS", destination)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--binary", type=Path, required=True)
    p.add_argument("--ranks", type=int, choices=(1, 2), required=True)
    a = p.parse_args()
    run(a.binary.resolve(), a.ranks, a.directory.resolve())
