"""Run the frozen full-orbit charge differential using private MPI case directories.

Each executable was configured separately for its physical topology. Keep the
source contract and binary hashes with each run. The linked case independently
scores all physical centres. A second check pairs the archived numerical rho
profiles by canonical centre ID and displacement scale across MPI layouts.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


CARD = Path(__file__).resolve().parents[1] / "FO_GAUSS_DEPOSIT.md"
RECEIPT = "FO_GAUSS_DEPOSIT_V1"


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def write_json(path, value):
    with path.open("x") as output:
        json.dump(value, output, indent=2, sort_keys=True, allow_nan=False)
        output.write("\n")


def run_case(binary, output, mode, species, ranks, launcher, environment, hashes):
    output.mkdir()
    command = [launcher, "-n", str(ranks), str(binary), "--fo-gauss-deposit", mode, species]
    write_json(output / "manifest.json", {"command": command, **hashes, "threads": 1})
    try:
        with (output / "run.log").open("x") as log:
            process = subprocess.run(command, cwd=output, env=environment, stdout=log,
                                     stderr=subprocess.STDOUT, timeout=240, check=False)
        receipts = [line.split() for line in (output / "run.log").read_text().splitlines()
                    if line.startswith(RECEIPT + " ")]
        if len(receipts) != 1 or receipts[0][1:4] != [mode, species, str(ranks)]:
            raise ValueError("missing, duplicate or mismatched linked receipt")
        status = receipts[0][4]
        if status not in {"PASS", "FAIL"} or process.returncode != int(status == "FAIL"):
            raise ValueError(f"receipt {status} disagrees with MPI exit {process.returncode}")
        metrics = {key: float(val) for key, val in (item.split("=") for item in receipts[0][5:])}
        if not metrics or not all(math.isfinite(value) for value in metrics.values()):
            raise ValueError("incomplete or nonfinite linked metrics")
        rows = read_observations(output / "gauss-deposit.tsv")
        report = {"status": status, "metrics": metrics, "saved_rows": len(rows)}
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        report = {"status": "ERROR", "reason": str(exc)}
    write_json(output / "result.json", report)
    return report


def read_observations(path):
    # MPI owner is expected to change with rank count. Match identical
    # physical centres and times. Keep measurements and references separate.
    values = {}
    with path.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            key = float(row["t"]), int(row["centre_id"])
            if key in values:
                raise ValueError(f"duplicate physical result in {path}")
            data = tuple(float(row[field]) for field in ("initial", "plus", "minus", "linear", "cubic", "layer"))
            if not all(math.isfinite(v) for v in data):
                raise ValueError(f"nonfinite density or reference in {path}")
            values[key] = data
    if not values:
        raise ValueError(f"empty observations in {path}")
    return values


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("periodic", type=Path)
    cli.add_argument("bounded", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--launcher", default="mpiexec")
    args = cli.parse_args()
    args.output.mkdir()
    # The requested diagnostic uses the unmodified laboratory source and
    # deterministic initial particles. Prevent an inherited wind-test option
    # from changing the setup.
    environment = {k: v for k, v in os.environ.items() if not k.startswith("AMPS_SCREEN_")}
    environment.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", AMPS_SCREEN_CURRENT_ESTIMATOR="laboratory")
    cases, pairs = {}, {}
    for mode in ("sheet", "oblique", "face", "sphere"):
        binary = (args.periodic if mode in ("sheet", "oblique") else args.bounded).resolve()
        hashes = {"binary_sha256": digest(binary), "contract_sha256": digest(CARD)}
        for species in ("electron", "ion"):
            name = f"{mode}-{species}"
            paths = []
            for ranks in (1, 4):
                label = f"{name}-{ranks}"
                path = args.output / label
                paths.append(path)
                cases[label] = run_case(binary, path, mode, species, ranks, args.launcher, environment, hashes)
            if any(cases[p.name]["status"] != "PASS" for p in paths):
                pairs[name] = {"status": "SKIPPED", "reason": "linked physical comparison required on both layouts"}
                continue
            left, right = [read_observations(p / "gauss-deposit.tsv") for p in paths]
            if left.keys() != right.keys():
                pairs[name] = {"status": "FAIL", "reason": "different physical support"}
                continue
            # The max per-cell bound for the one-rank fixture is formed from
            # its independent initial density and double machine epsilon.
            tolerance = cases[paths[0].name]["metrics"]["tolerance"]
            difference = max(abs(a - b) for key in left for a, b in zip(left[key], right[key]))
            pairs[name] = {"status": "PASS" if difference <= tolerance else "FAIL",
                           "max_absolute_difference": difference, "compared_rows": len(left)}
    write_json(args.output / "summary.json", {"linked": cases, "layouts": pairs})
    statuses = [case["status"] for group in (cases, pairs) for case in group.values()]
    for state in ("PASS", "FAIL", "ERROR", "SKIPPED"):
        print(f"{state} {statuses.count(state)}")
    return 2 if "ERROR" in statuses else int(any(s != "PASS" for s in statuses))


if __name__ == "__main__":
    raise SystemExit(main())
