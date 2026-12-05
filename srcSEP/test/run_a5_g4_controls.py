#!/usr/bin/env python3
"""Score the FWE27 chronological faults with the same assembled source executable.

K8, K10 and K14 each run all 65,536 realizations of all four cases. Positive
detection requires a rejected binomial class in every case, even if deterministic
cut checks also fail. K15 and doubled compression only need a cut readback;
their paired normal path and the unrelated identity must pass in every case.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(name, args):
    directory = args.output / name
    directory.mkdir()
    statistical = name in ("K8", "K10", "K14")
    argv = [str(args.binary), str(args.srcsep), str(directory),
            "--control" if statistical else "--cut-probe", name, "--seed", str(args.seed)]
    start = time.perf_counter()
    with (directory / "run.log").open("w") as log:
        result = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=False)
    lines = (directory / "run.log").read_text().splitlines()
    failures = [int(match.group(1)) for line in lines
                for match in [re.fullmatch(r"failed_classes=(\d+)", line)] if match]
    evidence = sorted(directory.glob("FWE27-*.csv"))
    detector = "binomial class in each of G4/K2, G4/K4, G4-2/K2 and G4-2/K4"
    if statistical:
        detected = (result.returncode == 1 and lines[-1:] == ["FAIL FWE27 exact chronology"]
                    and len(failures) == 4 and min(failures) >= 1 and len(evidence) == 5)
    else:
        detector = "rate identity" if name == "K15" else "compression identity"
        detected = (result.returncode == 0 and
                    lines[-1:] == [f"PASS FWE27 deterministic fault caught by {detector} in all four cases"]
                    and len(evidence) == 1)
    row = dict(name=name, detector=detector, detected=detected, child_exit=result.returncode,
               failed_classes=failures, scientific_csv_sha256={p.name: sha(p) for p in evidence},
               elapsed_seconds=time.perf_counter()-start, command=argv)
    (directory / "detection.json").write_text(json.dumps(row, indent=2)+"\n")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--srcsep", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20261129)
    args = parser.parse_args()
    if args.jobs < 1 or not 0 <= args.seed < 2**64:
        parser.error("invalid worker count or unsigned effective seed")
    args.binary = args.binary.resolve()
    args.srcsep = args.srcsep.resolve()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        cases = list(pool.map(lambda case: check(case, args), ("K8","K10","K14","K15","double-compression")))
    passed = all(row["detected"] for row in cases)
    with (args.output/"results.json").open("x") as out:
        json.dump(dict(status="PASS" if passed else "FAIL", binary_sha256=sha(args.binary),
                       reference_sha256=sha(args.srcsep/"validation/physics/a5_reference/FWE27.limits"),
                       cases=cases),out,indent=2)
        out.write("\n")
    for row in cases:
        print(("PASS" if row["detected"] else "FAIL"),"FWE27",row["name"],row["detector"])
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
