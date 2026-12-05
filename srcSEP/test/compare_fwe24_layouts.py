#!/usr/bin/env python3
"""Audit both linked FWE24 or FWE27 layouts and, optionally, the two standalone layouts.

The scientific rows are deterministic. Compare actual per-mesh bytes, not
process durations, artifact-directory names or JSON floating-point renderings.
"""
import argparse
import hashlib
import json
from pathlib import Path


R1_FACES = (8, 16, 32, 64, 128, 256, 512)
F2_SIDES = (81, 161, 321)
EXPECTED = ({"FWE24-invariants.csv"} | {f"FWE24-R1-{n}.csv" for n in R1_FACES}
            | {f"FWE24-F2-{n}.csv" for n in F2_SIDES})


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


FWE27_NOMINAL = {"FWE27-cut-audits.csv"} | {f"FWE27-{deck}-K{k}.csv"
                for deck in ("G4", "G4-2") for k in (2, 4)}
FWE27_TABLES = (FWE27_NOMINAL | {f"controls/{mode}/{name}" for mode in ("K8", "K10", "K14")
                                 for name in FWE27_NOMINAL}
                | {f"controls/{mode}/FWE27-cut-control.csv" for mode in ("K15", "double-compression")})


def receipts(paths, expected=EXPECTED):
    hashes = {}
    for path in paths:
        # Each control has the same four tree geometries as the nominal
        # arm. Include its mode name in the identity, exactly as the
        # native callback does, so swapped or omitted modes cannot pass.
        name = ("/".join(path.parts[-3:]) if path.parent.parent.name == "controls" else path.name)
        require(name not in hashes and path.stat().st_size > 0,
                f"duplicate or empty scientific file: {path}")
        hashes[name] = digest(path)
    require(set(hashes) == expected, f"wrong scientific receipt membership: {set(hashes)^expected}")
    text = "".join(f"{key}\t{hashes[key]}\n" for key in sorted(hashes))
    return hashes, hashlib.sha256(text.encode("utf-8")).hexdigest()


def native_layout(path, ranks, case="FWE24", expected=EXPECTED):
    report = json.loads(path.read_text())
    records = [r for r in report["results"] if r["id"] == case]
    require(report["exit_code"] == 0 and len(records) == 1 and records[0]["status"] == "PASS",
            f"missing successful {case} verdict in {path}")
    rows = [x for x in records[0]["configuration"] if x.startswith("mpi_rank_")]
    require(len(rows) == ranks, f"wrong rank count in {path}")
    output = []
    for rank, row in enumerate(rows):
        fields = row.split(";")
        require(fields[0] == f"mpi_rank_{rank}=status=PASS", f"rank {rank} verdict missing in {path}")
        files = [Path(x[len("artifact="):]) for x in fields if x.startswith("artifact=") and x.endswith(".csv")]
        hashes, actual = receipts(files, expected)
        reported = [x for x in fields if x.startswith("configuration=scientific_csv_sha256=")]
        require(reported == ["configuration=scientific_csv_sha256=" + actual],
                f"rank {rank} source files differ from native digest in {path}")
        # Rank paths and timings differ, whereas the verdict, effective
        # RNG seed, full-precision native metric records and classes with
        # their ordered replica fingerprints must agree across layouts.
        metrics = [x for x in fields if x.startswith("metric=")]
        seeds = [x for x in fields if x.startswith("seed=")]
        require(metrics and (case != "FWE27" or seeds == [f"seed={records[0]['seed']}"]),
                f"rank {rank} metric/seed record incomplete in {path}")
        canonical = "\n".join(["status=PASS", *seeds, *metrics, "csv_sha256=" + actual])
        output.append((hashes, hashlib.sha256(canonical.encode("utf-8")).hexdigest()))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("FWE24", "FWE27"), default="FWE24")
    parser.add_argument("--native", nargs=2, type=Path, metavar=("ONE_RANK_JSON", "TWO_RANK_JSON"), required=True)
    parser.add_argument("--source", nargs=2, type=Path, metavar=("STRICT_CSV_DIR", "SANITIZER_CSV_DIR"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    hashes = {}
    rank_digests = {}
    expected = EXPECTED if args.case == "FWE24" else FWE27_TABLES
    for ranks, path in enumerate(args.native, 1):
        for rank, (evidence, result_digest) in enumerate(native_layout(path, ranks, args.case, expected)):
            hashes[f"native-{ranks}-rank-{rank}"] = evidence
            rank_digests[f"native-{ranks}-rank-{rank}"] = result_digest
    require(len(set(rank_digests.values())) == 1, f"{args.case} native rank or layout result digests differ")
    for label, directory in zip(("strict", "sanitizer"), args.source or ()):
        paths = list(directory.glob(args.case+"-*.csv"))
        if args.case == "FWE27":
            paths.extend(directory.glob("controls/*/FWE27-*.csv"))
        hashes[label], _ = receipts(paths, expected)
    baseline = next(iter(hashes.values()))
    for label, evidence in hashes.items():
        mismatches = [name for name in sorted(baseline) if baseline[name] != evidence[name]]
        require(not mismatches, f"{label}: {args.case} physical results changed in {mismatches}")
    # Reading the reports and every scientific file precedes writing PASS.
    # Use a fresh output path to preserve the identity of older campaigns.
    with args.output.open("x") as stream:
        json.dump(dict(status="PASS", case=args.case, layouts=list(hashes), csv_sha256=baseline,
                       native_result_sha256=rank_digests,
                       native_reports=[dict(path=str(p), sha256=digest(p)) for p in args.native]),
                  stream, indent=2)
        stream.write("\n")
    print(f"PASS {args.case}: {len(baseline)} scientific CSVs identical across {len(hashes)} rank/build outputs")


if __name__ == "__main__":
    main()
