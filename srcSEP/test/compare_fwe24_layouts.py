#!/usr/bin/env python3
"""Audit both linked FWE24, FWE27, FWE29 or FWE31 layouts and, optionally, the two standalone layouts.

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


# The source suite has one directory per fixture, while each native rank
# publishes the eight scientific tables in its single rank-local directory.
# Control build directories likewise contain deliberately failing CSVs; those
# are a separate experiment and must never enter the nominal table inventory.
FWE29_SOURCE_TABLES = {
    "L1-P": {"FWE29-L1-P.csv"},
    "L1-PI": {"FWE29-L1-PI.csv"},
    "L1-X": {"FWE29-L1-X.csv", "FWE29-L1-X-readback.csv"},
    "L1-S": {"FWE29-L1-S.csv", "FWE29-L1-S-K12.csv", "FWE29-L1-S-identity.csv"},
    "P1": {"FWE29-P1.csv"},
}
FWE29_TABLES = set.union(*FWE29_SOURCE_TABLES.values())


FWE31_SOURCE_TABLES = {group: {"FWE31-" + group + ".csv"}
                       for group in ("replay", "transitions", "X1", "exact-cuts")}
GROUPS = {"FWE29": FWE29_SOURCE_TABLES, "FWE31": FWE31_SOURCE_TABLES}


def source_tables(directory, case):
    if case in GROUPS:
        result = []
        for fixture, expected in GROUPS[case].items():
            files = list((directory / fixture).glob("*.csv"))
            require({file.name for file in files} == expected,
                    f"{directory / fixture}: incomplete, misplaced or extra {case} table")
            result.extend(files)
        return result
    paths = list(directory.glob(case+"-*.csv"))
    if case == "FWE27":
        paths.extend(directory.glob("controls/*/FWE27-*.csv"))
    return paths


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


def native_layout(path, ranks, case="FWE24", expected=EXPECTED, effective_seed=None):
    report = json.loads(path.read_text())
    records = [r for r in report["results"] if r["id"] == case]
    if effective_seed is not None:
        # Repeated native invocations publish several independent rows in
        # the same report. Select the exact stream key, never its row order.
        # High unsigned keys in this study exceed binary64 exact precision.
        require(len(records)==1 and records[0]["status"]=="PASS",
                f"missing successful {case} descriptor in {path}")
        descriptor=records[0]
        invocations=descriptor.get("invocations", [])
        # Repeat-capable AMPS stores the descriptor once. Each replicate
        # owns its own effective seed, rank-level verdicts and output paths.
        if invocations:
            indices=[invocation["replicate_index"] for invocation in invocations]
            require(sorted(indices)==list(range(len(indices))), f"invalid replicate membership in {path}")
            candidates=[invocation["result"] for invocation in invocations]
            require(all(result["id"]==case and result["status"]=="PASS" for result in candidates),
                    f"unsuccessful or foreign {case} invocation in {path}")
        else:
            candidates=[descriptor]
        records = [record for record in candidates if record.get("seed") == effective_seed]
    require(report["exit_code"] == 0 and len(records) == 1 and records[0]["status"] == "PASS",
            f"missing successful {case} verdict in {path}")
    rows = [x for x in records[0]["configuration"] if x.startswith("mpi_rank_")]
    require(len(rows) == ranks, f"wrong rank count in {path}")
    output = []
    base_dir = None
    for rank, row in enumerate(rows):
        fields = row.split(";")
        require(fields[0] == f"mpi_rank_{rank}=status=PASS", f"rank {rank} verdict missing in {path}")
        files = [Path(x[len("artifact="):]) for x in fields if x.startswith("artifact=") and x.endswith(".csv")]
        if case in GROUPS:
            # Every adapter reads a rank-local wave/particle state. An
            # accidental second reference to rank zero's physical files
            # would otherwise reproduce a valid digest for both ranks.
            dirs = [Path(x.split("=", 2)[2]) for x in fields if x.startswith("configuration=test_artifact_directory=")]
            require(len(dirs) == 1, f"rank {rank} artifact directory declaration missing or repeated in {path}")
            directory = dirs[0].resolve()
            if rank == 0:
                base_dir = directory
            else:
                require(directory == base_dir / f"rank-{rank}", f"wrong rank-{rank} artifact directory in {path}")
            expected_verdicts = sorted(f"configuration=case_{fixture}=PASS" for fixture in GROUPS[case])
            require(sorted(f for f in fields if f.startswith("configuration=case_")) == expected_verdicts,
                    f"rank {rank}: missing, duplicated or nonpassing {case} fixture")
            actual_files = {p.resolve() for p in directory.glob("*.csv")}
            require(len(files) == len(expected) and all(f.resolve().parent == directory for f in files)
                    and {f.resolve() for f in files} == actual_files,
                    f"rank {rank}: missing, foreign or unreported {case} physical files")
        hashes, actual = receipts(files, expected)
        reported = [x for x in fields if x.startswith("configuration=scientific_csv_sha256=")]
        require(reported == ["configuration=scientific_csv_sha256=" + actual],
                f"rank {rank} source files differ from native digest in {path}")
        # Rank paths and timings differ, whereas the verdict, effective
        # RNG seed, full-precision native metric records and classes with
        # their ordered replica fingerprints must agree across layouts.
        metrics = [x for x in fields if x.startswith("metric=")]
        seeds = [x for x in fields if x.startswith("seed=")]
        require(metrics and (case not in ("FWE27","FWE31") or seeds == [f"seed={records[0]['seed']}"]),
                f"rank {rank} metric/seed record incomplete in {path}")
        canonical = "\n".join(["status=PASS", *seeds, *metrics, "csv_sha256=" + actual])
        output.append((hashes, hashlib.sha256(canonical.encode("utf-8")).hexdigest()))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("FWE24", "FWE27", "FWE29", "FWE31"), default="FWE24")
    selections = parser.add_mutually_exclusive_group(required=True)
    selections.add_argument("--source-only", action="store_true", help="compare strict and sanitizer outputs only")
    selections.add_argument("--native", nargs=2, type=Path, metavar=("ONE_RANK_JSON", "TWO_RANK_JSON"))
    parser.add_argument("--source", nargs=2, type=Path, metavar=("STRICT_CSV_DIR", "SANITIZER_CSV_DIR"))
    parser.add_argument("--effective-seed", type=int, help="exact FWE31 seed for a repeated native campaign")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.source_only and not args.source:
        parser.error("--source-only requires --source STRICT SANITIZER")
    if args.effective_seed is not None and (args.case != "FWE31" or not args.native
                                             or not 0 <= args.effective_seed < (1 << 64)):
        parser.error("--effective-seed requires FWE31 native inputs and an unsigned 64-bit key")
    hashes = {}
    rank_digests = {}
    expected = {"FWE24": EXPECTED, "FWE27": FWE27_TABLES, "FWE29": FWE29_TABLES, "FWE31": set.union(*FWE31_SOURCE_TABLES.values())}[args.case]
    for ranks, path in enumerate(args.native or (), 1):
        for rank, (evidence, result_digest) in enumerate(native_layout(path, ranks, args.case, expected, args.effective_seed)):
            hashes[f"native-{ranks}-rank-{rank}"] = evidence
            rank_digests[f"native-{ranks}-rank-{rank}"] = result_digest
    require(not rank_digests or len(set(rank_digests.values())) == 1, f"{args.case} native rank or layout result digests differ")
    for label, directory in zip(("strict", "sanitizer"), args.source or ()):
        paths = source_tables(directory, args.case)
        hashes[label], _ = receipts(paths, expected)
    baseline = next(iter(hashes.values()))
    for label, evidence in hashes.items():
        mismatches = [name for name in sorted(baseline) if baseline[name] != evidence[name]]
        require(not mismatches, f"{label}: {args.case} physical results changed in {mismatches}")
    # Reading the reports and every scientific file precedes writing PASS.
    # Use a fresh output path to preserve the identity of older campaigns.
    with args.output.open("x") as stream:
        json.dump(dict(status="PASS", case=args.case, layouts=list(hashes), csv_sha256=baseline,
                       native_result_sha256=rank_digests, **({"effective_seed":args.effective_seed} if args.effective_seed is not None else {}),
                       native_reports=[dict(path=str(p), sha256=digest(p)) for p in args.native or ()]),
                  stream, indent=2)
        stream.write("\n")
    print(f"PASS {args.case}: {len(baseline)} scientific CSVs identical across {len(hashes)} rank/build outputs")


if __name__ == "__main__":
    main()
