"""Collect the independent P1 ensemble for the two FWE30 branch-energy means.

Each replica evolves 64 particles sharing the same two magnetic-energy bins.
Two outer steps each apply half a material step, the finite-wave jump process
on the midpoint background, and the remaining half material step. The oracle
reports W_sigma(T)/W_sigma(0); its paired start-background control uses
common random numbers and is never counted as a second nominal replica.
"""
import argparse
import csv
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run_a5_f2_reference_qualification import digest, save

BINARY_SHA = "30e82f0fd21d81a2ff3b66c9bd1dd5823380b367c6939604ebfe322a00422faa"
PARENTS = {
    "tree-summary.json": "c44298bca8a308c60d42416447ff063f97cd0ccfd2bfd7657b8c1d38f6e2b535",
    "pilot-summary.json": "3fd100552ec9cdd432be67738c411ba1cdc25ccc3bb01b3df8bb6ee7894c0c45",
    "design.json": "b2d4463686f87ee7c395e00d13d2fb900772569010ec53712321d1ea4e7f0045",
}
# D9 fixes the nominal engine size. D11 requires a 16-fold independent
# reference, so exactly one engine-sized block is assigned to each shard.
PER_SHARD = 130442
SHARDS = 16
# A separate reference namespace from FWE26, the K10 pilot, G4 and the engine.
SEED = 0x4657453000000040


def collect(binary, directory, manifest, binding, begin):
    end = begin + PER_SHARD
    path = directory / f"p1-{begin}.csv"
    receipt = path.with_suffix(".json")
    partial = path.with_suffix(".partial")
    job = dict(begin=begin, end=end, manifest_sha256=binding)
    if digest(binary) != BINARY_SHA or digest(manifest) != binding:
        raise ValueError("reference executable or frozen attempt changed")
    if receipt.exists():
        if json.loads(receipt.read_text()) != dict(job, csv_sha256=digest(path)):
            raise ValueError(f"stale P1 shard at {begin}")
        return
    command = [str(binary), "p1-reference", str(begin), str(PER_SHARD),
               "64", "256", str(SEED)]
    with partial.open("w") as output, path.with_suffix(".log").open("a") as log:
        subprocess.run(command, stdout=output, stderr=log, check=True)
    # Check identity and complete coverage before publication. Science
    # statistics are reduced only after the entire declared ensemble exists.
    count = 0
    with partial.open() as data:
        reader = csv.DictReader(data)
        if not {"id", "plus_T", "minus_T", "mean_E"} <= set(reader.fieldnames or []):
            raise ValueError("P1 reference columns missing")
        for row in reader:
            if int(row["id"]) != begin + count:
                raise ValueError("P1 reference IDs out of order")
            count += 1
    if count != PER_SHARD:
        raise ValueError("P1 reference shard incomplete")
    partial.replace(path)
    save(receipt, dict(job, csv_sha256=digest(path)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--pilot", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 17))
    args = parser.parse_args()
    binary = args.binary.resolve()
    if digest(binary) != BINARY_SHA or any(digest(args.pilot / name) != sha
                                           for name, sha in PARENTS.items()):
        raise ValueError("unqualified simulator or pilot parents")
    begins = list(range(0, SHARDS * PER_SHARD, PER_SHARD))
    spec = dict(case="FWE30", role="independent reference", attempt=1,
                binary_sha256=BINARY_SHA, pilot_sha256=PARENTS,
                launcher_sha256=digest(Path(__file__)), seed=SEED, n=64,
                inverse_pitch_step=256, outer_steps=2, begin=begins,
                count_per_shard=PER_SHARD, total=SHARDS * PER_SHARD)
    args.output.mkdir(exist_ok=True, parents=True)
    manifest = args.output / "attempt.json"
    if manifest.exists():
        if json.loads(manifest.read_bytes()) != spec:
            raise ValueError("existing P1 attempt differs")
    else:
        save(manifest, spec)
    binding = digest(manifest)
    print(f"Sealed {spec['total']} independent P1 histories, SHA-256 {binding}", flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda start: collect(binary, args.output, manifest, binding, start), begins))
    print("Complete P1 reference coverage", flush=True)


if __name__ == "__main__":
    main()
