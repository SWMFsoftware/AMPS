"""Generate the disjoint FWE26 scoring reference, independently of the engine.

At fixed h=1/256 the two populations share the same physical weight.
The accepted pilot determines R; the reference contains exactly 16R independent
histories at each N. Persist the full partition before drawing. Reuse the A5.9
runner's atomic per-shard publication and hash-verified restart protocol.
"""
import argparse
import json
from pathlib import Path

from run_a5_f2_reference_qualification import digest, run_jobs, save


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--qualification", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    parent = json.loads((args.qualification / "attempt.json").read_text())
    result = args.qualification / "result.json"
    if (digest(args.binary) != parent["binary_sha256"] or
            digest(result) != "5e78f30dcdb42af83dd92ac7980db74086d55057c1183bc6cccddbe1a00922c2" or
            json.loads(result.read_text())["status"] != "PASS"):
        raise ValueError("unqualified F2 reference executable or result")
    # Distinct high-word namespace for scoring, separate from A5.7 pilots,
    # A5.9 continuum qualification, exact trees and production keyed streams.
    jobs = []
    for n, replicas in ((64, 14043), (256, 3928)):
        total = 16 * replicas
        for i in range(16):
            begin, end = i * total // 16, (i + 1) * total // 16
            jobs.append(dict(h=256, n=n, seed=0x4657452600000000 + n,
                             begin=begin, count=end-begin))
    spec = dict(attempt=1, reference_only=True, jobs=jobs,
                binary_sha256=digest(args.binary), qualification_sha256=digest(result),
                launcher_sha256=digest(Path(__file__)),
                shard_runner_sha256=digest(Path(__file__).with_name("run_a5_f2_reference_qualification.py")))
    args.output.mkdir(exist_ok=True, parents=True)
    manifest = args.output / "attempt.json"
    if manifest.exists():
        if json.loads(manifest.read_text()) != spec:
            raise ValueError("existing attempt inputs differ")
    else:
        save(manifest, spec)
    run_jobs(args, spec, manifest)
    print("Completed 224688 and 62848 independent F2 reference histories", flush=True)


if __name__ == "__main__":
    main()
