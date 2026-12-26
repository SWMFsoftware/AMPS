#!/usr/bin/env python3
"""Bounded-concurrency, offline population bank runner. No AMPS input mutation."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for buf in iter(lambda: stream.read(1024*1024), b""):
            value.update(buf)
    return value.hexdigest()


def run(job):
    root, name, args = job
    data = root / (name + ".tsv.gz")
    # Compress as the child writes. Suppress gzip's varying mtime field
    # so an unchanged input bank can be compared byte for byte.
    with data.open("xb") as output, (root / (name + ".log")).open("xb") as errors:
        with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=errors) as generator:
            zipped = subprocess.run(["gzip", "-n", "-1"], stdin=generator.stdout, stdout=output,
                                    stderr=errors, check=False)
            generator.stdout.close()
            completed = generator.wait()
    result = dict(name=name, command=args, sha256=digest(data), code=completed, gzip=zipped.returncode)
    if completed or zipped.returncode:
        raise RuntimeError(str(result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--species", type=int, nargs="+", choices=(0, 1), default=[1])
    parser.add_argument("--counts", type=int, nargs="+", default=[41, 48, 64, 96])
    parser.add_argument("--shapes", nargs="+", default=["isotropic", "anisotropic", "beams", "correlated", "stratified"])
    parser.add_argument("--methods", nargs="+", default=["fast", "strict", "legacy", "none", "five", "accurate", "local"])
    parser.add_argument("--modes", nargs="+", default=["frozen", "remixed"])
    parser.add_argument("--max-cells", type=int, default=400,
                        help="20000 for full adaptive extension, 400 for a development bank")
    parser.add_argument("--min-cells", type=int, help="fixed minimum sample size before the activity check")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--seed", type=int, default=8054)
    args = parser.parse_args()
    root = args.output
    root.mkdir(parents=True)
    with (root / "controls.log").open("wb") as log:
        subprocess.run([str(args.executable), "controls"], stdout=log, stderr=subprocess.STDOUT, check=True)
    jobs = []
    for method in args.methods:
        for species in args.species:
            for n in args.counts:
                for shape in args.shapes:
                    if shape == "stratified" and n != 64:
                        continue
                    for mode in args.modes:
                        values = list(map(str, (n, shape, method, species, mode, args.max_cells, args.seed)))
                        name = "-".join(values)
                        if args.min_cells is not None:
                            values.append(str(args.min_cells))
                        jobs.append((root, name, [str(args.executable)] + values))
    if not jobs or len({job[1] for job in jobs}) != len(jobs):
        raise ValueError("missing or duplicate job keys")
    info = dict(executable_sha256=digest(args.executable), jobs=[name for _, name, _ in jobs],
                workers=args.workers, seed=args.seed, max_cells=args.max_cells, min_cells=args.min_cells)
    (root / "plan.json").write_text(json.dumps(info, indent=2) + "\n")
    with (root / "runs.jsonl").open("x") as runs:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            for result in pool.map(run, jobs):
                print(json.dumps(result), file=runs, flush=True)
                print(result["name"], "complete", flush=True)


if __name__ == "__main__":
    main()
