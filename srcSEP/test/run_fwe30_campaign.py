"""Run a sealed FWE30 engine layout and compare the two P1 wave means.

Replicas at fixed N=64, K=2 and h=1/256 are independent. Each contains both
branches interacting with the same particles. All global IDs must be
present once before statistics are computed. The standard error of the
difference of the engine and independent reference means is the square
root of the sum of their sample variances divided by their sample sizes.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from run_fwe30_reference_ensemble import BINARY_SHA, PARENTS, PER_SHARD, SEED, SHARDS, digest, save

DEFAULT = 20261130
BOUNDED_SEED = 0x4657453330424e44
LAYOUTS = ("strict", "sanitized", "native-1", "native-2")
COLUMNS = ("plus_T", "minus_T", "mean_E")
ROOT = Path(__file__).resolve().parents[2]


def read(path):
    return json.loads(path.read_text())


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def publish(path, product):
    temporary = path.with_suffix(".partial.json")
    save(temporary, product)
    temporary.replace(path)


def read_values(path, begin, end):
    values = np.empty((end-begin, len(COLUMNS)))
    with path.open() as data:
        reader = csv.DictReader(data)
        require(set(("id", *COLUMNS)) <= set(reader.fieldnames or []),
                f"missing P1 columns in {path}")
        count = 0
        for row in reader:
            require(count < len(values) and int(row["id"]) == begin+count,
                    f"unexpected global ID in {path}")
            values[count] = [float(row[key]) for key in COLUMNS]
            count += 1
    require(count == len(values) and np.isfinite(values).all() and (values >= 0).all(),
            f"incomplete or invalid P1 values in {path}")
    return values


def reference_values(directory, manifest, binding):
    require(digest(directory/"attempt.json") == binding and
            manifest["binary_sha256"] == BINARY_SHA and manifest["pilot_sha256"] == PARENTS and
            manifest["total"] == PER_SHARD*SHARDS and manifest["count_per_shard"] == PER_SHARD and
            manifest["begin"] == list(range(0, PER_SHARD*SHARDS, PER_SHARD)) and
            (manifest["case"], manifest["role"], manifest["seed"], manifest["n"],
             manifest["inverse_pitch_step"], manifest["outer_steps"])
            == ("FWE30", "independent reference", SEED, 64, 256, 2), "wrong P1 reference")
    arrays = []
    receipts = {}
    for begin in manifest["begin"]:
        end = begin+PER_SHARD
        path = directory/f"p1-{begin}.csv"
        receipt = path.with_suffix(".json")
        require(read(receipt) == dict(begin=begin, end=end, manifest_sha256=binding,
                                      csv_sha256=digest(path)), f"stale P1 reference shard {begin}")
        arrays.append(read_values(path, begin, end))
        receipts[receipt.name] = digest(receipt)
    return np.concatenate(arrays), receipts


def run_native(binary, layout, run, manifest, binding, begin, end, seed):
    ranks = int(layout[-1])
    report = run/"results.json"
    artifacts = run/"artifacts"
    request = run/"request.txt"
    request.write_text(f"FWE30-shard-v1\n{manifest}\n{binding}\n{digest(binary)}\n"
                       f"{seed} {ranks} {begin} {end}\n")
    cmd = ["mpiexec", "-n", str(ranks), str(binary), "--test", "FWE30",
           "--test-input", str(request), "--test-json", str(report),
           "--test-output-dir", str(artifacts), "--test-junit", str(run/"results.xml")]
    save(run/"argv.json", cmd)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none")
    with (run/"stdout.log").open("w") as log:
        child = subprocess.run(cmd, cwd=run, env=env, stdout=log, stderr=subprocess.STDOUT)
    result = read(report)
    rows = result["results"]
    require(child.returncode==result["exit_code"] and len(rows)==1 and
            rows[0]["id"]=="FWE30" and rows[0]["status"]=="SKIP",
            f"invalid native shard report {report}")
    rows_by_rank = sorted(artifacts.rglob("FWE30-shard.csv"))
    require(len(rows_by_rank)==ranks, f"missing rank CSV in {artifacts}")
    # Identify shards by the first ID and validate the exact rank-local
    # residue before concatenation. A rank with no IDs still publishes a CSV
    # and an identity receipt, and takes part in coverage checks.
    paths = {}
    for path in rows_by_rank:
        fields = path.with_suffix(".receipt").read_text().split()
        require(len(fields)==5, f"invalid rank receipt {path}")
        rank, low, high = map(int, fields[:3])
        require(0 <= rank < ranks and rank not in paths and fields[3]==digest(path) and
                fields[4]==digest(request), f"duplicate rank or invalid receipt {path}")
        require((low, high)==(begin+(end-begin)*rank//ranks, begin+(end-begin)*(rank+1)//ranks),
                f"wrong native rank range {path}")
        read_values(path, low, high)
        paths[rank]=path
    with (run/"shard.csv").open("wb") as out:
        for rank in range(ranks):
            with paths[rank].open("rb") as data:
                if rank:
                    data.readline()
                for line in data:
                    out.write(line)


def run_case(args):
    output, binary = args.output.resolve(), args.binary.resolve()
    pilot = args.pilot.resolve()
    require(all(digest(pilot/name)==sha for name,sha in PARENTS.items()), "unreviewed P1 parents")
    layout = args.layout
    output.mkdir(parents=True, exist_ok=True)
    manifest = output/"attempt.json"
    count = 8 if args.bounded else PER_SHARD
    shards = args.shards
    jobs = [(i*count//shards,(i+1)*count//shards) for i in range(shards)]
    engine_seed = BOUNDED_SEED if args.bounded else DEFAULT
    reference = args.reference.resolve() if args.reference else None
    require(args.bounded or reference, "the nominal attempt requires a sealed independent reference")
    reference_manifest = read(reference/"attempt.json") if reference else None
    ref_sha = digest(reference/"attempt.json") if reference else None
    predecessors = {str(p.resolve()):digest(p) for p in args.predecessor}
    require(args.bounded or len(predecessors)>=4, "bind A4 and the three FWE27-FWE29 receipts")
    require(all(p.is_file() for p in args.predecessor), "missing predecessor receipt")
    files = [Path(__file__).resolve(), Path(__file__).resolve().with_name("fwe30_engine.cpp"),
             Path(__file__).resolve().with_name("fwe29_p1.cpp")]
    provenance = args.build_record.resolve()
    binary_hash = digest(binary)
    build = read(provenance)
    require(build["binary_sha256"] == binary_hash, "FWE30 executable differs from build record")
    spec = dict(case="FWE30", mode="bounded" if args.bounded else "qualification",
                layout=layout, seed=engine_seed, reference_manifest_sha256=ref_sha,
                binary_sha256=binary_hash, build_record_sha256=digest(provenance),
                inputs={**build["source_sha256"], **{str(p.relative_to(ROOT)):digest(p) for p in files}},
                parents=PARENTS, predecessors=predecessors, jobs=[list(pair) for pair in jobs])
    with (output/".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if manifest.exists():
            require(read(manifest)==spec, "existing FWE30 attempt has different inputs")
        else:
            publish(manifest, spec)
        binding = digest(manifest)

        def check_inputs():
            require(digest(manifest)==binding and digest(binary)==spec["binary_sha256"] and
                    digest(provenance)==spec["build_record_sha256"] and
                    all(digest(ROOT/name)==sha for name,sha in spec["inputs"].items()) and
                    all(digest(Path(name))==sha for name,sha in predecessors.items()),
                    "frozen FWE30 inputs changed")

        def run_one(job):
            begin,end=job
            directory = Path(tempfile.mkdtemp(prefix=f"job-{begin}-", dir=output))
            data = output/f"shard-{begin}.csv"
            receipt = data.with_suffix(".json")
            fields = dict(begin=begin, end=end, manifest_sha256=binding)
            check_inputs()
            if receipt.exists():
                require(read(receipt)==dict(fields,csv_sha256=digest(data)), f"stale engine shard {begin}")
            else:
                if layout.startswith("native"):
                    run_native(binary, layout, directory, manifest, binding, begin, end, engine_seed)
                else:
                    command = [str(binary), str(engine_seed), str(begin), str(end)]
                    save(directory/"argv.json", command)
                    with (directory/"shard.csv").open("w") as out,(directory/"stderr.log").open("w") as err:
                        subprocess.run(command, stdout=out, stderr=err, check=True)
                path=directory/"shard.csv"
                read_values(path,begin,end)
                check_inputs()
                path.replace(data)
                publish(receipt, dict(fields,csv_sha256=digest(data)))
            return data

        with ThreadPoolExecutor(args.workers) as pool:
            paths = list(pool.map(run_one,jobs))
        check_inputs()
        engine = np.concatenate([read_values(path,*job) for path,job in zip(paths,jobs)])
        # Hash the same keyed physical rows in every layout, ignoring the
        # placement of file headers and the job/rank boundaries.
        sha=hashlib.sha256()
        for path in paths:
            for line in path.read_bytes().splitlines(keepends=True)[1:]:
                sha.update(line)
        summary = dict(case="FWE30", layout=layout, replicas=count, data_sha256=sha.hexdigest(),
                       manifest_sha256=binding, mean_kinetic_J=float(engine[:,2].mean()))
        if args.bounded:
            summary.update(status="PASS", scope="bounded coverage")
        elif not all((reference/f"p1-{begin}.json").exists() for begin in reference_manifest["begin"]):
            summary.update(status="SKIP", scope="engine complete, reference collecting")
        else:
            oracle, receipts = reference_values(reference, reference_manifest, ref_sha)
            limits=read(pilot/"pilot-summary.json")["p1"]["checks"]
            checks={}
            for i,key in enumerate(COLUMNS[:2]):
                e,r=engine[:,i],oracle[:,i]
                delta=float(e.mean()-r.mean())
                se=math.sqrt(e.var(ddof=1)/len(e)+r.var(ddof=1)/len(r))
                limit=limits[key]["signed_effect"]["sizing_limit"]
                checks[key]=dict(engine=float(e.mean()), reference=float(r.mean()), difference=delta,
                                 combined_se=se, lower_effect_limit=limit, agreement=abs(delta)<=6*se,
                                 powered=0 < se <= limit/10)
            status="PASS"
            if not all(row["powered"] for row in checks.values()):
                status="ERROR"
            elif not all(row["agreement"] for row in checks.values()):
                status="FAIL"
            summary.update(status=status, checks=checks, reference_shards=receipts,
                           reference_manifest_sha256=ref_sha, reference_replicas=len(oracle),
                           scope="fixed K=2 finite-process law")
        path=output/"result.json"
        if path.exists():
            old=read(path)
            require(old==summary or (old["status"]=="SKIP" and
                    old["data_sha256"]==summary["data_sha256"]), "attempt has a different final score")
        publish(path,summary)
    print(summary["status"], output, flush=True)
    return {"PASS":0, "SKIP":0, "FAIL":1, "ERROR":2}[summary["status"]]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--build-record", required=True, type=Path)
    parser.add_argument("--pilot", required=True, type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--predecessor", type=Path, action="append", default=[])
    parser.add_argument("--layout", choices=LAYOUTS, required=True)
    parser.add_argument("--workers", type=int, default=4, choices=range(1,17))
    parser.add_argument("--shards", type=int, default=16, choices=(1,2,8,16))
    parser.add_argument("--bounded", action="store_true")
    return run_case(parser.parse_args())


if __name__=="__main__":
    raise SystemExit(main())
