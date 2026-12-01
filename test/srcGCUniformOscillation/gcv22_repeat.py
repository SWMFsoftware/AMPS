#!/usr/bin/env python3
"""Compare GCV-22 exact state records for two repeats at each fixed layout."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import time


LAYOUTS = (("mpi", 1, 1), ("mpi", 4, 1), ("native", 1, 1), ("native", 4, 1),
           ("hybrid", 1, 1), ("hybrid", 4, 1), ("hybrid", 1, 4), ("hybrid", 4, 4))
PRODUCTS = ("gcv05_diag.dat", "gcv05_gcv03.dat", "gcv05_gcv03_v2.dat", "gcv05_solver.dat")
STEPS = 50


def digest(path):
    with path.open("rb") as data:
        return sha256_file(data)


def sha256_file(data):
    fingerprint = sha256()
    for chunk in iter(lambda: data.read(1024*1024), b""):
        fingerprint.update(chunk)
    return fingerprint.hexdigest()


def write_json(path, result):
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(result, indent=2)+"\n")
    pending.replace(path)


def canonical_trace(path, global_records):
    """Sort only each worker-written marker group by its stable snapshot ID.

    Read/write thread scheduling can permute individual diagnostic lines.
    Hash the exact bytes after putting these records in a deterministic
    order. Other records keep their original order, and no value changes
    representation. Require one record per physical key across MPI ranks.
    """
    stages = {}
    totals = Counter()
    all_records = sha256()
    group_type = None
    group = []

    def flush_group():
        for _, line, stage in sorted(group):
            all_records.update(line)
            stages[stage].update(line)
        group.clear()

    complete = False
    with path.open("rb") as file:
        for line in file:
            if line.startswith(b"#"):
                flush_group()
                all_records.update(line)
                if line == f"# GCV10_COMPLETED {STEPS}\n".encode():
                    complete = True
                continue
            kind, *values = line.split(maxsplit=5)
            if len(values) < 3 or any(word in line.lower() for word in (b"nan", b"inf")):
                raise ValueError(f"invalid raw trace record in {path.name}: {line[:80]}")
            if kind == b"M":
                step = 0
                key = tuple(map(int, values[:4]))
            elif kind == b"A":
                step = int(values[0])
                key = tuple(map(int, values[1:3]))
            elif kind in (b"F", b"K", b"N", b"P", b"Q"):
                step = int(values[0])
                key = (int(values[1]),)
            else:
                raise ValueError(f"unknown trace record {kind!r}")
            stage = f"{step:02d}/{kind.decode()}"
            occupied = global_records.setdefault(stage, set())
            if key in occupied:
                raise ValueError(f"duplicate physical trace key {stage} {key}")
            occupied.add(key)
            totals[stage] += 1
            if stage not in stages:
                stages[stage] = sha256()
            if kind in (b"P", b"N"):
                if group_type != stage:
                    flush_group()
                group_type = stage
                group.append((key, line, stage))
            else:
                flush_group()
                all_records.update(line)
                stages[stage].update(line)
    flush_group()
    if not complete:
        raise ValueError(f"missing completion marker in {path.name}")
    return {"ordered_sha256": all_records.hexdigest(), "raw_sha256": digest(path),
            "stages": {stage: h.hexdigest() for stage, h in sorted(stages.items())},
            "counts": totals, "bytes": path.stat().st_size}


def minimum_trace_shape(physical_records, params):
    keys = dict(line.split(maxsplit=1) for line in params.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#"))
    cells = int(keys["cells_per_dim"])**3
    subsites = int(keys["particles_per_cell_dim"])**3
    expected = {f"{n:02d}/F": cells for n in range(STEPS+1)}
    expected["00/M"] = 81*3*cells
    for n in range(STEPS):
        for kind, count in (("K", cells), ("Q", cells), ("A", 3*cells),
                            ("N", 2*cells*subsites), ("P", 2*cells*subsites)):
            expected[f"{n:02d}/{kind}"] = count
    observed = {stage: len(keys) for stage, keys in physical_records.items()}
    mismatches = [(key, observed.get(key), count) for key, count in expected.items() if observed.get(key)!=count]
    if mismatches or set(observed)!=set(expected):
        raise ValueError(f"incomplete physical trace, first mismatches {mismatches[:6]}")
    return observed


def run(output, configuration, units, case, profile, ranks, threads, repeat, timeout):
    stem = f"{units}-{profile}"
    executable = configuration/f"{stem}.amps"
    common = configuration/f"{units}-{case}.params"
    label = f"{units}-{case}-{profile}-np{ranks}-omp{threads}"
    folder = output/label/f"repeat-{repeat}"
    folder.mkdir(parents=True)
    manifest = {"case": case, "units": units, "profile": profile, "ranks": ranks,
                "threads": threads, "repeat": repeat, "paired_layout": label}
    command = ["mpiexec", "-n", str(ranks), str(executable)]
    environment = {"OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE",
                   "OMPI_MCA_hwloc_base_binding_policy": "none"}
    manifest.update({"command": command, "environment": environment})
    try:
        receipt = configuration/f"{stem}.sha256"
        deadline = time.monotonic()+timeout
        while not receipt.is_file():
            if time.monotonic()>deadline:
                raise ValueError(f"build receipt not ready for {stem}")
            time.sleep(3)
        manifest["executable_sha256"] = digest(executable)
        manifest["build_receipt_sha256"] = digest(receipt)
        shutil.copyfile(common, folder/"gcv05.params")
        manifest["parameter_sha256"] = digest(folder/"gcv05.params")
        write_json(folder/"run_manifest.json", manifest)
        runtime = ["/usr/bin/time", "-o", str(folder/"time.txt"), "-f", "%e %U %S %M", *command]
        with (folder/"stdout.log").open("wb") as out, (folder/"stderr.log").open("wb") as err:
            done = subprocess.run(runtime, cwd=folder, stdout=out, stderr=err, timeout=timeout,
                                  env={**os.environ, **environment}, check=False)
        if done.returncode:
            raise ValueError(f"linked runtime exit {done.returncode}")
        expected_completion = f"# GCV05_COMPLETED {STEPS}\n".encode()
        products = {}
        for name in PRODUCTS:
            data = (folder/name).read_bytes()
            if not data.endswith(expected_completion):
                raise ValueError(f"incomplete science output {name}")
            products[name] = sha256(data).hexdigest()
        physical_records = {}
        traces = {str(rank): canonical_trace(folder/f"gcv22-rank-{rank:03d}.trace", physical_records)
                  for rank in range(ranks)}
        counts = minimum_trace_shape(physical_records, common)
        result = {**manifest, "status": "PASS", "products": products, "traces": traces, "counts": counts}
    except (OSError, subprocess.TimeoutExpired, ValueError, IndexError) as exc:
        result = {**manifest, "status": "ERROR", "reason": str(exc)}
    write_json(folder/"result.json", result)
    print(label, repeat, result["status"], result.get("reason", ""), flush=True)
    return result


def compare(one, two):
    if one["status"]!="PASS" or two["status"]!="PASS":
        return {"status": "ERROR", "reasons": [run.get("reason", "") for run in (one, two)]}
    if any(one[key]!=two[key] for key in ("executable_sha256", "parameter_sha256", "environment")):
        return {"status": "ERROR", "reason": "comparison inputs differ"}
    products = [name for name in PRODUCTS if one["products"][name]!=two["products"][name]]
    differences = {}
    for rank, a in one["traces"].items():
        b = two["traces"][rank]
        if a["ordered_sha256"]!=b["ordered_sha256"]:
            stages = set(a["stages"]) | set(b["stages"])
            differences[rank] = [stage for stage in sorted(stages)
                                 if a["stages"].get(stage)!=b["stages"].get(stage)]
    return {"status": "FAIL" if products or differences else "PASS",
            "different_science_files": products, "different_traces_by_rank": differences}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("configuration", type=Path, help="sealed executables, build receipts and parameters")
    parser.add_argument("output", type=Path)
    parser.add_argument("--unit", action="append", choices=("norm", "si"), default=[])
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=720)
    args = parser.parse_args()
    units = args.unit or ["norm"]
    output = args.output.resolve()
    output.mkdir(parents=True)
    configuration = args.configuration.resolve(strict=True)
    jobs = [(u, case, *layout) for layout in LAYOUTS for u in units for case in ("C2", "U")]
    summary = {"test": "GCV-22(a)", "steps": STEPS, "expected_runs": 2*len(jobs), "runs": {}, "pairs": {}}
    records = {}
    for repeat in (1, 2):
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            future = [pool.submit(run, output, configuration, *job, repeat, args.timeout) for job in jobs]
            for completed in as_completed(future):
                record = completed.result()
                label = record["paired_layout"]
                records[label, repeat] = record
                summary["runs"][f"{label}/repeat-{repeat}"] = record["status"]
                if repeat==2:
                    summary["pairs"][label] = compare(records[label, 1], record)
                write_json(output/"summary.json", summary)
    summary["counts"] = dict(Counter(pair["status"] for pair in summary["pairs"].values()))
    summary["status"] = "PASS" if summary["counts"]=={"PASS": len(jobs)} else "INCOMPLETE"
    write_json(output/"summary.json", summary)
    print(summary["status"], summary["counts"], flush=True)
    return 0 if summary["status"]=="PASS" else 1


if __name__=="__main__":
    raise SystemExit(main())
