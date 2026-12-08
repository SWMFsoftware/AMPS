"""Launch sealed FWE26 source shards and check their exact global-ID coverage.

Bounded mode uses disjoint unscored seed/partition diagnostics only. The
scientific gate requires all R, the released 16R same-law reference, and
its independently verified F2-to-continuum qualification. Rerunning a
partial shard after interruption uses the exact same ID range and inputs.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
TEST = ROOT / "srcSEP/test"
COUNTS = {64: 14043, 256: 3928}
DIAGNOSTIC = {64: 8, 256: 2}
PROBE_SEED = 0x4632365052464c54
REVIEW_DIR = ROOT / "srcSEP/validation/physics/a5_reference"
REFERENCE_SHA = "7abbef9bb65d8a4150c551c31f80ff8fbde026a69110be20c101bbfb3741a513"
REVIEW_SHA = "4ef6ffb4883ad6ed214164d7a321992b6e326275cf5d7134d91fd2f3c01b7364"
HEADER = ("id,plus_T,minus_T,dvar_T,plus_2T,minus_2T,dvar_2T,delta_mean_E_T,"
          "delta_mean_E_2T,events,plus_events,depletions,redraws")
EXPLICIT = (
    "srcSEP/test/fwe26_engine.cpp", "srcSEP/test/fwe26_engine.h",
    "srcSEP/test/fwe26_shard_main.cpp", "srcSEP/test/fwe26_cases.mk",
    "srcSEP/test/fwe29_cases.mk", "srcSEP/test/fwe29_p1_fixture.h",
    "srcSEP/test/fwe29_p1_freeze.py", "srcSEP/test/run_fwe26_engine.py",
    "srcSEP/util/sep_finite_wave_a5_fwe24_fixture.h",
    "srcSEP/util/sep_finite_wave_a5_simulator.cpp",
    "srcSEP/util/sep_finite_wave_a5_simulator.h",
    "srcSEP/util/sep_focused_transport_core.cpp",
    "srcSEP/util/sep_material_tube_kinematics.cpp",
    "srcSEP/util/sep_polarized_wkb_transport.cpp",
    "srcSEP/test/sep_a5_material_map.cpp",
    "srcSEP/test/run_fwe26_reference_ensemble.py",
    "srcSEP/test/run_a5_f2_reference_qualification.py",
)
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def save(path, obj):
    partial = path.with_suffix(".partial.json")
    partial.write_text(json.dumps(obj, indent=2, sort_keys=True)+"\n")
    partial.replace(path)

def inputs(binary, scored):
    # Include every project dependency used in the build, from the compiler's
    # actual -MMD output, plus external-to-this-kernel physics contracts.
    paths = {ROOT / name for name in EXPLICIT}
    for name in ("fwe26_engine","fwe26_shard_main","sep_finite_wave_a4_engine",
                 "sep_finite_wave_a5_reference","sep_finite_wave_a5_reference_checks",
                 "sep_finite_wave_jump","sep_finite_wave_harness","sep_resonant_collision",
                 "sep_transport_common"):
        dep = (binary.parent / (name+".d")).read_text().replace("\\\n"," ")
        for token in dep.splitlines()[0].split(":",1)[1].split():
            paths.add((ROOT / token).resolve())
    limits=ROOT/"srcSEP/validation/physics/a5_reference/FWE24.limits"
    paths.add(limits)
    for line in limits.read_text().splitlines():
        if line.startswith("sha256 "):
            _,path,expected=line.split()
            parent=ROOT/"srcSEP"/path
            if digest(parent)!=expected:
                raise ValueError("stale frozen FWE24 parent "+path)
            paths.add(parent)
    if scored:
        paths.update((TEST/"score_fwe26_ensemble.py",TEST/"fwe26_reference_review.py",
                      REVIEW_DIR/"fwe26-reference.json",REVIEW_DIR/"fwe26-reference-review.json"))
    return {str(path.relative_to(ROOT)): digest(path) for path in sorted(paths)}

def build_record(binary,layout):
    path=binary.with_suffix(".build.json")
    record=json.loads(path.read_text())
    if (record["layout"]!=layout or record["binary_sha256"]!=digest(binary)
            or any(digest(ROOT/k)!=v for k,v in record["source_sha256"].items())):
        raise ValueError("stale or wrong-layout FWE26 executable")
    return path

def check_rows(path, begin, count):
    with path.open(newline="") as file:
        if file.readline().rstrip("\r\n") != HEADER:
            raise ValueError(f"wrong FWE26 CSV header in {path}")
        rows = 0
        for values in csv.reader(file):
            if (len(values)!=13 or int(values[0])!=begin+rows
                    or not all(math.isfinite(float(v)) for v in values[1:9])
                    or any(int(v)<0 for v in values[9:]) or int(values[10])>int(values[9])):
                raise ValueError(f"invalid FWE26 row {rows} in {path}")
            rows += 1
        if rows != count:
            raise ValueError(f"missing or duplicate replica in {path}")

def verify_predecessor(directory, hashes):
    from compare_fwe24_layouts import EXPECTED
    paths={p.name:p for p in directory.glob("FWE24-*.csv")}
    if (set(paths)!=EXPECTED or set(hashes)!=EXPECTED
            or any(digest(p)!=hashes[name] for name,p in paths.items())):
        raise ValueError("missing or stale same-binary FWE24 science table")

def predecessor(args):
    directory=args.output.resolve()
    directory.mkdir(parents=True,exist_ok=False)
    binary=args.binary.resolve()
    build_record(binary,args.layout)
    binary_hash=digest(binary)
    env=dict(os.environ)
    env.setdefault("ASAN_OPTIONS","detect_leaks=0")
    with (directory/"fwe24.log").open("w") as log:
        subprocess.run([str(binary),"--fwe24",str(ROOT/"srcSEP"),str(directory)],
                       stdout=log,stderr=log,check=True,env=env)
    tables={p.name:digest(p) for p in directory.glob("FWE24-*.csv")}
    verify_predecessor(directory,tables)
    if digest(binary)!=binary_hash:
        raise ValueError("executable changed during FWE24 predecessor")
    save(directory/"result.json",dict(case="FWE24",status="PASS",layout=args.layout,
                                     binary_sha256=binary_hash, csv_sha256=tables))

def run(args):
    scored = args.mode=="qualification"
    seed = 20261129 if scored else PROBE_SEED
    sizes = COUNTS if scored else DIAGNOSTIC
    binary = args.binary.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    lock = (out/"campaign.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
    if scored and not (args.reference and args.sha256 and args.qualification and args.predecessor):
        raise ValueError("qualification requires frozen reference, its reviewed SHA, continuum qualification and same-build FWE24 receipt")
    if scored:
        # A user-supplied digest authenticates bytes, but cannot authorize
        # replacement reference statistics after inspecting an engine path.
        review=REVIEW_DIR/"fwe26-reference-review.json"
        if (args.sha256!=REFERENCE_SHA or digest(args.reference)!=REFERENCE_SHA
                or digest(REVIEW_DIR/"fwe26-reference.json")!=REFERENCE_SHA
                or digest(review)!=REVIEW_SHA):
            raise ValueError("unreviewed FWE26 reference or technical review")
        decision=json.loads(review.read_text())
        if (decision["status"]!="PASS" or decision["reference_sha256"]!=REFERENCE_SHA
                or decision["script_sha256"]!=digest(TEST/"fwe26_reference_review.py")):
            raise ValueError("stale FWE26 technical review")
        predecessor=json.loads(args.predecessor.read_text())
        # Require eleven scientific tables from the very executable about to
        # draw this ensemble. An older source-tree PASS alone cannot qualify it.
        if (predecessor.get("case")!="FWE24" or predecessor.get("status")!="PASS"
                or args.layout!=predecessor.get("layout")
                or digest(binary)!=predecessor.get("binary_sha256")):
            raise ValueError("source FWE24 predecessor absent, stale or from a different executable")
        verify_predecessor(args.predecessor.parent, predecessor["csv_sha256"])
        check_ref=[sys.executable,"-B",str(TEST/"score_fwe26_ensemble.py"),"verify",
                   "--reference",str(args.reference),"--sha256",args.sha256,
                   "--qualification",str(args.qualification)]
        subprocess.run(check_ref,check=True)
    if not (1<=args.shards<=256 and 1<=args.workers<=16):
        raise ValueError("invalid execution partition")
    partitions=[dict(n=n,begin=i*total//args.shards,count=(i+1)*total//args.shards-i*total//args.shards,
                     partition=i) for n,total in sizes.items() for i in range(args.shards)]
    jobs=[{k:part[k] for k in ("n","begin","count")} for part in partitions if part["count"]]
    spec=dict(schema=1,test="FWE26",mode=args.mode,layout=args.layout,seed=seed,
              binary_sha256=digest(binary),reference_sha256=args.sha256 if scored else None,
              input_sha256=inputs(binary,scored),sizes=sizes,jobs=jobs,attempt=1,
              partition=partitions,build_options=json.loads(build_record(binary,args.layout).read_text()))
    if scored:
        spec["fwe24_sha256"]=digest(args.predecessor)
    manifest=out/"attempt.json"
    if manifest.exists():
        if json.loads(manifest.read_text())!=json.loads(json.dumps(spec)):
            raise ValueError("existing FWE26 attempt has different inputs, executable or partition")
    else:
        save(manifest,spec)
    manifest_hash=digest(manifest)
    if args.seal_only:
        print(f"Sealed {args.mode} manifest {manifest_hash}, {len(jobs)} nonempty shards; no replicas drawn",flush=True)
        return
    def execute(part):
        n,begin,count=(part[k] for k in ("n","begin","count"))
        job=dict(n=n,begin=begin,count=count)
        # Several empty partitions can have the same begin. Preserve each
        # header separately; only nonempty partitions contribute replica IDs.
        name=(f"N{n}-{begin}" if count else f"empty-N{n}-partition-{part['partition']}")
        data=out/(name+".csv")
        receipt=out/(name+".json")
        if (digest(manifest)!=manifest_hash or digest(binary)!=spec["binary_sha256"]
                or any(digest(ROOT/k)!=v for k,v in spec["input_sha256"].items())):
            raise ValueError(f"qualification inputs changed before {name}")
        if scored:
            if digest(args.predecessor)!=spec["fwe24_sha256"]:
                raise ValueError("stale predecessor")
            subprocess.run(check_ref,check=True,stdout=subprocess.DEVNULL)
        if receipt.exists():
            if json.loads(receipt.read_text())!=dict(job=job,csv_sha256=digest(data),manifest_sha256=manifest_hash):
                raise ValueError(f"stale or foreign completed shard {name}")
        else:
            partial=out/(name+".partial.csv")
            command=[str(binary),str(n),str(seed),str(begin),str(begin+count)]
            with partial.open("w") as stream,(out/(name+".log")).open("a") as log:
                env=dict(os.environ)
                env.setdefault("ASAN_OPTIONS","detect_leaks=0")
                subprocess.run(command,stdout=stream,stderr=log,check=True,env=env)
            check_rows(partial,begin,count)
            partial.replace(data)
            save(receipt,dict(job=job,csv_sha256=digest(data),manifest_sha256=manifest_hash))
        check_rows(data,begin,count)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(execute,partitions))
    merged={}
    for n,total in sizes.items():
        dest=out/f"merged-N{n}.csv"
        tmp=dest.with_suffix(".partial.csv")
        position=0
        with tmp.open("wb") as stream:
            stream.write((HEADER+"\n").encode())
            for job in jobs:
                if job["n"]!=n: continue
                if job["begin"]!=position: raise ValueError("duplicate or gap")
                with (out/f"N{n}-{position}.csv").open("rb") as part:
                    part.readline()
                    stream.write(part.read())
                position+=job["count"]
        check_rows(tmp,0,total)
        tmp.replace(dest)
        merged[n]=digest(dest)
    save(out/"coverage.json",dict(status="PASS",scope="partition-coverage",scored=False,
                                 manifest_sha256=manifest_hash,merged=merged))
    if scored:
        subprocess.run([sys.executable,"-B",str(TEST/"score_fwe26_ensemble.py"),"score",
                        "--engine",str(out),"--reference",str(args.reference),"--sha256",args.sha256,
                        "--qualification",str(args.qualification),"--output",str(out/"score.json")],check=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["bounded","qualification","predecessor"])
    p.add_argument("output",type=Path)
    p.add_argument("--binary",required=True,type=Path)
    p.add_argument("--layout",required=True,choices=["strict","sanitized"])
    p.add_argument("--shards",default=16,type=int)
    p.add_argument("--workers",default=8,type=int)
    p.add_argument("--seal-only",action="store_true",help="verify and write the sealed partition without drawing")
    p.add_argument("--reference",type=Path)
    p.add_argument("--sha256")
    p.add_argument("--qualification",type=Path)
    p.add_argument("--predecessor",type=Path)
    options=p.parse_args()
    if options.mode=="predecessor": predecessor(options)
    else: run(options)
