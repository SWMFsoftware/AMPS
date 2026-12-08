#!/usr/bin/env python3
"""Run FWE26's MPI qualification shards and publish the full-score native verdict.

The input ensemble and its partition are frozen before any engine draws. MPI
partitions one job's realization IDs; the eight fields per realization remain
physical measurements of one independent interacting cell. Read no interim
means or Z scores, including when resuming an interrupted qualification.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from compare_fwe24_layouts import native_layout
from run_fwe26_engine import (COUNTS, DIAGNOSTIC, EXPLICIT, HEADER, PROBE_SEED, REFERENCE_SHA,
                              REVIEW_DIR, REVIEW_SHA, check_rows, digest, save)

ROOT = Path(__file__).resolve().parents[2]
TEST = ROOT / "srcSEP/test"
SCORER = TEST / "score_fwe26_ensemble.py"
EXTRA = ("srcSEP/component_tests.cpp", "srcSEP/makefile",
         "srcSEP/util/sep_finite_wave_a5_f2_validation.cpp", "srcSEP/util/sep_finite_wave_a5_f2_validation.h",
         "srcSEP/util/sep_finite_wave_a4_engine.cpp", "srcSEP/util/sep_finite_wave_a4_engine.h",
         "srcSEP/util/sep_finite_wave_jump.cpp", "srcSEP/util/sep_finite_wave_jump.h",
         "srcSEP/util/sep_finite_wave_harness.cpp", "srcSEP/util/sep_resonant_collision.cpp",
         "src/models/sep_common/sep_transport_common.cpp", "src/models/sep_common/sep_transport_common.h",
         "src/models/sep_common/sep_test_registry.cpp", "src/general/input/amps_input_digest.h",
         "srcSEP/test/run_fwe26_native.py", "srcSEP/test/compare_fwe24_layouts.py")


def require(test, message):
    if not test:
        raise ValueError(message)


def handoff(path, protocol, fields):
    # A small TSV bridge avoids a competing native JSON parser. The immutable
    # job manifest remains authoritative, and both its bytes and the executable
    # are hashed by every native rank prior to the first collision draw.
    require(all(not any(c in str(value) for c in "\r\n\t") for value in fields.values()), "invalid TSV path")
    path.write_text(protocol + "\n" + "".join(f"{k}\t{v}\n" for k, v in fields.items()))


def predecessor(binary, ranks, report, receipt):
    data = native_layout(report, ranks)
    require(all(row[0] == data[0][0] for row in data), "FWE24 rank readbacks differ")
    save(receipt, dict(case="FWE24", status="PASS", layout=f"native-{ranks}",
                       binary_sha256=digest(binary), report=str(report), report_sha256=digest(report),
                       science_sha256=data[0][0]))


def verify_predecessor(receipt, binary_sha, ranks):
    found = json.loads(receipt.read_text())
    require((found["case"], found["status"], found["layout"], found["binary_sha256"])
            == ("FWE24", "PASS", f"native-{ranks}", binary_sha), "FWE24 same-build prerequisite missing")
    report = Path(found["report"])
    require(digest(report) == found["report_sha256"], "FWE24 report changed")
    require(all(hashes == found["science_sha256"] for hashes, _ in native_layout(report, ranks)),
            "FWE24 scientific files changed")


def run_native(binary, ranks, run, request):
    argv = ["mpiexec", "-n", str(ranks), str(binary), "--test", "FWE26",
            "--test-input", str(request), "--test-output-dir", str(run / "artifacts"),
            "--test-json", str(run / "results.json"), "--test-junit", str(run / "results.xml")]
    save(run / "argv.json", argv)
    with (run / "stdout.log").open("w") as log:
        # Each MPI launch is an independent job. Open MPI's default would
        # bind the first rank of *every* job to the very same CPU core.
        # Inherit the scheduler's CPU set and retain one thread per rank.
        env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_hwloc_base_binding_policy="none")
        child = subprocess.run(argv, cwd=run, env=env,
                               stdout=log, stderr=subprocess.STDOUT)
    report = json.loads((run / "results.json").read_text())
    require(len(report["results"]) == 1 and child.returncode == report["exit_code"],
            f"invalid native completion in {run}")
    return report["results"][0]


def compiled_inputs(binary):
    """Identify the actual objects and configured headers in the linked SEP job."""
    stage = binary.parent
    main = stage / "build/main"
    objects = ("component_tests", "util/sep_finite_wave_a5_f2_validation", "test/fwe26_engine",
               "util/sep_finite_wave_a4_engine", "util/sep_finite_wave_harness",
               "util/sep_finite_wave_jump", "util/sep_resonant_collision",
               "util/sep_finite_wave_a5_reference_validation", "util/sep_finite_wave_a5_reference_checks",
               "util/sep_finite_wave_a5_reference", "util/sep_material_tube_kinematics",
               "util/sep_polarized_wkb_transport", "util/sep_focused_transport_core")
    deps = [(main / (obj + ".d"), main) for obj in objects]
    common = stage / "build/models/sep_common"
    deps.extend((common / "build" / (obj+".d"), common) for obj in ("sep_transport_common", "sep_test_registry"))
    configured = {binary.name: digest(binary)}
    source = set()
    for dep, cwd in deps:
        obj = dep.with_suffix(".o")
        configured[str(obj.relative_to(stage))] = digest(obj)
        files = dep.read_text().replace("\\\n", " ").splitlines()[0].split(":",1)[1].split()
        for entry in files:
            path = (cwd / entry).resolve()
            if stage not in path.parents:
                continue  # System and MPI headers are covered by the configured binary.
            rel = path.relative_to(stage)
            if str(rel) in configured:
                continue
            configured[str(rel)] = digest(path)
            if str(rel).startswith("build/main/"):
                original = "srcSEP/" + str(path.relative_to(main))
            elif str(rel).startswith("build/"):
                original = "src/" + str(path.relative_to(stage/"build"))
            else:
                original = str(rel)
            if (ROOT/original).is_file():
                source.add(original)
            if original.startswith(("srcSEP/test/", "srcSEP/util/", "src/models/sep_common/")) and (ROOT/original).exists():
                require(digest(ROOT/original) == configured[str(rel)], "stale linked FWE26 input: "+original)
    return source, configured


def make_spec(a, binary, sizes, seed):
    files = set(EXPLICIT) | set(EXTRA)
    compiled, configured = compiled_inputs(binary)
    files.update(compiled)
    limits = ROOT/"srcSEP/validation/physics/a5_reference/FWE24.limits"
    files.add(str(limits.relative_to(ROOT)))
    for line in limits.read_text().splitlines():
        if line.startswith("sha256 "):
            _, path, expected = line.split()
            parent = ROOT/"srcSEP"/path
            require(digest(parent) == expected, "changed FWE24 parent: "+path)
            files.add(str(parent.relative_to(ROOT)))
    if a.mode == "qualification":
        files.add(str(SCORER.relative_to(ROOT)))
        for name in ("fwe26-reference.json", "fwe26-reference-review.json"):
            files.add(str((REVIEW_DIR/name).relative_to(ROOT)))
        files.add("srcSEP/test/fwe26_reference_review.py")
    hashes = {f: digest(ROOT / f) for f in sorted(files)}
    partitions = [dict(n=n, begin=i*total//a.shards, count=(i+1)*total//a.shards-i*total//a.shards,
                       partition=i) for n, total in sizes.items() for i in range(a.shards)]
    jobs = [{k: p[k] for k in ("n", "begin", "count")} for p in partitions if p["count"]]
    return dict(schema=1, test="FWE26", mode=a.mode, layout=f"native-{a.ranks}", seed=seed,
                binary_sha256=digest(binary), reference_sha256=a.sha256 or "0"*64,
                input_sha256=hashes, sizes={str(k): v for k, v in sizes.items()}, jobs=jobs,
                attempt=1, partition=partitions, fwe24_sha256=digest(a.predecessor),
                build_options={"OMP_NUM_THREADS": 1, "MPI_ranks": a.ranks,
                               "OMPI_MCA_hwloc_base_binding_policy":"none", "compiled_inputs":configured,
                               "configuration_sha256": digest(binary.parent / "Makefile.conf"),
                               "options_sha256": digest(binary.parent / "Makefile.local")})


def collect(run, desc, request, fields, job, ranks, data):
    require(desc["id"] == "FWE26" and desc["status"] == "SKIP" and
            "FWE26_shard=complete" in desc["configuration"], f"native shard refused: {run}: {desc['message']}")
    # Rank zero reports each rank's artifact directory before reduction. Assert
    # disjoint ownership even for a zero-length local range. Each rank's exact
    # rows are concatenated in increasing global ID without altering a byte.
    tmp = data.with_suffix(".partial.csv")
    rank_rows = [x for x in desc["configuration"] if x.startswith("mpi_rank_")]
    require(len(rank_rows) == ranks, "missing native rank receipts")
    base = (run / "artifacts").resolve()
    with tmp.open("wb") as dest:
        dest.write((HEADER+"\n").encode())
        for rank in range(ranks):
            rank_fields = rank_rows[rank].split(";")
            require(rank_fields[0] == f"mpi_rank_{rank}=status=SKIP" and
                    "configuration=FWE26_shard=complete" in rank_fields, "incomplete rank-local FWE26 shard")
            dirs = [x.split("=", 2)[2] for x in rank_fields if x.startswith("configuration=test_artifact_directory=")]
            require(len(dirs) == 1, "rank-local artifact directory missing or duplicated")
            directory = Path(dirs[0]).resolve()
            require(directory == (base if not rank else base / f"rank-{rank}"), "foreign rank-local directory")
            rank_file, rec = directory/"FWE26-shard.csv", directory/"FWE26-shard-receipt.tsv"
            lines = rec.read_text().splitlines()
            require(lines[0] == "FWE26-native-shard-receipt-v1", f"invalid rank receipt: {rec}")
            lo = job["begin"] + job["count"]*rank//ranks
            hi = job["begin"] + job["count"]*(rank+1)//ranks
            wanted = {k: str(fields[k]) for k in ("manifest_sha256","reference_sha256","executable_sha256",
                                                       "attempt","mode","seed","population")}
            wanted.update(request_sha256=digest(request), rank=str(rank), ranks=str(ranks),
                          begin=str(lo), end=str(hi), csv_sha256=digest(rank_file))
            actual = dict(line.split("\t") for line in lines[1:])
            require(actual == wanted and len(actual)==len(lines)-1, f"wrong rank identity or range: {rec}")
            check_rows(rank_file, lo, hi-lo)
            with rank_file.open("rb") as src:
                src.readline()
                for line in src:
                    dest.write(line)
    check_rows(tmp, job["begin"], job["count"])
    tmp.replace(data)


def publish(args, spec, out, bindings, score):
    require(score["manifest_sha256"]==bindings["manifest_sha256"] and
            score["binary_sha256"]==spec["binary_sha256"] and score["reference_sha256"]==args.sha256
            and score["layout"]==spec["layout"] and score["seed"]==spec["seed"], "foreign final score")
    final = Path(tempfile.mkdtemp(prefix="publication.", dir=out))
    decoded = final/"score-rows.tsv"
    metadata = ["FWE26-decoded-v1", score["manifest_sha256"], score["reference_sha256"], score["binary_sha256"],
                score["layout"], str(score["seed"]), score["status"], score["data_sha256"]]
    cols = ("population","time","quantity","engine","reference","engine_se","reference_se","six_se","mde")
    decoded.write_text("\t".join(metadata)+"\n"+"".join(
        "\t".join(str(row[c]) for c in cols)+"\n" for row in score["checks"]))
    request=final/"request.tsv"
    fields={**bindings,"score":out/"score.json","score_sha256":digest(out/"score.json"),
            "decoded":decoded,"decoded_sha256":digest(decoded)}
    handoff(request,"FWE26-score-v1",fields)
    result=run_native(args.binary,args.ranks,final,request)
    require(result["status"]==score["status"] and len(result["metrics"])==32, "linked full-score reconstruction failed")
    save(out/"publication.json",dict(status=result["status"],native_report=str(final/"results.json"),
                                    report_sha256=digest(final/"results.json"),score_sha256=fields["score_sha256"]))
    require(result["status"]=="PASS",f"FWE26 completed with scientific outcome {result['status']}")


def campaign(a):
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    a.binary=a.binary.resolve()
    lock=(out/"campaign.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    scored=a.mode=="qualification"
    require(1<=a.shards<=256 and 1<=a.workers<=16 and a.ranks*a.workers<=16,"invalid MPI partition/worker count")
    if scored:
        require(a.reference and a.sha256 and a.qualification, "missing scientific scoring reference")
        review = REVIEW_DIR/"fwe26-reference-review.json"
        require(a.sha256 == REFERENCE_SHA and digest(a.reference) == REFERENCE_SHA and
                digest(REVIEW_DIR/"fwe26-reference.json") == REFERENCE_SHA and digest(review) == REVIEW_SHA,
                "unreviewed FWE26 reference or technical review")
        decision = json.loads(review.read_text())
        require(decision["status"] == "PASS" and decision["reference_sha256"] == REFERENCE_SHA and
                decision["script_sha256"] == digest(TEST/"fwe26_reference_review.py"), "stale FWE26 technical review")
    else:
        require(not (a.reference or a.sha256 or a.qualification), "bounded replay must use its disjoint control stream")
    sizes=COUNTS if scored else DIAGNOSTIC
    spec=make_spec(a,a.binary,sizes,20261129 if scored else PROBE_SEED)
    verify_predecessor(a.predecessor,spec["binary_sha256"],a.ranks)
    if scored:
        check_ref=[sys.executable,"-B",str(SCORER),"verify","--reference",str(a.reference.resolve()),
                   "--sha256",a.sha256,"--qualification",str(a.qualification.resolve())]
        subprocess.run(check_ref,check=True)
    attempt=out/"attempt.json"
    if attempt.exists():require(json.loads(attempt.read_text())==spec,"existing FWE26 attempt has different inputs or partition")
    else:save(attempt,spec)
    if a.freeze_only:
        print("FWE26 attempt frozen", digest(attempt), attempt)
        return
    bindings=dict(mode=a.mode,seed=spec["seed"],ranks=a.ranks,attempt=1,manifest=attempt,manifest_sha256=digest(attempt),
                  reference=a.reference.resolve() if scored else "-",reference_sha256=spec["reference_sha256"],
                  executable_sha256=spec["binary_sha256"])
    def execute(part):
        job={k:part[k] for k in ("n","begin","count")}
        name=(f"N{job['n']}-{job['begin']}" if job["count"] else f"empty-N{job['n']}-partition-{part['partition']}")
        data,receipt=out/(name+".csv"),out/(name+".json")
        require(digest(attempt)==bindings["manifest_sha256"] and digest(a.binary)==spec["binary_sha256"] and
                digest(a.predecessor)==spec["fwe24_sha256"] and
                all(digest(ROOT/k)==v for k,v in spec["input_sha256"].items()),f"stale FWE26 shard inputs: {name}")
        if receipt.exists():
            require(json.loads(receipt.read_text())==dict(job=job,csv_sha256=digest(data),manifest_sha256=digest(attempt)),
                    "retained native shard differs")
            check_rows(data,job["begin"],job["count"])
            return
        if scored:subprocess.run(check_ref,check=True,stdout=subprocess.DEVNULL)
        run=Path(tempfile.mkdtemp(prefix=name+".",dir=out))
        request=run/"request.tsv"
        fields={**bindings,"population":job["n"],"begin":job["begin"],"end":job["begin"]+job["count"]}
        handoff(request,"FWE26-shard-v1",fields)
        result=run_native(a.binary,a.ranks,run,request)
        collect(run,result,request,fields,job,a.ranks,data)
        save(receipt,dict(job=job,csv_sha256=digest(data),manifest_sha256=digest(attempt)))
    with ThreadPoolExecutor(a.workers) as workers:list(workers.map(execute,spec["partition"]))
    # Complete coverage is mandatory even in the bounded exercise. The latter
    # tests the mechanics of partitioning only and never invokes the physics scorer.
    hashes={}
    for n,total in sizes.items():
        target=out/f"merged-N{n}.csv";tmp=target.with_suffix(".partial.csv");pos=0
        with tmp.open("wb") as stream:
            stream.write((HEADER+"\n").encode())
            for job in spec["jobs"]:
                if n!=job["n"]:continue
                require(job["begin"]==pos,"overlap or missing path")
                with (out/f"N{n}-{pos}.csv").open("rb") as src:
                    src.readline()
                    for line in src:stream.write(line)
                pos+=job["count"]
        require(pos==total,"incomplete native coverage");check_rows(tmp,0,total)
        tmp.replace(target);hashes[n]=digest(target)
    save(out/"coverage.json",dict(status="PASS",scope="partition-coverage",scored=False,
                                 manifest_sha256=digest(attempt),merged=hashes))
    if scored:
        result=subprocess.run([*check_ref[:3],"score",*check_ref[4:],"--engine",str(out),"--output",str(out/"score.json")])
        require((out/"score.json").is_file(),"FWE26 scorer failed before producing its verdict")
        score=json.loads((out/"score.json").read_text())
        require(result.returncode==0 or score["status"] in ("FAIL","ERROR"),"invalid FWE26 scorer exit")
        publish(a,spec,out,bindings,score)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["predecessor","bounded","qualification"])
    p.add_argument("output",type=Path)
    p.add_argument("--binary",type=Path,required=True)
    p.add_argument("--ranks",type=int,required=True,choices=[1,2])
    p.add_argument("--shards",type=int,default=1)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--freeze-only",action="store_true",help="verify and seal the exact attempt without generating a replica")
    p.add_argument("--predecessor",type=Path,required=True,
                   help="actual FWE24 native JSON for predecessor mode; its bound receipt for an ensemble")
    p.add_argument("--reference",type=Path);p.add_argument("--sha256");p.add_argument("--qualification",type=Path)
    args=p.parse_args()
    if args.mode=="predecessor":
        predecessor(args.binary.resolve(),args.ranks,args.predecessor.resolve(),args.output.resolve())
    else:campaign(args)
