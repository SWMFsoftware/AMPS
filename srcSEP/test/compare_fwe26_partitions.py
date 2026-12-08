"""Compare exact FWE26 replica bytes across one, two and eight source shards.

This is a deterministic bounded coverage test. No observational or statistical
decision is made on these ten off-family replicas.
"""
import argparse
import hashlib
import json
from pathlib import Path

from run_fwe26_engine import HEADER, DIAGNOSTIC, PROBE_SEED, check_rows, digest, save

def compare(base, names=("strict","sanitized")):
    outputs = {}
    manifest_hashes = {}
    for layout in names:
        for count in (1,2,8):
            directory=base/layout/f"s{count}"
            spec=json.loads((directory/"attempt.json").read_text())
            report=json.loads((directory/"coverage.json").read_text())
            stamp=digest(directory/"attempt.json")
            if (spec["mode"]!="bounded" or spec["seed"]!=PROBE_SEED or spec["layout"]!=layout
                    or report["manifest_sha256"]!=stamp or report["status"]!="PASS"
                    or report["scope"]!="partition-coverage" or report["scored"] is not False):
                raise ValueError(f"wrong bounded partition or coverage receipt: {directory}")
            manifest_hashes[f"{layout}/{count}"]=stamp
            for n,total in DIAGNOSTIC.items():
                combined=hashlib.sha256((HEADER+"\n").encode())
                expected=[]
                for i in range(count):
                    begin,end=i*total//count,(i+1)*total//count
                    active=begin!=end
                    name=(f"N{n}-{begin}" if active else f"empty-N{n}-partition-{i}")
                    data=directory/(name+".csv")
                    receipt=json.loads((directory/(name+".json")).read_text())
                    job=dict(n=n,begin=begin,count=end-begin)
                    expected.append(dict(**job,partition=i))
                    if receipt!=dict(job=job,manifest_sha256=stamp,csv_sha256=digest(data)):
                        raise ValueError(f"missing or foreign bounded shard receipt {name}")
                    check_rows(data,begin,end-begin)
                    with data.open("rb") as source:
                        source.readline()
                        combined.update(source.read())
                if [j for j in spec["partition"] if j["n"]==n]!=expected:
                    raise ValueError(f"overlapping or incomplete frozen partition: {directory}")
                merged=directory/f"merged-N{n}.csv"
                check_rows(merged,0,total)
                sha=digest(merged)
                if sha!=combined.hexdigest() or sha!=report["merged"][str(n)]:
                    raise ValueError(f"invalid global-ID merge: {merged}")
                if n in outputs and outputs[n]!=sha:
                    raise ValueError(f"nonidentical raw science across layout/partition: {merged}")
                outputs[n]=sha
    return dict(status="PASS",scope="bounded unscored partition and layout identity",
                replicas=DIAGNOSTIC,seed=PROBE_SEED,merged_sha256=outputs,
                partition_sha256=manifest_hashes)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    save(args.output,compare(args.base))
    print("PASS FWE26 bounded partitions, identical raw replicas across 1/2/8 shards and both source layouts")
