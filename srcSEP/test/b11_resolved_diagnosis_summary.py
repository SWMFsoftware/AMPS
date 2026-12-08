"""Reduce the resolved development pilot against the two matched-mesh solvers."""

import argparse
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.stats import t

from run_b11_resolved_diagnosis import ARMS, CASES, CONFIG, file_digest, save


CUTS = (800, 1600, 2400)


def reduce_window(manifest, result, matched):
    expected = {tuple(case) for case in manifest["cases"]}
    if len(expected) != len(manifest["cases"]) or manifest["config"] != CONFIG:
        raise ValueError("unexpected diagnostic manifest")
    trials = {(row["sign"], row["seed"], row["arm"]): row for row in result["results"]}
    unlaunched = {tuple(case) for case in result["unlaunched"]}
    if len(trials) != len(result["results"]) or trials.keys() & unlaunched or trials.keys() | unlaunched != expected:
        raise ValueError("diagnostic trial membership differs from the manifest")
    statuses = ("PASS", "FAIL", "ERROR", "REFUSED")
    if any(row["status"] not in statuses for row in trials.values()):
        raise ValueError("unrecognized diagnostic status")

    # Reference differences are retained separately from Student intervals
    # over independent full-window keys. Both native work paths use joules.
    reference = {}
    for sign in CASES:
        for arm in ARMS:
            key = f"{sign}-{arm}"
            points = [matched[key][str(cut)] for cut in CUTS]
            if any(abs(point["nodal_J"]-point["BDF_J"])>1e-8 for point in points):
                raise ArithmeticError("matched-mesh solvers exceed their 1e-8 J allowance")
            reference[key] = [point["BDF_J"] for point in points]
    audited = {}
    for key, row in trials.items():
        if row["status"] != "PASS":
            continue
        history = row["history"]
        if [step["cut"] for step in history] != list(range(1,CONFIG["host_steps"]+1)):
            raise ValueError("diagnostic trial has incomplete host-cut coverage")
        work = np.array([[step["work_j"],step["conditional_work_j"]] for step in history])
        if not np.isfinite(work).all():
            raise ValueError("nonfinite diagnostic work")
        cumulative = np.cumsum(work,axis=0)[np.asarray(CUTS)//CONFIG["host_step_s"]-1]
        sign, _, arm = key
        audited[key] = np.column_stack((cumulative-np.array(reference[f"{sign}-{arm}"])[:,None],
                                        cumulative[:,0]-cumulative[:,1]))

    metrics = {}
    names = ("raw_minus_matched", "conditioned_minus_matched", "innovation")
    keys = sorted({case[1] for case in expected})
    for index, quantity in enumerate(names):
        for sign in CASES:
            for arm in ARMS:
                metrics[f"{sign}-{arm}:{quantity}"] = {
                    key:audited[(sign,key,arm)][:,index] for key in keys if (sign,key,arm) in audited}
            metrics[f"{sign}-paired:{quantity}"] = {
                key:(audited[(sign,key,"live")]-audited[(sign,key,"frozen")])[:,index]
                for key in keys if all((sign,key,arm) in audited for arm in ARMS)}
        for arm in ARMS:
            for symmetry, factor in (("odd",-1), ("even",1)):
                metrics[f"{arm}-{symmetry}:{quantity}"] = {
                    key:(audited[("growth",key,arm)]+factor*audited[("damping",key,arm)])[:,index]/2
                    for key in keys if all((sign,key,arm) in audited for sign in CASES)}

    # Project a Bonferroni 95% family to support diagnosis of correlated
    # objectives. A censored sample is explicitly descriptive only.
    family = len(metrics)*len(CUTS)
    intervals = {}
    for name, by_key in metrics.items():
        report = {"keys":list(by_key),"mean_j":None,"sd_j":None,"marginal_width_j":None,
                  "simultaneous_width_j":None}
        if by_key:
            data = np.asarray(list(by_key.values()))
            report["mean_j"] = data.mean(axis=0).tolist()
            if len(data)>1:
                sd = data.std(axis=0,ddof=1)
                report.update(sd_j=sd.tolist(),
                              marginal_width_j=(sd*t.ppf(.975,len(data)-1)/math.sqrt(len(data))).tolist(),
                              simultaneous_width_j=(sd*t.ppf(1-.05/(2*family),len(data)-1)/math.sqrt(len(data))).tolist())
        intervals[name] = report
    counts = {status:sum(row["status"]==status for row in trials.values()) for status in statuses}
    counts["unlaunched"] = len(unlaunched)
    return dict(scope="resolved development diagnosis",cuts_s=CUTS,declared_coordinates=family,
                confidence="95% two-sided Student, Bonferroni family",diagnostic_only=True,
                incomplete_or_censored=len(audited)!=len(expected),statuses=counts,
                reference_work_j=reference, intervals=intervals)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot",type=Path,required=True)
    parser.add_argument("--matched-reference",type=Path,required=True)
    parser.add_argument("--wait-seconds",type=int,default=0)
    args = parser.parse_args()
    manifest = args.pilot/"manifest.json"
    results = args.pilot/"results.json"
    deadline = time.monotonic()+args.wait_seconds
    while not results.exists() and time.monotonic()<deadline:
        time.sleep(min(20,max(0,deadline-time.monotonic())))
    result = json.loads(results.read_text())
    if result["manifest_sha256"]!=file_digest(manifest):
        raise ValueError("diagnostic manifest hash mismatch")
    summary = reduce_window(json.loads(manifest.read_text()),result,
                            json.loads(args.matched_reference.read_text()))
    summary["sha256"] = {path.name:file_digest(path) for path in
                         (manifest,results,args.matched_reference,Path(__file__))}
    save(args.pilot/"diagnosis.json",summary)


if __name__=="__main__":
    main()
