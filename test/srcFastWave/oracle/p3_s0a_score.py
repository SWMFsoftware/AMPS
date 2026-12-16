#!/usr/bin/env python3
"""Numerical S0a admission and two-seed stability score for P3 revision 4.

Run preflight only on independently certified enriched all-relative OFF and
L/C histories. The evidence schema is a reducer boundary. References to test
certificates and source raw files remain in the campaign packet. Each sample
is represented-number weighted and already in physical units. Candidate
scoring consumes an exact frozen preflight receipt. The Gaussian model is a
resource screen under assumed equal marginal history variances, not a
confidence interval or a test of application-level harm.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


LABELS = (203, 307, 4101, 4103)
SEEDS = {label: label + j*2**40 for j, label in enumerate(LABELS, start=1)}
PAIRED = (4101, 4103)
PUSHES = 200
WINDOW = slice(150, 200)  # Input has push 1 in slot 0.
METRICS = ("box_ion_km_s", "box_electron_km_s", "box_electron_K", "box_ion_K",
           "collar_ion_km_s", "collar_electron_km_s", "collar_electron_K", "collar_ion_K",
           "collar_density_cm3")
SIZES = np.array([15., 15., 15000., 15000., 15., 15., 15000., 15000., .4])
TRIALS = 40000
FORECAST_SEED = 2026121604
SPECIFICITY = .80
CHECKS = ("fields", "work", "sources", "drift", "inventory", "supply", "independent")


class Blocked(RuntimeError):
    """A required numerical control or valid preflight result is absent."""


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_history(path, label, mode, configuration):
    data = json.loads(path.read_text())
    if data["configuration"] != configuration or data["mode"] != mode or data["seed"] != SEEDS[label]:
        raise ValueError(f"history identity mismatch {path}")
    required = CHECKS + (("null_law", "null_active") if mode in ("L", "C") else ())
    if any(data["checks"].get(check) != "PASS" for check in required):
        raise Blocked(f"missing or inadmissible independent check in {path}")
    rows = data["samples"]
    if [r["push"] for r in rows] != list(range(1,PUSHES+1)):
        raise Blocked(f"missing complete 200-push history in {path}")
    y = np.asarray([[r["metrics"][key] for key in METRICS] for r in rows],dtype=float)
    e = np.asarray([[r["absolute_error"][key] for key in METRICS] for r in rows],dtype=float)
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(e)) or np.min(e)<0.:
        raise ValueError(f"nonfinite metric or invalid numerical enclosure in {path}")
    return y,e


def aggregate(history):
    values,errors = history
    values,errors = values[WINDOW],errors[WINDOW]
    scale = np.max(np.abs(values)+errors,axis=0)
    # Bound floating evaluation of both means in addition to the supplied
    # solve, deposit, arithmetic and independent reference error envelope.
    rounding = 4*np.finfo(np.float64).eps*scale
    means = np.array([math.fsum(column)/len(column) for column in values.T])
    abs_bounds = np.array([math.fsum(column)/len(column) for column in errors.T])+rounding
    return means,abs_bounds


def interval_difference(left, right):
    a,error_a = left
    b,error_b = right
    center = a-b
    radius = error_a+error_b+2*np.finfo(np.float64).eps*np.abs(center)
    return center-radius,center+radius


def correlations(reference, peer, trend):
    """A common off-ensemble trend is removed before Pearson estimation.

    Correlations of synchronous time samples proxy correlations of run
    means in the Gaussian sensitivity model. If either series has no
    resolved variation, the model cannot supply a preflight certificate.
    """
    a,b = (sample[WINDOW]-trend for sample in (reference[0],peer[0]))
    a,b = a-a.mean(axis=0),b-b.mean(axis=0)
    na,nb = np.linalg.norm(a,axis=0),np.linalg.norm(b,axis=0)
    if (np.any(na<=np.linalg.norm(reference[1][WINDOW],axis=0)) or
            np.any(nb<=np.linalg.norm(peer[1][WINDOW],axis=0))):
        raise Blocked("undefined paired correlation after removing common trend")
    return np.clip(np.einsum("ti,ti->i",a,b)/(na*nb),-1.,1.)


def lower_clean(sigmas, rho):
    """Gaussian marginal union bound, independent of joint series dependence."""
    tails = (math.erfc(size/(2*sigma*math.sqrt(1-r))) if r<1. else 0.
             for row in rho for seed in row for size,sigma,r in zip(SIZES,sigmas,seed))
    return max(0.,1.-sum(tails))


def forecast(sigmas, rho):
    """Three partner streams share the matched OFF draw.

    Per proposal the four OFF values used to build the simulated range
    include the last two paired values. Harmless candidates share each
    OFF seed with two nulls, with conditionally independent innovations.
    All series and seeds are independent in this model. The separate
    union bound above is valid even without their joint independence,
    conditional on the assumed Gaussian marginals and estimated sigmas.
    """
    rng = np.random.default_rng(FORECAST_SEED)
    off = rng.standard_normal((4,TRIALS,len(METRICS)))
    pair = off[2:]
    ranges = np.ptp(off,axis=0)*sigmas
    deltas = [((r[:,None,:]-1.)*pair+
               np.sqrt(1.-r[:,None,:]**2)*rng.standard_normal(pair.shape))*sigmas
              for r in rho]
    null_good = ~np.any(np.maximum(np.abs(deltas[0]),np.abs(deltas[1]))>SIZES,axis=(0,2))
    split = deltas[2]
    clean = null_good & ~np.any(np.abs(split)>SIZES,axis=(0,2))
    limits = np.maximum(ranges,SIZES)
    rejection = null_good & np.all(split[:,:,0]<-limits[:,0],axis=0) & np.all(split[:,:,2]>limits[:,2],axis=0)
    passed,failed = int(clean.sum()),int(rejection.sum())
    eligible = int(null_good.sum())
    fractions = np.array([passed,failed,TRIALS-passed-failed])/TRIALS
    return dict(lower_clean=lower_clean(sigmas,rho), clean=float(fractions[0]),
                false_rejection=float(fractions[1]), inconclusive=float(fractions[2]),
                trials=TRIALS, seed=FORECAST_SEED, null_clean=eligible,
                false_given_null=failed/eligible if eligible else None,
                monte_carlo_standard_errors=np.sqrt(fractions*(1-fractions)/TRIALS).tolist(),
                counts=[passed,failed,TRIALS-passed-failed])


def freeze_off(manifest_path):
    """Write OFF means, sigmas and ranges before opening any null history."""
    manifest = json.loads(manifest_path.read_text())
    cfg = manifest["configuration"]
    if (cfg.get("field_space") != "enriched-divergence" or
            cfg.get("clock") != "staggered" or cfg.get("step_s") != .1 or
            cfg.get("relocation") != "OFF" or cfg.get("body") is not False):
        raise ValueError("S0a requires a body-free staggered enriched wind with relocation OFF")
    paths = [manifest_path.parent/manifest["off"][str(label)] for label in LABELS]
    if len({p.resolve() for p in paths})!=len(paths):
        raise ValueError("reuse of an unmatched OFF history across seeds")
    off = [read_history(path,label,"OFF",cfg) for path,label in zip(paths,LABELS)]
    off_centres,off_errors = map(np.stack,zip(*map(aggregate,off)))
    sigmas = np.std(off_centres,axis=0,ddof=1)
    off_lo,off_hi = off_centres-off_errors,off_centres+off_errors
    hi_range = np.max(off_hi,axis=0)-np.min(off_lo,axis=0)
    lo_range = np.maximum(0.,np.max(off_lo,axis=0)-np.min(off_hi,axis=0))
    if np.any(sigmas<=np.max(off_errors,axis=0)):
        raise Blocked("unresolved OFF window variance")
    return {
        "status":"PASS", "contract_manifest_sha256":digest(manifest_path),
        "scorer_sha256":digest(__file__),
        "configuration":cfg, "metrics":METRICS, "sizes":SIZES.tolist(),
        "wind_labels":LABELS, "actual_seeds":SEEDS, "decision_pushes":[151,200],
        "source_identity":"all-relative",
        "off_history_sha256":{str(p):digest(p) for p in paths},
        "off_means":off_centres.tolist(), "off_range_bounds":[lo_range.tolist(),hi_range.tolist()],
        "off_sample_sd":sigmas.tolist(),
    },off


def preflight(manifest_path, freeze_path):
    frozen=json.loads(freeze_path.read_text())
    if frozen.get("status")!="PASS":
        raise Blocked("missing qualified all-relative freeze")
    controls,off=freeze_off(manifest_path)
    if json.loads(json.dumps(controls))!=frozen:
        raise ValueError("OFF history, controls manifest or scoring code changed after freeze")
    controls["off_freeze_sha256"]=digest(freeze_path)
    manifest = json.loads(manifest_path.read_text())
    cfg = controls["configuration"]
    sigmas = np.asarray(controls["off_sample_sd"])
    null_paths=[[manifest_path.parent/manifest["nulls"][str(label)][mode] for label in PAIRED]
                for mode in ("L","C")]
    control_paths=[*map(Path,controls["off_history_sha256"]),*sum(null_paths,[])]
    if len({p.resolve() for p in control_paths})!=len(control_paths):
        raise ValueError("reuse of an unmatched history across labels or modes")
    controls["null_history_sha256"]={str(p):digest(p) for p in sum(null_paths,[])}
    nulls=[[read_history(path,label,mode,cfg) for path,label in zip(paths,PAIRED)]
           for mode,paths in zip(("L","C"),null_paths)]
    null_gaps=[]
    rhos=[]
    raw_rhos=[]
    reason=None
    for modes in nulls:
        gaps=[]
        rows=[]
        raw_rows=[]
        for i,(comparison,base) in enumerate(zip(modes,off[2:]),start=2):
            lo,hi = interval_difference(aggregate(comparison),aggregate(base))
            gaps.append([lo.tolist(),hi.tolist()])
            if np.any(np.maximum(abs(lo),abs(hi))>SIZES):
                reason="null exceeds engineering size or is unresolved"
            trend = np.mean([hist[0][WINDOW] for j,hist in enumerate(off) if j!=i],axis=0)
            rows.append(correlations(base,comparison,trend))
            raw_rows.append(correlations(base,comparison,np.zeros_like(trend)))
        null_gaps.append(gaps)
        rhos.append(rows)
        raw_rhos.append(raw_rows)
    conservative = np.min(rhos,axis=0)
    stress = np.minimum(0.,conservative)
    scenarios = [forecast(sigmas,np.asarray([*rhos,candidate])) for candidate in (conservative,stress)]
    controls.update(null_gap_bounds=null_gaps, null_time_correlation=np.asarray(rhos).tolist(),
                    null_raw_time_correlation=np.asarray(raw_rhos).tolist(),
                    scenarios=scenarios, candidate_rhos=[conservative.tolist(),stress.tolist()],
                    negative_unit_correlation_sensitivity=lower_clean(
                        sigmas,np.asarray([*rhos,-np.ones_like(stress)])))
    if any(min(s["lower_clean"],s["clean"])<SPECIFICITY for s in scenarios):
        reason = reason or "forecast specificity below 0.80"
    controls["status"] = "SKIPPED" if reason else "PASS"
    controls["authorize_split"] = reason is None
    controls["reason"] = reason
    return controls


def source_decision(lo,hi,range_hi):
    """S0a signs are fixed before seeing a candidate. Broad changes are kept."""
    limits = np.maximum(SIZES,range_hi)
    if np.all(np.maximum(abs(lo),abs(hi))<=SIZES):
        return "PASS"
    if np.all(hi[:,0]<-limits[0]) and np.all(lo[:,2]>limits[2]):
        return "FAIL"
    return "SKIPPED"


def score(manifest_path, freeze_path, receipt_path, candidate_path):
    saved = json.loads(receipt_path.read_text())
    if not saved.get("authorize_split") or saved["status"]!="PASS":
        raise Blocked("split source was not authorized by its two-null forecast")
    # JSON normalization preserves dictionary keys of audited integer labels.
    if saved != json.loads(json.dumps(preflight(manifest_path,freeze_path))):
        raise ValueError("controls, effective settings or preflight receipt changed")
    controls = json.loads(manifest_path.read_text())
    candidate = json.loads(candidate_path.read_text())
    cfg = saved["configuration"]
    all_ranges = saved["off_range_bounds"]
    lo,hi,raw = [],[],[]
    for label in PAIRED:
        path = candidate_path.parent/candidate[str(label)]
        split = read_history(path,label,"split",cfg)
        control_path = manifest_path.parent/controls["off"][str(label)]
        control = read_history(control_path,label,"OFF",cfg)
        lower,upper = interval_difference(aggregate(split),aggregate(control))
        lo.append(lower)
        hi.append(upper)
        raw.append(digest(path))
    status = source_decision(np.asarray(lo),np.asarray(hi),np.asarray(all_ranges[1]))
    return {"status":status,"configuration":cfg,"metrics":METRICS,"decision_pushes":[151,200],
            "paired_labels":PAIRED,"difference_bounds":[np.asarray(lo).tolist(),np.asarray(hi).tolist()],
            "preflight_sha256":digest(receipt_path),"split_history_sha256":raw}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("freeze","preflight","score"))
    parser.add_argument("controls",type=Path)
    parser.add_argument("--off-freeze",type=Path)
    parser.add_argument("--receipt",type=Path)
    parser.add_argument("--candidate",type=Path)
    args = parser.parse_args()
    if args.stage!="freeze" and args.off_freeze is None:
        parser.error("preflight and score require the frozen OFF receipt (--off-freeze)")
    if args.stage=="score" and (args.receipt is None or args.candidate is None):
        parser.error("score requires --receipt and --candidate")
    try:
        if args.stage=="freeze":
            result = freeze_off(args.controls)[0]
        elif args.stage=="preflight":
            result = preflight(args.controls,args.off_freeze)
        else:
            result = score(args.controls,args.off_freeze,args.receipt,args.candidate)
    except (Blocked,FileNotFoundError) as exc:
        result = {"status":"SKIPPED","authorize_split":False,"reason":str(exc)}
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
