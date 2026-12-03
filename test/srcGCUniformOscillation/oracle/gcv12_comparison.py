#!/usr/bin/env python3
"""Evaluate the proposed GCV-12 common-target comparator before freeze."""

import argparse
from decimal import Decimal
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

from slab_profiles import read_profile, reference


def profile_values(value, size):
    """Accept a common bound or a bound at each declared physical sample."""
    values = np.asarray(value,dtype=float)
    if values.ndim == 0:
        values = np.full(size,values.item())
    if values.shape != (size,) or not np.all(np.isfinite(values)):
        raise ValueError("invalid support profile shape or non-finite entry")
    return values


def envelope(gc, fo, continuous, normalizer, support, calibration):
    # Everything supplied as support is already normalized. O-6 covers
    # the FO numerical bias plus simultaneous seed uncertainty. The
    # physical GC model allowance and GC numerical bias are separate.
    size = len(gc)
    norm = Fraction(float(normalizer))
    exact_fo = [[Fraction(float(value)) for value in node] for node in fo.T]
    means = [sum(samples)/len(samples) for samples in exact_fo]
    exact_differences = [abs(Fraction(float(value))-mean)/norm for value,mean in zip(gc,means)]
    differences = np.array([float(value) for value in exact_differences])
    fo_mean = np.array([float(mean) for mean in means])
    fo_bias = profile_values(support["fo_bias"],size)
    gc_bias = profile_values(support["gc_bias"],size)
    model = profile_values(support.get("model_allowance",0),size)
    if np.any(fo_bias < 0) or np.any(gc_bias < 0) or np.any(model < 0):
        raise ValueError("expected nonnegative deterministic bounds")

    if "student_t_critical" in calibration:
        # The normalized standard error squared is a rational quantity.
        # Exact accumulation makes a constant ensemble give zero exactly.
        variances = [sum((sample-mean)**2 for sample in samples)
                     / (len(samples)*(len(samples)-1)*norm**2)
                     for samples,mean in zip(exact_fo,means)]
        seed_bound = calibration["student_t_critical"] * np.sqrt([float(x) for x in variances])
    else:
        # Certified per-seed bounds are on the normalized profile,
        # including its signed analytic reference level.
        low = profile_values(support["seed_lower"],size)
        high = profile_values(support["seed_upper"],size)
        if np.any(high < low) or np.any(fo/normalizer < low) or np.any(fo/normalizer > high):
            raise ValueError("realized FO profile violates its supplied bounded-seed law")
        seed_bound = (high-low)*calibration["hoeffding_range_factor"]
    limit = fo_bias+gc_bias+model+seed_bound
    ratio = np.divide(differences,limit,out=np.zeros(size),where=limit > 0)
    exact_limits = [sum(Fraction(float(value)) for value in values)
                    for values in zip(fo_bias,gc_bias,model,seed_bound)]
    exact_fo_support = max(Fraction(float(bias))+Fraction(float(seed))
                           for bias,seed in zip(fo_bias,seed_bound))
    zero_miss = any(limit == 0 and difference != 0
                    for limit,difference in zip(exact_limits,exact_differences))
    gc_analytic_error = float(np.max(abs(gc-continuous))/normalizer)
    return {
        "gc_error_against_continuous": gc_analytic_error,
        "within_O1_limit": gc_analytic_error <= 0.02,
        "fo_mean_error_against_continuous": float(np.max(abs(fo_mean-continuous))/normalizer),
        "within_envelope": all(difference <= limit for difference,limit in zip(exact_differences,exact_limits)),
        "maximum_ratio": None if zero_miss else float(np.max(ratio)),
        "zero_envelope_mismatch": zero_miss,
        "maximum_full_orbit_support": float(exact_fo_support),
        "within_O6_ceiling": exact_fo_support <= Fraction(0.002),
        "absolute_difference_over_scale": differences.tolist(),
        "envelope_over_scale": limit.tolist(),
        "simultaneous_seed_term_over_scale": seed_bound.tolist(),
    }


def evaluate_profiles(gc, fo, beta, contract):
    if len(fo) < 8:
        raise ValueError("the preregistered comparator needs at least eight distinct FO seeds")
    gc = np.asarray(gc,dtype=float)
    fo = np.asarray(fo,dtype=float)
    continuous_j, continuous_b = (np.asarray(values) for values in reference(beta))
    size = len(continuous_j)
    if gc.shape != (size,3) or fo.shape[1:] != gc.shape:
        raise ValueError("each slab profile needs the shared corner and centre mesh")
    if not np.all(np.isfinite(gc)) or not np.all(np.isfinite(fo)) or np.ptp(continuous_b) <= 0:
        raise ValueError("expected finite profiles with a resolved continuous magnetic ripple")
    points, alpha = contract["family_points"], float(contract["alpha"])
    if not isinstance(points,int) or points < 2*size or not 0 < alpha < 1:
        raise ValueError("the declared comparison family must cover both profiles")
    if not contract.get("seed_law_evidence"):
        raise ValueError("supply the independent seed-law evidence used by the freeze")
    method = contract["calibration"]
    if method == "student-t":
        from scipy.stats import t
        calibration = {"student_t_critical":float(t.isf(alpha/(2*points),len(fo)-1))}
    elif method == "bounded":
        calibration = {"hoeffding_range_factor":math.sqrt(math.log(2*points/alpha)/(2*len(fo)))}
    else:
        raise ValueError(f"unknown simultaneous seed calibration {method}")
    return {
        "scope": "proposed comparator replay",
        "seeds": len(fo), "family_points": points, "alpha": alpha,
        "calibration": calibration,
        "current": envelope(gc[:,1],fo[:,:,1],continuous_j,np.max(abs(continuous_j)),
                            contract["current"],calibration),
        "magnetic": envelope(gc[:,2],fo[:,:,2],continuous_b,np.ptp(continuous_b),
                             contract["magnetic"],calibration),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gc",type=Path)
    parser.add_argument("--fo",action="append",nargs=2,required=True,metavar=("SEED","RUN"))
    parser.add_argument("--contract",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    gc, setup = read_profile(args.gc)
    size = len(gc)
    initial_field = (args.gc/"slab-eq.input").read_text().split()[2:2+size]
    seen_seeds, seen_runs = set(), {args.gc.resolve()}
    fo = []
    for seed, run in args.fo:
        seed, run = int(seed), Path(run).resolve()
        if seed < 0 or seed in seen_seeds or run in seen_runs:
            raise ValueError("FO seed identifiers and linked runs must be distinct")
        profile, options = read_profile(run)
        field = (run/"slab-eq.input").read_text().split()[2:2+size]
        if options != setup or list(map(Decimal,field)) != list(map(Decimal,initial_field)):
            raise ValueError(f"{run}: slab state or final-tenth physical window differs from GC")
        fo.append(profile)
        seen_seeds.add(seed)
        seen_runs.add(run)
    result = evaluate_profiles(gc,fo,setup[0],json.loads(args.contract.read_text()))
    result["declared_seed_ids"] = sorted(seen_seeds)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
