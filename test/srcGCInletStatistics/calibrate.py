#!/usr/bin/env python3
"""Independent Poisson ensembles and GCV-18 class A/B/C development planner."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta, binom, poisson

from reference import FEATURES, fixture_from_reference, groups, observables, require, sha256


FAULTS = ("independent_draws", "parallel_weight", "mu_B0", "wrong_frame", "additive", "no_exits", "outside_support")
BATCH_ENSEMBLES = 48


def configuration(f, fault):
    # A finite 10% D32 overrun is a precisely defined power alternative.
    # It stays below the B* pole and has a finite flux. The deterministic
    # window check catches any configured overrun, including smaller ones.
    expanded = fault == "outside_support" and math.isfinite(f.support)
    v_max = max(f.v_max, 1.10*f.support) if expanded else f.v_max
    eps = 1.10*f.Q if expanded else f.Q
    vmax_e, vmax_mu = f.ey/f.B0, f.mu_cap*f.slope/(abs(f.q)*f.B0)
    bound = f.b_x/f.B0*v_max + (vmax_e + vmax_mu)/(1-eps)
    if fault == "parallel_weight":
        bound = v_max
    if fault == "wrong_frame":
        bound += vmax_e + np.linalg.norm(f.bulk)
    return v_max, bound * (1 + 128*np.finfo(float).eps)


def proposals(f, y, rng, fault, v_max):
    B, bx, bz, _, _ = f.field(y)
    v = f.bulk[0]*bx+f.bulk[2]*bz + f.vt*rng.standard_normal(y.size)
    mu = -np.log1p(-rng.random(y.size))*f.tperp/(f.B0 if fault == "mu_B0" else B)
    in_window = (np.abs(v) <= v_max) & (mu <= f.mu_cap)
    # Clip solely for evaluation of elements that are already excluded.
    # Otherwise an unsampled Gaussian tail could evaluate beyond the pole.
    vx, vz, _ = f.characteristic(y, np.clip(v, -v_max, v_max), np.minimum(mu, f.mu_cap), additive=fault == "additive")
    if fault == "wrong_frame":
        # Replace E x B with the reservoir's perpendicular bulk projection.
        # The prescribed magnetic drifts and the sampled parallel velocity
        # remain unchanged. This mutant also reports the substituted drift.
        meridian_bulk = f.bulk[0]*bz-f.bulk[2]*bx
        drift_delta = meridian_bulk-f.ey/B
        vx, vz = vx+bz*drift_delta, vz-bx*drift_delta
    weight = np.abs(v) if fault == "parallel_weight" else vx
    weight = np.where(in_window & (vx > 0), weight, 0.0)
    return v, mu, vx, vz, weight


def reset_independent_mu(f, y, v, rng, bound):
    # Preserve the rate and the v and mu marginals conditional on y.
    # A second independent rejection draw supplies mu for every crossing.
    # The resulting v,mu pair can itself point outward. Such a birth is
    # observed in attempt moments and lost before first deposit.
    pending = np.arange(y.size)
    out = np.empty_like(y)
    rounds = 0
    while pending.size:
        _, mu, _, _, weight = proposals(f, y[pending], rng, "truth", f.v_max)
        require(np.max(weight, initial=0) <= bound, "invalid rejection bound for decorrelation control")
        keep = rng.random(pending.size)*bound < weight
        out[pending[keep]] = mu[keep]
        pending = pending[~keep]
        rounds += 1
        require(rounds < 10000, "independence-control redraw is exhausted")
    vx, vz, _ = f.characteristic(y, v, out)
    return out, vx, vz


def sample_ensembles(f, size, rng, fault="truth"):
    # Thinning a marked Poisson process supplies the correct independence
    # across face elements, time steps and the N_s seeds in each ensemble.
    # This sampler does not use the quadrature rates or production RNG.
    v_max, bound = configuration(f, fault)
    envelope = f.ns*f.n*f.ly*f.lz*f.final_time/f.w*bound
    size_by_ensemble = rng.poisson(envelope, size)
    index = np.repeat(np.arange(size), size_by_ensemble)
    y = f.ly*rng.random(index.size)
    v, mu, vx, vz, weight = proposals(f, y, rng, fault, v_max)
    require(np.max(weight, initial=0) <= bound, "invalid rejection bound")
    keep = rng.random(index.size)*bound < weight
    index, y, v, mu, vx, vz = (a[keep] for a in (index, y, v, mu, vx, vz))
    if fault == "independent_draws":
        mu, vx, vz = reset_independent_mu(f, y, v, rng, bound)
    B, bx, bz, _, _ = f.field(y)
    drift = f.ey/B
    if fault == "wrong_frame":
        drift = f.bulk[0]*bz-f.bulk[2]*bx
    feat = np.stack((np.ones_like(v), v, mu, v*v, v*mu, mu*B, bz*drift, -bx*drift))
    birth = rng.random(index.size)*f.final_time
    z = rng.random(index.size)*f.lz
    if fault == "no_exits":
        vz[:] = 0
    step_end = (np.floor(birth/f.dt)+1)*f.dt

    def inside(at, xlo, xhi):
        age = np.maximum(at-birth, 0)
        xx, zz = age*vx, z+age*vz
        return (birth < at) & (xlo <= xx) & (xx < xhi) & (0 <= zz) & (zz < f.lz)

    accepted = inside(step_end, 0, f.lx)
    require(not np.any(inside(f.final_time, 0, f.lx) & ~accepted), "inlet fixture is not a monotone residence process")
    all_groups = groups(f)
    out = np.zeros((size, len(all_groups), len(FEATURES)))
    for j, group in enumerate(all_groups):
        if group.kind == "attempt":
            eligible = np.ones_like(accepted)
        elif group.kind == "conditional":
            lo, hi = group.values
            eligible = (lo <= v) & (v < hi)
        elif group.kind == "accepted":
            eligible = accepted
        elif group.kind == "immediate":
            eligible = ~accepted
        elif group.kind == "later":
            eligible = accepted & ~inside(f.final_time, 0, f.lx)
        elif group.kind == "slab":
            lo, hi, at = group.values
            eligible = inside(at, lo, hi)
        elif group.kind == "plane":
            x, start, stop = group.values
            travel = x/np.where(vx > 0, vx, 1)
            end = birth+travel
            at_plane = z+travel*vz
            eligible = (vx > 0) & (start <= end) & (end < stop) & (0 <= at_plane) & (at_plane < f.lz)
        else:
            raise ValueError(f"unknown group {group.kind}")
        for k, values in enumerate(feat):
            out[:, j, k] = np.bincount(index[eligible], weights=values[eligible], minlength=size)
    return out


def formulas(f, ref, allocation):
    out = []
    require(ref["development_error_budgets_met"], f"numerical refinement or support budget failed for {f.case}")
    for o, row in zip(observables(f), ref["observables"]):
        require(o.name == row["name"], "reference does not match fixture observables")
        ratio = None
        if o.stat_class == "A":
            ell = math.log(2/allocation)
            b = row["contribution_bound"]/3 * ell
            # On solving the two-sided Bernstein bound for |S - ES|,
            # t = b + sqrt(b^2 + 2 sigma^2 log(2/p)).
            sigma_hi = row["sigma"] * (1 + row["sigma_quadrature_relative_change"])
            ratio = (b + math.hypot(b, sigma_hi*math.sqrt(2*ell)))/row["sigma"]
        out.append((o, row, ratio))
    return out


def trial_scores(values, columns, alpha_per_test):
    max_c = np.zeros(values.shape[0])
    failed_ab = np.zeros(values.shape[0], dtype=bool)
    max_a = np.zeros(values.shape[0])
    min_b = np.ones(values.shape[0])
    for o, row, bernstein in columns:
        actual = o.value(values[:, o.group_index, :])
        if o.stat_class == "B":
            # Discrete two-sided equal-tail test. Numerical quadrature
            # uncertainty is treated as an interval in lambda here.
            # The interval is estimated in development, see README.
            uncertainty = row["quadrature_estimate"]
            low, high = max(0.0, row["mean"]-uncertainty), row["mean"]+uncertainty
            p = np.minimum(1, 2*np.minimum(poisson.cdf(actual, low), poisson.sf(actual-1, high)))
            failed_ab |= p < alpha_per_test
            min_b = np.minimum(min_b, p)
        else:
            z = np.abs(actual-row["mean"])/row["sigma"]
            if o.stat_class == "A":
                bound = bernstein + row["quadrature_estimate_sigma_fraction"]
                failed_ab |= z > bound
                max_a = np.maximum(max_a, z/bound)
            else:
                max_c = np.maximum(max_c, z)
    return max_c, failed_ab, max_a, min_b


def collect(fixtures, columns, n, seed, alpha_per_test, fault="truth"):
    sequence = seed if isinstance(seed, np.random.SeedSequence) else np.random.SeedSequence(seed)
    streams = [np.random.default_rng(s) for s in sequence.spawn(len(fixtures))]
    all_c = np.empty(n)
    all_ab = np.empty(n, dtype=bool)
    all_a = np.empty(n)
    all_b = np.empty(n)
    for start in range(0, n, BATCH_ENSEMBLES):
        chunk = min(BATCH_ENSEMBLES, n-start)
        max_c, failed_ab, max_a, min_b = np.zeros(chunk), np.zeros(chunk, dtype=bool), np.zeros(chunk), np.ones(chunk)
        for f, c, rng in zip(fixtures, columns, streams):
            value = sample_ensembles(f, chunk, rng, fault=fault)
            mc, ab, ma, mb = trial_scores(value, c, alpha_per_test)
            max_c, failed_ab, max_a, min_b = np.maximum(max_c, mc), failed_ab | ab, np.maximum(max_a, ma), np.minimum(min_b, mb)
        dest = slice(start, start+chunk)
        all_c[dest], all_ab[dest], all_a[dest], all_b[dest] = max_c, failed_ab, max_a, min_b
    return all_c, all_ab, all_a, all_b


def upper_limit(k, n, confidence):
    return 1.0 if k == n else float(beta.ppf(confidence, k+1, n-k))


def lower_limit(k, n, confidence):
    return 0.0 if k == 0 else float(beta.ppf(1-confidence, k, n-k+1))


def confirmation_plan(alpha_c, confidence, power):
    require(0 < alpha_c < 1 and 0 < confidence < 1 and 0 < power < 1, "invalid confirmation requirements")
    n = math.ceil(math.log1p(-confidence)/math.log1p(-alpha_c))
    while True:
        # Equivalent to determining, by exact binomial inversion, the
        # largest k whose one-sided CP upper limit is <= alpha_c.
        k = int(binom.ppf(1-confidence, n, alpha_c))
        if upper_limit(k, n, confidence) > alpha_c:
            k -= 1
        chance = float(binom.cdf(k, n, alpha_c/2))
        if chance >= power:
            return {"M_each_set": n, "largest_confirming_rejections": k, "design_confirmation_probability": chance}
        n = math.ceil(1.25*n)


def calibrate(p, reference, formal_size=False, planning_only=False):
    ref = reference["cases"]
    fixtures = [fixture_from_reference(p, c, ref[c]) for c in ("a", "a-prime")]
    counts = {cl: sum(r["class"] == cl for c in ref.values() for r in c["observables"]) for cl in "ABC"}
    allocation = p["familywise_alpha"]/sum(counts.values())
    alpha_c = allocation*counts["C"]
    confidence = p["confirmation_confidence"]
    design = confirmation_plan(alpha_c, confidence, p["confirmation_design_power"])
    columns = [formulas(f, ref[f.case], allocation) for f in fixtures]
    report = {"counts_by_class": counts, "allocation_by_class": {cl: k*allocation for cl, k in counts.items()},
              "allocation_per_A_or_B_test": allocation, "familywise_alpha": p["familywise_alpha"],
              "confidence": confidence, "design": design,
              "class_A_z_B": {f.case: {o.name: z for o, _, z in c if z is not None} for f, c in zip(fixtures, columns)}}
    if planning_only:
        return report
    require(len({p[key] for key in ("calibration_seed", "confirmation_seed", "power_seed")}) == 3, "reused ensemble seed")
    n = design["M_each_set"] if formal_size else p["development_calibration_ensembles"]
    cal, ab_cal, a_cal, b_cal = collect(fixtures, columns, n, p["calibration_seed"], allocation)
    quantile = 1-alpha_c/2
    cutoff = float(np.quantile(cal, quantile, method="higher"))
    confirm, ab_confirm, a_confirm, b_confirm = collect(fixtures, columns, n, p["confirmation_seed"], allocation)
    failures = int(np.sum(confirm > cutoff))
    upper = upper_limit(failures, n, confidence)
    report["calibration"] = {"M_each_set": n, "quantile": quantile, "z_cutoff": cutoff,
                             "confirmation_rejections": failures, "confirmation_rate_upper": upper,
                             "confirmation_met": upper <= alpha_c, "full_planned_sample": formal_size,
                             "A_B_rejections_calibration": int(np.sum(ab_cal)), "A_B_rejections_confirmation": int(np.sum(ab_confirm)),
                             "max_class_A_cutoff_ratios": [float(np.max(a_cal)), float(np.max(a_confirm))],
                             "min_class_B_p_values": [float(np.min(b_cal)), float(np.min(b_confirm))]}
    report["faults"] = {}
    power_seeds = np.random.SeedSequence(p["power_seed"]).spawn(len(FAULTS))
    for fault, seed in zip(FAULTS, power_seeds):
        c, ab, a, b = collect(fixtures, columns, p["development_calibration_ensembles"], seed, allocation, fault=fault)
        hits = int(np.sum(ab | (c > cutoff)))
        size = c.size
        lower = lower_limit(hits, size, confidence)
        report["faults"][fault] = {"rejections": hits, "M": size, "rejection_probability": hits/size,
                                  "rejection_probability_lower": lower, "power_requirement_met": lower >= p["fault_power_minimum"],
                                  "class_A_or_B_rejections": int(np.sum(ab)), "class_C_rejections": int(np.sum(c > cutoff)),
                                  "median_class_A_cutoff_ratio": float(np.median(a)), "median_min_B_p": float(np.median(b))}
    return report


def main():
    ar = argparse.ArgumentParser(description=__doc__)
    ar.add_argument("config", type=Path)
    ar.add_argument("reference", type=Path)
    ar.add_argument("--output", type=Path, required=True)
    sizes = ar.add_mutually_exclusive_group()
    sizes.add_argument("--plan-only", action="store_true")
    sizes.add_argument("--full-calibration-size", action="store_true")
    args = ar.parse_args()
    p, ref = (json.loads(path.read_text()) for path in (args.config, args.reference))
    input_id = sha256(args.config)
    require(input_id == ref["input_sha256"], "inputs were changed since reference quadrature")
    result = {"status": "development", "input_sha256": input_id, "reference_result_sha256": sha256(args.reference),
              "planner_sha256": sha256(__file__), "statistics": calibrate(p, ref, args.full_calibration_size, args.plan_only)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
