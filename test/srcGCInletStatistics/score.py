#!/usr/bin/env python3
"""Validate and score tagged production records for the static GCV-18 fixtures."""

import argparse
import json
from pathlib import Path

import numpy as np

from calibrate import formulas, trial_scores
from reference import FEATURES, fixture_from_reference, groups, require, sha256


def unique_ids(items, description):
    out = set(items)
    require(len(out) == len(items) and all(type(i) is int and 0 < i < 2**64 for i in out),
            f"nonunique or invalid {description} IDs")
    return out


def weights_ok(weights, f):
    return np.all(np.isfinite(weights)) and np.all(np.abs(weights/f.w-1) <= 16*np.finfo(float).eps)


def capture(f, seeds, by_seed=False):
    """Use production measurements as observations, independent of reference paths."""
    require(len(seeds) == f.ns and len({s["seed"] for s in seeds}) == f.ns, "missing or reused production seeds")
    bins = groups(f)
    index = {g.name: i for i, g in enumerate(bins)}
    sums = np.zeros((f.ns, len(bins), len(FEATURES)))
    for seed_index, seed in enumerate(seeds):
        attempts = seed["attempts"]
        ids = unique_ids([a[0] for a in attempts], "attempt")
        values = np.asarray([a[1:] for a in attempts], dtype=float).reshape((-1, 6))
        xf_y, xf_z, te, v, mu, w = values.T
        require(np.all(np.isfinite(values)) and np.all((0 <= xf_y) & (xf_y < f.ly) & (0 <= xf_z) & (xf_z < f.lz))
                and np.all((0 <= te) & (te < f.final_time)) and weights_ok(w, f), "invalid crossing record")
        # Inclusive D32 and sampling-window gates also catch a rare support
        # violation that cannot be guaranteed visible to a statistical test.
        require(np.all(np.abs(v) <= f.v_max) and np.all((0 <= mu) & (mu <= f.mu_cap)), "attempt leaves declared window")
        require(np.all(np.abs(f.m/f.q*v*f.field(xf_y)[4]) <= f.Q), "attempt fails D32")
        crossing = np.stack((np.ones_like(v), v, mu, v*v, v*mu))
        sums[seed_index, index["attempt"], :5] += crossing.sum(axis=1)
        for j, g in enumerate(bins):
            if g.kind == "conditional":
                lo, hi = g.values
                sums[seed_index, j, :5] += crossing[:, (lo <= v) & (v < hi)].sum(axis=1)
        accepted = unique_ids(seed["accepted"], "accepted")
        immediate = unique_ids(seed["immediate_exits"], "immediate exit")
        deposited = unique_ids(seed["first_deposit"], "first deposit")
        exits = unique_ids(seed["later_exits"], "later exit")
        final = unique_ids(seed["final_residents"], "final resident")
        require(accepted | immediate == ids and not accepted & immediate and deposited == accepted and
                final | exits == accepted and not final & exits, "crossing, deposit or exit ledger does not close")
        for g, side in [("accepted", accepted), ("immediate_exit", immediate), ("later_exit", exits)]:
            sums[seed_index, index[g], 0] += len(side)
        snapshots = seed["snapshots"]
        require(set(snapshots) == {str(s) for s in f.p["slab_steps"]}, "missing snapshot step")
        for step, snap in snapshots.items():
            seen = unique_ids([row[0] for row in snap], "snapshot")
            require(seen <= accepted, "snapshot contains an unaccepted tag")
            if int(step) == f.final_step:
                require(seen == final, "final snapshot does not match final population")
            data = np.asarray([row[1:] for row in snap], dtype=float).reshape((-1, 9))
            x, y, z, v, mu, B, v_ex, v_ez, w = data.T
            require(np.all(np.isfinite(data)) and np.all((0 <= x) & (x < f.lx) & (0 <= y) & (y < f.ly) &
                        (0 <= z) & (z < f.lz) & (B > 0) & (mu >= 0)) and weights_ok(w, f), "invalid slab sample")
            if f.slope == 0:
                _, bx, bz, _, _ = f.field(f.h/2)
                eps = 64*np.finfo(float).eps*f.ey/f.B0
                require(np.all(np.abs(v_ex-f.ey*bz/f.B0) <= eps) and np.all(np.abs(v_ez+f.ey*bx/f.B0) <= eps),
                        "uniform E-cross-B drift failed the deterministic check")
            feat = np.stack((np.ones_like(v), v, mu, v*v, v*mu, mu*B, v_ex, v_ez))
            for j, (lo, hi) in enumerate(zip(f.slabs[:-1], f.slabs[1:])):
                sums[seed_index, index[f"slab_{step}_{j}"]] += feat[:, (lo <= x) & (x < hi)].sum(axis=1)
        birth_by_id = {row[0]: row[3] for row in attempts}
        planes = seed["plane_crossings"]
        require(unique_ids([row[0] for row in planes], "plane crossing") <= ids, "unregistered plane crossing")
        # A crossing may occur during a birth pre-step, even if that event
        # subsequently exits before its first deposit.
        times = np.asarray([row[1] for row in planes], dtype=float)
        require(np.all(np.isfinite(times)) and np.all(times < f.final_time) and
                all(birth_by_id[i] <= time for i, time in planes), "invalid plane crossing time")
        start, stop = (s*f.dt for s in f.p["plane_window_steps"])
        sums[seed_index, index["plane"], 0] += np.count_nonzero((start <= times) & (times < stop))
    return sums if by_seed else sums.sum(axis=0, keepdims=True)


def score(p, reference, calibration, observed):
    outputs = {}
    result = calibration["statistics"]
    cutoff = result["calibration"]["z_cutoff"]
    alpha_per_test = result["allocation_per_A_or_B_test"]
    for case in ("a", "a-prime"):
        f = fixture_from_reference(p, case, reference["cases"][case])
        records = observed[case]
        require(records["units"] == p["units"], "production records have mismatched units")
        by_seed = capture(f, records["seeds"], by_seed=True)
        values = by_seed.sum(axis=0, keepdims=True)
        columns = formulas(f, reference["cases"][case], alpha_per_test)
        c, ab, a, b = trial_scores(values, columns, alpha_per_test)
        outputs[case] = {
            "inside_candidate_limits": bool(c[0] <= cutoff and not ab[0]), "max_class_C": c[0],
            "max_class_A_cutoff_ratio": a[0], "min_class_B_p": b[0],
            "observables": {o.name: observable_report(o, row, values[0, o.group_index], by_seed[:, o.group_index])
                            for o, row, _ in columns},
        }
    return outputs


def observable_report(observable, reference, value, by_seed):
    observed = float(observable.value(value))
    row = {"value": observed, "reference": reference["mean"], "sigma": reference["sigma"],
           "z": (observed-reference["mean"])/reference["sigma"]}
    if observable.stat_class in "AB":
        observed_scatter = np.std(observable.value(by_seed), ddof=1)
        expected_scatter = reference["sigma"]/np.sqrt(by_seed.shape[0])
        row["additive_seed_scatter_over_reference"] = float(observed_scatter/expected_scatter)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("config", "reference", "calibration", "observed"):
        p.add_argument(field, type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    config, reference, calibration, observed = (json.loads(path.read_text()) for path in (a.config, a.reference, a.calibration, a.observed))
    input_hash = sha256(a.config)
    require(all(rec["input_sha256"] == input_hash for rec in (reference, calibration, observed)), "fixture input identity differs")
    require(calibration["reference_result_sha256"] == sha256(a.reference), "calibration used a different reference")
    if reference.get("centre_record_sha256") is not None:
        require(observed["centre_record_sha256"] == reference["centre_record_sha256"], "linked geometry record mismatch")
    out = {"status": "development", "input_sha256": input_hash, "observed_sha256": sha256(a.observed),
           "cases": score(config, reference, calibration, observed)}
    a.output.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
