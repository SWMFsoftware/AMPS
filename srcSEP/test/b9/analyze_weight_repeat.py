"""Attribute archived growth work to bins, or pool two disjoint damping cohorts."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from run_weight_pilot import FRESH_DAMPING_SEEDS, SEEDS, digest


def paired_excess(root, level, sign, seeds):
    """Return per-seed interval/bin particle work in joules after both subtractions."""
    receipt = json.loads((root / "results.json").read_text())
    group = receipt["groups"][f"{sign}-{level}"]
    if group["refused"] or group["attempted"] != len(seeds):
        raise ValueError("A whole-cohort work estimate requires every live trial")
    histories = []
    for seed in seeds:
        arms = []
        for arm in ("live", "frozen"):
            row = receipt["inputs"][str((level, seed, arm, sign))]
            path = root / row["file"]
            if digest(path) != row["sha256"]:
                raise ValueError(f"Changed input {path}")
            with np.load(path) as a:
                # Conditional work is E[ΔK | native populations and waves at
                # interval start]. The mean-field work advances their smooth
                # counterparts on the identical node and wave grid.
                excess = a["conditioned"] - a["mean_field"]
                np.testing.assert_allclose(excess, a["wave"] + a["population"] + a["interaction"],
                                           rtol=0, atol=3e-14)
                arms.append(excess)
        histories.append(arms[0] - arms[1])
    history = np.asarray(histories)
    np.testing.assert_allclose(history.mean(axis=0).sum(axis=1).cumsum(),
                               group["history"]["finite_weight_excess"]["mean_J"], rtol=0, atol=3e-14)
    return history


def interval(values):
    """Marginal two-sided Student interval over independent seed keys."""
    mean = values.mean(axis=0)
    half = t.ppf(.975, len(values)-1) * values.std(axis=0, ddof=1) / np.sqrt(len(values))
    return {key: value.tolist() for key, value in
            (("mean_J", mean), ("lower95_J", mean-half), ("upper95_J", mean+half))}


def analyze(low, high, repeat=None):
    roots = [low, high]
    if repeat is None:
        result = {}
        for level, root in ((120, low), (240, high)):
            h = paired_excess(root, level, "growth", SEEDS)
            # Sum signed terms before ranking; neighbouring bins or successive
            # time intervals may cancel. Retain all bins and cuts in the receipt.
            result[str(level)] = dict(by_bin=interval(h.sum(axis=1)),
                                      by_100s_interval=interval(h.sum(axis=2)),
                                      by_800s_interval=interval(h.reshape(len(h),3,8,128).sum(axis=(2,3))),
                                      mean_interval_bin_J=h.mean(axis=0).tolist())
    else:
        roots.append(repeat)
        if set(SEEDS) & set(FRESH_DAMPING_SEEDS):
            raise ValueError("Development cohorts overlap")
        old, fresh = [], []
        for level, root in ((120, low), (240, high)):
            old.append(paired_excess(root, level, "damping", SEEDS).sum(axis=(1,2)))
            fresh.append(paired_excess(repeat, level, "damping", FRESH_DAMPING_SEEDS).sum(axis=(1,2)))
        result = {}
        for name, (a,b) in (("fresh",fresh), ("original",old),
                            ("pooled",[np.concatenate(values) for values in zip(old,fresh)])):
            result[name] = dict(n=len(a), excess120=interval(a), excess240=interval(b),
                                paired_shift=interval(b-a), per_seed_shift_J=(b-a).tolist(),
                                zero_refusals_upper99=1-.01**(1/len(a)))
        audit = json.loads((repeat / "results.json").read_text())
        for key, value in result["fresh"]["paired_shift"].items():
            np.testing.assert_allclose(value, audit["paired_weight_shift"]["damping"]["finite_weight_excess"][key][-1],
                                       rtol=0, atol=3e-14)
    return dict(development_only=True, input_receipt_sha256={str(p):digest(p/"results.json") for p in roots},
                original_keys=list(SEEDS),fresh_keys=list(FRESH_DAMPING_SEEDS) if repeat else [],results=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("low", "high", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--repeat",type=Path)
    args = parser.parse_args()
    data = analyze(args.low, args.high, args.repeat)
    with args.output.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")
