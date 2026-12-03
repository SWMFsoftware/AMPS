#!/usr/bin/env python3
"""Prepare the GCV-10 order support record for one fixed-time ladder.

Pass replay JSONs in coarse-to-fine order. Optional linked JSONs in
the same order supply observations. A separate support file carries the
independently derived intervals, with one entry per level in "levels".
Each entry has "replay_sha256", "reference", "faults" and optionally
"observed". The reference and observed maps hold each metric's [low,
high] amplitude. The faults map holds intervals keyed by the exact
fault names in the output. The top-level "derivation" identifies the
independent supporting calculation, and "nominated_faults" maps the
metric to its predeclared fault. Add "linked_sha256" to each supported
level with linked observations. Omitted intervals are undecidable.
"""

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
import hashlib
import json
import math
from pathlib import Path

import numpy as np


ORDER_OFFSET = 0.1
MIN_FAULT_SEPARATION = 0.2


def max_partial(increments):
    values = tuple(increments)
    return max(abs(math.fsum(values[:i])) for i in range(1, len(values)+1))


def faults(replay):
    # These controls edit the diagnostic functional on the independent
    # replay, preserving the same orbit and field samples. They qualify
    # discrimination of the ledger, not of a different coupled solver.
    steps = replay["steps"]
    result = {
        "S_bet": {"betatron_linearized_norm_only": 0.0},
        "S_tr": {
            "transport_omit_time_correction": max_partial(
                s["R_tr"]-s["R_tr_time"] for s in steps),
            "transport_endpoint_velocity_instead_of_midpoint": max_partial(
                s["R_tr"]-s["R_tr_transport"] for s in steps),
            "transport_vgc_instead_of_midpoint": max_partial(
                s["R_tr"]+s["R_polmu"] for s in steps),
        },
    }
    if all("R_tr_displacement" in step for step in steps):
        result["S_tr"]["transport_omit_mirror_work"] = max_partial(
            s["R_tr_displacement"] for s in steps)
    if "S_pol" in replay["metrics"]:
        result["S_pol"] = {
            "polarization_omit_spatial_transport": abs(math.fsum(
                s["R_polB"]-s["D_pol_dt"] for s in steps)),
        }
    return result


def linked_amplitude(linked, metric):
    if metric == "S_bet":
        return linked["sums_of_remainders"]["R_bet2"]
    if metric == "S_tr":
        return linked["max_partial_sum_R_tr"]
    return linked.get("polarization_defect", {}).get("S_pol")


def interval(entry, section, name, value):
    pair = entry.get(section, {}).get(name)
    if pair is None:
        return None
    lo, hi = pair
    if value is None or not all(math.isfinite(t) for t in (lo, hi)) or not 0 <= lo <= value <= hi:
        raise ValueError(f"{section} interval for {name} does not enclose its finite amplitude")
    return lo, hi


def order(coarse, fine):
    if coarse is None or fine is None or min(coarse, fine) <= 0:
        return None
    return math.log2(coarse)-math.log2(fine)


def order_interval(coarse, fine):
    if coarse is None or fine is None or min(coarse[0], fine[0]) <= 0:
        return None
    # Logarithms of the exact binary64 amplitudes. Decimal ln rounds to
    # nearest, so its adjacent decimal values enclose the exact log.
    # Use directed Decimal arithmetic for the differences and quotients
    # before converting the two endpoints outwards to binary64.
    with localcontext() as context:
        context.prec = 70
        binary_base = Decimal(2).ln()
        denom = binary_base.next_minus(), binary_base.next_plus()
        context.rounding = ROUND_FLOOR
        low = (Decimal.from_float(coarse[0]).ln().next_minus()
               - Decimal.from_float(fine[1]).ln().next_plus())
        lower = min(low/d for d in denom)
        context.rounding = ROUND_CEILING
        high = (Decimal.from_float(coarse[1]).ln().next_plus()
                - Decimal.from_float(fine[0]).ln().next_minus())
        upper = max(high/d for d in denom)
    return float(np.nextafter(float(lower), -np.inf)), float(np.nextafter(float(upper), np.inf))


def metric_pair(metric, coarse, fine, linked, support, negative_controls, nomination):
    reference = [record["metrics"][metric] for record in (coarse, fine)]
    measured = [linked_amplitude(row, metric) if row else None for row in linked]
    reference_intervals = [interval(row, "reference", metric, value)
                           for row, value in zip(support, reference)]
    measured_intervals = [interval(row, "observed", metric, value)
                          for row, value in zip(support, measured)]
    expected = order(*reference)
    predicted_enclosure = order_interval(*reference_intervals)
    proposed_threshold = expected-ORDER_OFFSET if expected is not None else None

    result = {
        "reference_amplitudes": reference,
        "point_reference_order": expected,
        "reference_intervals": reference_intervals,
        "reference_order_interval": predicted_enclosure,
        "point_proposed_threshold": proposed_threshold,
        "observed_amplitudes": measured,
        "observed_point_order": order(*measured),
        "observed_intervals": measured_intervals,
        "observed_order_interval": order_interval(*measured_intervals),
        "controls": {},
    }
    if negative_controls[0][metric].keys() != negative_controls[1][metric].keys():
        raise ValueError("ladder levels use different negative control outputs")
    for name in negative_controls[0][metric]:
        values = [level[metric][name] for level in negative_controls]
        spans = [interval(entry, "faults", name, value) for entry, value in zip(support, values)]
        if name == "betatron_linearized_norm_only":
            # The norm's convex term vanishes identically if the norm
            # is replaced by its tangent plane. The positive-amplitude
            # integrity check, rather than a fictitious log order,
            # distinguishes this algebraic omission.
            spans = [(0.0, 0.0), (0.0, 0.0)]
        point_fault_order = order(*values)
        fault_order = order_interval(*spans)
        drops_signal = spans == [(0.0, 0.0), (0.0, 0.0)]
        separation = (float(np.nextafter(predicted_enclosure[0]-fault_order[1], -np.inf))
                      if predicted_enclosure and fault_order else None)
        result["controls"][name] = {
            "amplitudes": values,
            "point_order": point_fault_order,
            "point_correct_minus_fault_order": (expected-point_fault_order
                                               if expected is not None and point_fault_order is not None else None),
            "intervals": spans,
            "order_interval": fault_order,
            "supported_order_separation": separation,
            "discriminates": bool(predicted_enclosure and (
                drops_signal or (separation is not None and separation >= MIN_FAULT_SEPARATION
                                 and fault_order[1] < proposed_threshold))),
            "omits_signal": drops_signal,
        }

    result["nominated_fault"] = nomination
    result["support_status"], result["hypothetical_observed_result"] = "ERROR", "UNSCORED"
    if not predicted_enclosure:
        result["reason"] = "positive reference amplitudes need independently supported bounds"
    elif predicted_enclosure[0] < proposed_threshold:
        result["reason"] = "reference uncertainty crosses the point prediction minus 0.1"
    elif not result["controls"].get(nomination, {}).get("discriminates"):
        result["reason"] = "the nominated control needs support that distinguishes the order criterion"
    else:
        result["support_status"] = "SUPPORTED"
        observed_order = result["observed_order_interval"]
        if any(bound is not None for bound in measured_intervals):
            result["hypothetical_observed_result"] = "ERROR"
        if observed_order:
            if observed_order[0] >= proposed_threshold:
                result["hypothetical_observed_result"] = "PASS"
            elif observed_order[1] < proposed_threshold:
                result["hypothetical_observed_result"] = "FAIL"
            else:
                result["hypothetical_observed_result"] = "ERROR"
    return result


def run(paths, linked_paths=None, support_path=None):
    replay_levels = [json.loads(path.read_text()) for path in paths]
    first = replay_levels[0]
    if first["case"] != "U":
        raise ValueError("this support contract is for the thermal U ladder")
    for level in replay_levels:
        keys = ("case", "unit_mode", "polarization", "thermal_seed", "common_parameter_sha256")
        if level.get("counterfactual_fault") or any(level.get(k) != first.get(k) for k in keys):
            raise ValueError("reference levels must share the declared load, units and polarization")
    for a, b in zip(replay_levels, replay_levels[1:]):
        if not math.isclose(a["dt"], 2*b["dt"], rel_tol=1e-14) or len(b["steps"]) != 2*len(a["steps"]):
            raise ValueError("expected successive halvings of dt at fixed physical time")
    hashes = [hashlib.sha256(path.read_bytes()).hexdigest() for path in paths]
    support = json.loads(support_path.read_text()) if support_path else {}
    support_levels = support.get("levels", [{} for _ in paths])
    if support_path and [level["replay_sha256"] for level in support_levels] != hashes:
        raise ValueError("the support file does not identify the supplied replay levels")
    if support_path and not support.get("derivation"):
        raise ValueError("the support file must identify the independent derivation")
    if support_path and (first.get("thermal_seed") is None or not first.get("common_parameter_sha256")):
        raise ValueError("regenerate legacy replays with their declared load identity before supplying bounds")
    linked_levels = ([json.loads(path.read_text()) for path in linked_paths]
                     if linked_paths else [None for _ in paths])
    linked_hashes = [hashlib.sha256(path.read_bytes()).hexdigest()
                     for path in linked_paths] if linked_paths else None
    if len(replay_levels) != len(linked_levels):
        raise ValueError("supply one linked result per replay level")
    for a, b in zip(replay_levels, linked_levels):
        if b and (len(a["steps"]) != len(b["steps"]) or
                  any(a[k] != b[k] for k in ("case", "unit_mode", "polarization"))):
            raise ValueError("linked result does not match its replay level")
        if a.get("thermal_seed") is not None and b and (
            a["thermal_seed"] != b.get("thermal_loading", {}).get("seed")
        ):
            raise ValueError("linked result used another thermal seed")
    if support_path and linked_hashes:
        for level, digest in zip(support_levels, linked_hashes):
            if level.get("observed") and level.get("linked_sha256") != digest:
                raise ValueError("the observed enclosure does not identify its linked result")

    metrics = ("S_bet", "S_tr", "S_pol") if first["polarization"] else ("S_bet", "S_tr")
    controls = [faults(level) for level in replay_levels]
    pairs = []
    for i, (coarse, fine) in enumerate(zip(replay_levels, replay_levels[1:])):
        bounds = support_levels[i:i+2]
        pairs.append({"dt": [coarse["dt"], fine["dt"]],
                      "metrics": {metric: metric_pair(metric, coarse, fine, linked_levels[i:i+2],
                                                      bounds, controls[i:i+2],
                                                      support.get("nominated_faults", {}).get(metric))
                                  for metric in metrics}})
    return {"scope": "GCV-10 order support review before qualification",
            "case": first["case"], "unit_mode": first["unit_mode"],
            "thermal_seed": first.get("thermal_seed"),
            "common_parameter_sha256": first.get("common_parameter_sha256"),
            "replay_sha256": hashes, "linked_sha256": linked_hashes,
            "support_derivation": support.get("derivation"),
            "pairs": pairs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("levels", type=Path, nargs="+", help="coarse-to-fine replay JSONs")
    parser.add_argument("--linked", type=Path, nargs="+", help="matched linked results")
    parser.add_argument("--support", type=Path, help="independent amplitude enclosure JSON")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if len(args.levels) < 2:
        parser.error("at least two replay levels are required")
    result = run(args.levels, args.linked, args.support)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
