#!/usr/bin/env python3
"""Run A5.7 reference-only development checks and the independent sizing pilot."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
import hashlib
import json
from math import ceil, floor, sqrt
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.stats import binom

SEP = Path(__file__).resolve().parents[1]
PHYSICS = SEP / "validation" / "physics"
sys.path.insert(0, str(PHYSICS))
import a5_continuum_chronology_reference as exact

TREE_SAMPLES = 65536
TREE_CASES = ("g4-1", "g4-2", "g4-4", "pair-2", "pair-4", "depletion-2", "depletion-4")
BATCHES, BATCH_SIZE = 32, 256
T99 = 2.453
PILOT_CASES = ("f2-64", "f2-256", "p1")
SCORING_SE_RATIO = 1 + 1 / 16
# D10 applies 20% of each *evolving-bin* 2T signal at both checkpoints.
F2_EFFECT = (0.2 * (1.023599080709 - 1), 0.2 * (1 - 0.980184644343), 0.2 * 2.7698265921e-31)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_explicit_decks(executable, output):
    """Fixed keys for bounded replay only; A5.9 reserves its own scoring keys."""
    cases = [("f2-reference", n, denominator) for n in (16, 64, 256, 1024)
             for denominator in (128, 256)]
    cases.append(("p1-reference", 64, 256))
    records = {}
    # A common *development* key makes ignoring h or N detectable by the
    # cross-grid trace digest. Independent keys for physical inference are
    # selected by the freeze manifest before its first draw.
    seed = 0x7576696641350000
    for mode, n, denominator in cases:
        deck = list(map(str, (n, denominator, hex(seed))))

        def collect(begin, count):
            run = subprocess.run([str(executable), mode, str(begin), str(count), *deck],
                                 capture_output=True, check=True)
            lines = run.stdout.splitlines(keepends=True)
            ids = [int(row.split(b",", 1)[0]) for row in lines[1:]]
            if ids != list(range(begin, begin+count)):
                raise RuntimeError(f"{mode} {n} {denominator}: wrong replica IDs")
            return lines[0], lines[1:]

        # With a keyed particle stream, the trajectory of replica r does
        # not depend on how the worker got r. Compare entire numerical rows,
        # including work, depletions and P1's paired start-frozen control.
        header, full = collect(100, 8)
        joined = []
        for begin, count in ((100, 2), (102, 3), (105, 3)):
            partial_header, rows = collect(begin, count)
            if header != partial_header:
                raise RuntimeError("incompatible simulator shard header")
            joined.extend(rows)
        if joined != full:
            raise RuntimeError(f"{mode} {n} {denominator}: partition changed the trajectories")
        label = f"{mode}-N{n}-h{denominator}"
        records[label] = {"seed": hex(seed), "replicas": [100, 108], "sha256":
                          hashlib.sha256(header + b"".join(full)).hexdigest()}
        if mode == "f2-reference":
            # F2 has no external material work. Decode its independent
            # plasma-momentum diagnostic and magnetic-bin readbacks as
            # w_tot Δ<E> + 2 Σ_b ΔW_b [J]. The physical qualification
            # scores ΔVar(E); this first moment is only a diagnostic.
            initial = exact.f2_setup()["w_bins"]
            rows = list(csv.DictReader(line.decode("ascii") for line in [header, *full]))
            for cut in ("T", "2T"):
                residuals = [exact.S5B_WEIGHT * float(row[f"delta_mean_{cut}_J"]) +
                             2 * (initial[1] * (float(row[f"plus_{cut}"])-1) +
                                  initial[-1] * (float(row[f"minus_{cut}"])-1)) for row in rows]
                records[label][f"max_abs_energy_residual_{cut}_J"] = max(map(abs, residuals))
    if len({value["sha256"] for value in records.values()}) != len(cases):
        raise RuntimeError("different A5 reference grids returned identical samples")
    # A wrapped replica interval can repeat old keys. Partial strings and
    # out-of-contract grids must not silently fall back to a pilot case.
    invalid = [(("18446744073709551615", "2", "64", "256", "0"), "replica interval wraps"),
               (("-1", "1", "64", "256", "0"), "expected an unsigned integer"),
               (("0", "1", "64", "256", "1junk"), "expected an unsigned integer"),
               (("0", "1", "32", "256", "0"), "unsupported A5 reference"),
               (("0", "1", "64", "512", "0"), "unsupported A5 reference")]
    for argv, reason in invalid:
        result = subprocess.run([str(executable), "f2-reference", *argv], capture_output=True, text=True)
        if result.returncode == 0 or reason not in result.stderr:
            raise RuntimeError(f"reference sampler failed to refuse {argv}: {result.stderr}")
    write_json(output / "bounded-layout.json", records)


def sample(executable, output, mode, count):
    csv = output / (mode + ".csv")
    with csv.open("x") as report, (output / (mode + ".log")).open("x") as log:
        subprocess.run([str(executable), mode, "0", str(count)], stdout=report, stderr=log, check=True)
    data = np.genfromtxt(csv, names=True, delimiter=",")
    if len(data) != count or not np.array_equal(data["id"], np.arange(count)):
        raise RuntimeError(f"{mode}: missing or out-of-order replica")
    for name in data.dtype.names:
        if not np.isfinite(data[name]).all():
            raise RuntimeError(f"{mode}: nonfinite field {name}")
    return data


def tree_scores(data, law, overflow, depth, depletion, prefix=""):
    # Keep classes with expected count >= 25. Pool the rest with the
    # overflow sink, including rare classes observed outside the table.
    kept = {key: value for key, value in law.items() if TREE_SAMPLES * value >= 25}
    aggregate = overflow + sum(value for key, value in law.items() if key not in kept)
    if abs(aggregate + sum(kept.values()) - 1) > 1e-12:
        raise RuntimeError("exact tree does not conserve probability")
    classes = Counter()
    for row in data:
        n = int(row[prefix + "events"])
        key = (n, int(row[prefix + "plus_events"]))
        if depletion:
            key += (bool(row[prefix + "plus_T"] == 0), bool(row[prefix + "minus_T"] == 0))
        classes[key if n <= depth and key in kept else ("pooled",)] += 1
    kept[("pooled",)] = aggregate
    result = []
    for key, probability in kept.items():
        p = float(probability)
        if not 0 < p < 1:
            raise RuntimeError(f"degenerate scored class {key}")
        expected = TREE_SAMPLES * p
        sd = sqrt(expected * (1 - p))
        low = ceil(expected - 6 * sd) - 1
        high = floor(expected + 6 * sd)
        tail = binom.cdf(low, TREE_SAMPLES, p) + binom.sf(high, TREE_SAMPLES, p)
        result.append({"class": list(key), "p": p, "count": classes[key],
                       "z": (classes[key] - expected) / sd, "false_fail_tail": float(tail)})
    return result


def check_tree(executable, output, mode):
    data = sample(executable, output, mode, TREE_SAMPLES)
    cuts = int(mode[-1])
    depletion = mode.startswith("depletion")
    pair = mode.startswith("pair")
    tree = exact.G4D() if depletion else exact.G4Pair() if pair else exact.G4()
    law, overflow, moments = tree.run_pair(cuts) if pair else tree.run(cuts)
    scores = tree_scores(data, law, overflow, tree.depth, depletion)
    largest = max(abs(item["z"]) for item in scores)
    result = {"classes": scores, "largest_class_abs_z": largest,
              "bonferroni_bound": sum(item["false_fail_tail"] for item in scores),
              "fallback_preparations": int(sum(data["fallback"])),
              "depletions": int(sum(data["depletions"])), "pass": largest <= 6}
    if depletion:
        control = tree_scores(data, law, overflow, tree.depth, True, "control_")
        bad = max(control, key=lambda item: abs(item["z"]))
        result.update({"cached_control_largest": bad,
                       "pass": result["pass"] and result["fallback_preparations"] > 0 and abs(bad["z"]) > 6})
    else:
        # Fail if the sampled magnetic moments disagree with the exact
        # truncated moments. Overflow contributes zero to both estimators.
        m1, m2 = moments[:2], moments[-2:]
        z_scores = []
        for i, (name, sign) in enumerate((("plus_T", 1), ("minus_T", -1))):
            wave = tree.w0[sign] * data[name] * (data["events"] <= tree.depth)
            se = sqrt((m2[i] - m1[i] ** 2) / TREE_SAMPLES)
            z_scores.append(float((wave.mean() - m1[i]) / se))
        result["truncated_moment_z"] = z_scores
        result["pass"] = result["pass"] and max(map(abs, z_scores)) <= 6
    write_json(output / (mode + ".json"), result)
    return result


def batch_limit(estimates, upper=True):
    se = estimates.std(ddof=1) / sqrt(BATCHES)
    mean = estimates.mean()
    limit = mean + (T99 if upper else -T99) * se
    return {"estimate": float(mean), "batch_se": float(se), "sizing_limit": float(limit),
            "batch_values": estimates.tolist()}


def batch_variance(values):
    return batch_limit(values.reshape(BATCHES, BATCH_SIZE).var(axis=1, ddof=1))


def pilot_summary(mode, data):
    common = {field: int(sum(data[field])) for field in ("events", "fallback", "depletions", "redraws")}
    common["checks"] = {}
    if mode.startswith("f2"):
        for time in ("T", "2T"):
            for prefix, mde in zip(("plus", "minus", "dvar"), F2_EFFECT):
                field = prefix + "_" + time
                sizing = batch_variance(data[field])
                sizing["mde"] = mde
                sizing["estimated_engine_replicas"] = ceil(sizing["sizing_limit"] * SCORING_SE_RATIO *
                                                           (8.326 / mde) ** 2)
                common["checks"][field] = sizing
            y = data["plus_" + time].reshape(BATCHES, BATCH_SIZE)
            centered = y - y.mean(axis=1, keepdims=True)
            m2 = (centered ** 2).mean(axis=1)
            g2 = (centered ** 4).mean(axis=1) / m2 ** 2 - 3
            # Section 3.3. The finite sample adjustment to excess kurtosis
            # removes the Gaussian bias. G2+2 estimates kappa-1, which
            # multiplies the relative variance of a sample variance.
            n = BATCH_SIZE
            adjusted = (n - 1) * ((n + 1) * g2 + 6) / ((n - 2) * (n - 3)) + 2
            sizing = batch_limit(adjusted)
            sizing["estimated_engine_replicas"] = ceil(sizing["sizing_limit"] * SCORING_SE_RATIO *
                                                       (8.326 / 0.2) ** 2)
            common["checks"]["scaled_plus_variance_" + time] = sizing
    else:
        # Paired K10 minus correct. Orient each effect before computing
        # the lower limit, so even a large sign error cannot qualify.
        for name, sign in (("plus_T", 1), ("minus_T", -1)):
            effect = sign * (data["control_" + name] - data[name])
            lower = batch_limit(effect.reshape(BATCHES, BATCH_SIZE).mean(axis=1), upper=False)
            bound = lower["sizing_limit"]
            variance = batch_variance(data[name])
            common["checks"][name] = {"signed_effect": lower, "variance": variance,
                "estimated_engine_replicas": None if bound <= 0 else
                ceil(variance["sizing_limit"] * SCORING_SE_RATIO * (10 / bound) ** 2)}
        common["control_events"] = int(sum(data["control_events"]))
        common["control_depletions"] = int(sum(data["control_depletions"]))
    requirements = [item["estimated_engine_replicas"] for item in common["checks"].values()]
    common["estimated_engine_replicas"] = (None if common["depletions"] or
        common.get("control_depletions", 0) or None in requirements else max(requirements))
    return common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__), SEP / "test/a5_reference_samples.cpp",
               SEP / "util/sep_finite_wave_a5_simulator.cpp", SEP / "util/sep_finite_wave_a5_simulator.h",
               PHYSICS / "a5_continuum_chronology_reference.py"]
    # Write the pilot design and the provenance before any draw. Tree
    # qualification and pilot use separate seed namespaces in the CLI.
    write_json(output / "design.json", {
        "executable_sha256": sha(executable),
        "sources": {str(path.resolve().relative_to(SEP)): sha(path) for path in sources},
        "tree_cases": TREE_CASES, "tree_replicas": TREE_SAMPLES,
        "pilot_cases": PILOT_CASES if args.pilot else [],
        "pilot_seeds": {"f2-64": "0x6bf7c210a5000040", "f2-256": "0x6bf7c210a5000100",
                        "p1": "0x6bf7c210a5100040"},
        "batches": BATCHES, "batch_size": BATCH_SIZE, "batch_t99": T99, "f2_means_mde": F2_EFFECT,
        "f2_variance_relative_mde": 0.2, "pilot_f2_power_factor": 8.326,
        "p1_signed_effect_power_factor": 10, "simulator_to_engine_scored_ratio": 16,
    })
    limits = subprocess.check_output([str(executable), "limits", "0", "0"], text=True)
    (output / "depletion-limits.txt").write_text(limits)
    check_explicit_decks(executable, output)
    print("explicit-decks PASS nine grids and replica partitions", flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        trees = dict(zip(TREE_CASES, pool.map(partial(check_tree, executable, output), TREE_CASES)))
        write_json(output / "tree-summary.json", trees)
        for mode, result in trees.items():
            print(mode, "PASS" if result["pass"] else "FAIL",
                  "largest class |z|", f'{result["largest_class_abs_z"]:.4f}', flush=True)
        if not all(result["pass"] for result in trees.values()):
            return 1
        if args.pilot:
            trials = [pool.submit(sample, executable, output, mode, BATCHES * BATCH_SIZE)
                      for mode in PILOT_CASES]
            pilot = {mode: pilot_summary(mode, result.result()) for mode, result in zip(PILOT_CASES, trials)}
            write_json(output / "pilot-summary.json", pilot)
            for mode, result in pilot.items():
                print(mode, "estimated engine replicas", result["estimated_engine_replicas"], flush=True)
            if any(result["estimated_engine_replicas"] is None for result in pilot.values()):
                return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
