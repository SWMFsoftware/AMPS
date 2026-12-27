#!/usr/bin/env python3
"""Score the Phase 4 disabled-baseline precision study by independent history."""

import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys


ARMS = ("native-wind", "nodal-wind", "native-sphere", "nodal-sphere")
SEED_A = tuple(range(8101, 8109))
SEED_B = tuple(range(8201, 8209))
DUPLICATE_SEED = 8101
TIMES = tuple(range(41, 61))
METRICS = {
    "inflow_B_rms_nT": "nT",
    "upstream_ion_speed_km_s": "km/s",
    "wake_ion_density_over_inlet": "1",
    "wake_electron_temperature_K": "K",
    "electron_collection_rate_s": "represented electrons/s",
    "proton_collection_rate_s": "represented protons/s",
}
COLLECTION = ("electron_collection_rate_s", "proton_collection_rate_s")
FAMILY_SIZE = 20
TAIL_PROBABILITY = 0.025 / FAMILY_SIZE
# sqrt(7 / chi-square(7 degrees of freedom).ppf(0.05)). The proposal prints
# 1.7972; retain the unrounded value for the integer forecast search.
SD_MULTIPLIER = 1.7971507316515405
CHECKPOINT = 64
FORECAST_LIMIT = 1_048_576
SEED_LINE = re.compile(rb"(?m)^([ \t]*seed[ \t]*=[ \t]*)([0-9]+)([ \t]*(?:![^\r\n]*)?)\r?$")
OBSERVER_LINE = re.compile(rb"(?m)^[ \t]*population_observer_steps[ \t]*=[ \t]*(600)[ \t]*\r?\n")
RECEIPT_PREFIXES = (b"WIND_TUPLES ", b"WIND_NATIVE_AMR_SOLVE ", b"WIND_NODAL_SOLVE ", b"WIND_SPHERE_STEP ")
SHA256 = re.compile(r"[0-9a-f]{64}\Z")
STATUSES = ("PASS", "FAIL", "ERROR", "SKIPPED")


class Unavailable(ValueError):
    """A required run product or sample has yet to be produced."""


class Rejected(ValueError):
    """A run supplied a completed, negative mechanical gate."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def no_duplicate_json_keys(items):
    result = {}
    for key, value in items:
        require(key not in result, f"duplicate JSON key {key}")
        result[key] = value
    return result


def invalid_json_float(value):
    raise ValueError(f"invalid JSON number {value}")


def read_json(path):
    try:
        payload = path.read_bytes()
        obj = json.loads(payload, object_pairs_hook=no_duplicate_json_keys,
                         parse_constant=invalid_json_float)
        require(isinstance(obj, dict), "expected a JSON object")
    except ValueError as issue:
        raise ValueError(f"{path.name}: {issue}") from issue
    return obj, hashlib.sha256(payload).hexdigest()


def real(value):
    return type(value) in (int, float) and math.isfinite(value)


def series(values, label, nonnegative=False, integer=False):
    require(isinstance(values, list), f"{label}: expected a per-second list")
    if len(values) < len(TIMES) or any(value is None for value in values):
        raise Unavailable(f"{label}: incomplete seconds 41–60")
    require(len(values) == len(TIMES), f"{label}: invalid per-second list length")
    for second, value in zip(TIMES, values):
        require(real(value) and (not nonnegative or value >= 0)
                and (not integer or type(value) is int), f"{label}: invalid value at {second} s")
    return values


def same_serialized_value(first, second):
    # Accept a few binary64 arithmetic operations in the scorer's reduction.
    # This check protects the aggregation interface, independently of any
    # physics tolerance or claimed arithmetic floor for interventions.
    return math.isclose(first, second, rel_tol=16 * sys.float_info.epsilon, abs_tol=0.0)


def read_metrics(doc, solver, geometry, seed):
    require(doc.get("status") in STATUSES, "metrics.json: unknown status")
    if doc["status"] == "SKIPPED":
        raise Unavailable(f"metrics.json: {doc.get('reason', 'required baseline metric unavailable')}")
    if doc["status"] == "FAIL":
        raise Rejected(f"metrics.json: {doc.get('reason', 'baseline mechanical checks failed')}")
    require(doc["status"] == "PASS", f"metrics.json: {doc.get('reason', 'upstream metrics ERROR')}")
    expected = dict(schema_version=1, solver=solver, geometry=geometry, seed=seed, ranks=4)
    for key, value in expected.items():
        require(type(doc.get(key)) is type(value) and doc[key] == value,
                f"metrics.json: expected {key}={value!r}, found {doc.get(key)!r}")

    times = doc["times_s"]
    require(isinstance(times, list), "metrics.json: invalid times_s")
    if len(times) < len(TIMES) and times == list(TIMES[:len(times)]):
        raise Unavailable("metrics.json: truncated scoring window")
    require(times == list(TIMES), "metrics.json: expected seconds 41 through 60 exactly once in order")
    primaries = doc["primary"]
    histories = doc["primary_series"]
    require(isinstance(primaries, dict) and isinstance(histories, dict), "invalid primary metric tables")
    active = tuple(metric for metric in METRICS if geometry == "sphere" or metric not in COLLECTION)
    for name in active:
        if primaries.get(name) is None or histories.get(name) is None:
            raise Unavailable(f"metrics.json: {name} unavailable")
        values = series(histories[name], name, nonnegative=name != "upstream_ion_speed_km_s")
        primary = primaries[name]
        require(real(primary) and same_serialized_value(primary, statistics.mean(values)),
                f"metrics.json: {name} is inconsistent with its per-second mean")
    if geometry == "wind":
        require(all(primaries.get(name) is None and histories.get(name) in (None, [None] * len(TIMES))
                    for name in COLLECTION),
                "metrics.json: body-free collection is unavailable by construction")

    counts = doc["count_series"]
    require(isinstance(counts, dict), "metrics.json: invalid count_series")
    mandatory_counts = {"wake_electron_markers", "wake_proton_markers"}
    if geometry == "sphere":
        for species in ("electron", "proton"):
            mandatory_counts.update({f"{species}_collection_macros", f"{species}_collection_represented"})
    for name in sorted(mandatory_counts):
        if counts.get(name) is None:
            raise Unavailable(f"metrics.json: count series {name} unavailable")
    for name, values in counts.items():
        if name not in mandatory_counts and values == [None] * len(TIMES):
            # A geometric region or optional sampling diagnostic can be
            # unavailable throughout the window. Keep that gap explicit.
            counts[name] = None
            continue
        if values is not None:
            series(values, name, nonnegative=True, integer=name.endswith(("_markers", "_macros")))
    if geometry == "sphere":
        for species in ("electron", "proton"):
            increments = counts[f"{species}_collection_represented"]
            one_second_rates = histories[f"{species}_collection_rate_s"]
            require(all(same_serialized_value(num, rate) for num, rate in zip(increments, one_second_rates)),
                    f"metrics.json: inconsistent represented {species} exposure over 1 s intervals")

    inlet_temperature = doc["config"]["inlet_electron_temperature_K"]
    require(real(inlet_temperature) and inlet_temperature > 0, "metrics.json: invalid inlet temperature")
    return dict(primary={name: primaries[name] for name in active},
                primary_series={name: histories[name] for name in active},
                count_series=counts, inlet_temperature_K=inlet_temperature)


def read_run(path, solver, geometry, expected_seed):
    exit_doc, exit_hash = read_json(path / "exit.json")
    require(type(exit_doc.get("returncode")) is int, "exit.json: invalid returncode")
    require(exit_doc["returncode"] == 0, f"exit.json: run returned {exit_doc['returncode']}")
    require(exit_doc.get("mpi_processes") == 4, "exit.json: expected 4 executed MPI ranks")
    manifest, manifest_hash = read_json(path / "run_manifest.json")
    seed = manifest.get("seed")
    duplicate = expected_seed is None
    require(type(seed) is int and seed == (DUPLICATE_SEED if duplicate else expected_seed),
            f"run_manifest.json: unexpected seed {seed!r}")
    configuration = dict(solver=solver, geometry=geometry, steps=600, ranks=4, threads=1, sample_every=10,
                         population_observer_steps=0 if duplicate else 600, observation_inputs=[])
    for key, expected in configuration.items():
        require(manifest.get(key) == expected, f"run_manifest.json: expected {key}={expected!r}")
    for key in ("executable_sha256", "input_sha256", "source_inventory_sha256"):
        require(isinstance(manifest.get(key), str) and SHA256.fullmatch(manifest[key]),
                f"run_manifest.json: invalid {key}")
    require(isinstance(manifest.get("source_revision"), str)
            and re.fullmatch(r"[0-9a-f]{40}", manifest["source_revision"]),
            "run_manifest.json: invalid source revision")
    cpus, command, env = (manifest.get(key) for key in ("cpus", "command", "environment"))
    require(isinstance(cpus, list) and len(cpus) == 4 and all(type(cpu) is int and cpu >= 0 for cpu in cpus)
            and len(set(cpus)) == 4, "run_manifest.json: expected four distinct bound CPUs")
    require(isinstance(command, list) and command and all(isinstance(arg, str) for arg in command),
            "run_manifest.json: invalid command")
    require(isinstance(env, dict) and env.get("OMP_NUM_THREADS") == "1",
            "run_manifest.json: expected one OpenMP thread")
    deck = (path / "run.in").read_bytes()
    require(hashlib.sha256(deck).hexdigest() == manifest["input_sha256"], "run.in: input SHA-256 mismatch")
    matches = list(SEED_LINE.finditer(deck))
    require(len(matches) == 1 and int(matches[0][2]) == seed, "run.in: seed missing, duplicated, or inconsistent")
    seedless_deck = deck[:matches[0].start(2)] + deck[matches[0].end(2):]
    baseline_deck, observer_lines = OBSERVER_LINE.subn(b"", seedless_deck)
    require(observer_lines == (0 if duplicate else 1) and b"population_observer_steps" not in baseline_deck,
            "run.in: observer setting does not match the requested arm")
    metrics_doc, metrics_hash = read_json(path / "metrics.json")
    metrics = read_metrics(metrics_doc, solver, geometry, seed)
    require(metrics_doc.get("run_manifest", manifest) == manifest and metrics_doc.get("exit", exit_doc) == exit_doc,
            "metrics.json: embedded run provenance differs from the completed inputs")
    return dict(**metrics, seed=seed, source_revision=manifest["source_revision"],
                executable_sha256=manifest["executable_sha256"], input_sha256=manifest["input_sha256"],
                source_inventory_sha256=manifest["source_inventory_sha256"], cpus=cpus,
                command=command, environment=env,
                seedless_input_without_observer_sha256=hashlib.sha256(baseline_deck).hexdigest(),
                exit_sha256=exit_hash, manifest_sha256=manifest_hash, metrics_sha256=metrics_hash)


def describe(values):
    n = len(values)
    result = dict(n=n, mean=statistics.mean(values), minimum=min(values), maximum=max(values))
    if n >= 2:
        variance = statistics.variance(values)
        result.update(sample_variance=variance, sample_sd=math.sqrt(variance))
    return result


def temporal(values):
    # Biased normalized autocovariance, using the same denominator for all
    # lags. Initial positive sequence of adjacent autocorrelation pairs
    # (lag 0+1, 2+3, ...) limits the effect of noisy late lags on short runs.
    mean = statistics.mean(values)
    residual = [v - mean for v in values]
    denominator = math.fsum(v * v for v in residual)
    if denominator == 0:
        return dict(status="SKIPPED", reason="constant series", acf=None, effective_samples=None)
    lag_count = len(values)
    acf = [math.fsum(a * b for a, b in zip(residual, residual[lag:])) / denominator
           for lag in range(lag_count)]
    positive_pairs = []
    for left, right in zip(acf[::2], acf[1::2]):
        if left + right <= 0:
            break
        positive_pairs.append(left + right)
    tau = max(1.0, 2 * math.fsum(positive_pairs) - 1)
    return dict(status="PASS", acf=acf, positive_lag_pairs=len(positive_pairs),
                integrated_correlation_time_samples=tau, effective_samples=lag_count / tau)


def count_distributions(runs):
    profiles = {}
    for name, values in runs[0]["count_series"].items():
        if values is None:
            profiles[name] = dict(status="SKIPPED", reason="metric unavailable in this geometry")
            continue
        per_seed = {str(run["seed"]): describe(run["count_series"][name]) for run in runs}
        pooled = sorted(value for run in runs for value in run["count_series"][name])
        quantiles = statistics.quantiles(pooled, n=20, method="inclusive")
        profiles[name] = dict(status="PASS", per_seed=per_seed, pooled_descriptive=describe(pooled),
                              quantiles=dict(zip(("p05", "median", "p95"),
                                                 [quantiles[i] for i in (0, 9, 18)])))
        if name.endswith(("_markers", "_macros")):
            profiles[name]["histogram"] = dict(Counter(pooled))
    return profiles


def margin(name, mean, inlet_electron_temperature_K):
    if name == "inflow_B_rms_nT":
        return 0.03
    if name == "upstream_ion_speed_km_s":
        return 2.0
    if name == "wake_ion_density_over_inlet":
        return min(0.003, 0.05 * mean)
    if name == "wake_electron_temperature_K":
        return 0.05 * min(inlet_electron_temperature_K, mean)
    return 0.01 * mean


def forecast(difference_sd, margin_abs, duplicate_delta):
    # This uses the observed baseline duplicate difference only as a lower
    # bound on a floor. The later pilot determines actual candidate scatter
    # and independently assesses arithmetic and serialization uncertainty.
    if difference_sd <= 0 or margin_abs is None or duplicate_delta >= margin_abs / 2:
        return dict(status="SKIPPED", reason="degenerate variance, scale, or repeatability budget")
    s_star = max(duplicate_delta, SD_MULTIPLIER * difference_sd)

    def half_width(n):
        return student_critical(n - 1) * s_star / math.sqrt(n) + duplicate_delta

    report = dict(independent_upper_sd_abs=s_star, observed_duplicate_delta_abs=duplicate_delta,
                  half_width_at_64=half_width(CHECKPOINT))
    if half_width(FORECAST_LIMIT) > margin_abs / 2:
        return dict(**report, status="PASS", projected_pairs=None, projected_pairs_gt=FORECAST_LIMIT,
                    above_checkpoint=True)
    low, high = 8, 8
    while half_width(high) > margin_abs / 2:
        high *= 2
    while low < high:
        mid = (low + high) // 2
        if half_width(mid) <= margin_abs / 2:
            high = mid
        else:
            low = mid + 1
    return dict(**report, status="PASS", projected_pairs=low, above_checkpoint=low > CHECKPOINT,
                projected_half_width_abs=half_width(low))


def beta_fraction(a, b, x):
    """Continued fraction for the regularized incomplete beta function."""
    tiny = 1e-300

    def nonzero(value):
        return math.copysign(max(abs(value), tiny), value)

    c, d = 1.0, 1.0 / nonzero(1.0 - (a + b) * x / (a + 1.0))
    result = d
    for m in range(1, 401):
        offset = a + 2 * m
        terms = (m * (b - m) * x / ((offset - 1) * offset),
                 -(a + m) * (a + b + m) * x / (offset * (offset + 1)))
        for coefficient in terms:
            d = 1.0 / nonzero(1.0 + coefficient * d)
            c = nonzero(1.0 + coefficient / c)
            change = c * d
            result *= change
        if abs(change - 1.0) < 4e-15:
            return result
    raise ArithmeticError("incomplete beta fraction did not converge")


def student_upper_tail(t, df):
    # P(T_df > t) = I_{df/(df + t**2)}(df/2, 1/2) / 2 for t >= 0.
    if t == 0:
        return 0.5
    a, b = df / 2, 0.5
    y = t * t / (df + t * t)
    x = 1.0 - y
    norm = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                    + a * math.log1p(-y) + b * math.log(y))
    if x < (a + 1) / (a + b + 2):
        return 0.5 * norm * beta_fraction(a, b, x) / a
    return 0.5 * (1 - norm * beta_fraction(b, a, y) / b)


@lru_cache(maxsize=None)
def student_critical(df):
    low, high = 0.0, 8.0
    for _ in range(44):
        mid = (low + high) / 2
        if student_upper_tail(mid, df) > TAIL_PROBABILITY:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def file_hash(path):
    digester = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digester.update(block)
    return digester.hexdigest()


def selected_receipts(path):
    with path.open("rb") as stream:
        return [line for line in stream if line.startswith(RECEIPT_PREFIXES)]


def verify_matched_configuration(reference, run, label):
    invariant_keys = ("source_revision", "source_inventory_sha256", "executable_sha256",
                      "seedless_input_without_observer_sha256", "inlet_temperature_K", "cpus", "command", "environment")
    for key in invariant_keys:
        require(run[key] == reference[key], f"{label}: inconsistent {key} across histories")
    availability = {name: values is not None for name, values in run["count_series"].items()}
    expected = {name: values is not None for name, values in reference["count_series"].items()}
    require(availability == expected, f"{label}: inconsistent count-series coverage")


def duplicate_check(arm_path, recorded, duplicate):
    verify_matched_configuration(recorded, duplicate, "duplicate")
    recorded_path, duplicate_path = arm_path / str(DUPLICATE_SEED), arm_path / "duplicate"
    ordinary = []
    for path in (recorded_path, duplicate_path):
        ordinary.append({entry.name: entry for entry in path.iterdir()
                         if entry.is_file() and entry.suffix in (".csv", ".tsv")
                         and not entry.name.startswith("population_")})
    require(all(ordinary), "duplicate comparison requires ordinary .csv and .tsv outputs")
    matched = sorted(ordinary[0].keys() & ordinary[1].keys())
    different_names = sorted(ordinary[0].keys() ^ ordinary[1].keys())
    different_bytes = [name for name in matched if file_hash(ordinary[0][name]) != file_hash(ordinary[1][name])]

    first = selected_receipts(recorded_path / "stdout.log")
    second = selected_receipts(duplicate_path / "stdout.log")
    expected_solve = RECEIPT_PREFIXES[1 if arm_path.name.startswith("native-") else 2]
    require(all(sum(line.startswith(expected_solve) for line in lines) == 600 for lines in (first, second)),
            "duplicate comparison requires all 600 deterministic solver receipts on each run")
    receipt_differences = sum(left != right for left, right in zip(first, second)) + abs(len(first) - len(second))

    metrics = {}
    for name, series_first in recorded["primary_series"].items():
        series_second = duplicate["primary_series"][name]
        metrics[name] = dict(mean_difference=duplicate["primary"][name] - recorded["primary"][name],
                             max_per_second_difference_abs=max(abs(a - b) for a, b in zip(series_first, series_second)))
    metrics_identical = all(all(delta == 0 for delta in metric.values()) for metric in metrics.values())
    count_differences = sorted(name for name in recorded["count_series"].keys() | duplicate["count_series"].keys()
                               if recorded["count_series"].get(name) != duplicate["count_series"].get(name))
    good = (not different_names and not different_bytes and receipt_differences == 0
            and metrics_identical and not count_differences)
    return dict(status="PASS" if good else "FAIL", seed=DUPLICATE_SEED,
                ordinary_outputs_compared=len(matched), different_file_names=different_names,
                different_file_hashes=different_bytes,
                selected_receipt_counts=[len(first), len(second)], receipt_differences=receipt_differences,
                metrics=metrics, different_count_series=count_differences)


def parity_check(root, arm):
    """Check the two 8101 histories before the remaining cohort has run."""
    require(arm in ARMS, f"unknown arm {arm!r}")
    solver, geometry = arm.split("-")
    path = Path(root) / "runs" / arm
    recorded = read_run(path / str(DUPLICATE_SEED), solver, geometry, DUPLICATE_SEED)
    duplicate = read_run(path / "duplicate", solver, geometry, None)
    return duplicate_check(path, recorded, duplicate)


def metric_summary(name, runs, duplicate, can_freeze):
    group_a, group_b = runs[:len(SEED_A)], runs[len(SEED_A):]
    values_a, values_b = [[run["primary"][name] for run in group] for group in (group_a, group_b)]
    pair_differences = [b - a for a, b in zip(values_a, values_b)]
    swapped_differences = [a - b for a, b in zip(values_a, values_b)]
    a_stats, b_stats = describe(values_a), describe(values_b)
    pair_stats, swapped_stats = describe(pair_differences), describe(swapped_differences)
    pooled = describe(values_a + values_b)
    covariance = math.fsum((a - a_stats["mean"]) * (b - b_stats["mean"])
                           for a, b in zip(values_a, values_b)) / (len(SEED_A) - 1)
    per_seed_acf = {str(run["seed"]): temporal(run["primary_series"][name]) for run in runs}
    ess = [item["effective_samples"] for item in per_seed_acf.values() if item["effective_samples"] is not None]
    series_mean = pooled["mean"]
    metric_margin = margin(name, series_mean, runs[0]["inlet_temperature_K"]) if series_mean > 0 else None
    duplicate_delta = abs(duplicate["primary"][name] - runs[0]["primary"][name])
    floor_ok = metric_margin is not None and duplicate_delta < metric_margin / 2
    resolved = floor_ok and pair_stats["sample_sd"] > 0 and pooled["sample_sd"] > 0
    scale_status = "PASS" if can_freeze and resolved else "SKIPPED"
    if not can_freeze:
        scale_reason = "independent seed audit or same-seed duplicate gate unavailable or failed"
    elif not resolved:
        scale_reason = "nonpositive baseline scale, insufficient repeatability, or unresolved variance"
    else:
        scale_reason = None
    sample_forecast = forecast(pair_stats["sample_sd"], metric_margin, duplicate_delta)
    return dict(unit=METRICS[name], group_a=a_stats, group_b=b_stats, pooled=pooled,
                pair_order="B minus A", pair_differences=pair_stats,
                pairs=[dict(seed_a=sa, seed_b=sb, mean_a=a, mean_b=b, b_minus_a=diff, a_minus_b=swapped)
                       for sa, sb, a, b, diff, swapped in zip(SEED_A, SEED_B, values_a, values_b,
                                                            pair_differences, swapped_differences)],
                group_swap=dict(pair_order="A minus B", pair_differences=swapped_stats,
                                pooled_mean=statistics.mean(values_b + values_a),
                                variance_change=swapped_stats["sample_variance"] - pair_stats["sample_variance"]),
                empirical_pair_covariance=covariance,
                independent_variance_from_pooled_seeds=2 * pooled["sample_variance"],
                independent_variance_from_groups=a_stats["sample_variance"] + b_stats["sample_variance"],
                temporal=dict(by_seed=per_seed_acf, effective_samples=describe(ess) if ess else None,
                              constant_histories=len(runs) - len(ess)),
                baseline_scale=dict(status=scale_status, margin_abs=metric_margin, pooled_mean=series_mean,
                                    reason=scale_reason),
                independent_stress_forecast=sample_forecast)


def status_for(statuses):
    return next((status for status in ("ERROR", "FAIL", "SKIPPED", "PASS") if status in statuses), "SKIPPED")


def scores_for_checks(checks):
    counts = Counter(item["status"] for item in checks)
    return {status: counts[status] for status in STATUSES}


def seed_audit(root):
    path = root / "A" / "keys.json"
    try:
        obj, sha256 = read_json(path)
        status = obj.get("status")
        require(status in STATUSES, "unknown seed audit status")
        if status != "PASS":
            return dict(status=status, sha256=sha256, reason=obj.get("reason", "seed audit incomplete or failed"))
        require(obj.get("seeds") == list(SEED_A + SEED_B) and obj.get("duplicate") == DUPLICATE_SEED,
                "seed audit covers a different seed schedule")
        require(type(obj.get("collisions")) is int and obj["collisions"] == 0,
                "seed audit PASS requires zero collisions")
        return dict(status="PASS", sha256=sha256, collisions=0)
    except FileNotFoundError:
        return dict(status="SKIPPED", reason="missing A/keys.json")
    except (OSError, ValueError, ArithmeticError) as issue:
        return dict(status="ERROR", reason=f"A/keys.json: {issue}")


def run_arm(root, label, audit):
    solver, geometry = label.split("-")
    path = root / "runs" / label
    runs = {}
    inputs = {}
    for run_id in tuple(map(str, SEED_A + SEED_B)) + ("duplicate",):
        try:
            run = read_run(path / run_id, solver, geometry, None if run_id == "duplicate" else int(run_id))
        except FileNotFoundError as issue:
            inputs[run_id] = dict(status="SKIPPED", reason=f"missing {Path(issue.filename).name}")
        except Unavailable as issue:
            inputs[run_id] = dict(status="SKIPPED", reason=str(issue))
        except Rejected as issue:
            inputs[run_id] = dict(status="FAIL", reason=str(issue))
        except (OSError, ValueError, KeyError, TypeError, ArithmeticError) as issue:
            inputs[run_id] = dict(status="ERROR", reason=str(issue))
        else:
            inputs[run_id] = dict(status="PASS", seed=run["seed"], source_revision=run["source_revision"], cpus=run["cpus"],
                                  **{key: h for key, h in run.items() if key.endswith("_sha256")})
            runs[run_id] = run
    status = status_for([item["status"] for item in inputs.values()])
    arm = dict(status=status, geometry=geometry, solver=solver, runs=inputs,
               run_counts=scores_for_checks(inputs.values()))
    if status != "PASS":
        arm["reason"] = "all 16 independent histories and the duplicate are required"
        return arm

    independent = [runs[str(seed)] for seed in SEED_A + SEED_B]
    recorded, duplicate = runs[str(DUPLICATE_SEED)], runs["duplicate"]
    try:
        for run in independent:
            verify_matched_configuration(recorded, run, str(run["seed"]))
        replicate = duplicate_check(path, recorded, duplicate)
        can_freeze = audit["status"] == replicate["status"] == "PASS"
        metrics = {name: metric_summary(name, independent, duplicate, can_freeze) for name in recorded["primary"]}
        count_profiles = count_distributions(independent)
        arm.update(status=status_for([audit["status"], replicate["status"]] +
                                     [metric["baseline_scale"]["status"] for metric in metrics.values()]),
                   duplicate=replicate, metrics=metrics, count_distributions=count_profiles)
    except FileNotFoundError as issue:
        arm.update(status="SKIPPED", reason=f"duplicate comparison missing {Path(issue.filename).name}")
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError) as issue:
        arm.update(status="ERROR", reason=str(issue))
    return arm


def campaign(root):
    audit = seed_audit(root)
    arms = {label: run_arm(root, label, audit) for label in ARMS}
    return dict(schema_version=1, status=status_for([audit["status"]] +
                                                   [arm["status"] for arm in arms.values()]),
                statistics_sha256=file_hash(Path(__file__)),
                scope="disabled M0 baseline precision and repeatability",
                statistical_unit="one independent 60 s seed history",
                selection=dict(seed_a=SEED_A, seed_b=SEED_B, duplicate_seed=DUPLICATE_SEED,
                               ranks=4, threads=1, base_cells=16, steps=600, step_s=0.1, sample_every=10,
                               times_s=TIMES, collection_window="(40,60] s"),
                planning=dict(family_size=FAMILY_SIZE, student_upper_tail=TAIL_PROBABILITY,
                              upper_sd_multiplier=SD_MULTIPLIER, resource_checkpoint_pairs=CHECKPOINT,
                              interpretation="independent baseline stress forecast with observed M0 repeatability; "
                                             "arithmetic uncertainty and actual paired intervention scatter pending"),
                autocorrelation=dict(estimator="per-history normalized autocovariance with initial positive pair sum",
                                     meaning="diagnostic within-run temporal counts under stationarity, capped at 20",
                                     lag_offsets_s=tuple(range(len(TIMES)))),
                withheld=dict(candidate_equivalence="SKIPPED", confirmation_sample_size="SKIPPED",
                              observational_validation="SKIPPED"),
                seed_independence=audit, arm_counts=scores_for_checks(arms.values()),
                run_counts=scores_for_checks(check for arm in arms.values() for check in arm["runs"].values()),
                arms=arms)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign_root", type=Path)
    result = campaign(parser.parse_args().campaign_root)
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(result["status"] in ("FAIL", "ERROR"))


if __name__ == "__main__":
    raise SystemExit(main())
