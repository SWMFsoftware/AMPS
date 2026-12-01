#!/usr/bin/env python3
"""Check FWE22 reports of one or more build layouts for the long routine.

FWE22 is the Phase A4 finite-represented-weight convergence ensemble
(srcSEP/validation/physics/A4_SHARED_WAVES_PLAN.md, sections 6-8). Each
build layout replays one frozen keyed ensemble: seed 20261129, 32,768 engine
paths at N = 8 and 1,024 each at N = 32 and 128. The physics verdict is the
test's own PASS against the independent W1 reference, which the C++ callback
computes. This script checks two further things:

1. Report integrity. The report holds exactly FWE22, PASS, the declared
   seed and the compiled W1 reference digest, and the engine sample was
   actually drawn. The 19 metrics have the declared acceptance contract and
   lie inside their bounds. The CSV holds the nine checkpoints in order and
   agrees with the registry metrics. On MPI layouts, every rank reports the
   same PASS, metrics and a private CSV.
2. Cross-layout replay identity. The A4 plan requires the same keyed result
   in every layout. Every CSV, standalone or rank-local, must equal the
   strict-layout CSV of the A4 closure campaign byte for byte
   (srcSEP/test/fwe22_closure_strict.csv, SHA-256
   1bba5dd58ab68dd681fd19b06d198b490c8dae58fa50d90e3e10f2404fd1d8a3,
   2026-11-29, GNU 9.4.0). That file is a reproducibility baseline, not a
   physics oracle: a layout that reproduces it reproduces the closure
   ensemble, whose verdict the independent reference decided.

The rules follow the closure campaign's cross-layout comparator
(test_output/srcSEP/a4-closure.hh4rf2/native-final/compare-fwe22.py), with
the strict layout replaced by the committed baseline so that each layout can
be checked on its own in a separate MakefileTest/Table block.

Usage, one --report per layout (RANKS = 0 for a standalone source build):

    check_fwe22_layout.py --report LABEL RANKS RESULTS_JSON [--report ...]

Exit status 0 when every layout passes. Otherwise status 1, with a single
line "FWE22 layout check failed: <reason>" on stderr, which the Table check
copies into the test's .diff as its result.
"""

import argparse
import csv
import hashlib
import json
import re
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRCSEP = HERE.parent
DEFAULT_BASELINE = HERE / "fwe22_closure_strict.csv"
BASELINE_SHA256 = "1bba5dd58ab68dd681fd19b06d198b490c8dae58fa50d90e3e10f2404fd1d8a3"
DEFAULT_HEADER = SRCSEP / "util" / "sep_finite_wave_a4_w1_frozen.h"

SEED = 20261129
SIZES = (8, 32, 128)
REPLICAS = {8: 32768, 32: 1024, 128: 1024}
EXPECTED_COLUMNS = [
    "particles", "time_s", "omega_mean", "omega_variance", "omega_fourth",
    "zero_count", "depletion_ci_lo", "depletion_ci_hi", "mean_z", "variance_z",
]
DEPLETION_TEST = "N8_depletion_exact_two_sided_test"
EXPECTED_METRICS = {DEPLETION_TEST} | {
    f"omega_{kind}_z_{size}_{checkpoint}"
    for size in SIZES for checkpoint in range(3) for kind in ("mean", "N_variance")
}


class CheckError(ValueError):
    """A layout does not meet the FWE22 report or replay contract."""


def require(condition, message):
    if not condition:
        raise CheckError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compiled_reference_digest(header):
    """The W1 qualification-input digest compiled into the qualified header."""
    text = Path(header).read_text(encoding="ascii")
    require("constexpr W1ReferenceStatus W1Status = W1ReferenceStatus::Qualified;" in text,
            f"{header} is not a qualified W1 header")
    match = re.search(r'W1ReferenceInputsSha256\[\] = "([0-9a-f]{64})"', text)
    require(match is not None, f"{header} has no W1ReferenceInputsSha256")
    return match.group(1)


def validate_metrics(rows, layout):
    """Every metric once, with the declared contract, inside its bound.

    The depletion test is an exact binomial acceptance flag (tolerance 0,
    unit 1); every other metric is a z value against six standard errors."""
    metrics = {}
    for name, value, tolerance, comparison, unit in rows:
        require(name not in metrics, f"{layout} reports {name} twice")
        expected_tolerance, expected_unit = (0, "1") if name == DEPLETION_TEST else (6, "SE")
        require(comparison == "<=" and tolerance == expected_tolerance and unit == expected_unit,
                f"{layout} reports an unexpected acceptance contract for {name}")
        require(value.is_finite() and 0 <= value <= tolerance, f"{layout} metric {name} is outside its bound")
        metrics[name] = value
    require(set(metrics) == EXPECTED_METRICS, f"{layout} has incomplete or extra metrics")
    return metrics


def validate_table(path, metrics, layout):
    """Nine checkpoint rows in (N, checkpoint) order, consistent with the metrics."""
    with Path(path).open(newline="") as stream:
        table = csv.DictReader(stream)
        require(table.fieldnames == EXPECTED_COLUMNS, f"{layout} CSV columns differ")
        rows = list(table)
    require(len(rows) == 9, f"{layout} CSV does not hold all nine checkpoints")
    for index, row in enumerate(rows):
        size, checkpoint = SIZES[index // 3], index % 3
        values = {field: Decimal(row[field]) for field in EXPECTED_COLUMNS}
        require(all(value.is_finite() for value in values.values()), f"{layout} row {index} is not finite")
        require(values["particles"] == size, f"{layout} row {index} is out of particle-size order")
        require(values["time_s"] > 0 and (not checkpoint or values["time_s"] > Decimal(rows[index - 1]["time_s"])),
                f"{layout} row {index} has an invalid checkpoint time")
        count = values["zero_count"]
        require(0 <= count <= REPLICAS[size] and count == count.to_integral_value(),
                f"{layout} row {index} has an invalid depletion count")
        require(0 <= values["depletion_ci_lo"] <= count / REPLICAS[size] <= values["depletion_ci_hi"] <= 1,
                f"{layout} row {index} has an invalid depletion interval")
        for label, column in (("mean", "mean_z"), ("N_variance", "variance_z")):
            # The registry stores binary64 metrics; the CSV keeps the long
            # double value with round-trip decimal precision.
            require(float(values[column]) == float(metrics[f"omega_{label}_z_{size}_{checkpoint}"]),
                    f"{layout} row {index} disagrees with registry metric {label}")
    return rows


def find_csv(artifacts, layout):
    paths = [Path(path) for path in artifacts if Path(path).name == "FWE22.csv"]
    require(len(paths) == 1 and paths[0].is_absolute() and paths[0].is_file(),
            f"{layout} must name exactly one existing FWE22.csv")
    return paths[0]


def read_report(layout, report, ranks, reference):
    """{sample label: (metrics, csv path)} for one layout's results.json.

    ranks = 0 is a standalone source build. ranks >= 1 is a native layout, in
    which every MPI rank replays the full keyed ensemble and reports it in a
    'mpi_rank_<r>=' configuration entry with a rank-private CSV."""
    require(Path(report).is_file(), f"{layout} report {report} is missing")
    parsed = json.loads(Path(report).read_text(), parse_float=Decimal, parse_int=Decimal)
    cases = parsed["results"]
    require(len(cases) == 1 and cases[0]["id"] == "FWE22", f"{layout} report has incorrect membership")
    require(parsed["exit_code"] == 0 and parsed["not_run_invocation_count"] == 0,
            f"{layout} report includes unsuccessful invocations")
    result = cases[0]
    require(result["status"] == "PASS", f"{layout} FWE22 status is {result['status']}: {result.get('message', '')}")
    require(result["seed"] == SEED, f"{layout} uses seed {result['seed']}, not {SEED}")
    reference_setting = f"reference_inputs_sha256={reference}"
    settings = result["configuration"]
    require(settings.count(reference_setting) == 1 and "engine_sample=not_run" not in settings,
            f"{layout} report was not scored against the compiled W1 reference")
    metric_rows = [(row["name"], row["value"], row["tolerance"], row["comparison"], row["units"])
                   for row in result["metrics"]]
    metrics = validate_metrics(metric_rows, layout)
    path = find_csv(result["artifacts"], layout)
    rank_settings = [setting.partition("=") for setting in settings if setting.startswith("mpi_rank_")]
    required_ranks = {f"mpi_rank_{rank}" for rank in range(ranks)}
    require(len(rank_settings) == ranks and {fields[0] for fields in rank_settings} == required_ranks,
            f"{layout} report has {len(rank_settings)} rank entries, expected {ranks}")
    if ranks == 0:
        validate_table(path, metrics, layout)
        return {layout: (metrics, path)}

    samples = {}
    for rank_name, _, data in rank_settings:
        rank_layout = f"{layout}/{rank_name}"
        fields = data.split(";")
        require("status=PASS" in fields and f"seed={SEED}" in fields,
                f"{rank_layout} was nonpassing or used the wrong seed")
        require(fields.count(f"configuration={reference_setting}") == 1,
                f"{rank_layout} lacks the compiled W1 reference digest")
        rows = []
        for field in fields:
            if field.startswith("metric="):
                name, value, comparison, tolerance, unit = field.split("=", 1)[1].split(":")
                rows.append((name, Decimal(value), Decimal(tolerance), comparison, unit))
        rank_metrics = validate_metrics(rows, rank_layout)
        rank_csv = find_csv([field.split("=", 1)[1] for field in fields if field.startswith("artifact=")],
                            rank_layout)
        rank = int(rank_name.rsplit("_", 1)[1])
        expected_csv = path if rank == 0 else path.parent / f"rank-{rank}" / path.name
        require(rank_csv == expected_csv, f"{rank_layout} CSV is missing or not rank-private")
        if rank == 0:
            require(rank_metrics == metrics, f"{layout} result disagrees with its own rank-0 metrics")
        validate_table(rank_csv, rank_metrics, rank_layout)
        samples[rank_layout] = (rank_metrics, rank_csv)
    return samples


def check(reports, baseline, header):
    require(digest(baseline) == BASELINE_SHA256,
            f"baseline {baseline} changed; it must stay the closure strict CSV")
    reference = compiled_reference_digest(header)
    issues = []
    for label, ranks, report in reports:
        for sample, (metrics, path) in read_report(label, Path(report), ranks, reference).items():
            if digest(path) != BASELINE_SHA256:
                with Path(path).open(newline="") as stream:
                    rows = list(csv.DictReader(stream))
                with Path(baseline).open(newline="") as stream:
                    expected = list(csv.DictReader(stream))
                changed = [f"row {index} {key}: {row[key]} versus {old[key]}"
                           for index, (row, old) in enumerate(zip(rows, expected))
                           for key in EXPECTED_COLUMNS if row[key] != old[key]]
                issues.append(f"{sample} CSV differs from the closure strict replay: "
                              + ("; ".join(changed[:4]) if changed else "byte formatting differs"))
            else:
                print(f"{sample} PASS seed={SEED} max_z={max(metrics.values())} "
                      f"csv_sha256={BASELINE_SHA256} (equals the closure strict replay)")
    require(not issues, " | ".join(issues))
    print(f"FWE22: {len(reports)} layout(s) pass and reproduce the closure strict replay byte for byte.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--report", nargs=3, action="append", required=True,
                        metavar=("LABEL", "RANKS", "RESULTS_JSON"),
                        help="layout label, MPI rank count (0 = standalone) and results.json")
    parser.add_argument("--baseline", type=Path, default=DEFAULT_BASELINE)
    parser.add_argument("--qualified-header", type=Path, default=DEFAULT_HEADER)
    args = parser.parse_args(argv)
    try:
        reports = [(label, int(ranks), path) for label, ranks, path in args.report]
        require(all(ranks >= 0 for _, ranks, _ in reports), "RANKS must be 0 or positive")
        check(reports, args.baseline, args.qualified_header)
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError) as error:
        print(f"FWE22 layout check failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
