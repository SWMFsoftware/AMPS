#!/usr/bin/env python3
"""Run stationary B7 transport and ownership qualification in fresh processes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
import operator
from pathlib import Path
import subprocess
import sys

from run_b6_native_guards import run_case

PHYSICS = Path(__file__).resolve().parents[1] / "validation" / "physics"
MODES = ("pulse", "varying", "boundary", "reflection", "cascade")
LEDGER_CONTROL = "boundary-omit-overwrite"
SPEED_CONTROLS = ("varying-speed-slower", "varying-speed-faster")


def score(report, ranks, mode, spectral):
    def read(code, _text):
        cases = json.loads(report.read_text())["results"]
        if len(cases) != 1 or cases[0]["id"] != "B7N01":
            return "ERROR", "unexpected linked B7 result"
        case = cases[0]
        status, reason = case["status"], case["message"]
        if status not in ("PASS", "FAIL", "SKIP", "ERROR") or (
                status == "PASS" and code != 0) or (status == "FAIL" and code != 1):
            return "ERROR", "invalid status or exit-code disagreement"
        # Every rank reports its real owner or replica values. Missing or
        # stale trace data is an infrastructure failure, not a transport FAIL.
        if status in ("PASS", "FAIL"):
            for rank in range(ranks):
                paths = list(report.parent.rglob(f"b7-trace-rank-{rank}.csv"))
                if len(paths) != 1:
                    return "ERROR", f"missing or duplicated owner trace for rank {rank}"
                trace = paths[0]
                manifest = trace.with_suffix(".csv.manifest").read_text().splitlines()
                if ("schema srcsep-b7-native-trace-v1" not in manifest or
                        "complete true" not in manifest or
                        f"bytes {trace.stat().st_size}" not in manifest):
                    return "ERROR", f"invalid completion manifest at rank {rank}"
        if mode == LEDGER_CONTROL and status in ("PASS", "FAIL"):
            predicates = {"=": operator.eq, "<=": operator.le, ">=": operator.ge, ">": operator.gt}
            failures = [m["name"] for m in case["metrics"] if m["comparison"] in predicates
                        and not predicates[m["comparison"]](m["value"], m["tolerance"])]
            if status == "FAIL" and failures == ["cache_whole_line_ledger_error_j"]:
                return "PASS", "omitted cache overwrite was detected by the whole-line ledger alone"
            return "FAIL", f"cache ledger control produced native {status} with failing metrics {failures}"
        if mode in SPEED_CONTROLS and status in ("PASS", "FAIL"):
            channels = ("b0_k11", "b0_k29", "b1_k13", "b1_k52") if spectral else ("b0_k0", "b1_k0")
            expected = {"signed_flux_error_" + channel for channel in channels}
            flux = {m["name"]: m for m in case["metrics"] if m["name"].startswith("signed_flux_error_b")}
            if (status == "FAIL" and flux.keys() == expected and
                    all(m["value"] > m["tolerance"] for m in flux.values())):
                return "PASS", "the imposed Alfvén-speed error failed every active channel's face-flux check"
            return "FAIL", f"speed control produced native {status} without failing every active-channel flux"
        return status, reason
    return read


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--ranks", nargs="+", choices=(1, 2), type=int, default=[1, 2])
    parser.add_argument("--modes", nargs="+", choices=(*MODES, LEDGER_CONTROL, *SPEED_CONTROLS),
                        default=(*MODES, LEDGER_CONTROL, *SPEED_CONTROLS))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout-s", type=int, default=300,
                        help="wall-clock limit per linked case, including AMPS startup")
    args = parser.parse_args()
    if args.jobs < 1 or args.timeout_s < 1:
        parser.error("--jobs and --timeout-s must be positive")
    exe = args.amps.resolve(strict=True)
    build_hash = sha256(exe.read_bytes()).hexdigest()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    receipt = PHYSICS / "b7_legacy_transport_candidate.json"
    with (output / "reference-verification.log").open("x") as log:
        check = subprocess.run([sys.executable, "-B",
                               str(PHYSICS / "b7_legacy_transport_reference.py"),
                               "verify"], stdout=log, stderr=subprocess.STDOUT, check=False)
    if check.returncode:
        return check.returncode
    jobs, results, metrics, inputs, traces = [], [], {}, {}, {}
    environment = dict(os.environ, OMP_NUM_THREADS="1")
    if args.jobs > 1:
        # Independent Open MPI launchers can otherwise bind their local
        # rank zero to the same CPU and serialize concurrent fixture jobs.
        # Preserve an explicitly configured MPI placement policy.
        environment.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")
    for rank in args.ranks:
        for model, source in (("integrated", "self-consistent-integrated"),
                              ("wave-number-resolved", "self-consistent-spectral")):
            for mode in args.modes:
                if rank != args.ranks[0] and mode in SPEED_CONTROLS:
                    continue
                for polarity in ((1,) if mode == LEDGER_CONTROL else (1, -1)):
                    label = f"{model}-{mode}-{'aligned' if polarity > 0 else 'reversed'}-n{rank}"
                    case_dir = output / label
                    case_dir.mkdir()
                    request = case_dir / "request.txt"
                    request.write_text(f"srcsep-b7-native-v1 {mode} {polarity}\n")
                    inputs[label] = sha256(request.read_bytes()).hexdigest()
                    artifacts, report = case_dir / "artifacts", case_dir / "report"
                    command = [args.mpiexec, "-n", str(rank), str(exe), "--test", "B7N01",
                               "--test-input", str(request), "--test-output-dir", str(artifacts),
                               "--test-output", str(report), "--shock-model", "analytical",
                               "--turbulence-model", model, "--turbulence-source", source,
                               "--coupling", "off", "--cascade", "off", "--reflection", "off"]
                    jobs.append((label, rank, case_dir, report, command, mode))

    def run(job):
        label, rank, directory, report, command, mode = job
        child = []
        # Each native process may produce PIC diagnostics in its working
        # directory. Running from the case directory isolates those files
        # even when MPI launches from this campaign overlap.
        run_case(child, directory, environment, label, command,
                 score(report / "results.json", rank, mode, label.startswith("wave-number-resolved-")),
                 timeout=args.timeout_s)
        child[0]["log"] = str(Path(directory.name) / child[0]["log"])
        return child[0]

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        # Executor.map preserves the declared fixture order in results.json.
        results = list(pool.map(run, jobs))
    for job, result in zip(jobs, results):
        label, _, directory, report, _, _ = job
        if result["status"] in ("PASS", "FAIL"):
            case = json.loads((report / "results.json").read_text())["results"][0]
            metrics[label] = {entry["name"]: entry["value"] for entry in case["metrics"]}
            traces[label] = {str(path.relative_to(output)): sha256(path.read_bytes()).hexdigest()
                             for path in directory.rglob("b7-trace-*.csv")}
    # Only one owner contributes to each MPI cell inventory. Replicated
    # views and canonical scalar arithmetic therefore agree at both sizes.
    comparisons = {}
    for label, one_rank in metrics.items():
        other = label[:-1] + "2"
        if not label.endswith("-n1") or other not in metrics:
            continue
        other_metrics = metrics[other]
        deltas = {key: [one_rank.get(key), other_metrics.get(key)]
                  for key in sorted(one_rank.keys() | other_metrics.keys())
                  if one_rank.get(key) != other_metrics.get(key)}
        comparisons[label[:-3]] = {"status": "FAIL" if deltas else "PASS", "differences": deltas}
    report = {
        "schema": 1,
        "scope": "B7 stationary legacy operator verification",
        "build_revision": args.build_revision,
        "executable": str(exe),
        "executable_sha256": build_hash,
        "executable_unchanged": sha256(exe.read_bytes()).hexdigest() == build_hash,
        "reference_sha256": sha256(receipt.read_bytes()).hexdigest(),
        "request_sha256": inputs,
        "trace_sha256": traces,
        "omp_threads": 1,
        "timeout_s": args.timeout_s,
        "parallel_jobs": args.jobs,
        "openmpi_binding_policy": environment.get("OMPI_MCA_hwloc_base_binding_policy"),
        "metrics": metrics,
        "one_vs_two_rank": comparisons,
        "results": results,
    }
    (output / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    if not report["executable_unchanged"]:
        print("ERROR executable changed during the B7 campaign")
    return int(not report["executable_unchanged"] or
               any(row["status"] != "PASS" for row in (*results, *comparisons.values())))


if __name__ == "__main__":
    raise SystemExit(main())
