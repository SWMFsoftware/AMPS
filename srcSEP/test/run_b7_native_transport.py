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
LEDGER_CONTROL = "boundary-overwrite-mutant"
SPEED_CONTROLS = ("varying-speed-slower", "varying-speed-faster")


def score(report, ranks, mode, probe=None, faces=()):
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
            if status == "FAIL" and set(failures) == {
                    "cache_whole_line_ledger_error_j", "imposed_cache_signed_error_j",
                    "imposed_cache_max_bin_error_j"}:
                # The normal fixture ran unchanged against the mutated
                # production writer. Verify the positive predicted cap
                # receipt and the absence of an observed change as well.
                values = {m["name"]: m["value"] for m in case["metrics"]}
                if (values["expected_cache_change_j"] > 0 and values["imposed_cache_change_j"] == 0 and
                        values["cache_whole_line_ledger_error_j"] == values["expected_cache_change_j"]):
                    return "PASS", "production overwrite omission detected by ledger and cap readback"
            return "FAIL", f"cache ledger control produced native {status} with failing metrics {failures}"
        if probe and status in ("PASS", "FAIL"):
            values = {m["name"]: m for m in case["metrics"]}
            expected = {f"_b{row['branch']}_k{row['bin']}": row["face"] for row in faces}
            actual = {name[len("probe_face"):]: m["value"] for name, m in values.items()
                      if name.startswith("probe_face_b")}
            flux = {name[len("signed_flux_error"):]: m for name, m in values.items()
                    if name.startswith("signed_flux_error_b")}
            margins = {name[len("backtrace_margin"):]: m for name, m in values.items()
                       if name.startswith("backtrace_margin_b")}
            if (actual != expected or flux.keys() != expected.keys() or margins.keys() != expected.keys() or
                    any(m["tolerance"] != float(probe["absolute_flux_tolerance_magnetic_j"])
                        for m in flux.values()) or
                    any(m["tolerance"] != float(probe["minimum_support_margin_over_l"])
                        for m in margins.values())):
                return "ERROR", "linked scores do not use the verified B7 face fixture"
        if mode in SPEED_CONTROLS and status in ("PASS", "FAIL"):
            if (status == "FAIL" and probe and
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
    parser.add_argument("--modes", nargs="+", choices=(*MODES, *SPEED_CONTROLS),
                        default=(*MODES, *SPEED_CONTROLS))
    parser.add_argument("--overwrite-mutants", nargs=2, type=Path, metavar=("INTEGRATED_AMPS", "RESOLVED_AMPS"),
                        help="score separately built native overwrite mutants in boundary mode")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout-s", type=int, default=300,
                        help="wall-clock limit per linked case, including AMPS startup")
    args = parser.parse_args()
    if args.jobs < 1 or args.timeout_s < 1:
        parser.error("--jobs and --timeout-s must be positive")
    exe = args.amps.resolve(strict=True)
    build_hash = sha256(exe.read_bytes()).hexdigest()
    mutant_exes = [path.resolve(strict=True) for path in args.overwrite_mutants or ()]
    mutant_hashes = {str(path): sha256(path.read_bytes()).hexdigest() for path in mutant_exes}
    if mutant_exes and (len({build_hash, *mutant_hashes.values()}) != 3 or "boundary" not in args.modes):
        parser.error("overwrite controls require boundary mode and three distinct executables")
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    receipt = PHYSICS / "b7_legacy_transport_candidate.json"
    fixture = PHYSICS / "b7_legacy_transport_fixture.json"
    fixture_bytes, receipt_bytes = fixture.read_bytes(), receipt.read_bytes()
    with (output / "reference-verification.log").open("x") as log:
        check = subprocess.run([sys.executable, "-B",
                               str(PHYSICS / "b7_legacy_transport_reference.py"),
                               "verify"], stdout=log, stderr=subprocess.STDOUT, check=False)
    if check.returncode:
        return check.returncode
    fixture_hash = sha256(fixture_bytes).hexdigest()
    frozen = json.loads(receipt_bytes)
    if (frozen["fixture_sha256"] != fixture_hash or fixture.read_bytes() != fixture_bytes or
            receipt.read_bytes() != receipt_bytes):
        raise RuntimeError("B7 fixture or receipt changed during verification")
    (output / fixture.name).write_bytes(fixture_bytes)
    (output / receipt.name).write_bytes(receipt_bytes)
    probe = json.loads(fixture_bytes)["native"]["variable_face_probe"]
    jobs, results, metrics, inputs, traces = [], [], {}, {}, {}
    environment = dict(os.environ, OMP_NUM_THREADS="1")
    if args.jobs > 1:
        # Independent Open MPI launchers can otherwise bind their local
        # rank zero to the same CPU and serialize concurrent fixture jobs.
        # Preserve an explicitly configured MPI placement policy.
        environment.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")
    for rank in args.ranks:
        for index, (model, source) in enumerate((("integrated", "self-consistent-integrated"),
                                               ("wave-number-resolved", "self-consistent-spectral"))):
            for mode in (*args.modes, *([LEDGER_CONTROL] if mutant_exes else [])):
                if rank != args.ranks[0] and mode in SPEED_CONTROLS:
                    continue
                for polarity in ((1,) if mode == LEDGER_CONTROL else (1, -1)):
                    label = f"{model}-{mode}-{'aligned' if polarity > 0 else 'reversed'}-n{rank}"
                    case_dir = output / label
                    case_dir.mkdir()
                    request = case_dir / "request.txt"
                    input_mode = "boundary" if mode == LEDGER_CONTROL else mode
                    request_text = [f"srcsep-b7-native-v2 {input_mode} {polarity}"]
                    varying = mode == "varying" or mode in SPEED_CONTROLS
                    faces = frozen["native_face_probes"][model][str(polarity)] if varying else ()
                    if varying:
                        slower, _, faster = probe["speed_multipliers"]
                        request_text.append(f"{probe['absolute_flux_tolerance_magnetic_j']} "
                                            f"{probe['minimum_support_margin_over_l']} {slower} {faster}")
                        request_text.extend("{branch} {bin} {scale_j} {center_over_l} {width_over_l}".format(**p)
                                            for p in probe["profiles"])
                        request_text.extend("{branch} {bin} {face}".format(**row) for row in faces)
                    request.write_text("\n".join(request_text) + "\n")
                    inputs[label] = sha256(request.read_bytes()).hexdigest()
                    artifacts, report = case_dir / "artifacts", case_dir / "report"
                    job_exe = mutant_exes[index] if mode == LEDGER_CONTROL else exe
                    command = [args.mpiexec, "-n", str(rank), str(job_exe), "--test", "B7N01",
                               "--test-input", str(request), "--test-output-dir", str(artifacts),
                               "--test-output", str(report), "--shock-model", "analytical",
                               "--turbulence-model", model, "--turbulence-source", source,
                               "--coupling", "off", "--cascade", "off", "--reflection", "off"]
                    jobs.append((label, rank, case_dir, report, command, mode, faces))

    def run(job):
        label, rank, directory, report, command, mode, faces = job
        child = []
        # Each native process may produce PIC diagnostics in its working
        # directory. Running from the case directory isolates those files
        # even when MPI launches from this campaign overlap.
        run_case(child, directory, environment, label, command,
                 score(report / "results.json", rank, mode, probe if faces else None, faces),
                 timeout=args.timeout_s)
        child[0]["log"] = str(Path(directory.name) / child[0]["log"])
        return child[0]

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        # Executor.map preserves the declared fixture order in results.json.
        results = list(pool.map(run, jobs))
    for job, result in zip(jobs, results):
        label, _, directory, report, _, _, _ = job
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
        "schema": 2,
        "scope": "B7 stationary legacy operator verification",
        "build_revision": args.build_revision,
        "executable": str(exe),
        "executable_sha256": build_hash,
        "executable_unchanged": sha256(exe.read_bytes()).hexdigest() == build_hash,
        "overwrite_mutant_executable_sha256": mutant_hashes,
        "overwrite_mutant_executables_unchanged": all(sha256(Path(path).read_bytes()).hexdigest() == digest
                                                     for path,digest in mutant_hashes.items()),
        "fixture_sha256": fixture_hash,
        "reference_sha256": sha256(receipt_bytes).hexdigest(),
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
    return int(not report["executable_unchanged"] or not report["overwrite_mutant_executables_unchanged"] or
               any(row["status"] != "PASS" for row in (*results, *comparisons.values())))


if __name__ == "__main__":
    raise SystemExit(main())
