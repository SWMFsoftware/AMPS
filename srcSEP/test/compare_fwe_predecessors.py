#!/usr/bin/env python3
"""Compare frozen scientific evidence in A1/A2, A4 and A5 verification campaigns."""

import argparse
import hashlib
import json
from pathlib import Path


PREDECESSORS = {f"FWE{index:02d}" for index in range(1, 10)}
A3_IDS = {f"FWE{index:02d}" for index in range(1, 17)}
A3_REFERENCE_IDS = {"FWE01", "FWE02", "FWE03", "FWE10"}
A4_LAYOUT_PATH = Path(__file__).with_name("finite_wave_a4_report_layouts.json")


def reports(root):
    if root.is_file():
        return {"native": root}
    paths = sorted(root.rglob("results.json"))
    result = {path.parent.name: path for path in paths}
    if len(result) != len(paths) or not result:
        raise ValueError(f"missing or ambiguous FWE source layouts in {root}")
    return result


def evidence(path, identities=PREDECESSORS, *, expected=None, mpi_ranks=None):
    # The registry writes numerical values at binary64 round-trip precision.
    # Preserve their JSON lexemes and order, including a possible signed zero.
    report = json.loads(path.read_text(), parse_float=str, parse_int=str)
    cases = {}
    for result in report["results"]:
        identity = result["id"]
        if expected is not None and (identity not in expected or result["status"] != "PASS"):
            raise ValueError(f"unexpected or nonpassing {identity} in {path}")
        if identity not in identities:
            continue
        if identity in cases or result["status"] != "PASS":
            raise ValueError(f"duplicate or nonpassing {identity} in {path}")
        artifacts = {}
        for item in result["artifacts"]:
            csv = Path(item)
            if csv.suffix != ".csv":
                continue
            # Native rank zero publishes the registry artifact. Other ranks
            # use private sibling directories with the same evidence schema.
            for member in [csv, *sorted(csv.parent.glob(f"rank-*/{csv.name}"))]:
                key = member.relative_to(csv.parent).as_posix()
                artifacts[key] = hashlib.sha256(member.read_bytes()).hexdigest()
        if not artifacts or not result["metrics"]:
            raise ValueError(f"{identity} is missing CSV or metric evidence in {path}")
        rank_metrics = {}
        for setting in result["configuration"]:
            if setting.startswith("mpi_rank_"):
                rank, data = setting.split("=", 1)
                if expected is not None and rank in rank_metrics:
                    raise ValueError(f"duplicate {rank} evidence for {identity} in {path}")
                rank_metrics[rank] = [field for field in data.split(";")
                                      if field.startswith(("status=", "seed=", "metric="))]
        if mpi_ranks is not None:
            ranks = {f"mpi_rank_{rank}" for rank in range(mpi_ranks)}
            seed_field = None if result["seed"] is None else f"seed={result['seed']}"
            if rank_metrics.keys() != ranks or any(
                "status=PASS" not in fields
                or (seed_field is not None and seed_field not in fields)
                or not any(field.startswith("metric=") for field in fields)
                for fields in rank_metrics.values()
            ):
                raise ValueError(f"missing or invalid MPI rank metrics for {identity} in {path}")
            for artifact in (name for name in artifacts if "/" not in name):
                rank_copies = {name for name in artifacts if name.endswith(f"/{artifact}")}
                required_copies = {f"rank-{rank}/{artifact}" for rank in range(1, mpi_ranks)}
                if rank_copies != required_copies:
                    raise ValueError(f"incorrect MPI CSV coverage for {identity} in {path}")
        cases[identity] = (result["seed"], result["metrics"], rank_metrics, artifacts)
    if expected is not None:
        reported = [result["id"] for result in report["results"]]
        if len(reported) != len(expected) or set(reported) != expected:
            raise ValueError(f"incorrect report membership in {path}")
    return cases


def compare(baseline, candidate):
    before, after = reports(baseline), reports(candidate)
    if before.keys() != after.keys():
        raise ValueError("baseline and candidate report layouts differ")
    seen = set()
    for layout in sorted(before):
        previous, current = evidence(before[layout]), evidence(after[layout])
        if previous.keys() != current.keys():
            raise ValueError(f"A1/A2 selector coverage differs for {layout}")
        for identity in previous:
            if previous[identity] != current[identity]:
                raise ValueError(f"{identity} seed, metrics or CSV bytes changed in {layout}")
        seen.update(previous)
        print(f"{layout}: {len(previous)} A1/A2 results with matching seeds, metrics and CSV bytes")
    if seen != PREDECESSORS:
        raise ValueError(f"missing predecessor results: {', '.join(sorted(PREDECESSORS - seen))}")


def a4_layouts():
    """Return exact report memberships for the four build and MPI layouts."""
    baseline_source = {}
    for mode in ("strict", "sanitized"):
        baseline_source[mode] = set(A3_REFERENCE_IDS)
        baseline_source[f"jump-{mode}"] = A3_IDS - A3_REFERENCE_IDS
    layout = json.loads(A4_LAYOUT_PATH.read_text())
    new_routine = {"FWE17", "FWE18", "FWE19", "FWE20", "FWE21", "FWE23"}
    candidate_source = {
        **baseline_source,
        "shared-strict": new_routine, "shared-sanitized": new_routine,
    }
    if layout["source"].keys() != candidate_source.keys() or any(
        len(layout["source"][label]) != len(ids) or set(layout["source"][label]) != ids
        for label, ids in candidate_source.items()
    ):
        raise ValueError("inconsistent A4 source report manifest")
    candidate_native = A3_IDS | new_routine
    if len(layout["native"]) != len(candidate_native) or set(layout["native"]) != candidate_native:
        raise ValueError("inconsistent A4 native routine manifest")
    return baseline_source, candidate_source, candidate_native


def compare_a4(baseline_source, candidate_source, baseline_native, candidate_native):
    """Require per-report PASS and compare A3 scientific evidence by layout.

    Source-only reference and kernel callbacks have separate reports in each
    build. Native MPI reports contain the complete routine membership. Paths,
    elapsed time and test descriptions can differ between builds, while seed,
    metric lexemes and each rank's CSV bytes must match exactly.
    """
    if len(baseline_native) != 2 or len(candidate_native) != 2:
        raise ValueError("A4 requires exactly one- and two-rank native reports")
    baseline_layout, candidate_layout, native_ids = a4_layouts()
    previous, current = reports(baseline_source), reports(candidate_source)
    if previous.keys() != baseline_layout.keys() or current.keys() != candidate_layout.keys():
        raise ValueError("missing or unexpected A4 source report")

    def compare_layout(label, before, after):
        if before.keys() != after.keys():
            raise ValueError(f"predecessor report membership changed in {label}")
        for identity in before:
            if before[identity] != after[identity]:
                raise ValueError(f"{identity} seed, metrics or CSV bytes changed in {label}")
        print(f"{label}: {len(before)} predecessor results match")

    for label, path in sorted(current.items()):
        after = evidence(path, A3_IDS, expected=candidate_layout[label])
        before = (evidence(previous[label], A3_IDS, expected=baseline_layout[label])
                  if label in previous else {})
        compare_layout(label, before, after)
    for ranks, (before_path, after_path) in enumerate(zip(baseline_native, candidate_native), 1):
        before = evidence(before_path, A3_IDS, expected=A3_IDS, mpi_ranks=ranks)
        after = evidence(after_path, A3_IDS, expected=native_ids, mpi_ranks=ranks)
        compare_layout(f"native n={ranks}", before, after)


def a5_layouts(include_a5):
    """The source runner writes a separate chronology report per compiler.
    The A4 extended FWE22 remains a separate invocation in all layouts.
    Extended A5 ensembles have their own global replica coverage gate.
    """
    _, routine, native = a4_layouts()
    result = dict(routine)
    extra = {"FWE24", "FWE25", "FWE27", "FWE28", "FWE29", "FWE31"}
    for mode in ("strict", "sanitized"):
        result["extended-" + mode] = {"FWE22"}
        if include_a5:
            result["chronology-" + mode] = extra
    for ranks in (1, 2):
        result[f"native-{ranks}"] = native | extra if include_a5 else native
        result[f"extended-native-{ranks}"] = {"FWE22"}
    return result


def a5_evidence(index, include_a5):
    """Resolve report paths relative to an explicit campaign index. Reject
    aliases and absent rank evidence before comparing any predecessor."""
    layout = a5_layouts(include_a5)
    def unique(pairs):
        if len(dict(pairs)) != len(pairs):
            raise ValueError(f"duplicate report key in {index}")
        return dict(pairs)
    paths = json.loads(index.read_text(), object_pairs_hook=unique)
    if paths.keys() != layout.keys():
        raise ValueError(f"incorrect A5 report layout set in {index}")
    normalized = {label: (index.parent / path).resolve() for label, path in paths.items()}
    if len(set(normalized.values())) != len(normalized):
        raise ValueError(f"reused A5 report in {index}")
    cases = {}
    for label, path in normalized.items():
        ids = layout[label]
        ranks = int(label.split("-")[-1]) if "native-" in label else None
        rows = evidence(path, ids, expected=ids, mpi_ranks=ranks)
        for identity, record in rows.items():
            if identity in A3_IDS or identity in {"FWE17", "FWE18", "FWE19", "FWE20", "FWE21", "FWE22", "FWE23"}:
                cases[label, identity] = record
    return cases


def compare_a5(baseline, candidate):
    previous = a5_evidence(baseline, False)
    current = a5_evidence(candidate, True)
    if previous.keys() != current.keys():
        raise ValueError("A5 predecessor coverage differs")
    for key in sorted(previous):
        if previous[key] != current[key]:
            raise ValueError(f"{key}: predecessor seed, rank metrics or CSV bytes changed")
    print(f"A5: {len(previous)} predecessor case/layout comparisons matched")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="source report parent or native JSON report")
    parser.add_argument("candidate", type=Path, help="matching candidate report parent or native JSON")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--a5", action="store_true", help="compare A4 and A5 campaign report-path indices")
    mode.add_argument("--a4", action="store_true", help="compare all four A4 predecessor layouts")
    parser.add_argument("--baseline-native", nargs=2, type=Path, metavar=("RANK1", "RANK2"))
    parser.add_argument("--candidate-native", nargs=2, type=Path, metavar=("RANK1", "RANK2"))
    args = parser.parse_args()
    if args.a4 and not (args.baseline_native and args.candidate_native):
        parser.error("--a4 requires --baseline-native and --candidate-native")
    if not args.a4 and (args.baseline_native or args.candidate_native):
        parser.error("native report pairs require --a4")
    try:
        if args.a4:
            compare_a4(args.baseline, args.candidate, args.baseline_native, args.candidate_native)
        elif args.a5:
            compare_a5(args.baseline, args.candidate)
        else:
            compare(args.baseline, args.candidate)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"{'A4 predecessor' if args.a4 else 'A5' if args.a5 else 'A1/A2'} preservation failed: {error}\n")
