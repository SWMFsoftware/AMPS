"""Verify reproducibility of FWE26 across strict, sanitizer and linked MPI jobs.

Bounded mode exercises ten separate-seed paths at three partitions. Full mode
requires every nominal draw and compares independent scores only after all
four campaigns are complete. No intermediate physical statistic is inspected.
"""
import argparse
import json
from pathlib import Path

from compare_fwe26_partitions import compare
from run_fwe26_engine import REFERENCE_SHA, digest, save


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def bounded(source, native):
    left = compare(source, ("strict", "sanitized"))
    right = compare(native, ("native-1", "native-2"))
    require(left["merged_sha256"] == right["merged_sha256"], "source and MPI bounded replicas differ")
    return dict(status="PASS", scope="bounded layout/partition identity", layouts=4,
                source=left, native=right, merged_sha256=left["merged_sha256"])


def full(directories):
    from score_fwe26_ensemble import read_ensemble

    layouts = ("strict", "sanitized", "native-1", "native-2")
    require(len(directories) == len(layouts), "all four complete FWE26 layouts required")
    # Check completeness before opening a data CSV or inspecting any score.
    for layout, directory in zip(layouts, directories):
        require((directory/"score.json").is_file(), "layout not yet scored: "+layout)
        if layout.startswith("native-"):
            require((directory/"publication.json").is_file(), "native verdict missing: "+layout)
    anchor = None
    hashes = {}
    for layout, directory in zip(layouts, directories):
        spec, _, raw_sha = read_ensemble(directory)
        result = json.loads((directory/"score.json").read_text())
        require(spec["mode"] == "qualification" and spec["layout"] == result["layout"] == layout and
                spec["reference_sha256"] == result["reference_sha256"] == REFERENCE_SHA and
                spec["seed"] == result["seed"] == 20261129 and result["manifest_sha256"] == digest(directory/"attempt.json") and
                result["binary_sha256"] == spec["binary_sha256"] and result["data_sha256"] == raw_sha and
                len(result["checks"]) == 16, "foreign or incomplete full score: "+layout)
        # A measured FAIL may be just as reproducible as a PASS. Preserve the
        # scientific outcome independently of this byte-identity assertion.
        scientific = {k:result[k] for k in ("status","seed","checks","ensembles","reference_ensembles","data_sha256")}
        require(anchor is None or scientific == anchor, "FWE26 reproducibility mismatch: "+layout)
        anchor = scientific
        hashes[layout] = digest(directory/"score.json")
        if layout.startswith("native-"):
            receipt = json.loads((directory/"publication.json").read_text())
            report = Path(receipt["native_report"])
            require(receipt["score_sha256"] == hashes[layout] and receipt["status"] == result["status"] and
                    digest(report) == receipt["report_sha256"], "foreign linked FWE26 verdict: "+layout)
            rows = json.loads(report.read_text())["results"]
            require(len(rows) == 1 and rows[0]["id"] == "FWE26" and rows[0]["status"] == result["status"],
                    "linked FWE26 result differs from its full scorer: "+layout)
    return dict(status="PASS", scope="full four-layout identity", physics_status=anchor["status"],
                data_sha256=anchor["data_sha256"], score_sha256=hashes, reference_sha256=REFERENCE_SHA)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    b = actions.add_parser("bounded")
    b.add_argument("source", type=Path); b.add_argument("native", type=Path)
    f = actions.add_parser("full")
    f.add_argument("directories", nargs=4, type=Path, metavar="LAYOUT", help="strict, sanitized, native-1, native-2")
    for command in (b, f):
        command.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    outcome = bounded(args.source, args.native) if args.action == "bounded" else full(args.directories)
    outcome["comparator_sha256"] = digest(Path(__file__))
    save(args.output, outcome)
    print(outcome["status"], outcome["scope"], args.output)
