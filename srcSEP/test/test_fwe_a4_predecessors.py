#!/usr/bin/env python3
"""Exercise report and artifact integrity without running the physics engine."""

from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compare_fwe_predecessors import A3_IDS, a4_layouts, compare_a4


def write_report(path, ids, ranks=0):
    """Produce unique CSV paths and the rank schema written by the native runner."""
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for identity in sorted(ids):
        directory = path.parent / identity
        directory.mkdir()
        artifact = directory / "result.csv"
        artifact.write_text("metric,value\nleft,1.25\n")
        for rank in range(1, ranks):
            private_artifact = directory / f"rank-{rank}" / artifact.name
            private_artifact.parent.mkdir()
            private_artifact.write_bytes(artifact.read_bytes())
        rows.append({
            "id": identity, "seed": 20606, "status": "PASS",
            "metrics": [{"name": "left", "value": 1.25}],
            "artifacts": [str(artifact)],
            "configuration": [f"mpi_rank_{i}=status=PASS;seed=20606;metric=left:1.25"
                              for i in range(ranks)],
        })
    path.write_text(json.dumps({"results": rows}))


class A4PredecessorTest(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.baseline = self.root / "baseline"
        self.candidate = self.root / "candidate"
        self.baseline_native = tuple(self.root / f"a3-native-{i}" / "native.json" for i in (1, 2))
        self.candidate_native = tuple(self.root / f"a4-native-{i}" / "native.json" for i in (1, 2))
        a3_source, a4_source, a4_native = a4_layouts()
        for path, reports in ((self.baseline, a3_source), (self.candidate, a4_source)):
            for label, membership in reports.items():
                write_report(path / label / "results.json", membership)
        for rank, (before, after) in enumerate(zip(self.baseline_native, self.candidate_native), 1):
            write_report(before, A3_IDS, rank)
            write_report(after, a4_native, rank)

    def compare(self):
        with redirect_stdout(io.StringIO()):
            compare_a4(self.baseline, self.candidate, self.baseline_native, self.candidate_native)

    def change_results(self, report, change):
        payload = json.loads(report.read_text())
        change(payload["results"])
        report.write_text(json.dumps(payload))

    def test_valid_candidate_contains_a4_ids(self):
        self.compare()

    def test_changed_fwe16_metric(self):
        report = self.candidate / "jump-strict/results.json"
        self.change_results(report, lambda rows: rows[-1]["metrics"][0].update(value=1.26))
        with self.assertRaisesRegex(ValueError, "FWE16.*changed"):
            self.compare()

    def test_changed_fwe10_csv(self):
        (self.candidate / "strict/FWE10/result.csv").write_text("metric,value\nleft,1.24\n")
        with self.assertRaisesRegex(ValueError, "FWE10.*changed"):
            self.compare()

    def test_wrong_source_report(self):
        self.change_results(self.candidate / "strict/results.json",
                            lambda rows: rows[-1].update(id="FWE13"))
        with self.assertRaisesRegex(ValueError, "unexpected.*FWE13"):
            self.compare()

    def test_missing_report(self):
        (self.candidate / "shared-sanitized/results.json").unlink()
        with self.assertRaisesRegex(ValueError, "missing or unexpected"):
            self.compare()

    def test_missing_predecessor_or_shared_case(self):
        for report, identity in (
            (self.candidate / "jump-strict/results.json", "FWE13"),
            (self.candidate_native[1], "FWE12"),
            (self.candidate / "shared-strict/results.json", "FWE23"),
        ):
            with self.subTest(identity=identity):
                original = report.read_text()
                self.change_results(report, lambda rows: rows.__setitem__(
                    slice(None), [row for row in rows if row["id"] != identity]))
                with self.assertRaisesRegex(ValueError, "incorrect report membership"):
                    self.compare()
                report.write_text(original)

    def test_missing_rank_csv(self):
        (self.candidate_native[1].parent / "FWE16/rank-1/result.csv").unlink()
        with self.assertRaisesRegex(ValueError, "MPI CSV coverage.*FWE16"):
            self.compare()

    def test_changed_rank_metric(self):
        self.change_results(self.candidate_native[1], lambda rows: rows[0]["configuration"].__setitem__(
            1, "mpi_rank_1=status=PASS;seed=20606;metric=left:1.24"))
        with self.assertRaisesRegex(ValueError, "FWE01.*changed"):
            self.compare()


if __name__ == "__main__":
    unittest.main()
