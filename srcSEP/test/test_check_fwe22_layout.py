#!/usr/bin/env python3
"""Self-tests of check_fwe22_layout.py, the FWE22 long-routine check.

The fixtures are synthetic reports in the two shapes FWE22 writes: a
standalone source report (ranks = 0) and a native report whose MPI ranks
each replay the ensemble into a rank-private CSV. Their CSVs are copies of
the committed closure baseline, so the positive cases pass only if the
checker accepts a faithful replay, and each negative case changes exactly
one property the checker must reject. No AMPS executable is needed.

Run: /usr/bin/python3 -B -m unittest srcSEP/test/test_check_fwe22_layout.py
"""

import csv
import importlib.util
import io
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("check_fwe22_layout", HERE / "check_fwe22_layout.py")
check = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check)
REFERENCE = check.compiled_reference_digest(check.DEFAULT_HEADER)


def baseline_metrics():
    """The 19 registry metrics implied by the baseline CSV (z values, six-SE bound)."""
    with check.DEFAULT_BASELINE.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    metrics = [dict(name=check.DEPLETION_TEST, value=0, tolerance=0, comparison="<=", units="1")]
    for index, row in enumerate(rows):
        size, checkpoint = check.SIZES[index // 3], index % 3
        for label, column in (("mean", "mean_z"), ("N_variance", "variance_z")):
            metrics.append(dict(name=f"omega_{label}_z_{size}_{checkpoint}", value=float(row[column]),
                                tolerance=6, comparison="<=", units="SE"))
    return metrics


class LayoutCheckTest(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix="fwe22-layout-check-"))

    def tearDown(self):
        shutil.rmtree(self.root)

    def report(self, name, ranks, seed=check.SEED, status="PASS", configuration=None, metrics=None):
        """Write a synthetic FWE22 report with baseline CSVs; return its path."""
        directory = self.root / name
        artifact = directory / "artifacts" / "FWE22" / "replicate-0"
        artifact.mkdir(parents=True)
        csv_path = artifact / "FWE22.csv"
        shutil.copyfile(check.DEFAULT_BASELINE, csv_path)
        metrics = baseline_metrics() if metrics is None else metrics
        base = list(configuration if configuration is not None
                    else [f"reference_inputs_sha256={REFERENCE}"])
        settings = list(base)
        for rank in range(ranks):
            rank_csv = csv_path if rank == 0 else artifact / f"rank-{rank}" / "FWE22.csv"
            if rank:
                rank_csv.parent.mkdir()
                shutil.copyfile(check.DEFAULT_BASELINE, rank_csv)
            fields = [f"status={status}", f"seed={seed}"]
            fields += [f"configuration={setting}" for setting in base]
            fields += [f"metric={m['name']}:{m['value']}:{m['comparison']}:{m['tolerance']}:{m['units']}"
                       for m in metrics]
            fields.append(f"artifact={rank_csv}")
            settings.append(f"mpi_rank_{rank}=" + ";".join(fields))
        result = dict(id="FWE22", status=status, message="synthetic", seed=seed, configuration=settings,
                      metrics=metrics, artifacts=[str(csv_path)])
        path = directory / "results.json"
        path.write_text(json.dumps(dict(exit_code=0, not_run_invocation_count=0, results=[result])))
        return path

    def run_check(self, *reports):
        argv = []
        for label, ranks, path in reports:
            argv += ["--report", label, str(ranks), str(path)]
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            status = check.main(argv)
        return status, err.getvalue()

    def test_faithful_source_and_native_layouts_pass(self):
        status, error = self.run_check(("source-strict", 0, self.report("strict", 0)),
                                       ("native-2", 2, self.report("native", 2)))
        self.assertEqual(status, 0, error)

    def test_changed_rank_private_csv_is_rejected(self):
        path = self.report("native", 2)
        rank_csv = path.parent / "artifacts" / "FWE22" / "replicate-0" / "rank-1" / "FWE22.csv"
        text = rank_csv.read_text().splitlines()
        text[1] = text[1].replace(",0,0,", ",1,0,", 1)   # one N = 8 depletion count
        rank_csv.write_text("\n".join(text) + "\n")
        status, error = self.run_check(("native-2", 2, path))
        self.assertEqual(status, 1)
        self.assertIn("mpi_rank_1", error)

    def test_wrong_seed_is_rejected(self):
        status, error = self.run_check(("source-strict", 0, self.report("strict", 0, seed=1)))
        self.assertEqual(status, 1)
        self.assertIn("seed", error)

    def test_nonpassing_status_is_rejected(self):
        status, error = self.run_check(("source-strict", 0, self.report("strict", 0, status="FAIL")))
        self.assertEqual(status, 1)
        self.assertIn("status is FAIL", error)

    def test_unscored_or_wrong_reference_is_rejected(self):
        cases = ([], [f"reference_inputs_sha256={REFERENCE}", "engine_sample=not_run"],
                 ["reference_inputs_sha256=" + "0" * 64])
        for index, configuration in enumerate(cases):
            with self.subTest(configuration=configuration):
                status, error = self.run_check(("source-strict", 0, self.report(
                    f"strict-{index}", 0, configuration=configuration)))
                self.assertEqual(status, 1)
                self.assertIn("W1 reference", error)

    def test_missing_rank_is_rejected(self):
        status, error = self.run_check(("native-2", 2, self.report("native", 1)))
        self.assertEqual(status, 1)
        self.assertIn("expected 2", error)

    def test_metric_outside_bound_is_rejected(self):
        metrics = baseline_metrics()
        metrics[1]["value"] = 6.5
        status, error = self.run_check(("source-strict", 0, self.report("strict", 0, metrics=metrics)))
        self.assertEqual(status, 1)
        self.assertIn("outside its bound", error)

    def test_missing_report_is_rejected(self):
        status, error = self.run_check(("source-sanitized", 0, self.root / "absent" / "results.json"))
        self.assertEqual(status, 1)
        self.assertIn("missing", error)


if __name__ == "__main__":
    unittest.main()
