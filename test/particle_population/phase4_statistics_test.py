#!/usr/bin/env python3
"""Algebraic and parser fixtures for the Phase 4 baseline aggregation."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import phase4_statistics as stats


def write_json(path, document):
    path.write_text(json.dumps(document), encoding="utf-8")


def write_run(path, arm, seed, group_index):
    solver, geometry = arm.split("-")
    duplicate = path.name == "duplicate"
    path.mkdir(parents=True)
    deck = f"seed = {seed}\n" + ("" if duplicate else "population_observer_steps = 600\n")
    (path / "run.in").write_text(deck, encoding="utf-8")
    write_json(path / "run_manifest.json",
               dict(seed=seed, solver=solver, geometry=geometry, ranks=4, threads=1, steps=600,
                    sample_every=10, population_observer_steps=0 if duplicate else 600, observation_inputs=[],
                    source_revision="5" * 40, input_sha256=hashlib.sha256(deck.encode()).hexdigest(),
                    source_inventory_sha256="6" * 64, executable_sha256="a" * 64, cpus=[0, 1, 2, 3],
                    command=["mpiexec", "-n", "4", "amps", "-i", "run.in"], environment={"OMP_NUM_THREADS": "1"}))
    write_json(path / "exit.json", dict(returncode=0, mpi_processes=4))

    # Small exact binary fractions permit an independent integer-rational
    # oracle for the group means, variances, and swapped differences.
    step = 0.125
    centre = 20 + group_index * step
    if seed >= 8201:
        centre += step * (2 + group_index)
    values = [centre + step * (-1) ** t for t in stats.TIMES]
    active = tuple(name for name in stats.METRICS if geometry == "sphere" or name not in stats.COLLECTION)
    counts = dict(wake_electron_markers=[0, 2] * 10, wake_proton_markers=[1, 3] * 10,
                  example_unavailable_electron_neff=[None] * 20)
    if geometry == "sphere":
        for species in ("electron", "proton"):
            counts[f"{species}_collection_macros"] = [10, 12] * 10
            counts[f"{species}_collection_represented"] = values
    write_json(path / "metrics.json",
               dict(status="PASS", schema_version=1, solver=solver, geometry=geometry, seed=seed,
                    ranks=4, config=dict(inlet_electron_temperature_K=60000), times_s=stats.TIMES,
                    primary={key: centre if key in active else None for key in stats.METRICS},
                    primary_series={key: values if key in active else [None] * 20 for key in stats.METRICS},
                    count_series=counts))
    (path / "science-history.csv").write_text(f"value\n{centre}\n", encoding="utf-8")
    if not duplicate:
        (path / "population_ignored.tsv").write_text("observer fixture\n", encoding="utf-8")
    solver_receipt = "WIND_NATIVE_AMR_SOLVE" if solver == "native" else "WIND_NODAL_SOLVE"
    (path / "stdout.log").write_text("".join(f"{solver_receipt} {k}\n" for k in range(1, 601)), encoding="utf-8")


class TestCampaign(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.audit = self.root / "A" / "keys.json"
        self.audit.parent.mkdir()
        write_json(self.audit, dict(status="PASS", seeds=stats.SEED_A + stats.SEED_B,
                                    duplicate=stats.DUPLICATE_SEED, collisions=0))

    def arm(self, arm="native-wind"):
        root = self.root / "runs" / arm
        for group in (stats.SEED_A, stats.SEED_B):
            for index, seed in enumerate(group):
                write_run(root / str(seed), arm, seed, index)
        write_run(root / "duplicate", arm, stats.DUPLICATE_SEED, 0)
        return root

    def run_status(self, run="8101"):
        return stats.campaign(self.root)["arms"]["native-wind"]["runs"][run]["status"]

    def test_complete_histories(self):
        for arm in stats.ARMS:
            self.arm(arm)
        result = stats.campaign(self.root)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["run_counts"]["PASS"], 68)
        wind = result["arms"]["native-wind"]
        self.assertEqual(wind["duplicate"]["status"], "PASS")
        self.assertEqual(wind["duplicate"]["ordinary_outputs_compared"], 1)
        self.assertEqual(wind["count_distributions"]["wake_electron_markers"]["histogram"], {0: 160, 2: 160})
        field = wind["metrics"]["inflow_B_rms_nT"]
        self.assertEqual(field["group_a"]["mean"], 20.4375)
        self.assertEqual(field["group_b"]["mean"], 21.125)
        self.assertEqual(field["pooled"]["mean"], (20.4375 + 21.125) / 2)
        self.assertEqual(field["pair_differences"]["mean"], 0.6875)
        self.assertEqual(field["pair_differences"]["sample_variance"], 6 * 0.125**2)
        self.assertEqual(field["group_swap"]["pair_differences"]["mean"], -0.6875)
        self.assertEqual(field["group_swap"]["variance_change"], 0)
        self.assertEqual(field["pairs"][0], dict(seed_a=8101, seed_b=8201, mean_a=20, mean_b=20.25,
                                                b_minus_a=0.25, a_minus_b=-0.25))
        self.assertEqual(field["baseline_scale"]["margin_abs"], 0.03)
        self.assertEqual(field["temporal"]["effective_samples"]["n"], 16)
        self.assertEqual(field["independent_variance_from_pooled_seeds"], 2 * field["pooled"]["sample_variance"])
        self.assertNotIn("proton_collection_rate_s", wind["metrics"])
        sphere = result["arms"]["nodal-sphere"]
        rate = sphere["metrics"]["proton_collection_rate_s"]
        self.assertEqual(rate["baseline_scale"]["margin_abs"], 0.01 * rate["pooled"]["mean"])

    def test_missing_duplicate_and_missing_history(self):
        status = stats.campaign(self.root)
        self.assertEqual(status["run_counts"]["SKIPPED"], 68)
        self.assertEqual(status["status"], "SKIPPED")
        arm = self.arm()
        (arm / "duplicate" / "metrics.json").unlink()
        report = stats.campaign(self.root)["arms"]["native-wind"]
        self.assertEqual(report["status"], "SKIPPED")
        self.assertEqual(report["runs"]["duplicate"]["reason"], "missing metrics.json")
        self.assertNotIn("metrics", report)

    def test_audit_unavailable_withholds_complete_scale(self):
        self.arm()
        self.audit.unlink()
        result = stats.campaign(self.root)
        arm = result["arms"]["native-wind"]
        self.assertEqual(result["seed_independence"]["status"], "SKIPPED")
        self.assertEqual(arm["status"], "SKIPPED")
        self.assertEqual(arm["metrics"]["inflow_B_rms_nT"]["baseline_scale"]["status"], "SKIPPED")

    def test_truncated_and_corrupted_histories(self):
        arm = self.arm()
        metrics = arm / "8101" / "metrics.json"
        doc = json.loads(metrics.read_text())
        doc["times_s"].pop()
        write_json(metrics, doc)
        self.assertEqual(self.run_status(), "SKIPPED")
        doc["times_s"].append(59)
        write_json(metrics, doc)
        self.assertEqual(self.run_status(), "ERROR")
        metrics.write_text('{"status":"PASS","status":"PASS"}', encoding="utf-8")
        self.assertEqual(self.run_status(), "ERROR")

    def test_deck_identity_mismatch(self):
        arm = self.arm()
        (arm / "8101" / "run.in").write_text("seed = 8201\n", encoding="utf-8")
        self.assertEqual(self.run_status(), "ERROR")

    def test_nonzero_exit_is_error(self):
        arm = self.arm()
        write_json(arm / "8101" / "exit.json", dict(returncode=37, mpi_processes=4))
        (arm / "8101" / "metrics.json").unlink()
        self.assertEqual(self.run_status(), "ERROR")

    def test_duplicate_rejects_a_changed_ordinary_result(self):
        arm = self.arm()
        (arm / "duplicate" / "science-history.csv").write_text("value\n8\n", encoding="utf-8")
        result = stats.campaign(self.root)["arms"]["native-wind"]
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["duplicate"]["different_file_hashes"], ["science-history.csv"])

    def test_early_parity_rejects_changed_binding_and_receipts(self):
        arm = self.root / "runs" / "nodal-sphere"
        write_run(arm / "8101", "nodal-sphere", 8101, 0)
        write_run(arm / "duplicate", "nodal-sphere", 8101, 0)
        self.assertEqual(stats.parity_check(self.root, "nodal-sphere")["status"], "PASS")
        manifest = arm / "duplicate" / "run_manifest.json"
        obj = json.loads(manifest.read_text())
        obj["cpus"] = [4, 5, 6, 7]
        write_json(manifest, obj)
        with self.assertRaisesRegex(ValueError, "inconsistent cpus"):
            stats.parity_check(self.root, "nodal-sphere")
        obj["cpus"] = [0, 1, 2, 3]
        write_json(manifest, obj)
        log = arm / "duplicate" / "stdout.log"
        log.write_text(log.read_text().replace("SOLVE 600", "SOLVE 601"), encoding="utf-8")
        result = stats.parity_check(self.root, "nodal-sphere")
        self.assertEqual(result["status"], "FAIL")
        self.assertEqual(result["receipt_differences"], 1)


class TestAlgebra(unittest.TestCase):
    def test_temporal_size_known_lags(self):
        result = stats.temporal([1, 2, 3, 4])
        self.assertEqual(result["acf"], [1, 0.25, -0.3, -0.45])
        self.assertEqual(result["effective_samples"], 8 / 3)
        self.assertIsNone(stats.temporal([1] * 20)["effective_samples"])

    def test_margin_branches(self):
        self.assertEqual(stats.margin("wake_ion_density_over_inlet", 0.01, 60000), 0.0005)
        self.assertEqual(stats.margin("wake_ion_density_over_inlet", 0.1, 60000), 0.003)
        self.assertEqual(stats.margin("wake_electron_temperature_K", 50000, 60000), 2500)
        self.assertEqual(stats.margin("wake_electron_temperature_K", 70000, 60000), 3000)

    def test_independent_forecast_matches_review_examples(self):
        self.assertAlmostEqual(stats.student_critical(7), 4.59463820, places=7)
        self.assertAlmostEqual(stats.student_critical(63), 3.14963028, places=7)
        self.assertEqual(stats.forecast(0.178, 0.05, 0)["projected_pairs"], 1502)
        self.assertEqual(stats.forecast(0.018, 0.01, 0)["projected_pairs"], 388)
        self.assertEqual(stats.forecast(0.0182, 0.01, 0)["projected_pairs"], 397)
        self.assertEqual(stats.forecast(0, 0.01, 0)["status"], "SKIPPED")
        self.assertEqual(stats.forecast(0.0182, 0.01, 0.005)["status"], "SKIPPED")


if __name__ == "__main__":
    unittest.main(verbosity=2)
