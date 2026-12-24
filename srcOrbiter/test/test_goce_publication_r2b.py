"""Offline checks of the frozen V4 run design and statistical transformations."""

from collections import Counter
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import goce_publication_r2b as campaign
import goce_publication_r2b_analysis as analysis
import goce_publication_r2b_finalize as finalizer


class SlabRound2Test(unittest.TestCase):
    def test_schedule_covers_all_cells_and_balances_cpus(self):
        jobs = list(campaign.schedule())
        self.assertEqual(len(jobs), 192)
        self.assertEqual(Counter(name for name, _, _ in jobs), dict.fromkeys({n for n, _, _ in jobs}, 8))
        self.assertEqual(Counter(cpu for _, _, cpu in jobs), {12: 64, 13: 64, 14: 64})
        for first in range(0, len(jobs), 3):
            self.assertEqual(set(cpu for _, _, cpu in jobs[first:first + 3]), set(campaign.CPUS))

    def test_deck_edit_is_only_the_seed_and_requires_one_match(self):
        deck = b"# input with trailing spaces\r\n    seed  = 5  \r\n  quantity = 5\r\n"
        expected = b"# input with trailing spaces\r\n    seed  = 7  \r\n  quantity = 5\r\n"
        self.assertEqual(campaign.seed_deck(deck, 5, 7), expected)
        with self.assertRaisesRegex(ValueError, "exactly one"):
            campaign.seed_deck(deck, 6, 7)
        with self.assertRaisesRegex(ValueError, "exactly one"):
            campaign.seed_deck(deck + b"seed = 5\n", 5, 7)

    def test_oxygen_is_subtracted_from_the_dependent_total(self):
        sd = {analysis.OXYGEN: 3, "non_O": 4, "total": 5}
        self.assertEqual(analysis.standardized(6, 10, sd), [2.0, 1.0])
        self.assertEqual(analysis.standardized(-6, -2, sd), [-2.0, 1.0])

    def test_joint_signed_location_detects_opposing_stratum_means(self):
        shape = (len(analysis.STRATA), len(analysis.SPEEDS), analysis.REPLICATES, 2)
        values = np.zeros(shape)
        effects = 3.0 * (-1)**np.arange(len(analysis.STRATA))
        values[:, 1, :, 0] = effects[:, None]
        values[:, 1, :, 1] = -effects[:, None]
        self.assertAlmostEqual(float(values.mean()), 0)
        result = analysis.inference(values, draws=999)
        self.assertTrue(result["signed_location"]["reject"])
        self.assertFalse(result["increased_dispersion"]["reject"])
        self.assertEqual(result, analysis.inference(-values, draws=999))

    def test_centered_dispersion_is_invariant_to_speed_specific_fixed_bias(self):
        shape = (len(analysis.STRATA), len(analysis.SPEEDS), analysis.REPLICATES, 2)
        values = np.zeros(shape)
        values[:, 1, 0::2] = -2
        values[:, 1, 1::2] = 2
        offset = np.arange(3)[None, :, None, None] * 16
        np.testing.assert_array_equal(analysis.pair_scores(values), analysis.pair_scores(values + offset))
        result = analysis.inference(values, draws=999)
        self.assertTrue(result["increased_dispersion"]["reject"])
        self.assertFalse(result["signed_location"]["reject"])

    def test_holm_preserves_original_order_and_step_down_increase(self):
        np.testing.assert_allclose(analysis.holm([0.02, 0.01]), [0.02, 0.02])
        np.testing.assert_allclose(analysis.holm([0.03, 0.20]), [0.06, 0.20])
        np.testing.assert_allclose(analysis.holm([0.05, 0.70, 0.06]), [0.15, 0.70, 0.15])

    def test_missing_or_nonfinite_realizations_block_inference(self):
        shape = (len(analysis.STRATA), len(analysis.SPEEDS), analysis.REPLICATES, 2)
        values = np.zeros(shape)
        for candidate in (values[:, :, :-1], np.full(shape, np.nan)):
            with self.assertRaisesRegex(ValueError, "full, finite, balanced"):
                analysis.inference(candidate, draws=999)

    def test_pending_audit_emits_no_scoring_or_plot(self):
        counts = {"PASS": 0, "FAIL": 0, "ERROR": 0, "PENDING": 192}
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            (root / "plan.json").write_text("{}")
            with patch.object(analysis, "rows_and_audit", return_value=([], counts, {})):
                destination = root / "audit"
                result = analysis.report(root, {}, destination)
                self.assertEqual(result["inference_status"], "PENDING")
                self.assertNotIn("endpoints", result)
                self.assertEqual([p.name for p in destination.iterdir()], ["report.json"])

    def test_finalizer_refuses_nonrendering_source_change(self):
        with tempfile.TemporaryDirectory() as scratch:
            source = Path(scratch) / "original.py"
            compatible = Path(scratch) / "compatible.py"
            source.write_bytes(finalizer.FROZEN_LAYOUT + b"\nALPHA = 0.05\n")
            compatible.write_bytes(finalizer.COMPATIBLE_LAYOUT + b"\nALPHA = 0.05\n")
            finalizer.verify_compatible(source, compatible)
            compatible.write_bytes(finalizer.COMPATIBLE_LAYOUT + b"\nALPHA = 0.1\n")
            with self.assertRaisesRegex(ValueError, "only in the Matplotlib layout"):
                finalizer.verify_compatible(source, compatible)

    def test_recovery_preserves_a_scientific_failure(self):
        with tempfile.TemporaryDirectory() as scratch:
            output = Path(scratch)
            trial = dict(path="case")
            path = output / trial["path"]
            attempt = path / "attempt-001"
            attempt.mkdir(parents=True)
            archived = attempt / "receipt.json"
            archive_bytes = b'{"status":"FAIL","seed":2016180001}\n'
            archived.write_bytes(archive_bytes)
            # A session may close between archiving the attempt receipt and
            # publishing its top-level pointer. Rebuild only the pointer.
            with patch.object(campaign, "do_run") as native:
                campaign.run_trial(output, trial, {}, "digest", retry=True)
                native.assert_not_called()
            self.assertEqual(archived.read_bytes(), archive_bytes)
            self.assertEqual(campaign.load(path / "result.json")["status"], "FAIL")
            self.assertFalse((path / "attempt-002").exists())

    def test_final_renderer_writes_png_and_eps(self):
        shape = (len(analysis.STRATA), len(analysis.SPEEDS), analysis.REPLICATES, 2)
        example = np.arange(np.prod(shape), dtype=float).reshape(shape) / 100
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            analysis.make_figure(root, example)
            self.assertTrue((root / "v4-speed-contrast.png").read_bytes().startswith(b"\x89PNG"))
            self.assertTrue((root / "v4-speed-contrast.eps").read_bytes().startswith(b"%!PS-Adobe"))


if __name__ == "__main__":
    unittest.main()
