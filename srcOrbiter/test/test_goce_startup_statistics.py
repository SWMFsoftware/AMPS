"""Check the GOCE seed-level startup and scatter analysis contracts."""

import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_burn_in import REQUEST, SCHEDULE
from goce_startup_pilot import PILOT_REQUEST, PILOT_SCHEDULE, prefix_identity, replace_selected
from goce_startup_statistics import (contrast, covariance_partition, holm,
                                    prospective_detect_n, prospective_scatter_n,
                                    sign_flip_probability, summarize_attribution)


class StartupStatisticsTest(unittest.TestCase):
    def test_legacy_paired_screen_and_exact_seed_signs(self):
        self.assertEqual(sign_flip_probability(np.ones(8)), 2 / 256)
        self.assertEqual(sign_flip_probability(np.zeros(8)), 1.0)
        base = 10 * np.arange(8)
        changes = np.array([-2, -1, 0, 1, 2, 2, 2, 6])
        summary = contrast(base + changes, base)
        self.assertAlmostEqual(summary["difference_mean"], changes.mean())
        self.assertAlmostEqual(summary["paired_se"], changes.std(ddof=1) / math.sqrt(8))
        self.assertAlmostEqual(summary["leave_one_out_mean_min"], (changes.sum() - 6) / 7)
        self.assertAlmostEqual(summary["leave_one_out_mean_max"], (changes.sum() + 2) / 7)
        self.assertEqual((summary["n_negative"], summary["n_positive"]), (2, 5))

    def test_holm_preserves_order_and_bounds(self):
        np.testing.assert_allclose(holm([0.18, 0.01, 0.2, 0.04]), [0.36, 0.04, 0.36, 0.12])
        np.testing.assert_allclose(holm([0.9, 1.0]), [1.0, 1.0])

    def test_variance_partition_distinguishes_positive_and_negative_covariance(self):
        a = np.array([-3.0, -1.0, 1.0, 3.0])
        # The chosen native variances match every marginal empirical variance.
        variances = np.full((len(a), 3), a.var(ddof=1))
        positive, _ = covariance_partition(np.column_stack((a, a, a)), variances)
        negative, _ = covariance_partition(np.column_stack((a, -a, a)), variances)
        self.assertAlmostEqual(positive["marginal_to_native"], 1.0)
        self.assertAlmostEqual(positive["cross_window_to_native"], 2.0)
        self.assertAlmostEqual(positive["empirical_to_native"], 3.0)
        self.assertAlmostEqual(negative["cross_window_to_native"], -2/3)
        self.assertAlmostEqual(negative["empirical_to_native"], 1/3)

    def test_species_are_summed_within_seed(self):
        rows = [dict(case="fixture", window=1, seed=seed, species=species,
                     delta_hits_per_move=value, count_um_s2=value, mean_impulse_um_s2=value)
                for seed, x in enumerate((1, 2, 3)) for species, value in (("O", x), ("He", -x))]
        summary = summarize_attribution(rows)
        pooled = [row for row in summary if row["species"] == "TOTAL"]
        self.assertEqual(len(pooled), 3)
        self.assertTrue(all(row["difference_mean"] == row["paired_se"] == 0 for row in pooled))

    def test_prospective_power(self):
        # The alternatives are fixed to make implementation errors visible.
        self.assertEqual(prospective_detect_n(0.75), 20)
        self.assertEqual(prospective_detect_n(0.375), 71)
        self.assertEqual(prospective_scatter_n(0.212), 12)
        self.assertEqual(prospective_scatter_n(2.388), 24)

    def test_extended_schedule_keeps_sampling_before_move_and_deck_identity(self):
        self.assertEqual(PILOT_SCHEDULE, SCHEDULE + (1000, 1000))
        self.assertEqual(sum(PILOT_SCHEDULE) - 1, 7574)
        self.assertEqual(PILOT_REQUEST, REQUEST + 2000)
        original = f"    iterations = {REQUEST}\n      seed = 123456\n      characteristic_speed_m_s = 10800\n"
        self.assertEqual(replace_selected(original, 123456, 2015800000),
                         f"    iterations = {PILOT_REQUEST}\n      seed = 2015800000\n      characteristic_speed_m_s = 10800\n")
        with self.assertRaises(ValueError):
            replace_selected(original, 123457, 2015800000)

    def test_prefix_replay_reports_first_differing_record(self):
        full = b'{"output":0}\n{"output":1}\n{"output":2}\n'
        result = prefix_identity(b'{"output":0}\n{"output":1}\n', full, 2)
        self.assertEqual(result, dict(records_compared=2, first_different_record_1_based=None))
        result = prefix_identity(b'{"output":0}\n{"output":3}\n', full, 2)
        self.assertEqual(result["first_different_record_1_based"], 2)
        with self.assertRaises(ValueError):
            prefix_identity(b'{"output":0}\n{"output":1', full, 2)


if __name__ == "__main__":
    unittest.main()
