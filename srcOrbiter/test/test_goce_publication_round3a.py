"""Check covariance propagation for matched GOCE sampling windows."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round3a import matched_four, metrics


class WholeTrajectoryUncertaintyTests(unittest.TestCase):
    def test_negative_covariance_reduces_pool_variability(self):
        fluctuation = np.array([-1.0, 0.0, 1.0])
        values = 10 + np.column_stack([fluctuation, fluctuation, -fluctuation, fluctuation])
        weights = np.array([0, 1 / 3, 1 / 3, 1 / 3])
        result = metrics(values, np.ones_like(values), weights, np.random.default_rng(5), 99)
        self.assertAlmostEqual(result["empirical_full_variance_um2_s4"], 1 / 9)
        self.assertAlmostEqual(result["empirical_diagonal_um2_s4"], 1 / 3)
        self.assertAlmostEqual(result["empirical_off_diagonal_um2_s4"], -2 / 9)
        self.assertAlmostEqual(result["empirical_full_to_native"], 1 / 3)

    def test_paired_difference_removes_common_seed_shift(self):
        fluctuation = np.array([-1.0, 0.0, 1.0])
        values = 10 + fluctuation[:, None] + np.arange(4)[None, :]
        result = metrics(values, np.ones_like(values), np.array([-1, 1, 0, 0]),
                         np.random.default_rng(5), 99)
        self.assertEqual(result["mean_um_s2"], 1.0)
        self.assertEqual(result["sd_um_s2"], 0.0)
        self.assertEqual(result["empirical_diagonal_um2_s4"], 2.0)
        self.assertEqual(result["empirical_off_diagonal_um2_s4"], -2.0)
        self.assertEqual(result["full_to_native_bootstrap_95_high"], 0.0)

    def test_window_exposure_checks_mover_counts_and_indices(self):
        windows = [
            dict(window_iterations=1000, moves_exposed=1000,
                 first_move_1_based=1575 + 1000 * i, last_move_1_based=2574 + 1000 * i)
            for i in range(5)
        ]
        self.assertEqual(matched_four(windows), windows[:4])
        windows[3]["first_move_1_based"] += 1
        with self.assertRaisesRegex(ValueError, "Unexpected W3 native exposure"):
            matched_four(windows)


if __name__ == "__main__":
    unittest.main()
