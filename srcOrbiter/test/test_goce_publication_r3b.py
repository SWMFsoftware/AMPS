"""Regression checks for the archived slab diagnostic's variance accounting."""

import math
import unittest

import numpy as np

from goce_publication_r3b import (cell_summary, mixture_covariance, pooled_summary, scale_interval,
                                  sum_non_oxygen)
from goce_slab_integration import OXYGEN
import goce_drifting_slab as slab


def eight_runs(case, force_scale, residual_offset=0):
    """Independent test values with a known negative cross covariance."""
    results = []
    for i in range(8):
        count = force_scale * (i - 3.5)
        impulse = -0.5 * count
        results.append(dict(case=case, gas=OXYGEN, wall="dria", angle_deg=45,
                            speed=2, steady_N=100*force_scale, steady_se_N=2*force_scale,
                            native_se_N=force_scale, count_variance_fraction=0.8,
                            drag_residual_N=count+impulse+residual_offset,
                            count_N=count, impulse_N=impulse))
    return results


class SlabScatterTests(unittest.TestCase):
    def test_cell_variance_keeps_cross_covariance_and_removes_fixed_mean(self):
        report = cell_summary(eight_runs("a", 1, 21.0))
        self.assertAlmostEqual(report["residual_mean_N"], 21.0)
        self.assertAlmostEqual(report["observed_variance_N2"], 1.5)
        self.assertAlmostEqual(report["observed_count_over_oracle"], 1.5)
        self.assertAlmostEqual(report["observed_impulse_over_oracle"], 0.375)
        self.assertAlmostEqual(report["observed_twice_covariance_over_oracle"], -1.5)
        self.assertAlmostEqual(report["observed_over_native"], 1.5)
        self.assertAlmostEqual(report["observed_over_oracle"], 0.375)

    def test_equal_cell_scatter_uses_oracle_units_within_each_cell(self):
        a = cell_summary(eight_runs("a", 1, 3))
        b = cell_summary(eight_runs("b", 50, -50))
        report = pooled_summary([a, b], OXYGEN, "all")
        self.assertEqual(report["runs"], 16)
        self.assertAlmostEqual(report["equal_cell_mean_residual_pct"], 1.0)
        self.assertAlmostEqual(report["mean_within_cell_variance_ratio_oracle"], 0.375)
        self.assertAlmostEqual(report["conditional_df"], 14)
        np.testing.assert_allclose(
            [report["conditional_low95"], report["conditional_high95"]],
            scale_interval(0.375, 14))

    def test_non_oxygen_combines_disjoint_species_in_dimensional_units(self):
        native = {gas: {"sigma_drag_N": 5} for gas in slab.MASS}
        rows = [dict(gas=gas, hits=12, expected_steady_hits=10, measured_N=4.3, steady_N=4,
                     count_N=0.8, impulse_N=-0.5, steady_se_N=2, count_variance_fraction=0.4)
                for gas in slab.MASS]
        row = sum_non_oxygen(native, rows)
        self.assertEqual(row["hits"], 72)
        self.assertAlmostEqual(row["steady_N"], 24.0)
        self.assertAlmostEqual(row["count_N"]+row["impulse_N"], row["measured_N"]-row["steady_N"])
        self.assertAlmostEqual(row["steady_se_N"], math.sqrt(24))
        self.assertAlmostEqual(row["native_se_N"], math.sqrt(150))

    def test_refuses_an_incomplete_cell(self):
        with self.assertRaisesRegex(ValueError, "replicate count"):
            cell_summary(eight_runs("a", 1)[:-1])

    def test_mixture_covariance_uses_paired_seeds(self):
        oxygen = [dict(seed=i, drag_residual_N=i, steady_se_N=1) for i in range(8)]
        other = [dict(seed=i, drag_residual_N=-i/2, steady_se_N=math.sqrt(3)) for i in range(8)]
        total = [dict(seed=i, drag_residual_N=i/2, steady_se_N=2) for i in range(8)]
        row = mixture_covariance("a", oxygen, other[::-1], total)
        self.assertAlmostEqual(row["twice_O_non_O_covariance_over_mixture_oracle"], -1.5)
        self.assertAlmostEqual(row["total_variance_over_mixture_oracle"], 0.375)
        other[0]["seed"] = 8
        with self.assertRaisesRegex(ValueError, "same eight seeds"):
            mixture_covariance("a", oxygen, other, total)


if __name__ == "__main__":
    unittest.main()
