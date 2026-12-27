"""Check force-projection signs and preserve gaps in the development comparison."""

from pathlib import Path
import sys
import unittest

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tool"))
from goce_round4_comparison import PAIRS, WALLS, arrays, projection


class DevelopmentComparisonTests(unittest.TestCase):
    def test_gas_on_body_sign_and_units(self):
        # Algebraic fixture. These numbers are not flight data.
        self.assertAlmostEqual(projection([-0.015, 0.01, 0], [1, 0, 0], 1000), 15)
        with self.assertRaises(ValueError):
            projection([-0.015, 0.01, 0], [2, 0, 0], 1000)

    def test_time_weights_and_pair_specific_relative_error(self):
        # Supply deterministic test inputs to catch pair mixing and
        # multiplication by samples with no time support.
        rows = [dict(case=c, utc=f"2013-10-28T0{i}:00:00+00:00",
                     ccd_14_signed_um_s2=a, ccd_36_signed_um_s2=b)
                for i, (c, a, b) in enumerate((("a", -4, -6), ("b", -2, -3), ("c", 0, -7)))]
        model = {(w, r["case"]): 5.0 for w in WALLS for r in rows}
        stats, all_times = arrays(rows, model, np.array([2., 1., 0.]))
        self.assertEqual(len(stats), len(PAIRS)*len(WALLS))
        self.assertAlmostEqual(stats[0]["mean_residual_um_s2"], 5/3)
        self.assertAlmostEqual(stats[1]["mean_residual_um_s2"], 0)
        self.assertEqual(all_times[2]["relative_error_percent"], "")
        self.assertAlmostEqual(all_times[1]["relative_error_percent"], 150)


if __name__ == "__main__":
    unittest.main()
