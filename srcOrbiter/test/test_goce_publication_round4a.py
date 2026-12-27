"""Check equal-exposure pairing and conditional t sizing for GOCE Round 4A."""

import math
from pathlib import Path
import sys
import unittest

from scipy.stats import t

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round4a import paired_force, sized_count


def fixture(count):
    return [dict(window_iterations=1000, moves_exposed=1000,
                 first_move_1_based=1575 + i * 1000, last_move_1_based=2574 + i * 1000,
                 deceleration_um_s2=float(i)) for i in range(count)]


class LateReferenceTests(unittest.TestCase):
    def test_disjoint_late_reference_and_missing_window(self):
        self.assertAlmostEqual(paired_force(fixture(6), (4, 5), (1, 2, 3)), 2.5)
        self.assertAlmostEqual(paired_force(fixture(7), (4, 5, 6), (1, 2, 3)), 3.0)
        self.assertIsNone(paired_force(fixture(6), (4, 5, 6), (1, 2, 3)))
        self.assertIsNone(paired_force(fixture(4), (4, 5), (1, 2, 3)))

    def test_wrong_late_exposure_rejected(self):
        windows = fixture(6)
        windows[5]["window_iterations"] = 1001
        with self.assertRaisesRegex(ValueError, "Wrong native exposure for W5"):
            paired_force(windows, (4, 5), (1, 2, 3))

    def test_sizing_finds_smallest_qualifying_width(self):
        sigma, target, alpha = 0.04, 0.015, 0.05
        n = sized_count(sigma, target, alpha)
        self.assertLessEqual(t.ppf(.975, n - 1) * sigma / math.sqrt(n), target)
        self.assertGreater(t.ppf(.975, n - 2) * sigma / math.sqrt(n - 1), target)
        self.assertGreater(sized_count(sigma, target, alpha / 3), n)
        self.assertIsNone(sized_count(sigma, 0, alpha))


if __name__ == "__main__":
    unittest.main()
