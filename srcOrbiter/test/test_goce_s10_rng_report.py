"""Arithmetic checks for engine and schedule contrasts on paired decks."""

import unittest

import numpy as np

import goce_s10_rng_report as report
from goce_s10_seed_audit import key


class EngineComparisonTests(unittest.TestCase):
    def test_rank_zero_states(self):
        # These are the two logged rank-zero reset integers for the
        # aliased factorial cases. Distinct integers can agree in the
        # reduced state used to build the subtractive generator's table.
        self.assertEqual(key(1671487103), 509683705)
        self.assertEqual(key(671487103), 509683705)
        self.assertNotEqual(key(671487104), key(671487103))
        for invalid in (-1, 0, 2147483647):
            with self.assertRaises(ValueError):
                key(invalid)

    def test_within_deck_interactions(self):
        # An arithmetic identity on small matrices. Deck offsets are
        # different across engines but cancel in the schedule change.
        # This tests the code that forms paired residuals, without a
        # stochastic solver, scientific observations or external files.
        native, mt = report.ENGINES
        data = {}
        for order in report.probe.ORDERS:
            data[native, order] = np.arange(12).reshape(4, 3)
            data[mt, order] = np.arange(12, 24).reshape(4, 3)
        data[native, "swap_tangent"][:, 1] += [3, 3, 2, 2]
        data[mt, "swap_tangent"][:, 1] += [1, 1, 2, 2]
        rows = report.contrasts(data, np.array([0., 1., 2.]), [[0, 1], [2], [3]])
        self.assertEqual(len(rows), 42)
        by_test = {(r["contrast"], r["order"], r["component"]): r for r in rows}
        self.assertEqual(len(by_test), 42)
        y = by_test["schedule_interaction", "swap_tangent", "Y"]
        # The paired changes are (2,2,0,0). Group residual sums are
        # (2,-1,-1), so the small-sample cluster SE is 3/4.
        self.assertEqual(y["mean"], 1)
        self.assertAlmostEqual(y["se"], .75)
        self.assertEqual(by_test["native_minus_mt", "swap_tangent", "Y"]["mean"], -11)
        self.assertEqual(by_test["mt_minus_analytic", "native_order", "X"]["mean"], 16.5)
        for label in ("schedule_interaction", "mt_schedule_change"):
            x = by_test[label, "swap_tangent", "X"]
            self.assertEqual((x["mean"], x["se"], x["holm_p"]), (0., 0., 1.))


if __name__ == "__main__":
    unittest.main()
