"""Check matched exposure and force contrast arithmetic."""

import unittest

import numpy as np
from scipy.stats import ttest_ind

import goce_common_force as common
import goce_sparta_half_step as half
import goce_time_step_report as report


class TimeStepTests(unittest.TestCase):
    def test_deck_changes_only_exposure_controls_and_seed(self):
        state = dict(dt_s=2.5e-6, box_m=[-1, 1, -2, 2, -3, 3],
                     gas_temperature_k=293, wall_temperature_k=300,
                     velocity=[-5200, 400, 200], number_density_m3=1e14,
                     cll_tangential_momentum_accommodation=.5, cll_normal_energy_accommodation=.76,
                     reservoir={"weight": 1.5e11})
        a, b = (x.splitlines() for x in (common.sparta_deck(state, 7), half.deck(state, 8)))
        changed = [x.split()[0] for x, y in zip(a, b) if x != y]
        self.assertEqual(changed, ["seed", "timestep", "stats", "run", "fix", "fix", "run"])
        self.assertEqual(half.BURN, 2*common.BURN)
        self.assertEqual(half.WINDOW, 2*common.BLOCK)

    def test_four_independent_cohorts(self):
        # Force values here test arithmetic only.
        x = np.arange(32, dtype=float).reshape(8, 4)
        groups = {"a": x+15, "b": x*2, "c": x/2, "d": x/3}
        terms = (("a", 1), ("b", -1), ("c", -1), ("d", 1))
        two = report.contrast(groups, terms[:2])
        np.testing.assert_allclose(two["standardized"],
                                   ttest_ind(groups["a"], groups["b"], equal_var=False).statistic)
        four = report.contrast(groups, terms)
        np.testing.assert_allclose(four["delta_N"], sum(k*groups[n].mean(0) for n,k in terms))
        np.testing.assert_allclose(four["se_N"]**2, sum(groups[n].var(0, ddof=1)/8 for n,_ in terms))


if __name__ == "__main__":
    unittest.main()
