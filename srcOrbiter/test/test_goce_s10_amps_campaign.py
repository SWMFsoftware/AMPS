"""Local checks on the high-statistics slab estimator and exposure guards."""

import copy
import unittest

import numpy as np
from scipy.stats import ttest_ind

import goce_s10_amps_campaign as runs
import goce_s10_amps_report as reader


class CampaignTests(unittest.TestCase):
    def test_roster_and_exposure(self):
        # Output 0 includes a slot before the first solver move. All
        # subsequent windows are complete, non-overlapping intervals.
        self.assertEqual(sum(runs.WINDOWS[:6])-1, 1574)
        self.assertEqual(runs.WINDOWS[6:], [1000]*17)
        self.assertEqual(len(runs.ROSTER), 512)
        self.assertEqual(len(set(runs.ROSTER)), 512)
        self.assertTrue(set(runs.ROSTER).isdisjoint(reader.sparta.REPLICATION))

    def test_independent_uncertainties(self):
        a = np.array([1., 2., 3., 6.])
        b = np.array([-1., 1., 4., 5., 7.])
        result = reader.welch(a, b)
        self.assertAlmostEqual(result["mean"], a.mean()-b.mean())
        self.assertAlmostEqual(result["mean"]/result["se"],
                               ttest_ind(a, b, equal_var=False).statistic)
        self.assertAlmostEqual((result["low95"]+result["high95"])/2, result["mean"])
        with self.assertRaises(ValueError):
            reader.welch(np.zeros(4), np.ones(4))

    def test_force_integrity(self):
        # Arithmetic fixture for corrupt-record tests. No archive or
        # observational data enter these dimensionless test identities.
        row = dict(schema="test", frame="test", runtime_input={}, inflow={},
                   gas_surface_interaction={}, output_number=6, sample_length_iterations=1000,
                   mpi_processes=1, openmp_threads_per_process=1, random_seed=dict(run_seed=1),
                   species=[dict(name="O_NRLMSIS", hits=2, force_N=[-3., 0., 0.])],
                   total=dict(hits=2, hit_counter=2, force_N=[-3., 0., 0.], drag_N=3.,
                              sigma_drag_N=1., force_covariance_N2=np.eye(3).tolist(),
                              momentum_rate_sum_N=[-3000., 0., 0.]))
        row["total"]["hit_rate_s-1"] = 2.
        parts = dict(output_number=6, sample_length_iterations=1000,
                     total=dict(normal_force_N=[-2., 1., 0.], tangential_force_N=[-1., -1., 0.],
                                gas_translational_power_W=-4., wall_translational_power_W=4.))
        args = (parts, row, 1, 6, 1000, 1000., np.array([-1., 0., 0.]))
        f, h, sigma = reader.checked_window(row, *args)
        np.testing.assert_array_equal(f, [-3., 0., 0., 3.])
        self.assertEqual((h, sigma), (2, 1.))
        for field, value in (("hit_counter", 3), ("hit_rate_s-1", 3.),
                             ("drag_N", -3.), ("sigma_drag_N", 0.1)):
            changed = copy.deepcopy(row)
            changed["total"][field] = value
            with self.assertRaises(ValueError):
                reader.checked_window(changed, *args)


if __name__ == "__main__":
    unittest.main()
