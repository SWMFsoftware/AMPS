"""Analytical controls for the full-orbit cell velocity decomposition."""
import unittest
import numpy as np

from fo_wind_cell_energy import contrast, partition


class CellEnergyTests(unittest.TestCase):
    def test_cold_cells_and_common_boost(self):
        # Three cold markers of unequal represented mass form two
        # counterstreaming cells plus an empty cell. The projected velocity
        # difference is (4,4,0), so the between-cell parallel AND transverse
        # energies are ½ M1 M2/(M1+M2) * 16 = 6 in our test units.
        rows = np.array([[1, 1, 3, 4, 0, 0, 0], [2, 3, -1, 0, 0, 0, 0],
                         [0, 0, 0, 0, 0, 0, 0]], dtype=float)
        mass, count, momentum, energy = partition(rows)
        self.assertEqual((mass, count), (4, 3))
        np.testing.assert_allclose(momentum, [0, 4, 0])
        np.testing.assert_allclose(energy, [[0, 2], [6, 6], [0, 0]])
        rows[:2, 2:5] += [11, -4, 2]
        boosted = partition(rows)[-1]
        np.testing.assert_allclose(boosted[1:], energy[1:])
        np.testing.assert_allclose(boosted[0], [242, 26])

    def test_same_mean_with_internal_spread(self):
        # In each cell two equal-weight markers straddle (0,1,0) by
        # ±(sqrt(3),sqrt(3),0). This produces the SAME total energy and
        # momentum as the cold case, with all spread inside the cells.
        rows = np.array([[2, 1, 0, 1, 0, 3, 3], [2, 3, 0, 1, 0, 9, 9]])
        result = partition(rows)[-1]
        expected = np.array([[0, 2], [0, 0], [6, 6]])
        np.testing.assert_allclose(result, expected)
        swapped = result[[0, 2, 1]]
        np.testing.assert_allclose(swapped.sum(axis=0), expected.sum(axis=0))
        self.assertFalse(np.allclose(swapped, expected))

    def test_population_guards(self):
        valid = np.array([[1, 1, 0, 0, 0, 0, 0]], dtype=float)
        for column, value in ((0, .5), (0, 0), (1, -1), (2, np.nan), (5, -1), (6, 1)):
            broken = valid.copy()
            broken[0, column] = value
            with self.assertRaises(ValueError):
                partition(broken)

    def test_resolved_onset_and_cancelling_spread(self):
        # Do not divide by a net difference beneath the absolute two-arm
        # accounting bound. The signed parts may still be well resolved.
        left = np.zeros((3, 2, 3, 2))
        left[1, 0, 1, 0] = 1e-12
        left[2, 0, 1:, 0] = [1., -1.]
        report = contrast(left, np.zeros_like(left), 1e-10)
        self.assertEqual(report['onset'][0][1][0], 2)
        self.assertIsNone(report['within_fraction_of_spread'][0][0])
