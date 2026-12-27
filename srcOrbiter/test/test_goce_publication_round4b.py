"""Tests for density and composition reweighting at fixed reference state."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round4b import (CASES, SPECIES, TRACKED_DECK, coefficients, derive,
                                      mixtures, weighted_difference)


class FixedStateSensitivityTests(unittest.TestCase):
    def test_mixture_scaling_uses_mass_fractions(self):
        mass = np.array([2., 4.])
        initial = np.array([1., 1.])
        targets = np.array([[1., 1.], [1., 2.], [0., 4.]])
        scales = coefficients(targets, mass, initial)
        np.testing.assert_allclose(scales["density_and_composition"], targets)
        np.testing.assert_allclose(scales["composition"] @ mass, initial @ mass)
        np.testing.assert_allclose(scales["composition"] * scales["density"], targets)
        np.testing.assert_allclose(scales["density"][:, 0], [1., 10/6, 16/6])

    def test_covariance_preserves_anticorrelated_species(self):
        first = np.array([1., 2., 3., 4.])
        value = np.column_stack([first, 5. - first])
        self.assertEqual(weighted_difference(value, np.ones(2))["paired_se"], 0.)
        difference = weighted_difference(value, np.array([1., -1.]))
        self.assertAlmostEqual(difference["difference_mean"], 0.)
        self.assertAlmostEqual(difference["paired_se"], np.std(first, ddof=1))

    def test_documented_mixture_roster_and_missing_case(self):
        text = TRACKED_DECK.read_text()
        rows = mixtures(text)
        self.assertEqual(tuple(r["case"] for r in rows), CASES)
        self.assertEqual(rows[0]["utc"], "2013-10-28T21:02:20.192835+00:00")
        with self.assertRaisesRegex(ValueError, "roster"):
            mixtures(text.replace("two-orbits-001", "two-orbits-051"))

    def test_density_changes_force_and_cancels_in_area(self):
        n = np.arange(1., len(SPECIES)+1.)
        rows = [dict(case=case, utc="test state", number_densities=n*(1+i/100))
                for i, case in enumerate(CASES)]
        value = np.tile(np.arange(1., len(SPECIES)+1.)[None, :, None], (3, 1, 3))
        state = dict(mass_kg=np.ones(len(SPECIES)), native_number=n, density_kg_m3=n.sum())
        scenarios, _, _, _, _ = derive({"001": value}, rows, {"001": state})
        index = {(r["case"], r["quantity"], r["scenario"]): r for r in scenarios}
        end = "two-orbits-050"
        self.assertAlmostEqual(index[end, "drag_N", "density"]["change_pct"], 49.)
        self.assertEqual(index[end, "drag_area_m2", "density"]["change_pct"], 0.)
        self.assertAlmostEqual(index[end, "drag_N", "composition"]["change_pct"], 0.)


if __name__ == "__main__":
    unittest.main()
