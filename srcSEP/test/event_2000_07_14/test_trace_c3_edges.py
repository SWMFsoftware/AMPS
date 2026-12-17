"""Analytic controls for the independent optical edge measurements."""

import unittest

import numpy as np
from scipy.special import erfc

from trace_c3_edges import MIN_PAIR_SEPARATION_RSUN, derivative, inspect_profile


class TraceC3Edges(unittest.TestCase):
    def setUp(self):
        self.radius = np.linspace(4., 26., 441)
        # Two inward-bright steps of different amplitudes. Their derivative
        # centres are known independently of either analysis scale.
        self.brightness = (2.*erfc((self.radius-10.)/.15) +
                           .3*erfc((self.radius-14.)/.15))
        self.quiet = 1.e-3*np.sin(self.radius)

    def test_double_edge_and_brightness_order(self):
        edges, pairs = inspect_profile(
            self.radius, .7*self.brightness, self.brightness, self.quiet)
        self.assertEqual([row["projected_rsun"] for row in edges], [10., 14.])
        self.assertEqual(len(pairs), 1)
        self.assertGreater(pairs[0]["projected_separation_rsun"], MIN_PAIR_SEPARATION_RSUN)
        self.assertLess(pairs[0]["outer_to_inner_brightness"], .2)

    def test_missing_independent_background_edge(self):
        edges, pairs = inspect_profile(
            self.radius, np.zeros_like(self.brightness), self.brightness, self.quiet)
        self.assertEqual((edges, pairs), ([], []))

    def test_mask_cannot_generate_an_edge(self):
        masked = np.ones_like(self.radius)
        masked[(self.radius > 9.) & (self.radius < 11.)] = np.nan
        d = derivative(masked, self.radius[1]-self.radius[0], sigma=6.)
        self.assertTrue(np.isnan(d[(self.radius > 8.2) & (self.radius < 11.8)]).all())
        self.assertLess(np.nanmax(np.abs(d)), 1.e-12)
        edges, pairs = inspect_profile(self.radius, masked, masked, self.quiet)
        self.assertEqual((edges, pairs), ([], []))


if __name__ == "__main__":
    unittest.main()
