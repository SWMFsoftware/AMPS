#!/usr/bin/env python3
"""Independent geometry and finite-time checks of the GOCE first-hit bound."""

from itertools import product
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_direct_startup import direct_bounds, envelopes


class DirectStartupTests(unittest.TestCase):
    def test_skew_tetrahedron(self):
        # With an oblique facet the flux cannot be reconstructed by taking
        # only the incoming face of the outer box. Compare the envelope
        # against the exact unshadowed panel sum for both signs of every
        # velocity component, including grazing and zero velocity.
        vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        hull = vertices[[[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]]
        extent, area = envelopes(hull, [[-2, -2, -2], [4, 4, 4]])
        np.testing.assert_array_equal(extent, [4, 4, 5])
        np.testing.assert_array_equal(area, [3, 1.5, 1])
        for x, y, z in product((-3., 0., 3.), repeat=3):
            flux = max(3*x, 0) + max(1.5*y, 0) + max(z, 0) + max(-3*x-1.5*y-z, 0)
            self.assertLessEqual(flux, np.abs([x, y, z]) @ area)

    def test_point_plate_against_exact_empty_cube(self):
        # A unit test-area element at the origin receives molecules with
        # v_x>0. At t, a missing first arrival in a cube of half-width 1
        # has 0<v_x<1/t, |v_y|<1/t and |v_z|<1/t. Set m=k=T=n=1 in
        # consistent test units. Analytic flux and normal recoil integrate
        # the truncated Gaussian, independently of the envelope construction.
        times = np.array([0.5, 1., 2., 4.])
        cap = 1/times
        for drift in (-2., 0., 2.):
            upper, force = direct_bounds([1]*3, [1, 0, 0], times, [drift, 0, 0], 1, 1, 1, 1, 1, 1)
            p = ndtr(cap-drift) - ndtr(-drift)
            at_zero = math.exp(-drift**2/2) / math.sqrt(2*math.pi)
            at_cap = np.exp(-0.5*(cap-drift)**2) / math.sqrt(2*math.pi)
            first = drift*p + at_zero - at_cap
            second = drift*first + p - cap*at_cap
            sides = (2*ndtr(cap)-1)**2
            self.assertTrue(np.all(0 < first*sides))
            self.assertTrue(np.all(first*sides <= upper))
            self.assertTrue(np.all((second + math.sqrt(math.pi/2)*first)*sides <= force))
            self.assertTrue(np.all(np.diff(force) < 0))

    def test_dria_scaling_and_sign(self):
        # Reversing the incident stream leaves the symmetric bound fixed.
        # The impulse bound depends on the DRIA temperature at the speed cap.
        for alpha in (0., 0.82, 1.):
            hits, force = direct_bounds([2, 3, 6], [1]*3, [1], [-1, 2, 3], 2, 2, 4, 1, 5, alpha)
            opposite, _ = direct_bounds([2, 3, 6], [1]*3, [1], [1, -2, -3], 2, 2, 4, 1, 5, alpha)
            self.assertEqual(hits[0], opposite[0])
            reemission = (1-alpha)*2*49/3 + alpha*5
            self.assertAlmostEqual(force[0]/hits[0], 2*(7+math.sqrt(2*reemission)))

    def test_invalid_domain_time_or_law(self):
        with self.assertRaises(ValueError):
            envelopes([[[0, 0, 0], [1, 0, 0], [0, 1, 0]]], [[-1]*3, [1]*3])
        with self.assertRaises(ValueError):
            envelopes(np.zeros((1, 3, 3)), [[-1]*3, [1]*3])
        for time, alpha in ((0, 1.), (math.nan, 1.), (1., 1.01)):
            with self.assertRaises(ValueError):
                direct_bounds([1]*3, [1]*3, [time], [0]*3, 1, 1, 1, 1, 1, alpha)
