#!/usr/bin/env python3
"""Check the independently derived transverse bound and raster handling."""

import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_dcll_laboratory_certificate import Point, log_ratio_bound, point_bounds


class MixtureCertificateTest(unittest.TestCase):
    def test_sharp_gaussian_and_arbitrary_weight_mixture(self):
        sigma, near, far = .58, .12, 3.0
        ratio = math.exp(log_ratio_bound(far, near, sigma))

        def pdf(x, width):
            return math.exp(-.5 * (x / width)**2) / (math.sqrt(2 * math.pi) * width)

        self.assertAlmostEqual(pdf(far, sigma) / pdf(near, sigma), ratio, places=16)
        widths, weights = (.15, .37, sigma), (.5, .2, .3)
        mixed_near = sum(w * pdf(near, s) for w, s in zip(weights, widths))
        mixed_far = sum(w * pdf(far, s) for w, s in zip(weights, widths))
        self.assertLess(mixed_far / mixed_near, ratio)

    def test_ordinate_normalization_and_half_width(self):
        group = [Point(0.11, 0.02, .94, .03), Point(3.0, .05, .27, .04)]
        [row] = point_bounds(group, "analytic example", .6)
        scaled = [Point(p.velocity, p.velocity_radius, p.ordinate * 20, p.ordinate_radius * 20)
                  for p in group]
        [scaled_row] = point_bounds(scaled, "rescaled analytic example", .6)
        self.assertAlmostEqual(row["digitized_ratio_lower"], scaled_row["digitized_ratio_lower"], places=14)
        self.assertTrue(row["violates_point_density_envelope"])
        bound = log_ratio_bound(row["tail_min_abs_km_s"], row["anchor_max_abs_km_s"], .6,
                                row["minimum_extra_halfwidth_km_s"])
        self.assertAlmostEqual(math.exp(bound), row["digitized_ratio_lower"], places=14)
        with self.assertRaises(ValueError):
            log_ratio_bound(1, 0, .6, .6)


if __name__ == "__main__":
    unittest.main()
