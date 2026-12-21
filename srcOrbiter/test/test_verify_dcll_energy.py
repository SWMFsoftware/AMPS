#!/usr/bin/env python3
"""Exercise deterministic beam-tail enclosures against independent checks."""

from pathlib import Path
import sys
import unittest

import numpy as np
from scipy import special, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from audit_dcll import Beam, VARIANTS, reflect
from verify_dcll_energy import physical_gates, tail_enclosures, tail_from_cdfs


class EnergyTailTest(unittest.TestCase):
    def test_equal_variance_gaussian_squares(self):
        sigma = 0.4
        exact = stats.chi2.sf(1.0 / sigma**2, 3)
        previous_width = 1.0
        for bins in (256, 512, 1024):
            edges = np.arange(1, bins+1) / bins
            cdf = special.erf(np.sqrt(edges/2) / sigma)
            lo, hi = tail_from_cdfs([cdf]*3, [cdf]*3)
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            self.assertLess(hi - lo, previous_width)
            previous_width = hi - lo

    def test_published_beam_bounds_and_equilibrium(self):
        beam = Beam(5.0, 60.0, 675.0, 0.87, 0.72, (4.0, 9.57, 3.9), (8.0, 2.9, 3.9))
        bounds = tail_enclosures(beam, 1024, 1.0)
        verdict = physical_gates(beam)
        # The sampler uses directly transformed independent random draws.
        # Its equilibrium trial includes Rayleigh normal incident flux.
        random = np.random.default_rng(8675)
        count = 200_000
        draws = random.random((count, 12))
        incoming = beam.incident / beam.thermal_speed
        equilibrium = np.column_stack((-np.sqrt(random.exponential(size=count)),
                                       np.sqrt(random.exponential(size=count))))
        for name, folded, shared in VARIANTS:
            with self.subTest(interpretation=name):
                reflected = reflect(beam, incoming, draws, folded, shared)
                tail = np.mean((reflected**2).sum(axis=1) > np.dot(incoming, incoming))
                allowance = 6*np.sqrt(tail*(1-tail)/count)
                self.assertGreaterEqual(tail+allowance, bounds[name][0])
                self.assertLessEqual(tail-allowance, bounds[name][1])
                self.assertLess(bounds[name][1]-bounds[name][0], 0.004)
                energy = reflect(beam, equilibrium, draws, folded, shared)**2
                for value, reference in (
                    (energy[:, 0], verdict[name]["equilibrium_normal_energy_ratio"]),
                    (energy[:, 1:].sum(axis=1), verdict[name]["equilibrium_tangential_energy_ratio"]),
                ):
                    self.assertLess(abs(value.mean()-reference), 6*value.std(ddof=1)/np.sqrt(count))
                self.assertEqual(verdict[name]["beam_outward_support"], "PASS" if folded else "FAIL")
                self.assertEqual(verdict[name]["stationary_equilibrium_flux_necessary_moments"], "FAIL")


if __name__ == "__main__":
    unittest.main()
