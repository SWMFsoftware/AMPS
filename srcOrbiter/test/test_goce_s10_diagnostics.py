"""Local arithmetic checks for the S=10 diagnostic, independent of solver output."""

import math
import unittest

import numpy as np

import goce_slab_moments as moments
from goce_slab_replay_report import upstream_integral
from goce_slab_seed_spread_report import decompose, estimates


class DiagnosticTests(unittest.TestCase):
    def test_negative_covariance_in_sample_error(self):
        # A count excursion can coincide with an opposite impulse change.
        # Summing separate variances would overstate the sample variance.
        variation = np.array([-2., -1., 1., 2.])
        d = decompose(5+0.2*variation, 10+variation, 5., 10.)
        self.assertAlmostEqual(d["count_impulse_correlation"], -1.)
        self.assertAlmostEqual(d["count_term_N"]["sd"], 0.5*math.sqrt(10/3))
        self.assertAlmostEqual(d["impulse_term_N"]["sd"], 0.3*math.sqrt(10/3))
        self.assertAlmostEqual(d["residual_N"]["se"], 0.1*math.sqrt(10/3))

    def test_small_sample_interval(self):
        # Four trajectory means give three degrees of freedom.
        d = estimates(np.array([1., 2., 3., 4.]))
        self.assertAlmostEqual(d["mean"], 2.5)
        self.assertAlmostEqual((d["high95"]-2.5)/d["se"], 3.182446305, places=8)

    def test_inlet_quadrature_against_full_gaussian(self):
        # The two formulations condition on different normal velocities.
        # At a 12-sigma cutoff they must recover the same panel integrals.
        slab = moments.slab
        _, areas, normals, _ = slab.read_slab()
        panels = list(zip(normals, areas))
        u = np.array([-5462.9508688412334, 624.33724215328368, 468.25293161496296])
        mass = slab.MASS["O_NRLMSIS"]
        coeff = dict(normal_energy_accommodation=0.76,
                     tangential_momentum_accommodation=1-math.sqrt(1-0.76))
        state = dict(velocity=u, mass_kg=mass, gas_temperature_k=slab.GAS_K,
                     wall_temperature_k=slab.WALL_K, number_density_m3=slab.DENSITY,
                     **{"cll_"+key: v for key, v in coeff.items()})
        hits, force, _ = moments.steady(panels, u, mass, "cll", coeff, 96)
        rate, check = upstream_integral(panels, state, 96, 12/math.sqrt(2))
        self.assertAlmostEqual(rate/hits, 1., places=11)
        np.testing.assert_allclose(check, force, rtol=1e-11, atol=0)
        with self.assertRaisesRegex(ValueError, "Positive X"):
            upstream_integral(panels, dict(state, velocity=-u), 96, 3)


if __name__ == "__main__":
    unittest.main()
