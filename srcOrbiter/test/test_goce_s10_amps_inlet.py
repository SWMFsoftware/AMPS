"""Check reference moments and independent-seed summaries for the inlet audit."""

import math
import unittest

import numpy as np

import goce_drifting_slab as slab
from goce_s10_amps_inlet import interval, quadrature


class InletMomentTests(unittest.TestCase):
    def test_positive_inward_drift_flux_and_centered_moments(self):
        # At fourteen thermal standard deviations of inward drift,
        # replacing the positive-part normal by its full extension
        # changes each of these moments below double precision. The
        # native ±10 thermal-speed support has even smaller missing mass.
        mass = slab.MASS["O_NRLMSIS"]
        variance = slab.KB*293/mass
        velocity = -14*math.sqrt(variance)
        state = dict(velocity=[velocity, 100., -300.], mass_kg=mass,
                     gas_temperature_k=293., number_density_m3=1e14)
        flux, centered = quadrature(state, 96)
        self.assertAlmostEqual(flux/(-velocity*state["number_density_m3"]), 1., places=13)
        np.testing.assert_allclose(centered, [variance/velocity, 0., 0., variance, variance, variance],
                                   rtol=1e-12, atol=1e-13)

    def test_zero_drift_flux_and_flux_weighted_mean(self):
        # No normal drift gives the Rayleigh distribution in inward
        # speed. The two tangential directions remain Gaussian.
        mass = slab.MASS["O_NRLMSIS"]
        variance = slab.KB*293/mass
        state = dict(velocity=[0., 100., -300.], mass_kg=mass, gas_temperature_k=293.,
                     number_density_m3=1e14)
        flux, centered = quadrature(state, 96)
        expected_flux = state["number_density_m3"]*math.sqrt(variance/(2*math.pi))
        self.assertAlmostEqual(flux/expected_flux, 1., places=13)
        np.testing.assert_allclose(centered, [-math.sqrt(math.pi*variance/2), 0., 0.,
                                             2*variance, variance, variance], rtol=1e-12)

    def test_estimates_use_between_seed_standard_error(self):
        summary = interval([1., -1., 2., -2.])
        self.assertEqual(summary["n"], 4)
        self.assertEqual(summary["mean"], 0)
        self.assertAlmostEqual(summary["seed_se"], math.sqrt(10/12))
        self.assertAlmostEqual(summary["high95"], 2.9051627157557587)


if __name__ == "__main__":
    unittest.main()
