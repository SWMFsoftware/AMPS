"""Independent numerical checks for the calibrated pB diagnostic."""

import json
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import beta, hyp2f1

from coronal_pb_profile import PolarizedBrightness, fit_profile


def uniform_disk_truth(impact, exponent, reference):
    # For u = 0, integrate cos(theta)^(q+2) sqrt(1-cos(theta)^2/b^2)
    # analytically via the Euler beta integral. Use the classical electron
    # radius independently to check the absolute scattering normalization.
    a = (exponent + 3) / 2
    integral = beta(a, 0.5) * hyp2f1(-0.5, a, a + 0.5, impact**-2) / 2
    return np.pi * (2.8179403262e-15)**2 * 695700000 * (
        reference / impact)**exponent / impact * integral


def limb_darkened_truth(impact, exponent, limb_darkening):
    # Use the analytic van de Hulst A and B functions and a direct
    # line-of-sight quadrature in solar radii as an independent check on
    # both of the production quadrature transforms.
    def integrand(s):
        radius = np.hypot(impact, s)
        sine = 1 / radius
        cosine = np.sqrt(1 - sine**2)
        disk_a = cosine * sine**2
        disk_b = (3 * sine**2 - 1 + cosine**2 * (1 + 3 * sine**2)
                  * np.arctanh(sine) / sine) / 8
        return ((1 - limb_darkening) * disk_a + limb_darkening * disk_b
                ) * (impact / radius)**2 * (radius / 2.5)**-exponent

    integral = quad(integrand, 0, np.inf, epsabs=1e-11, epsrel=1e-11)[0]
    return np.pi * (2.8179403262e-15)**2 * 695700000 * integral / (1 - limb_darkening / 3)


class CoronalPolarizedBrightness(unittest.TestCase):
    def test_absolute_uniform_disk_response(self):
        impact = np.array([1.07, 1.39, 2.4, 4.7, 6.0])
        operator = PolarizedBrightness(impact, 0)
        for exponent in (2, 6, 15):
            np.testing.assert_allclose(operator.power_law(exponent, 2.5),
                                       uniform_disk_truth(impact, exponent, 2.5),
                                       rtol=1e-8, atol=0)

    def test_limb_darkened_response_and_refinement(self):
        impact = np.array([1.07, 1.39, 2.4, 4.7, 6.0])
        limb_darkening = 0.58
        exact = [limb_darkened_truth(b, 4.3, limb_darkening) for b in impact]
        nominal = PolarizedBrightness(impact, limb_darkening).power_law(4.3, 2.5)
        fine = PolarizedBrightness(impact, limb_darkening, order=128).power_law(4.3, 2.5)
        np.testing.assert_allclose(nominal, exact, rtol=1e-8, atol=0)
        np.testing.assert_allclose(nominal, fine, rtol=1e-10, atol=0)

    def test_density_and_slope_recovery(self):
        impact = np.linspace(2.4, 5.8, 32)
        reference = np.exp(np.mean(np.log(impact)))
        density_m3 = 1.18e11
        radiance = density_m3 * uniform_disk_truth(impact, 4.7, reference)
        fit = fit_profile(impact, radiance, 0)
        self.assertAlmostEqual(fit["exponent"], 4.7, places=6)
        self.assertLess(abs(fit["density_at_reference_m3"] / density_m3 - 1), 1e-7)
        self.assertLess(fit["max_abs_log_residual"], 1e-7)
        # Exercise the receipt representation as well as the numbers. NumPy
        # scalar booleans would otherwise pass arithmetic tests and break JSON.
        self.assertFalse(json.loads(json.dumps(fit, allow_nan=False))["exponent_at_bound"])

    def test_reject_nonphysical_input(self):
        with self.assertRaises(ValueError):
            PolarizedBrightness([1.0, 2.0], 0.58)
        with self.assertRaises(ValueError):
            PolarizedBrightness([2.0], -0.05)
        for samples in ([1e-9, -1e-9, 1e-10, 1e-10], [1e-9, np.nan, 1e-10, 1e-10]):
            with self.assertRaises(ValueError):
                fit_profile([2.5, 3, 4, 5], samples, 0.58)


if __name__ == "__main__":
    unittest.main(verbosity=2)
