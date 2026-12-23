"""Closed limits, geometry, statistical dependence and input guards for V2/V4."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import goce_drifting_slab as slab
import goce_slab_discrepancies as diag
import goce_slab_moments as theory


class SlabMoments(unittest.TestCase):
    def setUp(self):
        self.mass = slab.MASS[diag.OXYGEN]
        self.std = math.sqrt(slab.KB*slab.GAS_K/self.mass)
        self.tw = math.sqrt(slab.KB*slab.WALL_K/self.mass)
        self.face = [(np.array([-1., 0., 0.]), 1.)]

    def test_backwards_crossing_and_fractional_transit(self):
        # In a 4 m cube the reverse ray crosses the low x or high y face.
        # A velocity parallel to a face must never truncate a flight.
        x = np.array([[1., 1., 1.]]*3)
        v = np.array([[2., 0., 0.], [0., -4., 0.], [2., -12., 0.]])
        times = theory.backward_time(x, v, (np.zeros(3), np.full(3, 4.)))
        np.testing.assert_allclose(times, [.5, .75, .25])
        missing = theory.missing_fraction(np.array([0., 174., 174.5, 274., 374., 400.]), 174, 200)
        np.testing.assert_allclose(missing, [0., 0., .0025, .5, 1., 1.])

    def test_box_rate_at_zero_drift(self):
        # Sum of face areas is 52 m². Each receives the one-sided Gaussian
        # flux sigma/sqrt(2 pi), irrespective of its orientation.
        box = (np.zeros(3), np.array([2., 3., 4.]))
        rate = theory.weight_rate(box, np.zeros(3), self.std, 500)
        expected = 52*slab.DENSITY*self.std/math.sqrt(2*math.pi)/500
        self.assertAlmostEqual(rate/expected, 1., places=13)

    def test_forward_plate_exact_third_moment(self):
        mu = 1.7*self.std
        velocity = np.array([mu, 0., 0.])
        j1, j2 = slab.incoming_moments(mu, self.std)
        j3 = mu*j2 + 2*self.std**2*j1
        b = math.sqrt(math.pi/2)*self.tw
        for wall, mean, second in (("specular", 2*j2, 4*j3),
                                  ("diffuse", j2+j1*b, j3+2*j2*b+2*j1*self.tw**2)):
            hits, force, raw = theory.steady(self.face, velocity, self.mass, wall, {}, 64)
            self.assertAlmostEqual(hits/(slab.DENSITY*j1), 1., places=12)
            self.assertAlmostEqual(force[0]/(slab.DENSITY*self.mass*mean), 1., places=12)
            self.assertAlmostEqual(raw/(slab.DENSITY*self.mass**2*second), 1., places=12)

    def test_oblique_wall_model_endpoints(self):
        v = np.array([150., -2300., 710.])
        for law, coeff, endpoint in (
                ("dria", {"energy_accommodation": 1.}, "diffuse"),
                ("cll", {"normal_energy_accommodation": 1., "tangential_momentum_accommodation": 1.}, "diffuse"),
                ("cll", {"normal_energy_accommodation": 0., "tangential_momentum_accommodation": 0.}, "specular")):
            actual = theory.steady(self.face, v, self.mass, law, coeff, 96)
            expected = theory.steady(self.face, v, self.mass, endpoint, {}, 96)
            for a, e in zip(actual, expected):
                np.testing.assert_allclose(a, e, atol=0, rtol=1e-12)

    def test_dria_tangent_normal_cross_moment(self):
        # Direct Cartesian Gaussian integration checks the radial quadrature's
        # E[v_t1 b] coupling independently of the angular Bessel functions.
        w, ut, a = np.array([135., 400., 1600.]), 770., .82
        _, _, mean, _, cross = theory.recoil(w, ut, self.std, self.tw, "dria", {"energy_accommodation": a}, 96)
        z, weights = np.polynomial.hermite.hermgauss(48)
        tangent = z*math.sqrt(2)*self.std
        t1 = ut+tangent[:, None]
        b = np.sqrt(math.pi/2*(a*self.tw**2 + (1-a)*(w[:, None, None]**2+t1**2+tangent**2)/3))
        for field, direct in ((mean, b), (cross, b*t1)):
            np.testing.assert_allclose(field, weights @ direct @ weights / math.pi, rtol=1e-12, atol=0)

    def test_count_and_impulse_projection(self):
        hit_term, rest, variance = diag.decompose({"hits": 110, "drag_N": 23.}, 20., 100., 5.)
        np.testing.assert_allclose([hit_term, rest, variance], [2., 1., 4.])
        with self.assertRaisesRegex(ValueError, "variance split"):
            diag.decompose({"hits": 110, "drag_N": 23.}, 20., 100., 3.)

    def test_correlated_drag_gates(self):
        independent = 1-.95**2
        self.assertAlmostEqual(diag.drag_miss_probability(0), independent, places=13)
        p = diag.drag_miss_probability(.5)
        self.assertTrue(.05 < p < independent)
        oxygen = dict(seed=5, steady_se_N=.5, native_z=2.1)
        total = dict(seed=5, steady_se_N=1., native_z=-2.3)
        stats = diag.miss_distribution([(oxygen, total)])
        self.assertEqual(stats["observed"], 1)
        self.assertAlmostEqual(stats["prob_at_least_observed"], p)
        with self.assertRaisesRegex(ValueError, "not paired"):
            diag.miss_distribution([(oxygen, dict(total, seed=6))])

    def test_wrong_weight_echo_rejected(self):
        with TemporaryDirectory() as d:
            work = Path(d)
            rates = dict.fromkeys(slab.MASS, 2e15)
            lines = [f"Global {label} ({name}) = {value:.6e}\n" for name in slab.MASS
                     for label, value in (("Particle Weight", 2e10), ("Time Step", 1e-5))]
            (work/"run.log").write_text("".join(lines))
            diag.check_weights(work, 1e-5, rates)
            rates[diag.OXYGEN] *= 1.02
            with self.assertRaisesRegex(ValueError, "Wrong Particle Weight"):
                diag.check_weights(work, 1e-5, rates)


if __name__ == "__main__":
    unittest.main()
