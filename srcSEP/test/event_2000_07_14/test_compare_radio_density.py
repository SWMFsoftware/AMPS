"""Independent dimensional, timing and support checks for radio projection."""

import math
import unittest

import numpy as np

from compare_radio_density import (density_from_mass, drift_envelope, plasma_frequency_Hz,
                                   receiver_coverage, reception_bounds)


class RadioDensity(unittest.TestCase):
    def test_plasma_frequency_composition_and_degeneracy(self):
        # Independent SI cold-electron oscillator formula at 10⁹ m⁻³.
        charge, electron_mass, permittivity = 1.602176634e-19,9.1093837139e-31,8.8541878188e-12
        exact=math.sqrt(1e9*charge**2/(electron_mass*permittivity))/(2*math.pi)
        self.assertLess(abs(plasma_frequency_Hz(1000,1)/exact-1),4e-4)
        # One proton and one quarter of an alpha per numerator. The
        # same mass is exactly charge-balanced by 1.5 electrons.
        mass_number=1.67262192369e-27+.25*6.6446573357e-27
        self.assertAlmostEqual(density_from_mass(1e6*mass_number,.25),1.5,places=14)
        # H emission upstream is indistinguishable in frequency from F
        # from material with four times the upstream electron density.
        self.assertEqual(plasma_frequency_Hz(1000,2),plasma_frequency_Hz(4000,1))
        for n,h in ((0,1),(math.inf,2),(1,3)):
            with self.subTest(n=n,h=h), self.assertRaises(ValueError):
                plasma_frequency_Hz(n,h)

    def test_vacuum_arrival_with_moving_receiver(self):
        # 500 light-seconds between the Sun and Earth at emission.
        # The radial observer recedes at 0.0001c, so the independent
        # intercept is 500/(1-.0001) seconds after the source epoch.
        speed_of_light=299792458.0
        origin=1000
        earth=lambda t: np.array([(500+.0001*(t-origin))*speed_of_light,0,0])
        interval=reception_bounds(origin,[0,0,0],earth,2*speed_of_light)
        nominal=origin+500/(1-.0001)
        delta=2/(1-.0001)
        np.testing.assert_allclose(interval,[nominal-delta,nominal+delta],atol=1e-10,rtol=0)
        # When the two frequency intervals overlap, the broad envelope
        # permits either sign. Time bounds change which endpoint gives
        # the extremal ratio. Touching receive intervals give no bound.
        self.assertEqual(drift_envelope((20,30),(10,25),(0,2),(5,6)),
                         (-20/3,5/3))
        self.assertIsNone(drift_envelope((20,30),(10,25),(0,2),(2,6)))

    def test_gaps_and_second_burst_stay_separate(self):
        frequencies=np.array([100.,137.,200.])
        support=np.array([[0,0],[1,0],[0,1]])
        self.assertEqual(receiver_coverage(0,frequencies,support,(130,150),(40,41),300),
                         ("sampled_centers",1))
        self.assertEqual(receiver_coverage(0,frequencies,support,(130,150),(300,301),300),
                         ("no_valid_sample",0))
        self.assertEqual(receiver_coverage(0,frequencies,support,(140,190),(40,41),300),
                         ("no_measured_frequency_center_in_range",0))
        self.assertEqual(receiver_coverage(14*3600,frequencies,support,(130,150),
                                           (14*3600+1,14*3600+2),300),
                         ("separate_reported_burst_window",0))


if __name__=="__main__":
    unittest.main()
