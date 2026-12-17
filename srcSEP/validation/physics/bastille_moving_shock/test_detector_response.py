"""Analytic fixtures for D.2. None of these tables represent an instrument."""

import math
import unittest

from detector_response import EnergyPitchGrid, exposure_counts, count_rate, variable_exposure_counts


COORDINATES = "test spacecraft frame, pitch measured from +z"


class DetectorResponse(unittest.TestCase):
    def test_response_changes_inside_live_exposure(self):
        # A second response doubles acceptance at 4 s. The spectrum
        # change is at 5 s and an independent dead interval at 2–3 s.
        # Unit energy width and a hemisphere reduce the analytic answer
        # to 2π*(3*2+1*4+2*12), regardless of how intervals are traversed.
        def grid(value):
            return EnergyPitchGrid((1, 2), (0, 1), ((value,),), COORDINATES)

        history = [(0, 5, grid(2)), (5, 10, grid(6))]
        response = [(0, 4, grid(1)), (4, 10, grid(2))]
        live = [(0, 2), (3, 7)]
        self.assertAlmostEqual(variable_exposure_counts(history, response, live)/(68*math.pi), 1,
                               places=14)
        with self.assertRaisesRegex(ValueError, "response has uncovered live time"):
            variable_exposure_counts(history, [(0, 4, grid(1)), (5, 10, grid(2))], live)
        # The same response gap is immaterial if the detector is dead
        # throughout it. No renormalization to nominal duration applies.
        self.assertAlmostEqual(variable_exposure_counts(
            history, [(0, 2, grid(1)), (3, 10, grid(2))], live)/(72*math.pi), 1, places=14)

    def test_isotropic_count_rate_and_live_intervals(self):
        # Constant intensity 5, area 2, energy width 3 and full 4π
        # acceptance. Five live seconds spanning a change of intensity.
        # An extra solid-angle factor or a duty-factor rescale fails this.
        flux = EnergyPitchGrid((1, 4), (-1, 1), ((5,),), COORDINATES)
        brighter = EnergyPitchGrid((1, 4), (-1, 1), ((10,),), COORDINATES)
        area = EnergyPitchGrid((1, 4), (-1, 1), ((2,),), COORDINATES)
        self.assertAlmostEqual(count_rate(flux, area) / (120 * math.pi), 1, places=14)
        counts = exposure_counts([(0, 5, flux), (5, 10, brighter)],
                                 area, [(1, 3), (4, 7)])
        self.assertAlmostEqual(counts / (7 * 120 * math.pi), 1, places=14)

    def test_energy_edges_and_power_law_bin_means(self):
        # Mean of 12/E² in [1, 2] and [2, 4] is 6 and 1.5 respectively.
        # Integrating conservative means on their original edges gives
        # the exact analytic energy integral 9, then times 2π for one
        # hemisphere. A narrow feature crosses a response edge by 1/2.
        flux = EnergyPitchGrid((1, 2, 4), (0, 1), ((6,), (1.5,)), COORDINATES)
        area = EnergyPitchGrid((1, 4), (0, 1), ((1,),), COORDINATES)
        self.assertAlmostEqual(count_rate(flux, area) / (18 * math.pi), 1, places=14)
        line = EnergyPitchGrid((1, 1.875, 2.125, 4), (0, 1), ((0,), (8,), (0,)),
                          COORDINATES)
        edge = EnergyPitchGrid((2, 3), (0, 1), ((1,),), COORDINATES)
        self.assertAlmostEqual(count_rate(line, edge) / (2 * math.pi), 1, places=14)

    def test_directional_beam_and_axis_mismatch(self):
        # Positive pitch signal has support only in the upper half of
        # the detector's positive-pitch cell. Reversing the look loses it.
        flux = EnergyPitchGrid((1, 3), (-1, 0.75, 1), ((0, 10),), COORDINATES)
        forward = EnergyPitchGrid((1, 3), (-1, 0.5, 1), ((0, 1),), COORDINATES)
        backward = EnergyPitchGrid((1, 3), (-1, -0.5, 1), ((1, 0),), COORDINATES)
        self.assertAlmostEqual(count_rate(flux, forward) / (10 * math.pi), 1, places=14)
        self.assertEqual(count_rate(flux, backward), 0)
        wrong_frame = EnergyPitchGrid((1, 3), (-1, 1), ((1,),), "solar wind frame")
        with self.assertRaisesRegex(ValueError, "coordinate"):
            count_rate(flux, wrong_frame)

    def test_missing_support_and_live_overlap(self):
        # An instrument with tail acceptance cannot be predicted just
        # by integrating the model grid up to its highest energy.
        flux = EnergyPitchGrid((1, 4), (-1, 1), ((5,),), COORDINATES)
        tail = EnergyPitchGrid((1, 4, 5), (-1, 1), ((2,), (1,)), COORDINATES)
        with self.assertRaisesRegex(ValueError, "response support"):
            count_rate(flux, tail)
        no_tail = EnergyPitchGrid((1, 4, 5), (-1, 1), ((2,), (0,)), COORDINATES)
        disjoint = [(0, 4, flux), (5, 10, flux)]
        with self.assertRaisesRegex(ValueError, "uncovered live time"):
            exposure_counts(disjoint, no_tail, [(0, 10)])
        self.assertAlmostEqual(exposure_counts(disjoint, no_tail, [(0, 4), (5, 10)])
                               / (9 * 120 * math.pi), 1, places=14)
        with self.assertRaisesRegex(ValueError, "overlapping live intervals"):
            exposure_counts(disjoint, no_tail, [(0, 3), (2, 4)])
        for edges, values in (((1, 1), ((5,),)), ((1, 4), ((math.inf,),)),
                              ((1, 4), ((-1,),)), ((1, 4), ((1, 2),))):
            with self.subTest(edges=edges, values=values), self.assertRaises(ValueError):
                EnergyPitchGrid(edges, (-1, 1), values, COORDINATES)


if __name__ == "__main__":
    unittest.main()
