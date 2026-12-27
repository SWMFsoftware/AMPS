"""Independent checks for the matched F2 inlet substitution."""

import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round4b_temperature import normal_flux_rate, temperature_deck


class F2TemperatureTests(unittest.TestCase):
    def test_only_the_upstream_temperature_changes(self):
        example = ("wall_temperature_k = 400.0\n"
                   "    #begin upstream\n"
                   "      velocity_m_s = -7500, 100, 20\n"
                   "      temperature_k = 900.0\n"
                   "    #end upstream\n"
                   "    seed = 1003982\n")
        updated = temperature_deck(example, 900.0, 1050.0)
        self.assertEqual(updated, example.replace("900.0", "1050.0"))
        self.assertEqual(temperature_deck(updated, 1050.0, 900.0), example)
        with self.assertRaisesRegex(ValueError, "unique"):
            temperature_deck(example + "      temperature_k = 900.0\n", 900.0, 1050.0)

    def test_zero_bulk_flux_across_six_faces(self):
        thermal = 400.0
        density = 1e14
        areas = (1.0, 2.0, 4.0)
        rate = normal_flux_rate((0., 0., 0.), thermal, areas, density)
        exact = density*thermal*sum(areas)*(1-math.exp(-100))/math.sqrt(math.pi)
        self.assertAlmostEqual(rate/exact, 1.0, places=13)

    def test_shifted_flux_direction_and_hard_outward_cutoff(self):
        thermal = 300.0
        density = 1e14
        areas = (2.0, 0.0, 0.0)
        positive = normal_flux_rate((4500., 0., 0.), thermal, areas, density)
        negative = normal_flux_rate((-4500., 0., 0.), thermal, areas, density)
        expected = density*4500.*areas[0]*math.erf(10)
        self.assertAlmostEqual(positive/expected, 1., places=13)
        self.assertAlmostEqual(negative/expected, 1., places=13)


if __name__ == "__main__":
    unittest.main()
