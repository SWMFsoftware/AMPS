#!/usr/bin/env python3
"""Check the ideal flight-time operator independently of digitization."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from digitize_goto_beam import (GOTO_FLIGHT_PATH_M, OXYGEN_MOLAR_MASS_KG,
                                ballistic_signal)


class BallisticTofTest(unittest.TestCase):
    def test_monoenergetic_flight_time(self):
        speed_m_s = 7900.0
        energy_kj_mol = 0.5 * OXYGEN_MOLAR_MASS_KG * speed_m_s**2 / 1000
        tof_s, _ = ballistic_signal([energy_kj_mol], [1], GOTO_FLIGHT_PATH_M,
                                    OXYGEN_MOLAR_MASS_KG)
        self.assertAlmostEqual(tof_s[0] * speed_m_s, GOTO_FLIGHT_PATH_M, places=14)

    def test_jacobian_and_flux_conservation(self):
        energy = np.linspace(250, 750, 1001)
        flux_per_energy = np.full_like(energy, 1 / 500)
        tof_s, number_density = ballistic_signal(energy, flux_per_energy, GOTO_FLIGHT_PATH_M,
                                                 OXYGEN_MOLAR_MASS_KG)
        self.assertTrue(np.all(np.diff(tof_s) < 0))
        # The paper's N(t)t² relation uses the same molar energy units
        # throughout. Time integration additionally requires a factor v
        # to recover flux from number density in the ideal ionizer.
        recovered_flux = (tof_s**2 * number_density * 1000
                          / (OXYGEN_MOLAR_MASS_KG * GOTO_FLIGHT_PATH_M))
        np.testing.assert_allclose(recovered_flux, flux_per_energy, rtol=2e-15, atol=1e-16)
        flux_per_time = number_density * GOTO_FLIGHT_PATH_M / tof_s
        self.assertAlmostEqual(np.trapz(flux_per_time[::-1], tof_s[::-1]), 1.0, places=5)

    def test_rejects_nonphysical_source_energy(self):
        for invalid in (0, -1, float("nan")):
            with self.subTest(energy=invalid), self.assertRaises(ValueError):
                ballistic_signal([invalid], [1], GOTO_FLIGHT_PATH_M, OXYGEN_MOLAR_MASS_KG)


if __name__ == "__main__":
    unittest.main()
