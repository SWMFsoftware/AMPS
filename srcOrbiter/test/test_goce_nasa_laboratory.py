#!/usr/bin/env python3
"""Verify the laboratory table joins, frame conventions and moment oracles."""

import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_nasa_laboratory import (KB_SI_J_K, MASS_KG, Control, controls, force_rows, intersection,
                                  load_tables, nocilla_moments, prior_geometry_cache, reference_moments, uncertainty,
                                  verify_runtime_echo)


class LaboratoryTest(unittest.TestCase):
    def test_table_joins_and_signed_fit(self):
        observations, fits, carriers = load_tables()
        self.assertEqual((len(observations), len(fits), len(carriers)), (40, 40, 5))
        self.assertEqual((observations[3]["ft"], observations[3]["fn"]), (".679", ".581"))
        self.assertEqual((observations[20]["table"], observations[20]["pdf_page"]), (21, 37))
        self.assertEqual((fits[20]["printed_speed_ratio_s"], fits[20]["fitted_temperature_k"]), ("2.06", "318"))
        self.assertEqual((carriers[-1]["fn_He"], carriers[-1]["fn_H2"]), (".430", ".340"))
        cases = list(controls(fits))
        self.assertEqual(len({case.name for case in cases}), 64)
        self.assertEqual(sum(case.model == "nocilla" for case in cases), 36)
        self.assertEqual(sum(float(fit["drift_angle_deg"]) < 0 for fit in fits), 4)
        with self.assertRaises(ValueError):
            list(force_rows(observations, list(reversed(fits))))

    def test_force_projection_round_trip(self):
        observations, fits, _ = load_tables()
        row = list(force_rows(observations, fits))[37]
        self.assertEqual((row["table"], row["incidence_deg"]), (24, 50))
        theta = math.radians(50)
        incoming = 3180 * np.array([-math.cos(theta), math.sin(theta), 0])
        outgoing = np.array([row["outgoing_mean_n_m_s"], row["outgoing_mean_t_m_s"], 0])
        impulse = (incoming - outgoing) / 3180
        np.testing.assert_allclose(impulse, [-.834, .798, 0], rtol=0, atol=2e-16)
        self.assertLess(outgoing[1], 0)
        self.assertGreater(outgoing[0], 0)

    def test_printed_resolution_and_interval_feasibility(self):
        self.assertEqual(uncertainty("0"), 0.0)
        self.assertAlmostEqual(uncertainty("1.00"), .105)
        self.assertAlmostEqual(uncertainty(".581"), .0586)
        self.assertEqual(intersection([(0, 1), (.2, .6), (.3, .9)]), (.3, .6))
        self.assertEqual(intersection([(0, 1), (.2, .3), (.4, .9)]), (.4, .3))

    def test_zero_drift_and_signed_drift(self):
        variance = 450.0**2
        mean, second = nocilla_moments(0.0, 0.0, variance)
        np.testing.assert_allclose(mean, [math.sqrt(math.pi * variance / 2), 0, 0], rtol=1e-13)
        np.testing.assert_allclose(second, variance * np.array([2, 1, 1]), rtol=1e-13)
        forward, second_forward = nocilla_moments(501, 19.5, variance)
        backward, second_backward = nocilla_moments(501, -19.5, variance)
        np.testing.assert_array_equal(forward * np.array([1, -1, 1]), backward)
        np.testing.assert_array_equal(second_forward, second_backward)

    def test_cll_momentum_and_energy_conventions(self):
        incoming = np.array([-500, 200, 0])
        sigma_t = .5
        case = Control("cll", 539, 25, "cll", dict(normal_energy_accommodation=.5,
                                                   tangential_momentum_accommodation=sigma_t))
        mean, second = reference_moments(case, incoming, KB_SI_J_K)
        variance = KB_SI_J_K * 300 / MASS_KG
        self.assertEqual(mean[1], 100.0)
        self.assertAlmostEqual(second[1] - mean[1]**2, .75 * variance)
        self.assertAlmostEqual(second[0], 500**2 * .5 + variance)

    def test_runtime_echo_validates_resolved_parameters(self):
        deck = Path("nasa-n2-plate.in").resolve()
        case = Control("cll-1870-25", 1870, 25, "cll", dict(normal_energy_accommodation=.5,
                                                           tangential_momentum_accommodation=.5))
        echo = (f"input={deck}\ncase=cll-1870-25\nupstream_velocity_m_s=-1.870000000e+03 0 0\n"
                "upstream_temperature_k=3.000000000e+02\nupstream_number_density_m-3[N2_NRLMSIS]=1e21\n"
                "mass_kg[N2_NRLMSIS]=4.651734510e-26\nboltzmann_constant=1.380650300e-23\n"
                "species N2_NRLMSIS: model cll, alpha_n=0.5, sigma_t=0.5, wall temperature=300 K\n")
        verify_runtime_echo(echo, deck, case)
        for before, after in (("sigma_t=0.5", "sigma_t=0.7"), ("model cll", "model diffuse"),
                              ("1.380650300e-23", "1.380649000e-23"), ("case=cll-1870-25", "case=cll-3180-25"),
                              ("300 K", "300 C")):
            with self.subTest(field=before), self.assertRaises(ValueError):
                verify_runtime_echo(echo.replace(before, after), deck, case)

    def test_geometry_reuse_requires_matching_native_records(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for case in ("first", "second"):
                directory = root / "runs" / case
                directory.mkdir(parents=True)
                (directory / "run.log").write_text("PASS plate scattering: 20000 impacts, 0 absorbed\n")
                for name in ("a.mesh.bin", "a.CenterNodeMeasure.v5.bin", "b.TriangulationExternalNormalVector.bin"):
                    (directory / f"amr.sig={name}").write_text(name)
            self.assertEqual(prior_geometry_cache([root], 20000)["matching_completed_cases"], 2)
            (directory / "amr.sig=a.mesh.bin").write_text("different mesh")
            with self.assertRaisesRegex(ValueError, "differing geometry"):
                prior_geometry_cache([root], 20000)


if __name__ == "__main__":
    unittest.main()
