#!/usr/bin/env python3
"""Independent checks of the published oxygen coverage arithmetic."""
from dataclasses import replace
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import oxygen_coverage as model


def simpson(function, lo, hi, panels):
    """Composite Simpson quadrature over a finite interval."""
    step = (hi - lo) / panels
    return step / 3 * math.fsum(
        [function(lo), function(hi)]
        + [(4 if i % 2 else 2) * function(lo + i * step) for i in range(1, panels)]
    )


def sphere_incident_momentum(speed_ratio):
    """Compute E[X |V|] for a drifting Maxwellian in thermal-speed units."""
    def integrand(x):
        # Fold the streaming component onto x >= 0. The odd component
        # of the Gaussian density is evaluated without small differences.
        normal = math.exp(-(x - speed_ratio)**2) * -math.expm1(-4*x*speed_ratio)
        # Two perpendicular Gaussian components reduce to Rayleigh
        # radius r. This integral averages |V| conditional on x.
        speed = simpson(lambda r: 2*r*math.exp(-r*r)*math.hypot(x, r), 0, 8, 1024)
        return x * speed * normal / math.sqrt(math.pi)

    return simpson(integrand, 0, speed_ratio+9, 1024)


def sticking_integral(a):
    """Direct integration of the incident energy model in velocity space."""
    # Integrate the positive incident flux in x = v/c. The exp tail
    # beyond nine widths contributes less than 1e-34 here.
    b = math.sqrt(5.7*1.602176634e-19 / (1.380649e-23*93))
    flux = lambda x: x * math.exp(-(x-a)**2)
    return simpson(flux, 0, b, 16000) / simpson(flux, 0, a+9, 16000)


class OxygenCoverageTests(unittest.TestCase):
    def test_incoming_oxygen_pressure_matches_independent_velocity_quadrature(self):
        n, t = 1.5e15, 1016.5
        c2 = 2*model.BOLTZMANN_J_K*t / model.SPECIES_MASS_KG["O"]
        for s in (0, 1e-7, 0.02, 0.124999, 0.125, 0.6, 7, 30):
            with self.subTest(speed_ratio=s):
                expected = sphere_incident_momentum(s)
                actual = model.sesam_oxygen_pressure_pa(n, t, math.sqrt(c2)*s)
                actual /= n*model.SPECIES_MASS_KG["O"]*c2
                self.assertTrue(math.isclose(actual, expected, rel_tol=4e-9, abs_tol=1e-15),
                                (s, actual, expected))

    def test_sticking_matches_positive_incident_flux(self):
        k_t = model.BOLTZMANN_J_K * model.TRANSITION_TEMPERATURE_K
        c = math.sqrt(2*k_t/model.SPECIES_MASS_KG["O"])
        b = math.sqrt(model.ADSORPTION_ENERGY_J/k_t)
        for a in (0, b-3, b-0.2, b, b+0.2, b+3, b+12):
            with self.subTest(normalized_speed=a):
                expected = sticking_integral(a)
                actual = model.oxygen_sticking_fraction(a*c)
                self.assertTrue(math.isclose(actual, expected, rel_tol=2e-7),
                                (a, actual, expected))
        self.assertEqual(model.oxygen_sticking_fraction(50_000), 0)

    def test_public_rsm_example_and_langmuir_branch(self):
        # Inputs from RSM_Cd/src/RSM.inp at c3f49d51. Decimal arithmetic
        # using source constants independently gives the endpoint and
        # coverage below. The supplied file selects Freundlich and its
        # uncapped fraction is 1.07448671429622219.
        densities = dict.fromkeys(model.SPECIES_MASS_KG, 0.0)
        densities["O"] = 1e16
        state = model.ReferenceState("NRLMSISE-00", 1100, 7500, densities,
                                     4.479e-26/model.ATOMIC_MASS_UNIT_KG)
        langmuir = model.evaluate("walker-rsm-cll", state)
        self.assertAlmostEqual(langmuir["pressure_pa"], 0.0001518, places=18)
        self.assertAlmostEqual(langmuir["covered_fraction"], 0.9977257324278716, places=14)
        endpoint = langmuir["endpoints"]["mixture"]
        self.assertAlmostEqual(endpoint["clean_normal_energy_accommodation"],
                               0.12177090455267550, places=14)
        self.assertEqual(endpoint["covered_normal_energy_accommodation"], 1)
        self.assertEqual(endpoint["tangential_momentum_accommodation"], 1)
        freund = model.evaluate("walker-rsm-cll", state, "freundlich")
        self.assertEqual(freund["covered_fraction"], 1)
        self.assertEqual(model.evaluate("walker-rsm-cll",
                         replace(state, substrate_mass_amu=145))["endpoints"]["mixture"]
                         ["clean_normal_energy_accommodation"], 0)

    def test_reference_separates_endpoint_and_accommodation_mixtures(self):
        densities = dict.fromkeys(model.SPECIES_MASS_KG, 0.0)
        densities.update(O=1.4e15, N2=6.8e14)
        state = model.ReferenceState("NRLMSISE-00", 1016, 7815, densities, 145)
        sesam = model.evaluate("sesam-pilinski-2013", state)
        walk = model.evaluate("walker-mehta-dria", state)
        self.assertGreater(sesam["pressure_pa"], 30*walk["pressure_pa"])
        self.assertAlmostEqual(
            sesam["effective_energy_accommodation"],
            1 - (1-sesam["covered_fraction"])*(1-sesam["clean_energy_accommodation"]))
        self.assertEqual(set(walk["endpoints"]), set(densities))
        self.assertLess(walk["endpoints"]["O"]["clean_energy_accommodation"],
                        walk["endpoints"]["N2"]["clean_energy_accommodation"])
        self.assertEqual(model.mix_drag_area_m2(5, 3, 0.75), 3.5)
        self.assertEqual(model.mix_drag_area_m2(5, 3, 0), 5)
        self.assertEqual(model.mix_drag_area_m2(5, 3, 1), 3)
        self.assertEqual(model.langmuir_fraction(3e6, 0), 0)
        self.assertEqual(model.langmuir_fraction(1e308, 1e308), 1)

    def test_oxygen_only_diagnostic(self):
        # The coverage functions use O density alone. Changing the six-
        # species mixture and the substrate mass changes the reference
        # endpoint coefficients while leaving coverage unchanged.
        n_o, t_n, speed = 1.4e15, 1000, 7800
        densities = dict.fromkeys(model.SPECIES_MASS_KG, 0.0)
        densities["O"] = n_o
        state = model.ReferenceState("NRLMSISE-00", t_n, speed, densities, 65)
        alternate = replace(state, number_density_m3=dict(densities, N2=3e15),
                            substrate_mass_amu=145)
        sesam = model.sesam_coverage(n_o, t_n, speed)
        self.assertNotEqual(model.evaluate("sesam-pilinski-2013", state)["effective_energy_accommodation"],
                            model.evaluate("sesam-pilinski-2013", alternate)["effective_energy_accommodation"])
        for selected in (state, alternate):
            self.assertEqual(model.evaluate("sesam-pilinski-2013", selected)["covered_fraction"],
                             sesam["covered_fraction"])
        for name, pressure, constant in (
                ("walker-rsm-cll", n_o * 1.38e-23 * t_n, 2.89e6),
                ("walker-mehta-dria", n_o * 1.380649e-23 * t_n, 1.44e6),
                ("walker-mehta-cll", n_o * 1.380649e-23 * t_n, 2.89e6)):
            with self.subTest(model=name):
                coverage = model.walker_coverage(name, n_o, t_n)
                self.assertAlmostEqual(coverage["pressure_pa"], pressure, places=18)
                self.assertAlmostEqual(coverage["covered_fraction"],
                                       constant * pressure / (1.0 + constant * pressure), places=14)
                self.assertEqual(model.evaluate(name, alternate)["covered_fraction"],
                                 coverage["covered_fraction"])
        self.assertEqual(model.sesam_coverage(0, t_n, speed)["covered_fraction"], 0)
        with self.assertRaises(ValueError):
            model.walker_coverage("walker-rsm-cll", n_o, 0)

    def test_reject_missing_or_unsupported_inputs(self):
        densities = dict.fromkeys(model.SPECIES_MASS_KG, 1.0)
        state = model.ReferenceState("NRLMSISE-00", 1000, 7500, densities, 65)
        for invalid in (
                replace(state, atmosphere="NRLMSIS 2.1"),
                replace(state, number_density_m3=dict(densities, Ar=1.0)),
                replace(state, neutral_temperature_k=0.0),
                replace(state, substrate_mass_amu=float("nan")),
                replace(state, relative_speed_m_s=float("inf")),
                replace(state, number_density_m3=dict(densities, O=-1.0))):
            with self.subTest(state=invalid), self.assertRaises(ValueError):
                model.evaluate("sesam-pilinski-2013", invalid)
        with self.assertRaises(ValueError):
            model.evaluate("walker-mehta-cll", state, "freundlich")
        with self.assertRaises(ValueError):
            model.mix_drag_area_m2(1, 2, -0.1)


if __name__ == "__main__":
    unittest.main()
