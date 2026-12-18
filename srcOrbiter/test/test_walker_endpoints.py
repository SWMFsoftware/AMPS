#!/usr/bin/env python3
"""Checks for pairing AMPS Walker CLL endpoints and mixing their drag."""

import argparse
import copy
from decimal import Decimal
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import walker_endpoints as walker


class WalkerEndpointTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.job = root / "campaign"
        # This test uses the pure-O published RSM setup to check coefficients.
        # Its files and force samples exercise the CLI receipt format.
        self.state = {
            "atmosphere": "NRLMSISE-00", "neutral_temperature_k": 1100.0,
            "relative_speed_m_s": 7500.0, "substrate_mass_amu": 26.973168473361348,
            "number_density_m3": {"H": 0.0, "He": 0.0, "N": 0.0, "N2": 0.0,
                                  "O": 1e16, "O2": 0.0},
        }
        self.args = argparse.Namespace(
            directory=self.job, reference_state=root / "state.json", mesh=root / "mesh.bdf",
            executable=root / "solver", model="walker-rsm-cll", isotherm="langmuir",
            velocity_m_s=[-7500.0, 0.0, 0.0], wall_temperature_k=300.0,
            characteristic_speed_m_s=11000.0, iterations=1, ranks=3, seed=100,
            provenance="Published RSM numbers in a code verification fixture",
        )
        self.args.reference_state.write_text(json.dumps(self.state))
        self.args.mesh.write_text("geometry fingerprint fixture")
        self.args.executable.write_text("solver fingerprint fixture")

    def prepare(self):
        walker.prepare(self.args)
        return walker.load_plan(self.job)

    def test_public_example_endpoint_settings(self):
        plan = self.prepare()
        # Independent decimal arithmetic using the masses, shape factor,
        # isotherm coefficient and pressure from the pinned public C source.
        mu = Decimal("2.657e-26") / Decimal("4.479e-26")
        normal = Decimal("4.8") * mu / (1 + mu)**2 - 1
        kp = Decimal("2.89e6") * Decimal("1e16") * Decimal("1.38e-23") * 1100
        self.assertAlmostEqual(float(normal), plan["parameters"]["clean"]["O_NRLMSIS"]
                               ["normal_energy_accommodation"], places=14)
        self.assertAlmostEqual(float(kp / (1 + kp)), plan["reference"]["covered_fraction"],
                               places=14)
        self.assertEqual(plan["parameters"]["covered"], {"O_NRLMSIS": {
            "normal_energy_accommodation": 1, "tangential_momentum_accommodation": 1}})
        self.assertEqual(plan["density_m3"], {"O_NRLMSIS": 1e16})
        self.assertEqual(plan["seeds"], {"clean": 100, "covered": 103})
        self.assertIn("seed_offset = 3", (self.job / "walker.in").read_text())

    def test_reject_unsupported_conventions_and_seed_interval(self):
        for model in ("sesam-pilinski-2013", "walker-mehta-dria"):
            with self.subTest(model=model), self.assertRaises(ValueError):
                # The public CLI accepts CLL only. A mismatched invocation
                # of the Python helper must also fail before staging a deck.
                args = argparse.Namespace(**vars(self.args))
                args.model = model
                walker.prepare(args)
        self.args.seed = walker.MAX_SEED - 4
        with self.assertRaises(ValueError):
            walker.prepare(self.args)
        self.args.seed = 100
        self.state["number_density_m3"]["Ar"] = 1
        self.args.reference_state.write_text(json.dumps(self.state))
        with self.assertRaisesRegex(ValueError, "six reference species"):
            walker.prepare(self.args)

    def test_mehta_maps_species_specific_normal_coefficients(self):
        self.args.model = "walker-mehta-cll"
        self.state["number_density_m3"]["N2"] = 4e15
        self.args.reference_state.write_text(json.dumps(self.state))
        plan = self.prepare()
        mass = Decimal(str(self.state["substrate_mass_amu"]))
        for gas, mass_amu in (("O_NRLMSIS", "15.999"), ("N2_NRLMSIS", "28.014")):
            ratio = Decimal(mass_amu) / mass
            expected = max(0, Decimal("6") * ratio / (1 + ratio)**2 - 1)
            self.assertAlmostEqual(float(expected), plan["parameters"]["clean"][gas]
                                   ["normal_energy_accommodation"], places=14)
            self.assertEqual(plan["parameters"]["covered"][gas],
                             {"normal_energy_accommodation": 1, "tangential_momentum_accommodation": 1})

    def write_endpoint(self, plan, wall, drag):
        path = self.job / wall
        plots = path / "PT" / "plots"
        plots.mkdir(parents=True)
        q = (0.5 * 0.5e-9) * 7500 ** 2
        record = {
            "schema": "amps-orbiter-force-record/1", "mpi_processes": 3,
            "openmp_threads_per_process": 1, "sample_length_iterations": 25, "output_number": 0,
            "runtime_input": {"path": "../walker.in", "case": "", "wall": wall,
                              "resolved_sha256": plan["deck_sha256"]},
            "random_seed": {"run_seed": plan["seeds"][wall]},
            "gas_surface_interaction": {"model": {"O_NRLMSIS": "cll"}, "wall_temperature_k": 300},
            "inflow": {"velocity_m_s": [-7500, 0, 0], "speed_m_s": 7500, "temperature_k": 1100,
                       "mass_density_kg_m-3": 0.5e-9, "species": [
                           {"name": "O_NRLMSIS", "number_density_m-3": 1e16, "mass_kg": 5e-26}]},
            "frame": "mesh axes",
            "projected_area_m2": 2.0,
            "total": {"drag_N": drag, "sigma_drag_N": 0.1, "force_N": [-drag, 0.0001, 0.0002],
                      "Cd": drag / (q * 2.0), "hits": 100},
        }
        expected = plan["parameters"][wall]["O_NRLMSIS"]
        (path / "run.status").write_text("0\n")
        (plots / "force.json").write_text(json.dumps(record))
        (plots / "drag-coefficient-test.dat").write_text(
            f"resolved_sha256={plan['deck_sha256']}\nwall={wall}\nseed={plan['seeds'][wall]}\n"
            "iterations=1\nsample_length=25\ncharacteristic_speed_m_s=1.1e4\n"
            f"species.O_NRLMSIS.normal_energy_accommodation={expected['normal_energy_accommodation']:.9e}\n"
            "species.O_NRLMSIS.tangential_momentum_accommodation=1\n")
        return plots

    def test_weighted_drag_and_uncertainty(self):
        # Fabricated numerical outputs test the pairing contract independently
        # of collision sampling and the public RSM example coefficients.
        plan = self.prepare()
        self.write_endpoint(plan, "clean", 0.10)
        self.write_endpoint(plan, "covered", 0.50)
        clean, covered = [walker.read_endpoint(self.job, plan, wall) for wall in walker.WALLS]
        q = 0.0140625
        mean = walker.mix(clean, covered, 0.25)
        self.assertAlmostEqual(mean["drag_N"], 0.20)
        self.assertAlmostEqual(mean["drag_area_m2"], 0.20/q)
        self.assertAlmostEqual(mean["Cd"], 0.20/(2*q))
        self.assertAlmostEqual(mean["independent_hit_drag_sigma_N"], math.sqrt(10)/40)
        self.assertAlmostEqual(walker.mix(clean, covered, 0)["drag_N"], 0.10)
        self.assertAlmostEqual(walker.mix(clean, covered, 1)["drag_N"], 0.50)
        with self.assertRaises(ValueError):
            walker.mix(clean, covered, math.nan)
        changed = copy.deepcopy(covered)
        changed["sample_length"] += 1
        with self.assertRaisesRegex(ValueError, "sample_length"):
            walker.mix(clean, changed, 0.25)

    def test_reject_swapped_output_and_changed_artifacts(self):
        plan = self.prepare()
        self.write_endpoint(plan, "clean", 0.10)
        covered = self.write_endpoint(plan, "covered", 0.50)
        force = covered / "force.json"
        original = json.loads(force.read_text())
        for section, field, value in (("runtime_input", "wall", "clean"),
                                      ("random_seed", "run_seed", 100),
                                      ("inflow", "temperature_k", 900),
                                      ("total", "hits", 0),
                                      ("total", "drag_N", 5)):
            with self.subTest(field=field):
                changed = copy.deepcopy(original)
                changed[section][field] = value
                force.write_text(json.dumps(changed))
                with self.assertRaises(ValueError):
                    walker.read_endpoint(self.job, plan, "covered")
        self.assertEqual(plan, walker.load_plan(self.job))
        (self.job / "covered" / "goce.bdf").write_text("other geometry")
        with self.assertRaisesRegex(ValueError, "endpoint mesh"):
            walker.load_plan(self.job)


if __name__ == "__main__":
    unittest.main()
