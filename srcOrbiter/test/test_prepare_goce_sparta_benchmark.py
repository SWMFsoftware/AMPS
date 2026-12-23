#!/usr/bin/env python3
"""Synthetic contract checks for the GOCE/SPARTA input generator."""

import copy
from fractions import Fraction
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from convert_goce_sparta_mesh import bdf_text
from prepare_goce_sparta_benchmark import (
    KB_J_K, digest, make_configuration, make_deck, rotation, validate_conditions, validated_mesh,
)


class ContractFixtures(unittest.TestCase):
    # These manufactured inputs verify text generation and guard behavior.
    # They provide no flight, laboratory or SPARTA reference evidence.
    def setUp(self):
        self.mass = 2.65e-26
        self.speed = 7 * math.sqrt(2 * KB_J_K * 1000 / self.mass)
        self.node = {
            "table_node": [7, 0, 0], "reference_kind": "direct_simulation",
            "direct_node_evidence": "Synthetic positive fixture",
            "inflow_evidence": "Synthetic drift",
            "wall_evidence": "Synthetic diffuse wall",
            "gas_gas_collisions": False, "wall_model": "diffuse",
            "gas_minus_spacecraft_table_m_s": [self.speed, 0, 0],
            "gas_temperature_k": 1000.0, "speed_ratio_mass_kg": self.mass,
            "speed_ratio_abs_tolerance": 1e-7, "speed_ratio_tolerance_evidence": "Binary roundoff",
            "diffuse_emission_temperature_k": 620.0, "physical_wall_temperature_k": 400.0,
            "characteristic_speed_m_s": 9500.0, "seed": 20261222,
            "coefficient_uncertainty": {"kind": "unavailable", "source": "No observations in fixture"},
            "species": {"O": {"mass_kg": self.mass, "number_density_m-3": 1e14}},
        }
        self.keys = {(7, 0, 0): (-1.0, 0.25, 0.5), (7, 1, 0): (0.0, 0.0, 0.0)}
        self.basis = rotation([[0, -1, 0], [1, 0, 0], [0, 0, 1]])

    def test_rotation_force_normalization_inputs_and_deck(self):
        nodes, masses = validate_conditions([self.node], self.keys, self.basis, 4)
        self.assertEqual(masses, {"O": self.mass})
        record = nodes[0]
        np.testing.assert_equal(record["gas_minus_spacecraft_mesh_m_s"], [0.0, self.speed, 0.0])
        self.assertAlmostEqual(record["calculated_speed_ratio"], 7.0)
        self.assertEqual(record["dynamic_pressure_pa"], 0.5*self.mass*1e14*self.speed**2)
        deck = make_deck(record, 4, 175)
        self.assertIn("required_mpi_ranks = 4", deck)
        self.assertIn("wall_temperature_k = 620", deck)
        self.assertNotIn("wall_temperature_k = 400", deck)
        self.assertIn("number_density_m-3 = 100000000000000", deck)

    def test_lookup_rejected(self):
        self.node["reference_kind"] = "spline_lookup"
        with self.assertRaisesRegex(ValueError, "not an identified direct simulation"):
            validate_conditions([self.node], self.keys, self.basis, 4)

    def test_mismatched_speed_and_handedness_rejected(self):
        with self.assertRaisesRegex(ValueError, "right-handed"):
            rotation([[1, 0, 0], [0, 1, 0], [0, 0, -1]])
        self.node["gas_temperature_k"] *= 2
        with self.assertRaisesRegex(ValueError, "do not match S"):
            validate_conditions([self.node], self.keys, self.basis, 4)

    def test_mpi_seed_overlap_rejected(self):
        second = copy.deepcopy(self.node)
        second["table_node"] = [7, 1, 0]
        second["seed"] += 3
        with self.assertRaisesRegex(ValueError, "MPI seeds overlap"):
            validate_conditions([self.node, second], self.keys, self.basis, 4)

    def test_actual_domain_offsets_and_build_settings(self):
        config = make_configuration(dict(reference_injection_count=64, initial_sample_length=25,
                                         particle_buffer_length=2000, low_domain_extent_fractions=[0.5, 1, 2],
                                         high_domain_extent_fractions=[1, 1.5, 2]), {"O": self.mass})
        self.assertIn("xMinOffset=0.5, 1, 2", config)
        self.assertIn("xMaxOffset=1, 1.5, 2", config)
        self.assertIn("#include species.input", config)
        self.assertIn("SpeciesList=O", config)
        self.assertIn("meshfile=goce-sparta-metres.bdf", config)
        self.assertIn("Rnd=MersenneTwister", config)
        self.assertNotIn("const (N2_NRLMSIS,N2_NRLMSIS)", config)

    def test_positive_geometry_gate_and_geometry_rejected_after_face_flip(self):
        p = [tuple(map(Fraction, xyz)) for xyz in ((0, 0, 0), (1, 0, 0), (0, 3, 0), (0, 0, 9))]
        faces = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]
        with TemporaryDirectory() as temp:
            path = Path(temp) / "tetrahedron.bdf"
            path.write_text(bdf_text(p, faces))
            definition = dict(bdf_sha256=digest(path.read_bytes()), coordinate_unit="m",
                              source="Analytic tetrahedron fixture",
                              matching_evidence="Verification fixture only", table_origin_in_mesh_m=[0, 0, 0])
            self.assertEqual(validated_mesh(path, definition)["topology"]["facets"], 4)
            faces[0] = faces[0][::-1]
            path.write_text(bdf_text(p, faces))
            with self.assertRaisesRegex(ValueError, "hash"):
                validated_mesh(path, definition)
            definition["bdf_sha256"] = digest(path.read_bytes())
            with self.assertRaisesRegex(ValueError, "embedded shell"):
                validated_mesh(path, definition)


if __name__ == "__main__":
    unittest.main()
