#!/usr/bin/env python3
"""Checks of the i3_nife inputs (srcHartley2/i3/nife/prepare_i3_nife.py and reference/).

- every reaction conserves the compiled species masses exactly (input/species.input);
- the collision table holds all 21 pairs and equals what tools/make_collision_table.py writes;
- the carbonyl source rates cannot reach input/ while the eq. 4 rescaling is pending;
- every brightness model named by the generator exists in the core resonance-fluorescence module;
- the characteristic speeds bound the K-body recoil of every product (all excess energy to one product);
- when input/i3_nife.conf and input/i3_nife.in exist, they are current (--check).
"""
from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
NIFE = Path(__file__).resolve().parents[1]
REPO = NIFE.parents[2]
SPEC = importlib.util.spec_from_file_location("prepare_i3_nife", NIFE / "prepare_i3_nife.py")
P = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(P)


class Inputs(unittest.TestCase):
    def test_mass_conservation(self):
        masses = P.species_masses_amu()
        for r in P.load_csv(P.REFERENCE / "nife_reactions.csv"):
            products = P.expand(r["products"])
            if products:
                self.assertAlmostEqual(sum(masses[p] for p in products) / masses[r["reactants"]], 1.0, delta=1e-12)
        self.assertAlmostEqual(masses["FE"], 55.845)
        self.assertAlmostEqual(masses["NI"], 58.6934)

    def test_collision_table_complete_and_reproducible(self):
        table = P.load_collisions(P.REFERENCE / "nife_collisions.csv")
        self.assertEqual(len(table), 21)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "c.csv"
            subprocess.run([sys.executable, str(NIFE / "tools/make_collision_table.py"), "--out", str(out)],
                           check=True, capture_output=True)
            ref = list(csv.DictReader((P.REFERENCE / "nife_collisions.csv").open()))
            self.assertEqual(list(csv.DictReader(out.open())), ref)

    def test_pending_rates_are_not_written_to_input(self):
        sources = {r["species"]: r for r in P.load_csv(P.REFERENCE / "nife_case2_sources.csv")}
        if any(r["amps_rate_s-1"] == "PENDING_EQ4" for r in sources.values()):
            with self.assertRaises(SystemExit):
                P.model_inputs(False, P.REFERENCE / "nife_collisions.csv")
            proc = subprocess.run([sys.executable, str(NIFE / "prepare_i3_nife.py"), "--provisional-published-q"],
                                  capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("refusing", proc.stderr + proc.stdout)

    def test_models_exist_in_core_module(self):
        core = (REPO / "src/models/resonance_fluorescence/resonance_fluorescence.cpp").read_text()
        for _, sp, _, model, _, _ in P.EMISSIONS:
            self.assertIn(f'"{model}"', core)
            self.assertEqual(model[:2], sp[:2])

    def test_characteristic_speeds_bound_recoil(self):
        masses = P.species_masses_amu()
        reactions = P.load_csv(P.REFERENCE / "nife_reactions.csv")
        speeds = P.characteristic_speeds(reactions, masses, ["H2O", "FECO5", "NICO4"])
        self.assertEqual(speeds["H2O"], 2500)
        # Fe: 2500 m/s + the recoil of Fe taking all 1.05 eV against 5 CO
        self.assertGreater(speeds["FE"], 2500 + 1600)
        self.assertGreater(speeds["CO"], speeds["FE"])

    def test_checked_in_files_are_current(self):
        if not (REPO / "input/i3_nife.in").exists():
            self.skipTest("input/i3_nife.in not generated yet (eq. 4 pending)")
        subprocess.run([sys.executable, str(NIFE / "prepare_i3_nife.py"), "--check"], check=True)


if __name__ == "__main__":
    unittest.main()
