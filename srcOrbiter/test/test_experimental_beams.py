"""Offline checks of the beam campaign design. The MPI runner tests the solver."""
import math
import unittest

from experimental_beams import DECK, RANKS, matrix
from goce_plate_controls import SPECIES
from sphere_drag_check import case_parameters, resolve_case


class ExperimentalBeamPlan(unittest.TestCase):
    def test_complete_matrix_and_disjoint_rank_seeds(self):
        # A repeated directory or a reused rank seed invalidates the
        # comparison even when each individual trajectory is correct.
        rows = list(matrix())
        self.assertEqual(len(rows), 12)
        self.assertEqual(len({r[0] for r in rows}), len(rows))
        self.assertEqual(RANKS, 4)
        seeds = set()
        for _, case, _, base, count in rows:
            run = resolve_case(DECK, case).find("run")
            self.assertEqual(int(run.keys["wall_samples"]), count)
            self.assertEqual(count, 1_000_000 if case == "dcll-silica" else 4096)
            block = set(range(base, base + RANKS))
            self.assertTrue(seeds.isdisjoint(block))
            self.assertGreater(min(block), 0)
            self.assertLessEqual(max(block), 2**31 - 1)
            seeds.update(block)
        for specimen in ("raw-fep", "raw-alodine"):
            self.assertEqual([r[2] for r in rows if r[1] == specimen], [0, 15, 30, 45, 60])
        self.assertEqual([(r[1], r[2]) for r in rows if r[1] in ("raw-smooth", "dcll-silica")],
                         [("raw-smooth", 45), ("dcll-silica", 60)])

    def test_beam_energy_and_selection(self):
        # Check the deck with the independent Python case resolver before
        # spending CPU time on the finite-well histories. The production
        # preflight separately checks the resolved settings on all ranks.
        symbol = "O_NRLMSIS"
        for case in ("raw-fep", "raw-alodine", "raw-smooth", "dcll-silica"):
            with self.subTest(case=case):
                state = case_parameters(DECK, case, symbol)
                energy_j = 0.5 * SPECIES[symbol] * sum(v*v for v in state["velocity"])
                self.assertEqual(state["density"], 1.0)
                if case == "dcll-silica":
                    self.assertEqual(state["model"], "dcll_beam_experimental")
                    self.assertEqual(state["wall_temperature"], 675)
                    self.assertEqual(state["par"]["beam_energy_ev"], 5)
                    self.assertEqual(state["par"]["beam_incidence_deg"], 60)
                    self.assertTrue(math.isclose(energy_j / 1.602176634e-19, 5, rel_tol=1e-12))
                else:
                    self.assertEqual(state["model"], "raw3d_experimental")
                    self.assertEqual(state["wall_temperature"], 373.15)
                    self.assertTrue(math.isclose(energy_j * 6.02214076e23, 451900, rel_tol=1e-12))
                    axis = [state["par"]["principal_"+j] for j in "xyz"]
                    self.assertEqual(axis, [-0.6, 0.64, 0.48])


if __name__ == "__main__":
    unittest.main()
