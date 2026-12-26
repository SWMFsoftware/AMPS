#!/usr/bin/env python3
"""Analytical and rejection checks for the read-only lunar replay.

No measurements enter these algebraic fixtures. Geometry checks use the
frozen dimensions of the numerical cases. A bad row has to fail for its
specified reason before a population forecast can be interpreted.
"""
import tempfile
import unittest
from pathlib import Path

import numpy as np

import audit_wind_observer as audit


class TestGeometry(unittest.TestCase):
    def test_integer_tiling(self):
        # Coarse and fine sites share a lattice in integer half-cell units.
        # The missing central coarse cube covers exactly one eighth by volume.
        for n in (16, 32, 64):
            keys = audit.mesh(n, 1.)
            self.assertEqual(np.sum(keys[:, 3] == 2), 7*n**3//8)
            self.assertEqual(np.sum(keys[:, 3] == 1), n**3)
            audit.verify_tiling(keys[::-1], n, 1.)
        keys = audit.mesh(32, 0.)
        self.assertEqual(len(keys), 32768)
        audit.verify_tiling(keys, 32, 0.)
        for wrong in (keys[1:], np.vstack((keys[0], keys)), np.vstack((keys[1], keys[1:]))):
            with self.assertRaisesRegex(ValueError, "leaf tiling"):
                audit.verify_tiling(wrong, 32, 0.)

    def test_masks(self):
        for n, guide, counts in [(16, [0., 1.5, 0.], (512, 288, 1632, 608)),
                                 (64, [6.39, 2.33, 0.], (57344, 31732, 152544, 105674))]:
            keys = audit.mesh(n, 1.)
            h = keys[:, 3]*2./n
            centre = keys[:, :3]*2./n+h[:, None]/2-2.
            masks = audit.masks(centre, h, .5116, 4./n, 1., True)
            downstream = masks["downstream"]
            both = downstream | masks["lateral"]
            veto = audit.field_veto(centre, h, guide, 1.+8./n)
            self.assertTrue(np.array_equal(veto, audit.field_veto(centre, h, -np.array(guide), 1.+8./n)))
            self.assertEqual((downstream.sum(), (downstream & ~veto).sum(),
                              both.sum(), (both & ~veto).sum()), counts)

    def test_tangent(self):
        # A cell of width 0.5 with centre at y=1.25 just touches the
        # closed y=1 buffer. The first strictly exterior binary64 value
        # is a different input. Zero and non-finite fields veto a line.
        centre = np.array([[2., 1.25, 0.], [2., np.nextafter(1.25, 2.), 0.]])
        for direction, expected in (([1., 0., 0.], [True, False]),
                                    ([0., 0., 0.], [True, True]),
                                    ([np.nan, 0., 0.], [True, True])):
            self.assertEqual(audit.field_veto(centre, np.full(2, .5), direction, 1.).tolist(), expected)


class TestPhysicalLedgers(unittest.TestCase):
    def test_species_and_unequal_weights(self):
        # Cell zero has weights 1 and 3 and speeds 1 and 5. Its mean
        # speed is 4 and its central second moment is 12. The proton
        # weight is unrelated. Neither a slot count nor one launch
        # weight can reproduce both species budgets.
        p = np.zeros(4, dtype=audit.RECORD)
        p["cell"] = [0, 0, 0, 1]
        p["w"] = [1, 3, 10, 4]
        p["v"][:, 0] = [1, 5, -20, 0]
        p["s"] = [0, 0, 1, 0]
        ids = np.arange(1, 5)
        rows = audit.weighted_moments(p, ids, 3)
        self.assertEqual(rows[0][0].tolist(), [4, 4, 0])
        self.assertEqual(rows[1][0].tolist(), [10, 0, 0])
        self.assertEqual(rows[0][1][0, 0], 4)
        self.assertEqual(rows[0][2][0], 12)
        self.assertEqual(rows[0][3][0], 1.6)
        cfg = dict(speed_m_s=1, length_m=1, marker_weight_unit=1, B_T=1,
                   imf_x=0, imf_y=0, imf_z=0, mass_i_kg=3*audit.KB, mass_e_kg=3*audit.KB)
        sample = audit.regions(rows, cfg, np.zeros((3, 3)), np.array([1., 2., 1.]),
                               {"mixed": np.ones(3, dtype=bool)})["mixed"]
        self.assertAlmostEqual(sample["e_density_m3"], .8)
        self.assertAlmostEqual(sample["e_T_local_K"], 1.5)
        self.assertAlmostEqual(sample["e_T_pooled_K"], 5.5)
        p["w"][0] = -1.
        with self.assertRaisesRegex(ValueError, "weight or species"):
            audit.weighted_moments(p, ids, 3)

    def test_face_units_charge_momentum_energy(self):
        # One normalized proton crosses with v=(-3,4,0) and W=2.
        row = dict(macro_count=1, represented_number=2., charge_norm=2., px_norm=-6.,
                   py_norm=8., pz_norm=0., kinetic_norm=25.)
        records = [dict(weight=2., vx=-3., vy=4., vz=0.)]
        cfg = dict(mass_i_kg=1.)
        audit.face_budget(records, row, 1, cfg)
        for channel in ("represented_number", "charge_norm", "px_norm", "kinetic_norm"):
            with self.assertRaisesRegex(ValueError, channel):
                audit.face_budget(records, dict(row, **{channel: -row[channel]}), 1, cfg)

    def test_identity_and_clock(self):
        # Exchange two markers and recycle both slots. With identical
        # species and weights only the actual trajectory distinguishes
        # a swapped ID from a valid ownership change.
        p = np.zeros(2, dtype=audit.RECORD)
        p["w"] = 1.
        p["x"][:, 0] = [1., 2.]
        p["v"][:, 0] = [.25, -.25]
        q = p.copy()
        q["x"] += q["v"]
        ids, owner = np.array([1, 2]), np.array([0, 1])
        old = (ids, p, owner)
        def replay(tags):
            return audit.check_motion(old, (tags, q, owner[::-1]), {}, 1., 3)
        self.assertEqual(replay(ids)["migration_by_species"][0]["sent"], [1, 1, 0])
        with self.assertRaisesRegex(ValueError, "post-kick trajectory"):
            replay(ids[::-1])
        with self.assertRaisesRegex(ValueError, "missing inlet generation"):
            replay(ids+2)
        q["w"][0] *= 8.
        with self.assertRaisesRegex(ValueError, "transported weight"):
            replay(ids)

    def test_missing_or_duplicate_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"bad.tsv"
            for problem, reason in (("step\tstep\n1\t2\n", "schema"), ("a\tb\n1\n", "table width")):
                path.write_text(problem)
                with self.assertRaisesRegex(ValueError, reason):
                    list(audit.table(path))


if __name__ == "__main__":
    unittest.main(verbosity=2)
