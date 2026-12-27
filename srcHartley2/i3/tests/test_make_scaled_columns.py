#!/usr/bin/env python3
"""Tests of srcHartley2/i3/tools/make_scaled_columns.py (2026-12-24).

column_density() is checked against closed-form columns (uniform density; n = K/r^2) and against an independent
fine-grid quadrature of a piecewise-linear density; source_ancestors()/scaling_factors() against the reaction list
of the committed campaign inputs (srcHartley2/i3/campaigns/qfit_20261123/i3.conf, i3.in)."""
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPOSITORY / "srcHartley2/i3/tools"))
import make_scaled_columns as M  # noqa: E402

RNUC = 2.5e3          # m
REDGE = 4.0e9         # m


def geometric_nodes(n=3200):
    return np.geomspace(RNUC, REDGE, n)


class ColumnDensityTest(unittest.TestCase):
    def test_uniform_density(self):
        # n = n0 on [r_nuc, R]: N = 2 n0 sqrt(R^2 - b^2) (b >= r_nuc); near side n0 (sqrt(R^2-b^2) - sqrt(rn^2-b^2))
        r = geometric_nodes(500)
        n0 = 3.7e10
        b = np.array([0.0, 1.0e3, 2.5e3, 2.0e6, 1.0e9, 3.9e9])
        got = M.column_density(r, np.full_like(r, n0), b, RNUC)
        want = np.where(b >= RNUC, 2 * n0 * np.sqrt(REDGE ** 2 - b ** 2),
                        n0 * (np.sqrt(REDGE ** 2 - b ** 2) - np.sqrt(np.maximum(RNUC ** 2 - b ** 2, 0))))
        np.testing.assert_allclose(got, want, rtol=1e-12)

    def test_inverse_square(self):
        # n = K/r^2: N = (2K/b) atan(sqrt(R^2-b^2)/b) for b >= r_nuc; N(0) = K (1/r_nuc - 1/R) (near side only).
        # Linear interpolation between geometric nodes (ratio 1.0045) is accurate to ~2e-5.
        r = geometric_nodes()
        K = 1.0e25
        b = np.array([0.0, 2.0e6, 2.0e7, 2.0e8, 1.0e9, 3.0e9])
        got = M.column_density(r, K / r ** 2, b, RNUC)
        want = np.empty_like(b)
        want[0] = K * (1 / RNUC - 1 / REDGE)
        bb = b[1:]
        want[1:] = 2 * K / bb * np.arctan(np.sqrt(REDGE ** 2 - bb ** 2) / bb)
        np.testing.assert_allclose(got, want, rtol=1e-4)

    def test_piecewise_linear_vs_quadrature(self):
        # random piecewise-linear density on coarse nodes; independent quadrature along the line of sight
        rng = np.random.default_rng(20261224)
        r = np.sort(np.concatenate(([RNUC, REDGE], rng.uniform(RNUC, REDGE, 30))))
        n = rng.uniform(0.0, 1.0, r.size)
        for bk in (0.0, 1.0e3, 7.3e7, 1.234e9):
            s_lo = math.sqrt(max(max(RNUC, bk) ** 2 - bk ** 2, 0.0))
            s = np.linspace(s_lo, math.sqrt(REDGE ** 2 - bk ** 2), 400001)
            vals = np.interp(np.sqrt(bk ** 2 + s ** 2), r, n)
            quad = float(np.sum(0.5 * (vals[1:] + vals[:-1]) * np.diff(s))) * (2.0 if bk >= RNUC else 1.0)
            got = float(M.column_density(r, n, [bk], RNUC)[0])
            self.assertAlmostEqual(got / quad, 1.0, delta=1e-6, msg=f"b = {bk}")

    def test_beyond_edge_is_zero(self):
        r = geometric_nodes(100)
        self.assertEqual(float(M.column_density(r, np.ones_like(r), [REDGE * 1.01], RNUC)[0]), 0.0)


class ReadProfileTest(unittest.TestCase):
    HEAD = 'VARIABLES="X", "Number Density[1/m^3]", "Vx [m/s]"\n'

    def write(self, tmp, rows):
        path = Path(tmp) / "pic.H.s=0.out=6.dat"
        path.write_text(self.HEAD + "".join(" ".join(map(str, row)) + "\n" for row in rows))
        return path

    def test_duplicate_block_node_removed(self):
        with tempfile.TemporaryDirectory() as tmp:
            r, n, ndup = M.read_profile(self.write(tmp, [(1.0, 5.0, 0), (2.0, 4.0, 0), (2.0, 4.0, 1), (3.0, 3.0, 0)]))
            np.testing.assert_array_equal(r, [1.0, 2.0, 3.0])
            np.testing.assert_array_equal(n, [5.0, 4.0, 3.0])
            self.assertEqual(ndup, 1)

    def test_conflicting_duplicate_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                M.read_profile(self.write(tmp, [(1.0, 5.0, 0), (2.0, 4.0, 0), (2.0, 4.5, 1), (3.0, 3.0, 0)]))


class ScalingFamilyTest(unittest.TestCase):
    def test_campaign_reactions(self):
        camp = REPOSITORY / "srcHartley2/i3/campaigns/qfit_20261123"
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(camp / "i3.conf", Path(tmp) / "i3.conf")
            shutil.copy(camp / "i3.in", Path(tmp) / "i3.in")
            for case in range(1, 7):
                anc, sources, _ = M.source_ancestors(Path(tmp), case)
                self.assertEqual(sources, {"H2O", "CO", "CO2"})
                for sp in ("H2O", "OH", "H", "H2", "O"):
                    self.assertEqual(anc[sp], {"H2O"}, sp)
                self.assertEqual(anc["CO"], {"CO"})
                self.assertEqual(anc["CO2"], {"CO2"})
                fac = M.scaling_factors(anc, 0.75)
                self.assertEqual({sp: f for sp, (f, _) in fac.items()},
                                 {"H": 0.75, "H2": 0.75, "O": 0.75, "OH": 0.75, "H2O": 0.75, "CO": 1.0, "CO2": 1.0})

    def test_ambiguous_ancestry_stops(self):
        anc = {sp: {"H2O"} for sp in M.SPECIES_ORDER}
        anc["O"] = {"H2O", "CO2"}
        with self.assertRaises(SystemExit):
            M.scaling_factors(anc, 0.75)


class ObservationTest(unittest.TestCase):
    """Selection rule of item 5 on the committed observation files, and the bin mean of the model."""

    def setUp(self):
        self.archive = M.read_obs_archive(M.OBS_ARCHIVE)

    def test_archive_cases_use_archive(self):
        for c in (3, 5):
            obs, src = M.observations(c, self.archive, M.OBS_REFERENCE_DIR)
            self.assertEqual(src, "archive")
            self.assertEqual(sorted(obs), ["H", "O", "OH"])

    def test_other_cases_use_reference_oh_h(self):
        for c in (1, 2, 4, 6):
            obs, src = M.observations(c, self.archive, M.OBS_REFERENCE_DIR)
            self.assertEqual(src, "reference")
            self.assertEqual(sorted(obs), ["H", "OH"])
            for ob in obs.values():
                self.assertTrue(np.all(ob["xl"] < ob["x"]) and np.all(ob["x"] < ob["xu"]))
                self.assertTrue(np.all(ob["y"] > 0))

    def test_bin_mean_of_power_law(self):
        """B = K/b on a fine log grid: the mean over [a, c] is K ln(c/a)/(c - a)."""
        b = np.geomspace(2.5e3, 4e9, 400)
        ob = {"x": np.array([3.0]), "xl": np.array([2.0]), "xu": np.array([4.0])}
        mean, centre = M.model_at_obs(b, 1e20 / b, ob)
        self.assertAlmostEqual(mean[0] / (1e20 * math.log(2.0) / 2e8), 1.0, delta=1e-6)
        self.assertAlmostEqual(centre[0] / (1e20 / 3e8), 1.0, delta=1e-9)

    def test_bin_past_model_end_is_nan(self):
        b = np.geomspace(2.5e3, 1e8, 50)
        ob = {"x": np.array([0.5, 1.5]), "xl": np.array([0.0, 1.0]), "xu": np.array([0.9, 2.0])}
        mean, centre = M.model_at_obs(b, np.ones_like(b), ob)
        self.assertAlmostEqual(mean[0], 1.0, delta=1e-12)
        self.assertTrue(np.isnan(mean[1]) and np.isnan(centre[1]))


class RTCorrectionTest(unittest.TestCase):
    """Selection of the RT entries (item 6) on the committed RT reference, and the interpolation of C_RT."""

    def setUp(self):
        import json
        self.rt = json.loads(M.RT_JSON.read_text())
        self.entry = {(e["case"], e["line"]): e for e in self.rt["results"]}

    def shas(self, c):
        return {sp: self.entry[c, tag]["profile_sha256"] for sp, tag in M.RT_ENTRY.items()}

    def test_matching_run_gets_h_and_o(self):
        for c in (3, 5):
            out, notes = M.rt_corrections(self.rt, c, self.entry[c, "H"]["q_ratio"], self.shas(c))
            self.assertEqual(sorted(out), ["H", "O"])
            self.assertEqual(notes, [])
            np.testing.assert_array_equal(out["O"][1], self.entry[c, "O_J2"][M.RT_SECTOR]["C"])

    def test_other_q_or_profile_gets_none(self):
        q = self.entry[3, "H"]["q_ratio"]
        out, notes = M.rt_corrections(self.rt, 3, q * 1.01, self.shas(3))
        self.assertEqual(out, {})
        self.assertEqual(len(notes), 2)
        out, notes = M.rt_corrections(self.rt, 3, q, {"H": "0" * 64, "O": self.shas(3)["O"]})
        self.assertEqual(sorted(out), ["O"])
        self.assertEqual(len(notes), 1)

    def test_case_without_entry_gets_none(self):
        out, notes = M.rt_corrections(self.rt, 1, 0.5774, {"H": "x", "O": "y"})
        self.assertEqual((out, notes), ({}, []))

    def test_rt_factor_interpolation(self):
        rho = np.array([1.0, 10.0, 100.0])
        C = np.array([0.5, np.nan, 0.8])
        f = M.rt_factor(np.array([0.0, 1e2, 1e3, 1e4, 1e5, 1e6]), rho, C)
        self.assertTrue(np.isnan(f[0]))                    # b = 0: undefined (occultation counted once)
        expect = np.exp(np.interp(np.log([1.0, 1.0, 10.0, 100.0, 100.0]), np.log([1.0, 100.0]), np.log([0.5, 0.8])))
        np.testing.assert_allclose(f[1:], expect, rtol=1e-14)


if __name__ == "__main__":
    unittest.main()
