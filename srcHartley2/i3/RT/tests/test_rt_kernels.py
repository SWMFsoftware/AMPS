#!/usr/bin/env python3
"""Unit tests of the Monte Carlo RT kernels of ../rt_thick_correction.py, with independent analytic oracles and a
synthetic medium (no AMPS run needed). Run from any directory:

    python3 -m unittest discover -s srcHartley2/i3/RT/tests -v

Tests (each oracle is independent of the code under test):
  1. iso():          unit vectors; mean direction 0 within 5 standard errors.
  2. att():          exp(-p tau) per level; an empty level does not absorb, also for tau = inf.
  3. tally_index():  projected distance bin and azimuth sector of points with known geometry.
  4. sample_u():     conditioning u.k = v holds exactly; the conditional mean and covariance of an anisotropic drifting
                     Gaussian equal mu + S k (v - k.mu)/(k'Sk) and S - S k k'S/(k'Sk) (Gaussian conditioning formula).
  5. ray():          static, isothermal, uniform medium: tau = S n L G(v; sigma), G the normalized Gaussian, L the chord to
                     the domain edge; a ray aimed at the nucleus is flagged blocked.
  6. run_job():      synthetic coma (n ~ r^-2): photon conservation (injected = escaped + nucleus + left) to 1e-12 for a
                     thick H run and an O run with all O in J = 2; thin limit (cross section x 1e-6): C = 1 to 0.01 in
                     the projected-distance bins 100 km - 1e4 km.
"""
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rt_thick_correction as RT  # noqa: E402

np = RT.np
KB, AMU = RT.KB, RT.AMU


def synthetic_profile(n0=5e13, r0=1e3, vr=1000.0, temp=100.0):
    """n = n0 (r0/r)^2 on 1 km - 1e5 km, constant radial speed and temperature (dict as optical_depth.profile)."""
    r = np.geomspace(1e3, 1e8, 200)
    return {"r": r, "n": n0 * (r0 / r) ** 2, "vr": np.full_like(r, vr), "tpar": np.full_like(r, temp),
            "ttan": np.full_like(r, temp), "file": "synthetic", "sha256": "-"}


def write_run(dirpath, prof, out=1):
    """Minimal run directory: velocity files of H and O and the O brightness file with the geometry aux data."""
    plots = Path(dirpath) / "PT/plots"
    plots.mkdir(parents=True)
    head = ('VARIABLES = "X", "Number Density[1/m^3]", "Vx [m/s]", "Parallel Translational Temperature [K]", '
            '"Tangential Translational Temperature [K]"\n')
    rows = "".join(f"{a:.10e} {b:.10e} {c:.10e} {d:.10e} {e:.10e}\n"
                   for a, b, c, d, e in zip(prof["r"], prof["n"], prof["vr"], prof["tpar"], prof["ttan"]))
    for sp, s in (("H", 0), ("O", 2)):
        (plots / f"pic.{sp}.s={s}.out={out}.dat").write_text(head + rows)
    (plots / f"pic.O.brightness.s=2.out={out}.dat").write_text(
        'TITLE = "synthetic"\n'
        'DATASETAUXDATA HeliocentricRadialDirection="1 0 0"\n'
        'DATASETAUXDATA LineOfSightDirectionTowardObserver="0.5 0.8660254037844386 0"\n'
        'DATASETAUXDATA ImpactParameterDirection="0 0 1"\n'
        'ZONE T="none"\n')


class Kernels(unittest.TestCase):
    def test_iso(self):
        rng = np.random.default_rng(3)
        k = RT.iso(200000, rng)
        self.assertLess(np.max(np.abs(np.linalg.norm(k, axis=1) - 1)), 1e-12)
        se = 1.0 / math.sqrt(3 * len(k))                      # standard error of each mean component
        self.assertTrue(np.all(np.abs(k.mean(axis=0)) < 5 * se))

    def test_att(self):
        pops = np.array([1.0, 0.0, 0.0])
        a = RT.att(pops, np.array([0.0, 2.0, np.inf]))
        self.assertTrue(np.allclose(a[:, 0], [1.0, math.exp(-2.0), 0.0]))
        self.assertTrue(np.all(a[:, 1:] == 1.0))
        stat = np.array([5, 3, 1]) / 9.0
        b = RT.att(stat, np.array([1.5]))
        self.assertTrue(np.allclose(b[0], np.exp(-stat * 1.5)))

    def test_tally_index(self):
        n_obs = np.array([0.0, 0.0, 1.0])
        e1 = np.array([1.0, 0.0, 0.0])
        e2 = np.cross(n_obs, e1)
        rho_km = np.array([50.0, 50.0, 50.0, 50.0, 0.5, 5e6])
        ang = np.array([0.0, 0.5, 1.0, 1.5, 0.0, 0.0]) * math.pi
        x = np.stack([rho_km * 1e3 * np.cos(ang), rho_km * 1e3 * np.sin(ang), np.full(6, 7e6)], axis=1)
        ib, sec = RT.tally_index(x, n_obs, e1, e2)
        want = np.searchsorted(RT.RHO_EDGES_KM, 50.0) - 1
        self.assertTrue(np.all(ib[:4] == want))
        self.assertEqual(list(sec[:4]), [0, 1, 2, 3])
        self.assertEqual(list(ib[4:]), [-1, -1])                # inside 1 km and beyond 4e6 km: not tallied

    def test_sample_u_conditioning(self):
        prof = synthetic_profile(temp=100.0)
        prof["tpar"] = np.full_like(prof["r"], 400.0)        # anisotropic: radial T 4 x tangential T
        med = RT.Medium(prof, 1.00794, 0.4164, 121.567e-9, 1.0)
        rng = np.random.default_rng(11)
        n = 200000
        x = np.tile([3e6, 4e6, 0.0], (n, 1))                  # r = 5e6 m, radial unit (0.6, 0.8, 0)
        k = np.tile(np.array([1.0, 2.0, 2.0]) / 3.0, (n, 1))
        v = np.full(n, 1500.0)
        u = med.sample_u(x, k, v, rng)
        self.assertLess(np.max(np.abs(np.sum(u * k, axis=1) - v)), 1e-9 * 1500.0)
        rh = np.array([0.6, 0.8, 0.0])
        sr2, st2 = KB / (1.00794 * AMU) * 400.0, KB / (1.00794 * AMU) * 100.0
        Sig = st2 * np.eye(3) + (sr2 - st2) * np.outer(rh, rh)
        mu = 1000.0 * rh
        kk = k[0]
        Sk = Sig @ kk
        m_ref = mu + Sk * (1500.0 - kk @ mu) / (kk @ Sk)
        C_ref = Sig - np.outer(Sk, Sk) / (kk @ Sk)
        m = u.mean(axis=0)
        se = np.sqrt(np.maximum(np.diag(C_ref), 1e-30) / n)
        self.assertTrue(np.all(np.abs(m - m_ref) < 6 * se + 1e-6), (m, m_ref, se))
        C = np.cov(u.T)
        self.assertLess(np.max(np.abs(C - C_ref)) / np.max(np.abs(C_ref)), 0.02)

    def test_ray_uniform_medium(self):
        r = np.geomspace(1e3, 1e8, 50)
        prof = {"r": r, "n": np.full_like(r, 1e6), "vr": np.zeros_like(r), "tpar": np.full_like(r, 300.0),
                "ttan": np.full_like(r, 300.0)}
        med = RT.Medium(prof, 15.9994, 0.0520, 130.217e-9, 1.0)
        x = np.array([[2e7, 3e7, 0.0], [5e7, 0.0, 1e7]])
        d = np.array([[0.0, 0.0, 1.0], [0.6, 0.8, 0.0]])
        v = np.array([200.0, -700.0])
        s, cum, blocked = med.ray(x, d, v, 1.0)
        self.assertFalse(np.any(blocked))
        t0 = np.sum(x * d, axis=1)
        p2 = np.sum(x * x, axis=1) - t0 ** 2
        L = np.sqrt(1e16 - p2) - t0                           # chord from x to the edge r = 1e8 m
        sig2 = KB * 300.0 / (15.9994 * AMU)
        tau_ref = med.S * 1e6 * L * np.exp(-0.5 * v ** 2 / sig2) / np.sqrt(2 * math.pi * sig2)
        self.assertTrue(np.allclose(cum[:, -1], tau_ref, rtol=1e-9, atol=0), (cum[:, -1], tau_ref))
        self.assertTrue(np.allclose(s[:, -1], L, rtol=1e-12))
        _, _, blk = med.ray(np.array([[0.0, 0.0, 5e6]]), np.array([[0.0, 0.0, -1.0]]), np.array([0.0]), 1.0)
        self.assertTrue(blk[0])


class RunJob(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        write_run(cls.tmp.name, synthetic_profile())

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def job(self, **kw):
        base = {"case": 5, "line": "H", "pops": [1.0], "beta": 0.0, "q_ratio": 1.0, "n_samples": 16000, "seed": 7,
                "run": self.tmp.name, "out": 1}
        base.update(kw)
        return base

    def imbalance(self, res):
        return (res["injected"] - res["escaped"] - res["nucleus"] - res["left_after_kmax"]) / res["injected"]

    def test_conservation_thick_h(self):
        res = RT.run_job(self.job())
        self.assertLess(abs(self.imbalance(res)), 1e-12)
        self.assertEqual(res["left_after_kmax"], 0.0)

    def test_conservation_o_j2(self):
        res = RT.run_job(self.job(line="O", pops=[1.0, 0.0, 0.0], beta=0.2))
        self.assertLess(abs(self.imbalance(res)), 1e-12)

    def test_thin_limit(self):
        res = RT.run_job(self.job(sigma_scale=1e-6, n_samples=32000))
        C, _, th = RT.ratio(res, [0, 1, 2, 3])
        rc = np.sqrt(RT.RHO_EDGES_KM[1:] * RT.RHO_EDGES_KM[:-1])
        m = (rc > 100) & (rc < 1e4) & (th > 0)
        self.assertGreater(m.sum(), 20)
        self.assertLess(np.max(np.abs(C[m] - 1.0)), 0.01, C[m])


if __name__ == "__main__":
    unittest.main()
