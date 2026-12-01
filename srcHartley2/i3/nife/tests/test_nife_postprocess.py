#!/usr/bin/env python3
"""Independent checks of the i3_nife post-processing geometry (tools/nife_postprocess.py).

1. Pixel mean of B = 1/rho over a square of side a centred on the comet: 4 ln(1 + sqrt 2) / a (exact).
2. Pixel mean of a constant: the constant, for centred and off-centre pixels.
3. Off-centre pixel mean of 1/rho and of exp(-rho/L)/rho against a brute-force 2-D midpoint sum.
4. Outer column of n = A exp(-r/L)/r^2 beyond R against adaptive quadrature (scipy.integrate.quad).
5. The continuation fit recovers A and L from a synthetic collisionless profile.
6. The eq. 4 scaling factors are Q_AMPS / Q_run per parent, and are refused while the table is pending.
7. Area-mean distance of a pixel from the comet (log-log abscissa): centred a (sqrt 2 + ln(1 + sqrt 2)) / 6 (exact),
   off-centre against a brute-force 2-D sum.
8. Inside-domain brightness interpolated from a 200-point log grid like AMPS's reproduces the exact column of a
   truncated collisionless profile up to the domain edge (the chord factor near R).
9. Optical-depth diagnostic: share of the centre pixel's radiance from rho <= r for B = 1/rho,
   2 pi r / (4 a ln(1 + sqrt 2)) for r <= a/2 (exact), and the radius where tau falls below the limit.
"""
from __future__ import annotations

import importlib.util
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.dont_write_bytecode = True
SPEC = importlib.util.spec_from_file_location(
    "nife_postprocess", Path(__file__).resolve().parents[1] / "tools" / "nife_postprocess.py")
PP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PP)


def brute_pixel(f, d, a, n=1200):
    x = d - a / 2 + (np.arange(n) + 0.5) * a / n
    y = -a / 2 + (np.arange(n) + 0.5) * a / n
    X, Y = np.meshgrid(x, y)
    return float(np.mean(f(np.hypot(X, Y))))


class PixelAverage(unittest.TestCase):
    a = 27842e3

    def test_centred_inverse_rho_is_exact(self):
        got = PP.pixel_average(lambda r: 1.0 / np.maximum(r, 1e-30), 0.0, self.a)
        self.assertAlmostEqual(got * self.a / (4 * math.log(1 + math.sqrt(2))), 1.0, delta=2e-3)

    def test_constant(self):
        for d in (0.0, 0.4 * self.a, 3.0 * self.a, -7.0 * self.a):
            self.assertAlmostEqual(PP.pixel_average(lambda r: np.full_like(r, 2.5), d, self.a), 2.5, delta=2.5e-3)

    def test_off_centre_against_brute_force(self):
        L = 3e8
        for f in (lambda r: 1.0 / r, lambda r: np.exp(-r / L) / r):
            for d in (1.0 * self.a, 2.0 * self.a, 9.0 * self.a):
                self.assertAlmostEqual(PP.pixel_average(f, d, self.a) / brute_pixel(f, d, self.a), 1.0, delta=1e-3)


class PixelMeanDistance(unittest.TestCase):
    a = 27842e3

    def test_centred_exact(self):
        exact = self.a * (math.sqrt(2) + math.log(1 + math.sqrt(2))) / 6
        self.assertAlmostEqual(PP.pixel_average(lambda r: r, 0.0, self.a) / exact, 1.0, delta=1e-3)

    def test_off_centre_against_brute_force(self):
        for d in (1.0 * self.a, 4.0 * self.a):
            self.assertAlmostEqual(PP.pixel_average(lambda r: r, d, self.a) / brute_pixel(lambda r: r, d, self.a),
                                   1.0, delta=1e-4)


class Continuation(unittest.TestCase):
    R, A, L = 3e8, 4.0e22, 1.5e9

    def test_outer_column_against_quad(self):
        rho = np.array([1e6, 5e7, 2.9e8, 3.5e8, 5e8])
        got = PP.outer_column(rho, self.R, self.A, self.L)
        for p, g in zip(rho, got):
            z0 = math.sqrt(self.R ** 2 - p ** 2) if p < self.R else 0.0
            f = lambda z: self.A * math.exp(-math.hypot(p, z) / self.L) / (p * p + z * z)
            # exp(-60) beyond z0 + 60 L: negligible; finite interval for a robust reference
            ref = 2 * quad(f, z0, z0 + 60 * self.L, limit=1000, epsabs=0.0, epsrel=1e-10)[0]
            self.assertAlmostEqual(g / ref, 1.0, delta=2e-4, msg=f"rho={p}")

    def test_inside_column_near_edge(self):
        def exact(p):
            zmax = math.sqrt(max(self.R ** 2 - p ** 2, 0.0))
            f = lambda z: self.A * math.exp(-math.hypot(p, z) / self.L) / (p * p + z * z)
            return 2 * quad(f, 0.0, zmax, limit=500, epsabs=0.0, epsrel=1e-10)[0] if zmax > 0 else 0.0
        table = np.logspace(math.log10(2.5e3), math.log10(self.R), 200)
        B = np.array([exact(p) for p in table])
        q = np.concatenate((np.linspace(0.5, 0.999, 60) * self.R, [1e6, 3e7]))
        got = PP.inside_brightness(q, table, B, self.R)
        for p, g in zip(q, got):
            self.assertAlmostEqual(g / exact(p), 1.0, delta=5e-3, msg=f"rho/R={p / self.R:.4f}")

    def test_fit_recovers_collisionless_profile(self):
        u, tau = 700.0, self.L / 700.0
        r = np.linspace(1e7, self.R, 3000)
        n = self.A * np.exp(-r / self.L) / r ** 2
        v = np.full_like(r, u)
        A, L, uu, diag = PP.continuation(r, n, v, self.R, tau)
        self.assertAlmostEqual(A / self.A, 1.0, delta=1e-9)
        self.assertAlmostEqual(L / self.L, 1.0, delta=1e-12)
        self.assertAlmostEqual(diag["slope_ratio"], 1.0, delta=1e-6)


class OpticalDepthDiagnostic(unittest.TestCase):
    a = 27842e3

    def test_centre_share_inverse_rho_exact(self):
        f = lambda r: 1.0 / np.maximum(r, 1e-30)
        for r in (2.0e6, 3.0e6, 0.4 * self.a):
            exact = 2 * math.pi * r / (4 * self.a * math.log(1 + math.sqrt(2)))
            self.assertAlmostEqual(PP.centre_share_inside(f, r, self.a) / exact, 1.0, delta=3e-3, msg=f"r={r}")

    def test_thick_radius(self):
        rho = np.logspace(3.4, 8.5, 200)
        tau = 1.5 * (1e6 / rho)              # tau = 0.1 at rho = 1.5e7 m
        r = PP.thick_radius(rho, tau)
        self.assertLessEqual(r, 1.5e7)
        self.assertGreater(r, 1.5e7 / (rho[1] / rho[0]))
        self.assertEqual(PP.thick_radius(rho, 1e-4 * tau), 0.0)   # max tau 0.06: nowhere above the limit


class Eq4Scaling(unittest.TestCase):
    HEADER = "species,published_rate_s-1,outflow_speed_of_published_rate_km_s,amps_rate_s-1\n"

    def _write(self, tmp, fe, ni):
        run = Path(tmp)
        (run / "x.in").write_text("#case 2\n    source.FECO5.rate_s-1 = 2.8500e+24\n"
                                  "    source.NICO4.rate_s-1 = 3.6220e+24\n")
        table = run / "sources.csv"
        table.write_text(self.HEADER + f"H2O,3.775e+28,,3.775e+28\nFECO5,2.850e+24,0.659728,{fe}\n"
                                       f"NICO4,3.622e+24,0.659728,{ni}\n")
        return run, table

    def test_factor_is_target_over_run_rate(self):
        with tempfile.TemporaryDirectory() as tmp:
            run, table = self._write(tmp, "4.275e+24", "5.433e+24")
            f = PP.eq4_factors(run, table)
            self.assertAlmostEqual(f["FE"]["factor"], 4.275e24 / 2.85e24, delta=1e-12)
            self.assertAlmostEqual(f["NI"]["factor"], 5.433e24 / 3.622e24, delta=1e-12)
            self.assertEqual((f["FE"]["parent"], f["NI"]["parent"]), ("FECO5", "NICO4"))

    def test_pending_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            run, table = self._write(tmp, "PENDING_EQ4", "PENDING_EQ4")
            with self.assertRaises(SystemExit):
                PP.eq4_factors(run, table)


if __name__ == "__main__":
    unittest.main()
