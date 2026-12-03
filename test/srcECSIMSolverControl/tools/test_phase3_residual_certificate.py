#!/usr/bin/env python3
"""Exercise the native development certifier against exact represented inputs."""
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from phase3_certificate import ResidualCertifier
from phase3_matrix_replay import System, exact_field_update_terms, exact_residual, solve


class ResidualCertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        library = Path(directory.name) / "certificate.so"
        source = Path(__file__).with_name("phase3_residual_certificate.cpp")
        subprocess.run(["c++", "-std=c++17", "-O3", "-shared", "-fPIC", "-fno-fast-math",
                        "-ffp-contract=off", str(source), "-o", str(library)], check=True)
        cls.certifier = ResidualCertifier(library)

    def problem(self, matrix, rhs, solution, tolerance):
        coefficients = np.array(matrix, dtype=float)
        rows = len(rhs)
        return System((1, 1, 1), np.tile(np.arange(rows), (rows, 1)), coefficients,
                      np.zeros_like(coefficients), np.array(rhs, dtype=float),
                      np.array(solution, dtype=float), tolerance, rows, 0, {})

    def check_exact(self, system, status):
        result = self.certifier.prepare(system)(system.solution)
        self.assertEqual(result.status, status)
        lo, hi = result.interval
        oracle = exact_residual(system)["relative_residual_bound"]
        if oracle[0] == "+inf":
            self.assertEqual(lo, np.inf)
            self.assertEqual(hi, np.inf)
        else:
            self.assertLessEqual(lo, oracle[0])
            self.assertGreaterEqual(hi, oracle[1])
        for i, b in enumerate(system.rhs):
            residual = Fraction(float(b))
            for a, j in zip(system.coefficients[i], system.columns[i]):
                residual -= Fraction(float(a))*Fraction(float(system.solution[j]))
            self.assertLessEqual(abs(residual-Fraction(float(result.residual[i]))),
                                 Fraction(float(result.component_error[i])))
        return result

    def test_dot2_preserves_low_parts(self):
        # 2^53 + 1 - 2^53 loses the middle term in an ordinary dot product.
        system = self.problem([[2.0**53, 1, -2.0**53], [0, 1, 0], [0, 0, 1]],
                              [1, 1, 1], [1, 1, 1], 1e-13)
        self.assertTrue(np.all(self.check_exact(system, "certified").residual == 0))

        # The rounded product is 1. TwoProduct must recover the low part
        # so the returned signed residual is +2^-54.
        system = self.problem([[1+2.0**-27]], [1], [1-2.0**-27], 2.0**-56)
        result = self.check_exact(system, "definite_miss")
        self.assertEqual(result.residual[0], 2.0**-54)

    def test_near_threshold_and_zero_rhs(self):
        system = self.problem([[1]], [1], [15/16], 1/16)
        self.check_exact(system, "overlap")
        self.check_exact(replace(system, tolerance=1/16+1e-12), "certified")
        self.check_exact(replace(system, tolerance=1/16-1e-12), "definite_miss")
        self.check_exact(replace(system, rhs=np.zeros(1)), "definite_miss")
        self.check_exact(replace(system, rhs=np.zeros(1), solution=np.zeros(1)), "certified")
        cancel = self.problem([[1, -1], [-1, 1]], [0, 0], [1, 1], 1e-14)
        self.check_exact(cancel, "overlap")

    def test_scale_and_supported_arithmetic(self):
        system = self.problem([[2.0**400, 0, 0], [0, 2.0**-400, 0], [0, 0, 1]],
                              [0, 0, 1], [2.0**400, 2.0**-400, 1], 1e-14)
        self.check_exact(system, "definite_miss")
        check = self.certifier.prepare(system)
        unsupported = np.array([0, 0, 2.0**-450])
        self.assertEqual(check(unsupported).status, "unsupported_arithmetic")
        with self.assertRaises(ValueError):
            check(np.array([0, 0, np.nan]))

    def test_reconstructed_field_increment_fails(self):
        system = self.problem([[1]], [2.0**-54], [2.0**-54], 1e-14)
        self.check_exact(system, "certified")
        midpoint = np.array([1.0]) + system.solution
        self.check_exact(replace(system, solution=midpoint-1.0), "definite_miss")

    def test_replay_uses_the_certificate(self):
        # The one-step identity solve reaches ordinary tolerances. At a
        # tolerance below the first-stage error bound, its rounded zero
        # residual must not bypass the higher-precision path.
        system = self.problem([[1]], [1], [0], 1e-14)
        result = solve(system, lambda v: v, self.certifier.prepare(system))
        self.assertTrue(result["reached_tolerance"])
        self.assertEqual(result["operator_applications"], 2)
        self.assertEqual(result["certificates"][-1]["status"], "certified")
        narrow = replace(system, tolerance=1e-40, restarts=2)
        ambiguous = solve(narrow, lambda v: v, self.certifier.prepare(narrow))
        self.assertFalse(ambiguous["reached_tolerance"])
        self.assertEqual(ambiguous["operator_applications"], 2)
        self.assertEqual(ambiguous["certificates"][-1]["status"], "overlap")

    def test_signed_field_update_witness(self):
        shape = (3, 3, 3)
        # Store E_x = x/2, with E_conv=2. Use r_x = x in Gaussian units.
        # For h=2 and theta=1/2 the non-wrap cells must see +1/2 and -1.
        fields = np.zeros(shape+(3,))
        fields[..., 0] = np.arange(3)/2
        new = fields.ravel()
        rows = len(new)
        coefficients = np.ones((rows, 1))
        old = np.zeros(rows)
        system = System(shape, np.arange(rows).reshape(-1, 1), coefficients, coefficients,
                        2*new, old, 1e-14, 2, 0, {})
        check = self.certifier.prepare(system)(old)
        storage, solver, error = exact_field_update_terms(system, old, new, 2.0, 0.5, 2.0, check)
        np.testing.assert_array_equal(storage.reshape(shape)[0, 0], [Fraction(1, 2), Fraction(1, 2), -1])
        np.testing.assert_array_equal(solver.reshape(shape)[0, 0], [-1, -1, 2])
        self.assertTrue(np.all(error >= 0))
        self.assertEqual(sum(storage), 0)
        self.assertEqual(sum(solver), 0)


if __name__ == "__main__":
    unittest.main()
