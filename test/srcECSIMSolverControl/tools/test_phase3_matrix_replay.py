#!/usr/bin/env python3
"""Small analytic controls for the development replay."""
from pathlib import Path
from fractions import Fraction
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from phase3_matrix_replay import System, exact_residual, read_system, replay


class MatrixReplayTests(unittest.TestCase):
    def test_exact_residual_controls(self):
        # Dot product 2**53 + 1 - 2**53. Ordinary sequential double
        # arithmetic loses the middle term. The represented residual is zero.
        matrix = np.array([[2.0**53, 1, -2.0**53], [0, 1, 0], [0, 0, 1]])
        system = System((1, 1, 1), np.tile(np.arange(3), (3, 1)), matrix, np.eye(3),
                        np.ones(3), np.ones(3), 1e-16, 3, 0, {})
        self.assertEqual(exact_residual(system)["relative_residual_bound"], [0.0, 0.0])
        system.solution[1] = 0.5
        report = exact_residual(system)
        lo, hi = report["relative_residual_bound"]
        self.assertLessEqual(Fraction(lo)**2, Fraction(1, 6))
        self.assertGreaterEqual(Fraction(hi)**2, Fraction(1, 6))
        self.assertFalse(report["within_tolerance"])
        system.rhs[:] = 0
        self.assertEqual(exact_residual(system)["relative_residual_bound"], ["+inf", "+inf"])
        system.solution[:] = 0
        self.assertEqual(exact_residual(system)["relative_residual_bound"], [0.0, 0.0])

    def test_nonsymmetric_periodic_rows(self):
        # A = I + C T_{+x}, with C mixing the vector components and T
        # wrapping the +x neighbour. The reference FFT must preserve the
        # direction as well as the ordering of row and column components.
        rng = np.random.RandomState(41)
        grid = (3, 4, 5)
        coupler = np.array([[0.2, -0.3, 0.1], [0.1, 0.4, 0.0], [0.1, 0.2, 0.2]])
        solution = rng.randn(*grid, 3)
        rhs = solution + np.roll(solution, -1, axis=2) @ coupler.T
        with TemporaryDirectory() as path:
            directory = Path(path)
            for rank, z_indices in enumerate(((0,), (1, 2))):
                name = f"phase3_matrix_n0001_r{rank:04}.txt"
                with (directory / name).open("w") as stream:
                    rows = len(z_indices)*4*5*3
                    stream.write(f"AMPS_ECSIM_MATRIX_1 1 {rank} 2 5 4 3 {rows} 1e-12 15 2 0 0 None\n")
                    for z in z_indices:
                        for y, x, field in np.ndindex(4, 5, 3):
                            index = ((z*4+y)*5+x)*3+field
                            neighbor = ((z*4+y)*5+(x+1)%5)*3
                            stream.write(f"R {index} {rhs[z,y,x,field]:.17g} {solution[z,y,x,field]:.17g} 4\n")
                            stream.write(f"C {index} 1 1\n")
                            for component, value in enumerate(coupler[field]):
                                stream.write(f"C {neighbor+component} {value:.17g} 0\n")
            result = replay(read_system(directory, 1))
            self.assertLess(result["production"]["independently_recomputed_residual"], 1e-15)
            self.assertLess(result["relative_inf_norm_assembled_symmetry_defect"], 2e-15)
            candidates = result["candidates"]
            self.assertEqual(candidates["averaged_assembled_fft"]["iterations_per_call"], [1])
            self.assertEqual(candidates["averaged_assembled_fft"]["operator_applications"], 2)
            self.assertTrue(all(case["reached_tolerance"] for case in candidates.values()))
            self.assertGreater(candidates["none"]["operator_applications"], 2)

            (directory / "phase3_matrix_n0001_r0001.txt").unlink()
            with self.assertRaisesRegex(ValueError, "incomplete or mismatched rank"):
                read_system(directory, 1)


if __name__ == "__main__":
    unittest.main()
