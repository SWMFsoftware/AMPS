"""Exact control values and negative controls for the periodic vacuum EMF scorer."""
import unittest

import numpy as np
from fo_magnetic_diffusion import CASES, TOL, reference

class MagneticDiffusionTest(unittest.TestCase):
    def test_signed_work(self):
        # For the alternating y/z pair the singular value is 2/h. At
        # theta*c*dt*2/h=2, the initial E sign can reverse the magnetic
        # midpoint, converting the putatively diffusive term to an energy gain.
        for kind, work, total in (("gain", [-1, 5/4], 1/4), ("loss", [-1, 17/20], -3/20)):
            with self.subTest(kind=kind):
                _, split, energy = reference(kind)
                np.testing.assert_allclose(split, work, rtol=0, atol=TOL)
                self.assertAlmostEqual(energy, total, delta=TOL)

    def test_expected_nulls_and_response(self):
        for kind in CASES:
            with self.subTest(kind=kind):
                fields, work, energy = reference(kind)
                self.assertAlmostEqual(energy, sum(work), delta=TOL)
                if kind in ("null", "constant", "off"):
                    self.assertLess(np.abs(fields[0]).max(), TOL)
                else:
                    self.assertGreater(np.abs(fields[0]).max(), TOL)

    def test_isolated_axial_diffusion_symbol(self):
        # Freeze E_theta=0 only in this isolated operator check. For one
        # transverse B harmonic on the cell lattice the face EMF is
        # a/(2c) times the centre jump and Faraday differences the faces.
        # Thus B_new/B_old=1-2(a*dt/h) sin²(kh/2), including Nyquist.
        x = np.arange(32)
        courant = 3/8
        for mode in (0,1,5,13,16):
            b = np.cos(2*np.pi*mode*x/len(x))
            left_jump = b-np.roll(b,1)
            observed = b+courant/2*(np.roll(left_jump,-1)-left_jump)
            expected = b*(1-2*courant*np.sin(np.pi*mode/len(x))**2)
            np.testing.assert_allclose(observed,expected,atol=3e-15,rtol=0)

    def test_missing_and_reversed_terms(self):
        # Both mistakes are applied in the independent solve, leaving the
        # correct comparison unchanged. The zero-field constant cannot
        # expose these defects; the nonzero axial/smooth modes must do so.
        for kind in ("gain", "mixed", "limited"):
            correct, _, _ = reference(kind)
            for fault in (dict(omit_rhs=True), dict(reverse=True)):
                with self.subTest(kind=kind, fault=fault):
                    wrong, _, _ = reference(kind, **fault)
                    self.assertGreater(np.max(np.abs(wrong[1]-correct[1])), TOL)

    def test_midpoint_sparse_fallback(self):
        # Design control for the constant-coefficient fallback. The original
        # two-field system is H E-s C^T B=f, s C E+(I+s*kappa*C*C^T)B=B0.
        # Its electric elimination must left-multiply H by I+s*kappa*C^T C
        # even when the magnetized mass response makes H nonsymmetric.
        c = np.array([[1,-1,0],[0,1,-1]])
        h = np.array([[20,4,-2],[-3,14,1],[3,0,16]])/10
        s, kappa = 2., .5
        f, old = np.array([1,3,-4]), np.array([2,-1])
        block = np.block([[h, -s*c.T],[s*c, np.eye(2)+s*kappa*c@c.T]])
        exact = np.array([29160,20625,-63630,9820,-72782])/59656
        np.testing.assert_allclose(np.linalg.solve(block,np.r_[f,old]),exact,rtol=0,atol=2e-15)
        l = c.T@c
        left = np.eye(3)+s*kappa*l
        rhs = left@f+s*c.T@old
        e = np.linalg.solve(left@h+s*s*l,rhs)
        b = old-s*c@e-kappa*c@(h@e-f)
        np.testing.assert_allclose(np.r_[e,b],exact,rtol=0,atol=2e-15)
        self.assertGreater(np.max(np.abs(np.linalg.solve(h@left+s*s*l,rhs)-e)),1e-3)

if __name__ == "__main__":
    unittest.main()
