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

class TransportReferenceTest(unittest.TestCase):
    def test_reference_slope_on_ramps_and_extrema(self):
        from fo_front_wave import reference_slope
        left = np.array([1., 1., 1., 3., 2., 0., 1., 0.])
        right = np.array([1., 2., 4., 1., -1., 1., 0., 0.])
        for method, expected in (("minmod", [1,1,1,1,0,0,0,0]),
                                 ("mc", [1,1.5,2,2,0,0,0,0])):
            np.testing.assert_array_equal(reference_slope(left, right, method), expected)
            np.testing.assert_array_equal(reference_slope(-right, -left, method), -np.array(expected))
        with self.assertRaises(ValueError):
            reference_slope(left, right, "unknown")

    def test_limited_reference_zero_speed(self):
        # Turn off only the nonlinear forcing. This checks the staggered
        # complex signs, half-cell phases, and both species against the
        # independently written modal midpoint integrator on the two grids.
        from fo_front_wave import front_reference, limited_reference, wave_reference, K0
        for h in (1., .5):
            nx = int(32/h)
            field = limited_reference(nx, .5, 8, False, speed=0)
            np.testing.assert_allclose(np.stack((field[:,:,0].imag, field[:,:,1].real), axis=2),
                                       front_reference(nx, .5, 8, 0), rtol=0, atol=2e-15)
            state = limited_reference(nx, .5, 8, True, speed=0)
            x = h*np.arange(nx)[:,None]+h*np.array([0,.5,.5,.5])
            modal = (state*np.exp(-1j*K0*x)).mean(axis=1)
            np.testing.assert_allclose(modal, wave_reference(h, .5, 8, 0), rtol=0, atol=2e-19)

    def test_cold_wave_energy_metric(self):
        # For E,B,v_e,v_i the conserved twice-energy density has weights
        # (1/4pi,1/4pi,1,25). W A + A† W isolates the magnetic loss.
        from fo_front_wave import wave_operator, K0
        weight = np.diag([1/(4*np.pi), 1/(4*np.pi), 1, 25])
        for h in (1., .5):
            k = 2*np.sin(K0*h/2)/h
            for kappa in (0., h/16):
                operator = wave_operator(h, kappa)
                signed = weight @ operator + operator.conj().T @ weight
                np.testing.assert_allclose(signed, np.diag([0, -2*kappa*k*k/(4*np.pi), 0, 0]),
                                           rtol=0, atol=5e-16)

    def test_periodic_width_includes_return_front(self):
        from fo_front_wave import front, width, K0
        exact = 2*np.arcsin(np.arctanh(.8*np.tanh(4))/4)/K0
        for h in (1., .5):
            x = (np.arange(int(32/h))+.5)*h
            for time in (0, .25, .5, 8, 15):
                for delta in (0, 16):
                    measured = width(front(x-time), 4+time+delta, h, bool(delta))
                    self.assertLess(abs(measured-exact), .2)

    def test_erased_transition_has_no_physical_width(self):
        from fo_front_wave import width
        self.assertIsNone(width(np.full(32, .5), 4, 1., False))

    def test_laboratory_wave_is_sub_ion_branch(self):
        from fo_front_wave import wave_mode, K0
        w, _ = wave_mode(0)
        self.assertTrue(0 < w < 1)
        # Independent continuum cold-fluid characteristic in c=1 units.
        plasma = 4*np.pi*w*(1/(w+25) + .04/(w-1))
        self.assertAlmostEqual(w*w-K0*K0-plasma, 0., delta=2e-15)

if __name__ == "__main__":
    unittest.main()
