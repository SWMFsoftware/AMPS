"""Independent controls for staggering, current units, energy and signed response."""
import unittest
import numpy as np
from fo_signed_wind import current_defects, launch_coefficients, modal_work, split_signals


class SignedCharge(unittest.TestCase):
    def test_direct_quadrature_against_axial_gauss_and_both_cic_shapes(self):
        # Try two distinct k values. A centre/corner half-cell phase swap
        # or a continuum k in Gauss changes the complex Ex reference.
        for mode in (3, 8):
            nx, h, a, q = 32, .5, -1/4096, .08
            k = 2*np.pi*mode/nx
            case = launch_coefficients(q,a,h,nx,mode)
            center = q*a*(.75+.25*np.cos(k))/2
            corner = q*a*np.cos(k/2)/2
            field = -1j*4*np.pi*h*center/(2*np.sin(k/2))
            np.testing.assert_allclose(case,[center,field,corner],rtol=1e-14,atol=1e-19)
            self.assertGreater(abs(field*np.exp(.5j*k)-field),.2*abs(field))
        np.testing.assert_array_equal(launch_coefficients(.08,0,.5,32,8),0)

    def test_longitudinal_ampere_and_missing_prepared_current(self):
        # A nonzero correction makes a scorer using only the native
        # particle current fail even though the midpoint push still closes.
        native = np.array([[1+2j,.2,-.5],[-1j,.3,1.]])
        species = np.stack((.25*native,.75*native),axis=1)
        delta = -.6*native
        dt = .5
        ex = 3+np.r_[0,np.cumsum(-4*np.pi*dt*(native+delta)[:,0])]
        field = np.zeros_like(native)
        field[:,0] = (ex[:-1]+ex[1:])/2
        used,errors = current_defects(ex,field,native,species,delta,dt)
        self.assertLess(max(errors.values()),1e-14)
        np.testing.assert_allclose(used,.4*native)
        _,wrong = current_defects(ex,field,native,species,0*delta,dt)
        self.assertGreater(wrong['ampere'],1)
        _,wrong = current_defects(ex,field,native,species*.5,delta,dt)
        self.assertGreater(wrong['push'],1)

    def test_conjugate_pair_work_against_real_grid(self):
        # Give E and J different phases; using E*J rather than conj(E)*J
        # would change the sign. Two physical species need independent work.
        k = 2*np.pi*8*np.arange(32)/32
        e, j = np.sin(k)+.5*np.cos(k), 2*np.sin(k)-np.cos(k)
        coeff = lambda x: np.array([np.mean(x*np.exp(-1j*k)),0,0])
        self.assertAlmostEqual(modal_work(coeff(e),coeff(j),3),3*np.mean(e*j))

    def test_odd_even_and_half_amplitude(self):
        background = np.array([50j,8])
        linear = np.array([1j,3.])
        quadratic = np.array([.5,4j])
        history = lambda a: background+a*linear+a*a*quadratic
        odd, even = split_signals(history(1),history(-1),history(0))
        half, half_even = split_signals(history(.5),history(-.5),history(0))
        np.testing.assert_allclose(odd,linear)
        np.testing.assert_allclose(even,quadratic)
        np.testing.assert_allclose(2*half,odd)
        np.testing.assert_allclose(4*half_even,even)
