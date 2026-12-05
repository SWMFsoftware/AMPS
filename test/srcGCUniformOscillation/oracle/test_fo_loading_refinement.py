"""Numerical controls for the full-orbit continuum refinement fixture."""
import unittest

import numpy as np

from fo_continuum_reference import initial, loading, rhs
from run_fo_loading_refinement import cases, errors


class LoadingControls(unittest.TestCase):
    def test_charge_and_density_integrals(self):
        for shape,total in [('full',2.),('taper',sum(min(1,min(abs(i-15),abs(i-16))/4) for i in range(32))/16)]:
            for q in (16,32):
                x=(np.arange(32*q)+.5)/q
                plus=loading(x,shape,2)
                minus=loading(x,shape,-2)
                np.testing.assert_array_equal(plus,minus[::-1])
                np.testing.assert_allclose(plus.sum(axis=1)/q,total,rtol=2e-15)
                self.assertGreaterEqual(plus.min(),0)

    def test_exact_gauss_and_charged_acceleration(self):
        # Away from original knots E is a quadratic. Its symmetric
        # difference equals 4*pi*rho at every intervening midpoint.
        nx=512; dx=32/nx
        x=np.arange(nx)*dx
        s=initial(x,'taper','rest',2)
        ne,ni=loading(x+dx/2,'taper',2)
        np.testing.assert_allclose((np.roll(s[6],-1)-s[6])/dx,4*np.pi*(ni-ne),atol=2e-15)
        # At rest d(nqv_x)/dt = sum_s n_s q_s² E_x/m_s. This expected
        # field is computed independently from the density quadrature.
        e=np.cumsum(4*np.pi*(ni-ne)*dx)
        e=np.roll(e,1); e-=e.mean()
        ds=rhs(s,dx)
        np.testing.assert_allclose(s[1]*ds[3]-s[0]*ds[2],(s[0]+s[1]/25)*e,atol=1e-15)

    def test_neutral_translating_taper(self):
        # Equal densities and a common U in E_y=U B_z produce a
        # force-free pair. Verify density advection on a linear flank,
        # and verify zero acceleration and field source everywhere.
        x=np.arange(1024)/32
        s=initial(x,'taper','moving',0)
        d=rhs(s,1/32)
        np.testing.assert_allclose(d[2:],0,atol=1e-15)
        np.testing.assert_allclose(d[0],d[1],atol=0)
        np.testing.assert_allclose(d[0,(x>12)&(x<12.4)],1/(16*16*4),atol=1e-15)

    def test_physical_planes_and_independent_axes(self):
        ref=np.zeros((2,32,3))
        ref[:,:,0]=np.cos(2*np.pi*np.arange(32)/32)
        delta=np.zeros((2,8,8,32,3))
        delta[:,0,0,15,0]=.04
        delta[:,0,1,15,0]=-.04
        obs=errors(delta,ref)
        self.assertTrue((obs[:,0]>.01).all())
        np.testing.assert_array_equal(obs[:,1],0)
        study=list(cases())
        self.assertEqual(len(study),len(set(study)))
        self.assertEqual(len(study),104)
        self.assertTrue(all((g,4,16,4,'taper','moving','advective',1) in study for g in (1,2,4)))
        self.assertTrue(all((1,t,16,4,'taper','moving','laboratory',1) in study for t in (1,2,4)))


if __name__=='__main__':
    unittest.main()
