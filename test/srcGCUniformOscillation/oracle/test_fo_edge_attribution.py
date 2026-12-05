"""Local controls for the spatial observer and the unchanged point gate."""
import unittest

import numpy as np

from fo_edge_attribution import cic, point_verdict


class EdgeControls(unittest.TestCase):
    def test_constant_and_linear_fields(self):
        # Unit-normalized CIC reproduces constants and the first moment at
        # its centre. Exclude the seam only for the nonperiodic linear field.
        x = np.arange(512)/16
        p = np.stack((np.ones_like(x),x,-2*x),axis=-1)[None]
        for h in (.25,.5,1.):
            s = cic(p,h)
            np.testing.assert_allclose(s[0,:,0],1,atol=2e-15,rtol=0)
            np.testing.assert_allclose(s[0,1:-1],p[0,16:-16:16],atol=3e-14,rtol=0)

    def test_periodic_fourier_transfer_and_wrong_width(self):
        # A continuum sinusoid is attenuated by sinc(k h/2)^2. Exact
        # reconstruction of its fine-node samples as linear segments adds
        # O((k*dx)^2/8) interpolation error (linear interpolant bound).
        # Include the seam, both phases and a frequency that separates widths.
        nx, k, h = 4096, 2*np.pi*5/32, .5
        x = np.arange(nx)*32/nx
        p = np.stack((np.cos(k*x),np.sin(k*x)),axis=-1)[None]
        expected = p[:,::nx//32]*np.sinc(k*h/(2*np.pi))**2
        bound = (k*32/nx)**2/8 + 32*np.finfo(float).eps
        self.assertLessEqual(abs(cic(p,h)-expected).max(),bound)
        self.assertGreater(abs(cic(p,2*h)-expected).max(),100*bound)

    def test_ineligible_reference_and_borderline_error(self):
        np.testing.assert_array_equal(point_verdict(np.array([.005,.02,.01,.001]),
            np.array([.001,.001,.001,.003]),np.ones(4,dtype=bool)),['PASS','FAIL','SKIPPED','SKIPPED'])


if __name__=='__main__':
    unittest.main()
