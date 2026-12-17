"""Analytic checks of total brightness, finite cap shells and held-out fitting."""

import unittest

import numpy as np

from lasco_thomson_fit import (
    RSUN_M, SIGMA_THOMSON_M2, REFERENCE_DENSITY_M3, disk_kernel, fit_templates, shell_ray,
)


class LascoThomsonFit(unittest.TestCase):
    def test_uniform_disk_total_brightness(self):
        point = np.array([[0.,0.,5.],[0.,0.,5.]])
        outgoing = np.array([[0.,0.,1.],[1.,0.,0.]])
        cosine = np.sqrt(1.-1./25.)
        a = 1.-cosine
        c = (1.-cosine**3)/3.
        expected = 3.*SIGMA_THOMSON_M2/8.*np.array([a+c,1.5*a-.5*c])
        np.testing.assert_allclose(disk_kernel(point,outgoing,0.),expected,rtol=3e-15)
        self.assertGreater(expected[0],expected[1])

    def test_homothetic_shell_on_axis_and_off_axis(self):
        # The near-side camera sees only the one outward cap, between
        # r=8 and r=10 in solar-radius units. The cone excludes opposite x.
        observer = np.array([20.,0.,0.])
        rays = np.array([[-1.,0.,0.],[0.,1.,0.]])
        brightness, column = shell_ray(observer,rays,np.array([1.,0.,0.]),35.,8.,10.,.6,16)
        truth = 100.*REFERENCE_DENSITY_M3*RSUN_M*(1./8.-1./10.)
        self.assertAlmostEqual(column[0]/truth,1.,delta=2e-14)
        self.assertEqual(column[1],0.)
        self.assertGreater(brightness[0],0.)
        self.assertEqual(brightness[1],0.)
        # At a grazing but interior radial angle the material layer starts
        # sunward of the outer GENERATING sphere. Sun-centred integration
        # limits must preserve that part of the layer.
        psi = np.deg2rad(34.)
        radial = np.array([np.cos(psi),np.sin(psi),0.])
        factor = (np.cos(psi)+np.sqrt(np.sin(np.deg2rad(35.))**2-np.sin(psi)**2))
        factor /= 1.+np.sin(np.deg2rad(35.))
        _,oblique = shell_ray(20.*radial,-radial[None,:],np.array([1.,0.,0.]),
                              35.,8.,10.,.6,16)
        self.assertAlmostEqual(oblique[0]/(truth/factor),1.,delta=3e-14)

    def test_holdout_untouched_and_nonnegative(self):
        # The held-out row is deliberately discrepant. Fit should recover
        # the first coefficient with the second constrained at zero.
        observed = np.array([2., -1., 2., 800.])
        templates = np.array([[1.,0.],[0.,1.],[1.,0.],[1.,0.]])
        fit = np.array([True,True,True,False])
        coefficient, pred = fit_templates(observed,templates,fit)
        np.testing.assert_allclose(coefficient,[2.,0.])
        self.assertAlmostEqual(pred[-1],2.)


if __name__ == "__main__":
    unittest.main()
