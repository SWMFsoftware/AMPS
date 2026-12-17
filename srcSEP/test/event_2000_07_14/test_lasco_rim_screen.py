"""Offline B.2 verification of conditional LASCO rim geometry."""

import unittest

import numpy as np

from lasco_rim_screen import (
    ARCSEC_TO_RAD, LIGHT_M_S, RSUN_M, edge_radii, exposure_geometry, extract_peaks,
    fit_sweep, order_check, project_cap, runs,
)


class LascoRimScreen(unittest.TestCase):
    def test_finite_perspective_and_pa(self):
        # Independent centered-circle tangent: the distance from the centre
        # to the observer is D-C. tan(arcsin(a/(D-C))) gives the detector offset.
        distance = 210.0
        observer = np.array([distance, 0., 0.]) * RSUN_M
        angle = np.arcsin(1.0/distance)/ARCSEC_TO_RAD
        apparent, tangent = project_cap([12.0], [1., 0., 0.], 30.,
                                        [0., 90., 270.], observer, angle)
        np.testing.assert_allclose(apparent,
            np.tan(np.arcsin(4./(distance-8.)))/(angle*ARCSEC_TO_RAD),
            rtol=2e-15)
        np.testing.assert_allclose(np.linalg.norm(tangent - [8., 0., 0.], axis=-1),
                                   4., rtol=2e-15)
        # At east PA with a westward axis, the narrow cap does not meet the
        # corresponding forward sky ray. A reversed PA would swap the masks.
        west = [np.cos(np.deg2rad(45)), np.sin(np.deg2rad(45)), 0.]
        tilted, _ = project_cap([12.], west, 35., [90., 270.], observer, angle)
        self.assertTrue(np.isnan(tilted[0, 0]))
        self.assertGreater(tilted[0, 1], 0.)

    def test_peak_coverage_and_quiet_controls(self):
        radius = np.linspace(7., 18., 221)
        # Positive, broad synthetic brightness jumps versus a much smaller
        # quiet jump. A masked cell inside the stencil must cut the support.
        y = 1.5*(1.0 - np.tanh((radius-12.)/.10))
        window = extract_peaks(y, 4)
        peak = radius[window.index[np.argmax(window.drop)]]
        self.assertAlmostEqual(peak, 12., delta=.06)
        missing = y.copy()
        missing[(radius >= 11.6) & (radius <= 12.4)] = np.nan
        accepted, _ = edge_radii(radius, missing, y, y*.01, 4, .20)
        self.assertEqual(accepted.size, 0)
        rejected, _ = edge_radii(radius, y, y, y*2, 4, .20)
        self.assertEqual(rejected.size, 0)
        measured, _ = edge_radii(radius, y, y, y*.01, 4, .20)
        self.assertTrue(np.any(np.abs(measured-12.) <= .06))

    def test_sweep_holds_out_sector_and_masks(self):
        # A model row cannot qualify on fit sectors alone or by joining three
        # disjoint patches. The three adjacent entries include a held-out PA.
        predicted = np.full((5,7), 10.)
        predicted[2, 0] = np.nan
        measured = [[10.], [10.], [10.], [], [], [], []]
        fit, both, mask = fit_sweep(predicted, measured, .24)
        self.assertListEqual(fit.tolist(), [True, True, False, True, True])
        self.assertListEqual(both.tolist(), [True, True, False, True, True])
        self.assertFalse(mask[2,0])
        self.assertEqual(runs(both), [(0,1), (3,4)])
        for disconnected in ([[10.], [], [10.], [], [10.], [], []],
                             [[10.], [10.], [], [], [], [], []]):
            self.assertFalse(fit_sweep(predicted, disconnected, .24)[1].any())

    def test_clock_interpolation_and_ordered_prefix(self):
        # An observer moving linearly away along the +X axis, with exactly
        # two light seconds at the exposure midpoint, determines the clock
        # independently of the image projection.
        vectors = LIGHT_M_S*np.array([[1.,0.,0.],[3.,0.,0.]])
        table = np.array([0.,60.]), vectors
        position, source_s = exposure_geometry("2000-07-14T09:55:30Z",table,np.eye(3))
        np.testing.assert_array_equal(position,[2*LIGHT_M_S,0.,0.])
        self.assertEqual(source_s, 28.)
        with self.assertRaises(ValueError):
            exposure_geometry("2000-07-14T09:56:01Z",table,np.eye(3))
        # Three separately supported intervals cannot form a contiguous
        # outward track when the middle one lies sunward of the first.
        scenario = [{"case":"screen", "apex_rsun":[10.]}]
        epochs = [dict(reception_utc=str(i), conditional_fits=[
            dict(case="screen", candidate_intervals=[dict(apex_Rsun=b)])])
            for i,b in enumerate(([12.,13.],[11.,12.],[20.,21.]))]
        self.assertEqual(order_check(scenario,epochs)[0]["ordered_frames"],1)

if __name__ == "__main__":
    unittest.main()
