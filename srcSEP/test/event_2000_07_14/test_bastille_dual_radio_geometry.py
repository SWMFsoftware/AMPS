"""Verify timing, frame handling and measured-cell coverage offline."""

import unittest

import numpy as np

from bastille_dual_radio_geometry import (C_KM_S, common_coverage, ecliptic, frequency_cells,
                                           read_horizons, read_wind_offsets, receiver_path_difference,
                                           sun_reference, window_delay)


class BastilleDualRadioGeometry(unittest.TestCase):
    def test_bounds_enclose_exact_paths(self):
        # Independent vacuum oracle evaluates exact Euclidean path differences
        # for deterministic directions and both near/far source radii. It
        # catches a swapped remainder sign and opposite receiver-lag sign.
        wind, cass = np.array([150.e6, 0., 0.]), np.array([710.e6, 360.e6, 150.e6])
        radius = 24.e6
        bounds = receiver_path_difference(wind, cass, radius, 400000, 150000)
        self.assertGreater(bounds["sun_centre_lag_s"], 0)
        self.assertAlmostEqual(bounds["sun_centre_lag_s"],
                               (np.linalg.norm(cass)-np.linalg.norm(wind))/C_KM_S)
        angles = np.linspace(0, 2*np.pi, 60)
        mu = np.linspace(-1, 1, 33)
        for ri in (radius/2, radius):
            x = ri*np.array([[(1-z*z)**.5*np.cos(a), (1-z*z)**.5*np.sin(a), z]
                             for a in angles for z in mu])
            for sign in (-1, 1):
                d1 = np.linalg.norm(wind + sign*np.array([400000., 0., 0.])-x, axis=1)
                d2 = np.linalg.norm(cass - sign*np.array([150000., 0., 0.])-x, axis=1)
                lag = (d2-d1)/C_KM_S
                self.assertLessEqual(bounds["lag_s"][0], lag.min())
                self.assertGreaterEqual(bounds["lag_s"][1], lag.max())
        self.assertLess(np.diff(bounds["lag_s"])[0], 2*(2*radius+550000)/C_KM_S)
        with self.assertRaises(ValueError):
            receiver_path_difference(wind, cass, np.linalg.norm(wind))

    def test_frame_and_offsets(self):
        # Rotation signs follow the known positive equatorial Z component of
        # the ecliptic Y axis. Both norms must be invariant under rotation.
        np.testing.assert_allclose(ecliptic([[0., 0., 1.]])[0, 1:],
                                   [0.3977771559319137, 0.9174820620691818], atol=2.e-13)
        meta = {"parameters": [{"name": "PGSE", "units": "Re (1min)", "size": [3],
                                "description": "(Define Re = 6378km)", "fill": "-1e31"}]}
        t, d = read_wind_offsets("2000-07-14T00:00:00Z,3.,4.,0.\n"
                                 "2000-07-14T00:01:00Z,6.,8.,0.\n", meta)
        np.testing.assert_array_equal(t, [0., 60.])
        np.testing.assert_array_equal(d, [31890., 63780.])
        # Receiver motion enters through an endpoint enclosure across each
        # retarded epoch. Static radial positions give an analytic lag.
        earth = (np.array([0, 3600]), np.array([[C_KM_S*400,0,0]]*2))
        cass = (np.array([0, 3600]), np.array([[C_KM_S*1200,0,0]]*2))
        result = window_delay(earth, cass, (np.array([0, 3600]), d), (100, 200), 0)
        self.assertAlmostEqual(result["sun_centre_lag_s"], 800)
        self.assertAlmostEqual(result["lag_s"][1]-800,
                               result["wind_earth_proxy_allowance_s"])
        self.assertAlmostEqual(result["receive_s_since_utc_midnight"]["cassini"][0], 1300)

    def test_common_coverage_preserves_gaps(self):
        # Fix both native sample clocks and one geometric light time. A
        # missing middle bin and a 25 kHz centre mismatch must remain absent.
        track = (np.array([0, 300.]), np.array([[10*C_KM_S,0,0]]*2))
        samples = np.array([[10,2.e6,1], [11,2.e6,3], [131,2.e6,1],
                            [131,2.025e6,1], [299,2.e6,7], [301,2.e6,9]])
        adjusted = sun_reference(samples, track, 0, 180)
        np.testing.assert_allclose(adjusted[:,0], [0,1,121,121], atol=3.e-13)
        w = frequency_cells(adjusted, 0, 180, 60)
        c = frequency_cells(np.array([[59.9,2.e6,4], [61,2.e6,5], [122,2.05e6,1],
                                      [180,2.e6,1]]), 0, 180, 60)
        self.assertEqual(w, {(0,2.e6): [1,3], (2,2.e6): [1], (2,2.025e6): [1]})
        self.assertEqual(common_coverage(w,c)["joint_cells"], 1)
        self.assertEqual(common_coverage(w,c)["joint_frequency_hz"], [2.e6])

    def test_input_metadata_refuses_mismatch(self):
        native = ("Target body name: Earth (399)\nCenter body name: Sun (10)\n"
                  "Output units    : KM-S\nOutput type     : GEOMETRIC cartesian states\n"
                  "Reference frame : ICRF\nCalendar Date (UT )\n$$SOE\n"
                  "1234.5, A.D. 2000-Jul-14 12:00:00.0000, 100, 0, 0\n"
                  "1234.5, A.D. 2000-Jul-14 12:01:00.0000, 200, 0, 0\n$$EOE")
        self.assertEqual(read_horizons(native,"Earth (399)","ICRF")[0][1], 43260)
        for old, new in (("GEOMETRIC", "APPARENT"), ("ICRF", "B1950"), ("UT ", "TDB"),
                         ("Sun (10)", "Earth (399)"), ("KM-S", "AU-D")):
            with self.assertRaises(ValueError):
                read_horizons(native.replace(old,new), "Earth (399)", "ICRF")
        with self.assertRaises(ValueError):
            read_wind_offsets("", {"parameters": [{"name": "PGSE", "units": "km"}]})


if __name__ == "__main__":
    unittest.main()
