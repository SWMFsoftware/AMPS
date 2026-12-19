#!/usr/bin/env python3
"""Verify HWM14 input and velocity transport without creating flight evidence."""

import copy
from datetime import date
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_hwm14_winds import ALTITUDES, evaluate_winds, flow_with_wind, wind_ecef, wind_inputs


class FrameTest(unittest.TestCase):
    def test_cartesian_cardinal_directions(self):
        # North at either equatorial point is +z. East is +y from Greenwich
        # and -x from 90 degrees east.
        self.assertTrue(np.allclose(wind_ecef(0, 0, 4, 5), [0, 5, 4], atol=1e-12))
        self.assertTrue(np.allclose(wind_ecef(0, 90, 4, 5), [-5, 0, 4], atol=1e-12))

    def test_gas_relative_velocity_and_no_double_corotation(self):
        state = {
            "geodetic": [0, 0, 240000],
            "grf_from_ecef": [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
            "ecef_velocity_m_s": [10, 7600, 200],
            "flow_grf_m_s": [-7600, -200, -10],
        }
        self.assertTrue(np.array_equal(flow_with_wind(state, 0, 0)[0], state["flow_grf_m_s"]))
        flow, wind = flow_with_wind(state, 4, 5)
        self.assertTrue(np.array_equal(wind, [5, 4, 0]))
        self.assertTrue(np.array_equal(flow, [-7595, -196, -10]))

        bad_baseline = copy.deepcopy(state)
        bad_baseline["flow_grf_m_s"][0] += 460
        with self.assertRaisesRegex(ValueError, "corotation-only"):
            flow_with_wind(bad_baseline, 4, 5)
        mirror = copy.deepcopy(state)
        mirror["grf_from_ecef"][2][0] = -1
        with self.assertRaisesRegex(ValueError, "proper"):
            flow_with_wind(mirror, 4, 5)


class InputTest(unittest.TestCase):
    # Synthetic geoid displacement only for testing the algebraic sign and
    # conversion. Integration tests exercise the pinned real EGM96 grid.
    class Geoid:
        @staticmethod
        def transform(lon, lat, h, *, errcheck):
            return (lon, lat, h-30)

    def test_utc_boundary_daily_ap_and_height(self):
        table = {date(2013, 10, 28): ((10,)*7+(0,),2), date(2013, 10, 29): ((4,)*8,2)}
        cases = (("2013-10-28T23:59:59.500000+00:00", 301, 86399.5, 0),
                 ("2013-10-29T00:00:00+00:00", 302, 0, 4))
        for utc, doy, seconds, ap in cases:
            with self.subTest(utc=utc):
                state = {"utc": utc, "msis_input": [doy, seconds, 0, 0, 0, 0, 0, 999, ap],
                         "geodetic": [-45, 85, 220000]}
                sample = wind_inputs(state, table, self.Geoid())
                self.assertEqual(sample["iyd"], 13000+doy)
                self.assertEqual(sample["seconds"], seconds)
                self.assertEqual(sample["ap_3hr"], ap)
                self.assertEqual(sample["egm96_geoid_undulation_m"], 30)
                self.assertAlmostEqual(sample["egm96_geopotential_m"], 219970/(1+219970/6356766))
                state["msis_input"][8] = ap+1
                with self.assertRaisesRegex(ValueError, "disagree"):
                    wind_inputs(state, table, self.Geoid())

    def test_native_read_failure_even_with_exit_zero(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "points"
            path.write_text("#!/bin/sh\nprintf 'Can not find file hwm123114.bin\\n'\nexit 0\n")
            path.chmod(0o700)
            row = {"iyd": 13301, "seconds": 10, "gn_lat_deg": 1, "gn_lon_deg": 2,
                   "ap_3hr": 0, "wgs84_ellipsoidal_m": 220000}
            with self.assertRaisesRegex(ValueError, "Unexpected HWM14 record"):
                evaluate_winds(path.parent, [(row, ALTITUDES[0])])
            with self.assertRaisesRegex(ValueError, "Incomplete HWM14 output"):
                evaluate_winds(path.parent, [(row, ALTITUDES[0])]*2)


if __name__ == "__main__":
    unittest.main()
