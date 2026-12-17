"""Offline numerical and metadata tests for the radio and IPS packet."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from prepare_radio_ips import IPS_HEADER, inspect_ips, unique_samples


class RadioIPS(unittest.TestCase):
    def test_freeze_duplicates_and_clock_resets(self):
        # Three nearby array cells repeat one actual receiver sample.
        # Reuse of its native index at a genuinely later time survives.
        ns = np.array([12_200_000, 12_201_000, 50_000_000_000, 12_200_010, 0])
        value = np.array([4., 4., 8., 4., 2.])
        ids = np.array([8, 8, 8, 8, 2])
        time, data = unique_samples(ns, ids, value)
        np.testing.assert_array_equal(time,[0, 12_200_000, 50_000_000_000])
        np.testing.assert_array_equal(data,[2., 4., 8.])
        value[3] = 3.
        with self.assertRaisesRegex(ValueError,"inconsistent PSD"):
            unique_samples(ns, ids, value)

    def test_fixed_width_ips_fills_are_not_disturbance_gaps(self):
        # This fixed-width format places columns right next to each
        # other for -999 flags and large speed errors. Decimal UT is
        # not a sexagesimal encoding, and the P-point column is not a
        # shock radius. Only requested UT days are selected here.
        fixture = ("on the source surface but at the P-point\n"
                   "An error of -999 means\n"+IPS_HEADER+"\n"
                   "test     000714  0.12 0.74 -15   40  -8  355 1965 -999-999 1.21252\n"
                   "check    000715  6.28 0.74  11  -42  10  253 1965  8041614 0.63266\n"
                   "quiet    000713  0.12 0.74 -15   40  -8  355 1965 -999-999 1.21252\n")
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "ips.txt"
            p.write_text(fixture)
            first, second = inspect_ips(p)
        self.assertEqual(first["nominal_utc"],"2000-07-14T00:07:12Z")
        self.assertEqual(first["impact_parameter_AU"],.74)
        self.assertIsNone(first["speed_km_s"])
        self.assertEqual(first["g_value"],1.21252)
        self.assertEqual(second["speed_error_native_km_s"],1614)
        self.assertEqual(second["speed_km_s"],804)


if __name__=="__main__":
    unittest.main()
