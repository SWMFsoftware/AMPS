"""Offline controls for the LASCO projection and its conditional status."""

import math
from pathlib import Path
import tempfile
import unittest

from prepare_event import digest
from screen_front_projection import projection_factors, screen
from test_prepare_coronal_inputs import YHT


class BastilleFrontProjection(unittest.TestCase):
    def test_on_axis_and_limb_limits(self):
        edge, cut = projection_factors(0.0, 30.0, 0.0, 271.0)
        self.assertAlmostEqual(edge, 1 / 3)
        self.assertAlmostEqual(cut, 1.0)
        edge, cut = projection_factors(90.0, 30.0, 271.0, 271.0)
        self.assertAlmostEqual(edge, 1.0)
        self.assertIsNone(cut)

    def test_tangency_wrapping_and_rear_ray(self):
        # At 30-degree tilt and 30-degree width, the radial cut is tangent.
        edge, cut = projection_factors(30.0, 30.0, 359.0, 2.0)
        self.assertAlmostEqual(cut, math.sqrt(3) / 3, places=12)
        self.assertEqual((edge, cut), projection_factors(30.0, 30.0, -1.0, 2.0))
        self.assertEqual(projection_factors(35.0, 25.0, 273.0, 93.0), (None, None))
        self.assertEqual(projection_factors(35.0, 25.0, 273.0, 183.0), (None, None))
        with self.assertRaises(ValueError):
            projection_factors(0.0, float("nan"), 0.0, 0.0)

    def test_receipt_preserves_pick_clock_and_refuses_changed_bytes(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "height.yht"
            path.write_text(YHT)
            spec = {"sha256": digest(path), "bytes": path.stat().st_size,
                    "url": "https://example.org/fixture"}
            result = screen(path, spec)
            self.assertEqual(result["event_front_admission"], "SKIP")
            for case in result["prescribed_cases"]:
                first, second = case["heights"]
                self.assertEqual(first["reception_utc"], "2000-07-14T10:54:07Z")
                self.assertGreater(second["apex_radius_Rsun"], first["apex_radius_Rsun"])
                self.assertEqual(first["soho_radial_intercept_Rsun"] is not None,
                                 case["contains_sun_soho_ray"])
            path.write_text(YHT.replace("5.21", "6.21"))
            with self.assertRaisesRegex(ValueError, "pinned version"):
                screen(path, spec)


if __name__ == "__main__":
    unittest.main()
