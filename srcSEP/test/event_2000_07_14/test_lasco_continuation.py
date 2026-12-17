"""Offline checks for the Bastille LASCO C3 continuation operator.

Manufactured detector frames exercise the operator only. The observational
packet must separately pass its pinned hashes and real FITS clock check.
"""

import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from lasco_continuation import (calibrated_msb, catalog_times, check_sequence,
                                detector_coordinates, difference_profile, read_image)


def geometry():
    return dict(CRPIX1="3", CRPIX2="3", CDELT1="1", CDELT2="1",
                CROTA1="0", CROTA2="0", CTYPE1="HPLN-TAN", CTYPE2="HPLT-TAN",
                CUNIT1="arcsec", CUNIT2="arcsec", CRVAL1="0", CRVAL2="0", RSUN="1")


class LascoContinuation(unittest.TestCase):
    def test_frozen_adjacent_sequence_and_catalog_gaps(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "index.txt"
            # The candidate membership is based on native camera mode and
            # the retained sequence. The intermediate color stays excluded.
            sample = (
                "35055398.fts 2000/07/14 11:42:06 C3 19.2 1024 1024 20 1 Clear Clear",
                "35055399.fts 2000/07/14 12:17:44 C3 19.3 1024 1024 20 1 Clear Clear",
                "35055400.fts 2000/07/14 12:46:27 C3 19.1 1024 1024 20 1 Orange Clear",
                "35055401.fts 2000/07/14 14:25:22 C3 19.0 1024 1024 20 1 Clear Clear")
            path.write_text("\n".join(sample))
            entries = catalog_times(path)
            self.assertEqual(entries["35055399.fts"], "2000-07-14T12:17:44Z")
            self.assertEqual(check_sequence(entries, "35055398.fts",
                                            ["35055399.fts", "35055401.fts"]),
                             (["35055398.fts", "35055399.fts", "35055401.fts"], [0, 1]))
            with self.assertRaisesRegex(ValueError, "next same-mode"):
                check_sequence(entries, "35055398.fts", ["35055401.fts"])
            path.write_text("\n".join((*sample, sample[-1])))
            with self.assertRaisesRegex(ValueError, "duplicate"):
                catalog_times(path)

    def test_fits_clock_and_filter_rejection(self):
        # Minimal primary headers reach the validation before the detector
        # payload is read. Exercise the actual gzip and FITS header decoder.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "35055398.fts"
            header = dict(SIMPLE="T", FILENAME=path.name, TELESCOP="SOHO", DETECTOR="C3",
                          FILTER="Clear", POLAR="Clear", LEVEL="1.0", BUNIT="MSB",
                          BITPIX="16", NAXIS="2", NAXIS1="1024", NAXIS2="1024",
                          **{"DATE-OBS":"2000-07-14T11:42:06.228"})
            for key, field, failure in (("FILTER", "Orange", "FILTER"),
                                        ("DATE-OBS", "2000-07-14T11:33:43.337", "reception clock")):
                cards = {**header, key: field}
                encoded = "".join(f"{k:8s}= '{v}'".ljust(80) for k,v in cards.items())
                with gzip.open(path, "wb") as stream:
                    stream.write((encoded + "END".ljust(80)).ljust(2880).encode("ascii"))
                with self.assertRaisesRegex(ValueError, failure):
                    read_image(path, "2000-07-14T11:42:06Z")

    def test_detector_roll_and_reference_pixel(self):
        h = geometry()
        # At zero roll offsets map directly to column (west) and row
        # (north). At +90 deg, north moves along increasing column.
        for roll, expected in (("0", [[3., 2.], [2., 1.]]),
                               ("90", [[2., 3.], [3., 2.]])):
            h["CROTA1"] = h["CROTA2"] = roll
            np.testing.assert_allclose(
                detector_coordinates(h, np.array([0., -1.]), np.array([1., 0.])),
                expected, atol=1e-14, rtol=0.)
        h["CUNIT1"] = "deg"
        with self.assertRaisesRegex(ValueError, "arcsec"):
            detector_coordinates(h, np.array([1.]), np.array([0.]))

    def test_quantization_and_padding_masks(self):
        raw = np.asarray([[0, -99, 1, 10]])
        h = dict(BLANK="-99", DATAZER="1", BSCALE="0.5", BZERO="1", DSATVAL="6")
        np.testing.assert_array_equal(calibrated_msb(h, raw), [[np.nan, np.nan, 1.5, np.nan]])
        with self.assertRaisesRegex(ValueError, "DATAZER"):
            calibrated_msb({**h, "DATAZER": "2"}, raw)

    def test_world_ramp_and_common_coverage(self):
        # The same known linear brightness ramp has different arrays under a
        # one-pixel change in pointing. The registered difference is constant
        # everywhere, so a raw detector subtraction gives the wrong result.
        h0 = geometry()
        h1 = {**h0, "CRPIX1": "4"}
        cols = np.arange(8, dtype=float)
        old = np.broadcast_to(2*cols + 8, (8, 8))
        new = np.broadcast_to(2*(cols - 1) + 11, (8, 8))
        radii = np.array([0.2, 0.5, 1.2])
        med, coverage, spread = difference_profile(h0, old, h1, new, radii, 270.)
        np.testing.assert_allclose(med, 3., atol=2e-14, rtol=0.)
        np.testing.assert_array_equal(coverage, [1., 1., 1.])
        np.testing.assert_allclose(spread, 0., atol=2e-14, rtol=0.)
        # A support vane and an image gap must both survive the reprojection.
        for delta_image, angle in ((new, 130.), (np.full((8, 8), np.nan), 270.)):
            med, coverage, spread = difference_profile(h0, old, h1, delta_image, radii, angle)
            self.assertTrue(np.all(np.isnan(med)) and np.all(np.isnan(spread)))
            np.testing.assert_array_equal(coverage, [0., 0., 0.])


if __name__ == "__main__":
    unittest.main()
