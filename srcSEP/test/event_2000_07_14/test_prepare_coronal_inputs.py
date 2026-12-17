"""Bounded offline C1 preparation controls, using only manufactured parser inputs."""

import math
from pathlib import Path
import tempfile
import unittest

from prepare_coronal_inputs import (
    CLOCK, digest, eit_header, lasco_heights, metric_picks, prepare, read_catalog,
    radiation_windows, verify_asset, wind_dh, wso_coefficients,
)

# Width marks and extrapolated onset precede the real measurements in YHT.
# This tiny fixture serves only the parser test. It is never scored as data.
YHT = """#VERSION=3
#FEAT_CODE: 1=LE
#WDATA: 2.29 2000/07/14 10:54:07 225.2 C2 1 319.0 188.0
#ONSET1: 2000/07/14 10:24:36
#ONSET2: 2000/07/14 10:28:16
# HEIGHT   DATE     TIME   ANGLE  TEL  FC    COL     ROW
  5.21 2000/07/14 10:54:07 270.6 C2 1 463.0 253.0
  8.82 2000/07/14 11:18:06 271.8 C3 1 335.0 269.0
"""


def wso_fixture():
    lines = []
    for first in ("g's for Rotation beginning: CT1965:360", "h's"):
        for l in range(10):
            # Distinct coefficient sequences make an accidentally swapped
            # block or transposed l,m detectable without real magnetograms.
            offset = 1 if first.startswith("g") else 100
            line = " ".join(map(str, [l, *[1000*l + offset*m + offset for m in range(l+1)]]))
            lines.append(line + (" " + first if l == 1 else ""))
        lines.append("")
    return "\n".join(lines)


class BastilleCoronalInputs(unittest.TestCase):
    def test_catalog(self):
        values = read_catalog()["files"]
        self.assertGreaterEqual(len(values), 13)
        for name in ("height.yht", "wso-harmonic.txt", "iz20000714.gif",
                     "eit171.fts", "windcat.html"):
            self.assertIn(name, values)

    def test_asset_integrity(self):
        # Changing one byte without changing the size must still be an error.
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "sample"
            path.write_bytes(b"AB")
            spec = dict(bytes=2, sha256=digest(path))
            verify_asset(path, spec)
            path.write_bytes(b"AC")
            with self.assertRaisesRegex(ValueError, "pinned version"):
                verify_asset(path, spec)

    def test_lasco_sky_coordinates(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "event.yht"
            path.write_text(YHT)
            report = lasco_heights(path)
            self.assertEqual(len(report["rows"]), 2)
            self.assertEqual(report["rows"][0]["reception_utc"], "2000-07-14T10:54:07Z")
            self.assertEqual(report["rows"][0]["position_angle_deg"], 270.6)
            self.assertEqual(report["excluded_extrapolations_utc"]["#ONSET2"],
                             "2000-07-14T10:28:16Z")
            path.write_text(YHT.replace("270.6", "nan"))
            with self.assertRaisesRegex(ValueError, "leading-edge"):
                lasco_heights(path)

    def test_wso_native_blocks(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "cr1965"
            path.write_text(wso_fixture())
            terms = wso_coefficients(path)["terms"]
            self.assertEqual(len(terms), 55)
            self.assertEqual(terms[-1], dict(degree=9, order=9, g=9010.0, h=10000.0))
            path.write_text(wso_fixture().replace("CT1965", "CT1964"))
            with self.assertRaisesRegex(ValueError, "CR1965"):
                wso_coefficients(path)

    def test_eit_header_and_dh_calendar(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            # Header-only fixture. Native counts and position scale are
            # metadata, and C1 must not infer a calibration from them.
            cards = {
                "INSTRUME": "'EIT'", "WAVELNTH": "171", "DATE_OBS": "'2000-07-14T07:00:16.145Z'",
                "BUNIT": "'counts / pixel'", "NAXIS1": "1024", "NAXIS2": "1024",
                "CRPIX1": "507.", "CRPIX2": "510.", "CDELT1": "2.62", "CDELT2": "2.62",
                "EXPTIME": "7.594",
            }
            text = "".join(f"{name:8}= {value:70}" for name, value in cards.items())
            path = root / "eit"
            path.write_bytes((text + "END".ljust(80)).encode("ascii"))
            report = eit_header(path)
            self.assertEqual(report["native_intensity_unit"], "counts / pixel")
            self.assertEqual(report["arcsec_per_pixel"], [2.62, 2.62])
            dh = root / "wind"
            dh.write_text("2000/07/14 10:30 07/15 14:30 <a>14000</a>    <a>80</a>")
            self.assertEqual(wind_dh(dh)["stop_reception_utc"], "2000-07-15T14:30:00Z")
            self.assertEqual(wind_dh(dh)["start_kHz"], 14000)

    def test_emitter_density(self):
        # Invert the SI plasma-frequency relation rather than reusing the
        # MHz conversion under test. A lost h=2 factor changes density 4x.
        q_e, m_e, eps_0 = 1.602176634e-19, 9.1093837e-31, 8.8541878e-12
        reference_cm3 = ((2*math.pi*65e6)**2 * m_e * eps_0 / q_e**2) / 1e6
        result = metric_picks()["emitter_electrons_cm3_by_harmonic"]
        self.assertAlmostEqual(result["2"]/reference_cm3, 1., delta=0.001)
        self.assertEqual(result["1"]/result["2"], 4.)

    def test_missing_coverage(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            report = prepare(root / "absent", root / "no-assets", read_catalog())
            self.assertEqual(report["status"], "SKIP")
            self.assertEqual(report["coverage_status"], "SKIP")
            self.assertIsNone(report["parsed_observations"]["lasco"])
            self.assertNotIn("PASS", {p["status"] for p in report["sources"].values()})

    def test_early_exposure_clock(self):
        # Only the overlap classification changes for C1's earlier clock.
        # Keep native edges, reject incomplete/fill rows and ignore old model output.
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "radiation.csv"
            path.write_text(
                "platform,instrument,channel,start_UTC,stop_UTC,observation,model,comparison_units\n"
                "GOES-8,EPS,>10 MeV,2000-07-14T09:00:00Z,2000-07-14T09:05:00Z,2,999,pfu\n"
                "GOES-8,EPS,>10 MeV,2000-07-14T09:05:00Z,2000-07-14T09:10:00Z,,999,pfu\n")
            prior, updated = radiation_windows(path), radiation_windows(path, CLOCK)
            self.assertEqual(prior[0]["mask"], "outside_reporting_interval")
            self.assertEqual(updated[0]["mask"], "nominal_time_overlap_only")
            self.assertEqual(updated[0]["observed_archive_value"], 2.)
            self.assertEqual(updated[0]["start_utc"], CLOCK)
            self.assertEqual(prior[1], updated[1])
            self.assertEqual(updated[1]["mask"], "archive_fill")


if __name__ == "__main__":
    unittest.main()
