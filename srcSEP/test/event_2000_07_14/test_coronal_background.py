"""Offline C2 verification. The manufactured inputs here carry no event weight."""

import io
import math
import struct
import unittest

from prepare_coronal_background import (
    AU_M, MU0_H_M, OMEGA, START_UTC, fast_density_scale, horizon_at,
    patch_summary, parse_moments, provider_rows, radio_density_requirements, utc,
)
from prepare_coronal_imaging import (
    FITS_BLOCK, POLARIZERS, brightness_summary, fits_cards, polarizer_context,
)


class BastilleCoronalBackground(unittest.TestCase):
    def test_wso_phase_and_longitude(self):
        # In WSO's convention P_1^1(pi/2)=+1. After rotating longitude by
        # 90 degrees and converting to provider Y_11, an inward/outward sign
        # error would be exposed independently for both quadrature terms.
        terms = [{"degree": 0, "order": 0, "g": 7, "h": 0},
                 {"degree": 1, "order": 0, "g": 2, "h": 0},
                 {"degree": 1, "order": 1, "g": 3, "h": 4}]
        rows, monopole = provider_rows(terms, 90)
        self.assertEqual(monopole, 7)
        self.assertEqual([(l, m) for l, m, _, _ in rows], [(1, 0), (1, 1)])
        _, _, g, h = rows[1]
        native_per_t = math.sqrt(3 / (4 * math.pi)) * 1e6
        self.assertAlmostEqual(-native_per_t * g, 4)
        self.assertAlmostEqual(-native_per_t * h, -3)

    def test_ephemeris_wrap_and_single_light_time(self):
        # Crossing Carrington zero should interpolate on the short arc.
        # A distinct orientation at emission and receipt catches a duplicated
        # light-time correction and a changing frame origin.
        rows = [(utc("2000-07-14T09:00:00Z"), 0.5, 4., 1.),
                (utc("2000-07-14T10:00:00Z"), 359.5, 6., 1.)]
        result = horizon_at(rows, utc("2000-07-14T09:30:00Z"))
        self.assertAlmostEqual(result["carrington_deg"],
                               360 - math.degrees(OMEGA*AU_M/299792458.))
        self.assertEqual(result["latitude_deg"], 5.)
        with self.assertRaisesRegex(ValueError, "outside"):
            horizon_at(rows, utc("2000-07-14T08:30:00Z"))

    def test_wind_quality_mask_and_units(self):
        # Four archive samples span valid, flag-rejected, fill and outside
        # cases. The Wind radial surrogate uses -Vx_GSE rather than |V|.
        rows = io.StringIO("2000-07-14T05:59:00Z,10,-800,10,20,60,10,0\n"
                           "2000-07-14T06:00:00Z,10,-550,30,40,60,4,0.2\n"
                           "2000-07-14T06:01:00Z,5,-400,30,40,60,1,0.2\n"
                           "2000-07-14T06:02:00Z,10,-400,30,40,60,100000,0.2\n")
        result = parse_moments(rows, utc("2000-07-14T06:00:00Z"), utc(START_UTC),
                               (-128, 99999.9, 99999.9, 99999.9, 99999.9, 100000., 100000.))
        self.assertEqual(result["in_window"], 3)
        self.assertEqual(result["accepted"], 1)
        self.assertEqual(result["radial_speed_m_s"]["median"], 550000)
        self.assertEqual(result["electron_density_m3"]["median"], 4400000)
        self.assertAlmostEqual(result["alpha_to_proton"]["median"], .05)

    def test_radio_screen_and_unavailable_patch(self):
        # Spectrum should use electron density, including charge from alphas.
        # Compression multiplies ne by the mass compression for fixed
        # composition, and only a solved fast jump supplies that ratio.
        row = dict(patch_id=1, region="pfss-open", state="solved-fast-shock",
                   ne_m3=1e13, compression=4., mach=2., u1_m_s=300000.,
                   cf_m_s=150000., p_pa=1.35e-4, rho_kg_m3=1e-14,
                   b_t=0., cos_bn=0., un_m_s=30000., vn_m_s=330000.)
        rows = [row, dict(row, patch_id=2, state="subfast-front", compression=None,
                          u1_m_s=75000., vn_m_s=105000., mach=.5),
                dict(row, patch_id=3, region=None, state="ambient-unavailable",
                     compression=None, mach=None, u1_m_s=None, cf_m_s=None, ne_m3=None)]
        result = patch_summary(rows)
        self.assertEqual(result["solved_fast_patches"], 1)
        self.assertEqual(result["solved_fast_regions"], {"pfss-open": 1})
        self.assertEqual(result["unavailable_patches"], 1)
        self.assertAlmostEqual(result["maximum_solved_upstream_harmonic_mhz"], 17.96*math.sqrt(10))
        self.assertAlmostEqual(result["maximum_solved_downstream_harmonic_mhz"], 35.92*math.sqrt(10))
        with self.assertRaisesRegex(ValueError, "Mach"):
            patch_summary([dict(row, cf_m_s=350000.)])
        with self.assertRaisesRegex(ValueError, "dispersion"):
            patch_summary([dict(row, p_pa=2*row["p_pa"])])

    def test_level1_fits_scaling_and_blank(self):
        # An integer FITS blank has no radiometric meaning even when its
        # scaled value is positive. An independent hand calculation tests
        # both BSCALE and BZERO and catches reading the padding as pixels.
        keywords = dict(SIMPLE="T", BITPIX="16", NAXIS="2", NAXIS1="3", NAXIS2="1",
                        LEVEL="'1.0'", BUNIT="'MSB'", BSCALE="0.25", BZERO="10000", BLANK="-32768")
        header = "".join(f"{key:<8}= {value}".ljust(80) for key, value in keywords.items())
        header = (header+"END".ljust(80)).ljust(FITS_BLOCK).encode("ascii")
        pixels = struct.pack(">3h", -32768, 4, -8).ljust(FITS_BLOCK, b"\x00")
        stream = io.BytesIO(header+pixels)
        cards = fits_cards(stream)
        result = brightness_summary(cards, stream.read())
        self.assertEqual(result["shape"], [1, 3])
        self.assertEqual(result["finite_pixels"], 2)
        self.assertEqual(result["minimum_msb"], 9998.)
        self.assertEqual(result["maximum_msb"], 10001.)
        with self.assertRaisesRegex(ValueError, "truncated"):
            brightness_summary(cards, pixels[:-1])
        with self.assertRaisesRegex(ValueError, "mean solar brightness"):
            brightness_summary(dict(cards, BUNIT="DN"), pixels)
        # A floating-point detector can carry a NaN without furnishing a
        # brightness. Its neighboring signed pixels remain exact.
        floats = struct.pack(">3f", float("nan"), .5, -.25).ljust(FITS_BLOCK, b"\x00")
        decoded = brightness_summary(dict(cards, BITPIX="-32", BSCALE="1", BZERO="0"), floats)
        self.assertEqual((decoded["finite_pixels"], decoded["positive_pixels"]), (2, 1))
        self.assertEqual((decoded["minimum_msb"], decoded["maximum_msb"]), (-.25, .5))

    def test_polarizer_sequence_keeps_reception_clock(self):
        # A complete same-camera sequence still has four different exposure
        # clocks. Sequence integrity does not grant a calibrated pB inversion.
        rows = [dict(detector="C2", filter="Orange", shape=[512, 512],
                     polarizer=angle, reception_utc=f"2000-01-01T20:{i:02d}:03.5Z")
                for i, angle in enumerate(POLARIZERS)]
        result = polarizer_context(rows)
        self.assertEqual(result["sequence_span_s"], 180.)
        self.assertEqual(result["density_inversion"], "SKIP")
        with self.assertRaisesRegex(ValueError, "misordered"):
            polarizer_context(rows[-1:]+rows[:-1])
        with self.assertRaisesRegex(ValueError, "clock"):
            polarizer_context(rows[:1]+[dict(rows[1], reception_utc=rows[0]["reception_utc"])]+rows[2:])

    def test_radio_density_floor_and_fast_threshold(self):
        # In dimensioned SI readback choose sound speed 1 m/s, Alfvén speed
        # 4 m/s and normal inflow 2 m/s. The independent parallel and
        # perpendicular fast speeds reduce to max(c_s,v_A) and hypot(c_s,v_A).
        row = dict(rho_kg_m3=1.e-14, ne_m3=1.e13, p_pa=6.e-15, u1_m_s=2.,
                   b_t=4*math.sqrt(MU0_H_M*1.e-14), cos_bn=1.)
        self.assertAlmostEqual(fast_density_scale(row), 4.)
        self.assertAlmostEqual(fast_density_scale(dict(row, cos_bn=0.)), 16./3.)
        self.assertIsNone(fast_density_scale(dict(row, u1_m_s=.9)))
        result = radio_density_requirements([row, dict(row, u1_m_s=.9), dict(ne_m3=None)], 9.e7)
        self.assertEqual(result["unavailable_patches"], 1)
        self.assertEqual(result["alternatives"]["upstream"]["electron_density_floor_cm3"], 9.e7)
        downstream = result["alternatives"]["downstream"]
        self.assertEqual(downstream["electron_density_floor_cm3"], 2.25e7)
        self.assertEqual(downstream["density_factor_for_lane"]["minimum"], 2.25)
        self.assertAlmostEqual(downstream["density_factor_for_lane_and_fast_infimum"]["minimum"], 4.)
        self.assertEqual(downstream["no_finite_fast_density_factor"], 1)
        no_coverage = radio_density_requirements([dict(ne_m3=None)], 9.e7)
        self.assertIsNone(no_coverage["alternatives"]["upstream"]["density_factor_for_lane"])


if __name__ == "__main__":
    unittest.main()
