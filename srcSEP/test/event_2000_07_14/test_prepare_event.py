"""Verification of archive admission and UTC coverage, with no scoring."""

from collections import Counter
from datetime import timedelta
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

from prepare_event import (ACE_RAMP_UTC, ARCHIVE, CLOCK_UTC, GOES_PROXY_UTC,
                           SOHO_RAMP_UTC, exposure_mask, lag_bounds,
                           lag_prediction, prepare, utc, verify_manifest)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation" / "physics"))
from plot_bastille_goes_trends import CADENCE, CHANNELS, HOUR_STARTS, summarize
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation" /
                       "physics" / "bastille_moving_shock"))
from compare_hourly_spectra import fold, mean_of_native_hour


class BastillePreparation(unittest.TestCase):
    def test_hourly_spectrum_operator(self):
        # Two exact constant intensity cells in MeV. A filter spanning
        # half the first cell and two thirds of the second has the
        # weighted differential mean (0.5*4+2*1)/2.5 = 1.6.
        cells = ((1., 2., 4.), (2., 5., 1.))
        self.assertAlmostEqual(fold(cells, 1.5, 4.), 1.6)
        self.assertAlmostEqual(fold(cells, 1.5), 5.)
        with self.assertRaises(ValueError):
            fold(cells, 0.5, 4.)
        # Averaging twelve consecutive 300 s intervals gives their
        # arithmetic mean. One missing 300 s value invalidates the hour.
        t = utc("2000-07-14T16:00:00Z")
        five = timedelta(minutes=5)
        toy = {t+i*five: {"band":2*i+1.} for i in range(12)}
        self.assertEqual(mean_of_native_hour(toy,t,"band"),(12.,12))
        del toy[t+five]
        self.assertEqual(mean_of_native_hour(toy,t,"band"),(None,11))

    def test_fixed_exposure_trends(self):
        # Analytical operator fixture. Twelve varying samples average to
        # the given hourly mean. Scaling all model fluxes by a common
        # factor leaves the comparison of log changes invariant.
        series = {}
        for channel, means in zip(CHANNELS, ((3,6),(4,1))):
            series[channel] = {
                start + j*CADENCE: (value + (j-5.5)/100,
                                    10*(value + (j-5.5)/100))
                for start,value in zip(HOUR_STARTS,means) for j in range(12)}
        import math
        actual = summarize(series)
        for col in (0,1):
            self.assertAlmostEqual(actual[CHANNELS[0]]["log_change_observation_model"][col],
                                   math.log(2),places=14)
            self.assertAlmostEqual(actual["hardness"]["log_change_observation_model"][col],
                                   math.log(1/8),places=14)
        del series[CHANNELS[1]][HOUR_STARTS[0]+3*CADENCE]
        with self.assertRaisesRegex(ValueError, "Missing matched positive exposure"):
            summarize(series)

    def test_manifest_integrity(self):
        # Arbitrary bytes exercise package integrity without observations.
        # Both wrong member data and wrong trust pin must be caught.
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            member = root / "member"
            member.write_bytes(b"archived content")
            pinned = hashlib.sha256(b"archived content").hexdigest()
            index = root / "SHA256SUMS"
            index.write_text(f"{pinned}  member\n")
            trust = hashlib.sha256(index.read_bytes()).hexdigest()
            self.assertEqual(verify_manifest(index, trust), {"member": pinned})
            with self.assertRaisesRegex(ValueError, "manifest SHA-256 mismatch"):
                verify_manifest(index, "0" * 64)
            member.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "member SHA-256 mismatch"):
                verify_manifest(index, trust)

    def test_manifest_refuses_parent_escape(self):
        # A valid hash cannot authorize reads outside the chosen bundle.
        with tempfile.TemporaryDirectory() as temp:
            index = Path(temp) / "SHA256SUMS"
            index.write_text(f"{'a' * 64}  ../external\n")
            with self.assertRaisesRegex(ValueError, "invalid or duplicate manifest path"):
                verify_manifest(index, hashlib.sha256(index.read_bytes()).hexdigest())

    def test_ramp_projection(self):
        # A plane passes two fixed observers 75 s apart along its unit
        # normal at 1000 m/s. The perpendicular separation is irrelevant.
        bracket = lag_bounds(tuple(map(utc, ACE_RAMP_UTC)), tuple(map(utc, SOHO_RAMP_UTC)))
        self.assertEqual(bracket, [61, 107])
        good = lag_prediction((75_000, 70_000, 0), (2, 0, 0), 1000, bracket)
        backward = lag_prediction((75_000, 70_000, 0), (-2, 0, 0), 1000, bracket)
        self.assertEqual(good["lag_s"], 75)
        self.assertTrue(good["inside_bracket"])
        self.assertEqual(backward["lag_s"], -75)
        self.assertFalse(backward["inside_bracket"])

    def test_full_exposure_mask(self):
        # Exposure endpoints are half-open and the gate takes the whole
        # native window. A record that straddles the ramp cannot be averaged.
        clock, proxy = utc(CLOCK_UTC), utc(GOES_PROXY_UTC)
        step = timedelta(minutes=5)
        tick = timedelta(seconds=1)
        self.assertEqual(exposure_mask(proxy - step, proxy, True, proxy),
                         "nominal_time_overlap_only")
        self.assertEqual(exposure_mask(proxy - step + tick, proxy + tick, True, proxy),
                         "crosses_or_follows_observed_ramp")
        self.assertEqual(exposure_mask(clock - tick, clock + step - tick, True, proxy),
                         "outside_reporting_interval")
        self.assertEqual(exposure_mask(clock, clock + step, False, proxy), "archive_fill")

    @unittest.skipUnless(ARCHIVE.exists(), "external Bastille archive unavailable")
    def test_pinned_archive(self):
        # Recompute the lag and observation counts from verified source
        # bytes. These checks verify the preflight's bounded scope.
        receipt = prepare(ARCHIVE)
        self.assertEqual(receipt["status"], "SKIP")
        self.assertEqual(receipt["reporting_span_s"], 104220)
        self.assertEqual(receipt["manifest_files_verified"], 56)
        timing = receipt["L1_timing"]
        self.assertEqual(timing["SOHO_minus_ACE_lag_bounds_s"], [61, 107])
        self.assertAlmostEqual(timing["planes"]["Wind"]["lag_s"], 97.84312014, places=8)
        self.assertFalse(timing["planes"]["radial"]["inside_bracket"])
        exposures = Counter((row["instrument"], row["channel"])
                            for row in receipt["radiation_exposures"]
                            if row["mask"] == "nominal_time_overlap_only")
        self.assertEqual(exposures["EPS", ">100 MeV"], 342)
        self.assertEqual(exposures["SIS", ">10 MeV"], 6)
        self.assertEqual(exposures["SIS", ">30 MeV"], 6)


if __name__ == "__main__":
    unittest.main(verbosity=2)
