"""Offline checks of C7 time matching and energy projection."""

from datetime import timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from audit_goes_eps_timing import MINUTE, checked_start, offset_errors
from compare_observer_exposures import CHANNELS, EXPOSURE, SIDE_COLUMNS, comparison, model_channel_table, spectra
from run_tube_pilot import CLOCK, utc


class ObserverComparison(unittest.TestCase):
    def test_outside_model_energy_support_preserves_observations(self):
        # Complete temporal coverage cannot fill missing model energies.
        # The represented part above 10 MeV is [10, 40], with no claim
        # about the missing tail. Preserve other bands and their data.
        start = utc("2000-07-14T11:00:00Z")
        end = start + EXPOSURE
        model = {(start, end): (300., [(1., 40., 2.)])}
        table = {"test": {start: {key: 7. for key, _, _ in CHANNELS}}}
        rows = {r["channel"]: r for r in comparison(model, table, start, end, "start")}
        above10, above100 = rows["p3_flux_ic"], rows["p7_flux_ic"]
        self.assertEqual((above10["model"], above10["model_fold_upper_MeV"]), (60., 40.))
        self.assertEqual((above100["observed"], above100["model"], above100["model_status"]),
                         (7., None, "energy_uncovered"))
        self.assertEqual((rows["p1_flux_c"]["model"], rows["p4_flux_c"]["model"]),
                         (None, None))
        (window,) = model
        side_bins = [(1., 40., 300.)]
        projected = {r["channel"]: r for r in model_channel_table(
            model, {window: ((150., 150.), side_bins, side_bins)})}
        self.assertEqual(projected["p3_flux_ic"]["upstream_fluence"], 9000.)
        self.assertIsNone(projected["p7_flux_ic"]["downstream_fluence"])

    def test_exact_exposure_and_energy_band(self):
        # A constant differential intensity of 2 from 0.1 to 120 MeV
        # integrates to 40 pfu above 100 MeV and averages to 2 in P3.
        start = utc("2000-07-14T11:00:00Z")
        end = start + EXPOSURE
        bins = [(.1, 100., 2.), (100., 120., 2.), (120., 500., 0.)]
        grouped = {(start, end): (300., bins)}
        # This parsed-record fixture exercises validity rules only.
        table = {end: {key: (None if lo == 100. else 7.) for key, lo, _ in CHANNELS}}
        args = grouped, {"test": table}, end, end+2*EXPOSURE
        rows = {(r["native_tag_utc"], r["channel"]): r for r in comparison(*args, "end")}
        above100 = rows["2000-07-14T11:05:00Z", "p7_flux_ic"]
        self.assertEqual((above100["model"], above100["observed_status"]), (40., "archive_fill"))
        p3 = rows["2000-07-14T11:05:00Z", "p3_flux_c"]
        self.assertEqual((p3["model"], p3["observed"], p3["start_utc"]), (2., 7., "2000-07-14T11:00:00Z"))
        self.assertEqual(rows["2000-07-14T11:10:00Z", "p3_flux_c"]["observed_status"], "missing_tag")
        self.assertTrue(all(r["model"] is None for r in comparison(*args, "start")))

    def test_partial_and_unknown_timing_preserve_records(self):
        start = utc("2000-07-14T11:00:00Z")
        end = start + EXPOSURE
        # Positive intensities on a partial model exposure cannot be used
        # as a full bin. A valid zero in the observation stays available.
        model = {(start, end): (30., [(.1, 500., 1.)])}
        archive = {"test": {start: {key: 0. for key, _, _ in CHANNELS}}}
        for tag_mode, expected in (("start", "partial"), ("tags", "tag_convention_unresolved")):
            for row in comparison(model, archive, start, end, tag_mode):
                self.assertEqual((row["observed"], row["observed_status"]), (0., "available"))
                self.assertEqual((row["model"], row["model_status"]), (None, expected))
        archive["test"][start + timedelta(seconds=1)] = archive["test"][start]
        with self.assertRaisesRegex(ValueError, "off-grid"):
            list(comparison(model, archive, start, end, "start"))

    def test_spectrum_rejects_inconsistent_bins(self):
        # Each interval must contain a single coherent spectrum and
        # coverage count. A hole in energy would silently drop intensity.
        header = "start_s,stop_s,covered_s,T_low_MeV,T_high_MeV,j_per_cm2_s_sr_MeV\n"
        with TemporaryDirectory() as directory:
            path = Path(directory) / "spectrum.csv"
            path.write_text(header + "852,1152,300,0.1,100,2\n852,1152,300,100,500,1\n")
            (interval, (seconds, bins)), = spectra(path, CLOCK).items()
            self.assertEqual(interval[0], utc("2000-07-14T11:00:00Z"))
            self.assertEqual((seconds, bins[1]), (300., (100., 500., 1.)))
            for wrong in ("300,101,500,1", "299,100,500,1", "300,100,500,-1"):
                path.write_text(header + "852,1152,300,0.1,100,2\n852,1152," + wrong + "\n")
                with self.assertRaises(ValueError):
                    spectra(path, CLOCK)

    def test_timing_start_window_and_gap(self):
        # A bounded interval average of a linear ramp is its midpoint
        # value. Use that exact result with a rate changing every
        # minute to distinguish the eleven candidate offsets. These
        # manufactured samples only test indexing and gap handling.
        key = "p3_flux"
        start = utc("2000-07-14T11:00:00Z")
        stop = start+60*EXPOSURE
        one = {start+k*MINUTE: {key: 1000.+10*k} for k in range(-5, 305)}
        five = {start+k*MINUTE: {key: 1000.+10*(k+2)} for k in range(0, 300, 5)}
        errors, count = offset_errors(one, five, key, start, stop)
        self.assertEqual((count, errors[0]), (60, 0.))
        self.assertTrue(checked_start(errors, count))
        one[start][key] = None
        errors, count = offset_errors(one, five, key, start, stop)
        self.assertEqual((count, errors[0]), (58, 0.))

    def test_shock_side_fluence_projection(self):
        # A unit differential intensity integrated for 120 s upstream
        # and 180 s downstream gives a total fluence of 300 per MeV.
        # Compare the band integral, side durations and corruption path.
        header = "start_s,stop_s,covered_s,T_low_MeV,T_high_MeV,j_per_cm2_s_sr_MeV,"
        header += ",".join(SIDE_COLUMNS)+"\n"
        with TemporaryDirectory() as directory:
            path = Path(directory) / "shocked.csv"
            prefix = header+"852,1152,300,0.1,500,1,120,180,"
            path.write_text(prefix+"120,180\n")
            sides = {}
            result = spectra(path, CLOCK, sides)
            row = next(r for r in model_channel_table(result, sides) if r["channel"] == "p7_flux_ic")
            self.assertEqual((row["value"], row["upstream_fluence"], row["downstream_fluence"]),
                             (400., 48000., 72000.))
            path.write_text(prefix+"120,179\n")
            with self.assertRaisesRegex(ValueError, "shock-side exposure partition"):
                spectra(path, CLOCK)

    def test_timing_declines_shifted_or_flat_series(self):
        # A previous-window product would score exactly at offset -5.
        # A stationary product cannot discriminate offset at all.
        key = "p7_flux"
        start = utc("2000-07-14T11:00:00Z")
        stop = start+60*EXPOSURE
        one = {start+k*MINUTE: {key: 500.+10*k} for k in range(-5, 305)}
        five = {start+k*MINUTE: {key: 500.+10*(k-3)} for k in range(0, 300, 5)}
        errors, count = offset_errors(one, five, key, start, stop)
        self.assertEqual((count, errors[-5]), (60, 0.))
        self.assertFalse(checked_start(errors, count))
        for table in (one, five):
            for value in table.values():
                value[key] = 4.
        errors, count = offset_errors(one, five, key, start, stop)
        self.assertFalse(checked_start(errors, count))


if __name__ == "__main__":
    unittest.main()
