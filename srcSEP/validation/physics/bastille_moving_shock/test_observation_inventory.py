"""Offline checks of pre-model time and quality semantics."""

from datetime import timedelta
import unittest

from observation_inventory import exposure_rows
from prepare_event import utc


class ObservationInventory(unittest.TestCase):
    def test_fill_gap_zero_and_passage(self):
        # One complete pre-passage bin has a real zero. The next
        # straddles the ramp uncertainty and contains an archive fill.
        # The last expected time has no archive tag at all.
        start = utc("2000-07-14T11:00:00Z")
        cadence = timedelta(minutes=5)
        before, crossing, after = (start+index*cadence for index in range(3))
        bracket = (crossing+timedelta(minutes=1), crossing+timedelta(minutes=2))
        rows = list(exposure_rows("fixture", "test", "test-v1",
                                  {before: {"p": 0}, crossing: {"p": None}},
                                  [("p", 10, None)], cadence, "audited_start", bracket,
                                  before, after+cadence))
        self.assertEqual([r["archive_status"] for r in rows],
                         ["available", "archive_fill", "missing_tag"])
        self.assertEqual([r["passage_annotation"] for r in rows], ["pre", "mixed_or_ramp", "post"])
        self.assertEqual(rows[0]["observed"], 0)
        self.assertIsNone(rows[2]["native_tag_utc"])
        self.assertEqual(rows[1]["nominal_start_utc"], rows[1]["native_tag_utc"])
        self.assertTrue(all(r["absolute_comparison_status"] == "SKIP" for r in rows))
        self.assertTrue(all("model" not in r and r["live_s"] is None for r in rows))

    def test_unqualified_tags_and_cadence_refusal(self):
        # A native tag survives missing timing metadata. It cannot
        # become an exposure interval with a guessed start and stop.
        start = utc("2000-07-14T11:00:00Z")
        stop = start+timedelta(minutes=5)
        channels = [("p", 350, 420)]
        args = "test", "test", "test-v1"
        options = channels, stop-start, "tags_only", (start, start), start, stop
        row, = exposure_rows(*args, {start: {"p": 3}}, *options)
        self.assertEqual(row["time_basis"], "tags_only")
        self.assertEqual(row["observed"], 3)
        self.assertIsNone(row["nominal_start_utc"])
        self.assertIsNone(row["nominal_stop_utc"])
        with self.assertRaisesRegex(ValueError, "off-grid"):
            list(exposure_rows(*args, {start+timedelta(seconds=1): {"p": 3}}, *options))


if __name__ == "__main__":
    unittest.main()
