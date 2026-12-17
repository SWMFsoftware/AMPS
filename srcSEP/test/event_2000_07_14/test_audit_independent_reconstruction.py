"""Offline contract tests for the independent archive and radio audit."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from audit_independent_reconstruction import (
    archive_coverage, density_range_cm3, density_steps, fieldline_times,
    file_digest, select_time_bins,
)


CDN = "https://liu-se.cdn.openspaceproject.com/test/"


def inventory(names):
    """Construct catalog text for a parser fixture, separate from external data."""
    return "\n".join(CDN+name for name in names)


def volume(time):
    """A rendering descriptor with the documented spherical units and axes."""
    return ('return {Dimensions={100,100,128},LowerDomainBound={1,-90,0},'
            f'Time="{time}",UpperDomainBound={{15,90,360}},VisUnit="amu/cm^3"}}')


class IndependentReconstruction(unittest.TestCase):
    def test_catalog_pairing_and_clock(self):
        # An omitted whole time step is permitted. A missing partner for a
        # listed step, duplicate record, or reversed geometry clock is invalid.
        first = ["mas_merged_step_1.dictionary", "mas_merged_step_1.rawvolume"]
        third = ["mas_merged_step_3.dictionary", "mas_merged_step_3.rawvolume"]
        self.assertEqual(density_steps(inventory(first+third)), [1, 3])
        with self.assertRaisesRegex(ValueError, "unpaired"):
            density_steps(inventory(first+third[:1]))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            density_steps(inventory(first+first))
        a, b = ("2000-07-14T11-29-31-514.osfls", "2000-07-14T11-48-48-954.osfls")
        self.assertEqual((fieldline_times(inventory([a,b]))[1]).second, 48)
        with self.assertRaisesRegex(ValueError, "nonmonotone"):
            fieldline_times(inventory([b,a]))

    def test_archive_coverage_and_integrity(self):
        # Manufactures only metadata. The exact time differences can be read
        # from the labels, and a preview ending early/outside the apex must
        # never qualify as a data provider, even if its index is intact.
        times = ["2000-07-14T09:00:00.000", "2000-07-14T11:30:00.000", "2000-07-14T11:45:00.000"]
        config = {
            "pre_join_descriptor_step": 2, "pilot_join_apex_Rsun": 15.5,
            "pilot_join_solar_utc": "2000-07-14T11:33:00+00:00",
            "pilot_end_solar_utc": "2000-07-14T12:38:00+00:00",
        }
        files = {
            "bday-density_volume.asset": 'Identifier = "bastille_day_mas_density" Version = 1',
            "bday-fieldlines.asset": 'Identifier = "bastille_day_mas_fieldlines" Version = 1',
            "bastille_day_mas_fieldlines.txt": inventory([
                "2000-07-14T09-00-00-000.osfls", "2000-07-14T11-30-00-000.osfls",
                "2000-07-14T11-45-00-000.osfls"]),
            "bastille_day_mas_density.txt": inventory([
                f"mas_merged_step_{step}.{end}" for step in (1,2,3) for end in ("dictionary","rawvolume")]),
        }
        for step, time in enumerate(times, 1):
            files[f"bday-volume-{step}.dictionary"] = volume(time)
        for flavor in ("v5", "v173_report"):
            files[f"bday-cme20000714_{flavor}-params.js"] = (
                'var inputParams = {"mas_name":"test-parent","mas_cr_ut":"2000-07-14T00:00",'
                '"mas_res":"custom","eprem_pre_eruption_duration":"0.01",'
                '"eprem_num_rows_per_face":"8","eprem_r1":"215",};')
        with TemporaryDirectory() as temp:
            raw = Path(temp)
            for name, content in files.items():
                (raw/name).write_text(content)
            config["files"] = {name:{"sha256":file_digest(raw/name)} for name in files}
            result = archive_coverage(raw,config)
            self.assertEqual(result["pilot_common_clock_overlap_after_join_s"],720.)
            self.assertEqual(result["pilot_common_clock_shortfall_at_end_s"],3180.)
            self.assertTrue(result["pilot_join_apex_outside_sampled_density_domain"])
            self.assertEqual(result["physical_admission"],"SKIP")
            name="bday-volume-3.dictionary"
            (raw/name).write_text(volume(times[1]))
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                archive_coverage(raw,config)
            config["files"][name]["sha256"] = file_digest(raw/name)
            with self.assertRaisesRegex(ValueError, "clocks differ"):
                archive_coverage(raw,config)

    def test_radio_density_and_time_cells(self):
        # Exact frequencies from the independent square-law relation. Harmonic
        # ambiguity shifts inferred density by four, and the window uses the
        # measured receive clock with an excluded rightmost endpoint.
        self.assertEqual(density_range_cm3([8980.0,26940.0],1),[1.,9.])
        self.assertEqual(density_range_cm3([8980.0,26940.0],2),[.25,2.25])
        with self.assertRaises(ValueError):
            density_range_cm3([26940.0,8980.0],1)
        seconds=[-1,0,4,12,16,20]
        data=select_time_bins([s*10**9 for s in seconds],list(range(6)),0,5,4)
        self.assertEqual(data,[[1.,2.],[],[3.],[4.]])


if __name__ == "__main__":
    unittest.main()
