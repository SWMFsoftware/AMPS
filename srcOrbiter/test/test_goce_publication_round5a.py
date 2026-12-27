"""Small controls for the independent Round 5 archive readback and pilot."""

from datetime import datetime, timedelta, timezone
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import goce_publication_round5a as audit
import goce_publication_round5a_pilot as pilot


class IndependentAudit(unittest.TestCase):
    def test_projected_force_direction_and_scale(self):
        # A 10 mN backward force acting on 1000 kg gives +10 µm/s².
        # The third component is transverse and must cancel exactly.
        self.assertAlmostEqual(audit.deceleration([-0.006, -0.008, 8], [0.6, 0.8, 0], 1000), 10)
        with self.assertRaisesRegex(ValueError, "tangent"):
            audit.deceleration([-0.006, -0.008, 0], [0.6, 0, 0], 1000)
        with self.assertRaisesRegex(ValueError, "mass"):
            audit.deceleration([-0.006, -0.008, 0], [0.6, 0.8, 0], 0)

    def test_time_integral_and_clock_ordering(self):
        # Use unequal intervals across midnight. Integrating the linear
        # ramp 2t-1 over [0, 4] gives 12 in acceleration × time units.
        origin = datetime(2013, 10, 28, 23, 59, 58, tzinfo=timezone.utc)
        times = [origin + timedelta(seconds=s) for s in (0, 1, 4)]
        self.assertEqual(audit.integrate(times, [-1, 1, 7]), 12)
        with self.assertRaisesRegex(ValueError, "UTC"):
            audit.integrate(times[::-1], [-1, 1, 7])

    def test_archive_rejects_duplicate_or_missing_entries(self):
        rows = [dict(case="001", wall="dria"), dict(case="001", wall="cll")]
        expected = [("001", "dria"), ("001", "cll")]
        self.assertEqual(len(audit.unique(rows, ("case", "wall"), expected)), 2)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            audit.unique(rows + rows[:1], ("case", "wall"), expected)
        with self.assertRaisesRegex(ValueError, "roster"):
            audit.unique(rows[:1], ("case", "wall"), expected)
        with self.assertRaises(ValueError):
            audit.compare(math.inf, math.inf, "non-finite")

    def test_campaign_and_pilot_exposures(self):
        # The initial sample slot has zero particle exposure. Readback
        # counts actual moves from one and compares disjoint triplets.
        self.assertEqual(sum(audit.LENGTHS[:audit.FIRST_SCORED]) - 1, 2574)
        self.assertEqual(sum(audit.LENGTHS[audit.FIRST_SCORED:]), 3000)
        self.assertEqual(pilot.WINDOWS, [*audit.LENGTHS, 1000, 1000, 1000])
        self.assertEqual(sum(pilot.WINDOWS) - 1, 8574)

    def test_prior_reservations_and_new_rank_blocks(self):
        # Earlier non-MPI plans can contain string IDs and nested inputs.
        # They must not hide explicit seed reservations from the scanner.
        reservations = {"jobs": ["cad-review", {"rank_seeds": [3000, 3001]}],
                        "inputs": {"nested": {"seed": 6000}}}
        self.assertEqual(set(pilot.declared_ids(reservations)), {3000, 3001, 6000})
        roster = list(pilot.roster())
        self.assertEqual({(e, r) for e, r, _ in roster},
                         {(e, r) for e in ("013", "025", "038") for r in (1, 2)})
        seeds = [s + rank for _, _, s in roster for rank in range(6)]
        self.assertEqual(len(set(seeds)), 36)
        self.assertFalse(set(seeds).intersection(range(2016400000, 2016401800)))


if __name__ == "__main__":
    unittest.main()
