"""Verify the GOCE development roster and the three-window force export."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import goce_publication_round4a_campaign as campaign


class CampaignPlanningTests(unittest.TestCase):
    def test_unified_seed_and_stop_edit(self):
        template = campaign.DECK.read_text()
        proposed = campaign.candidate_deck(template)
        starts = campaign.blocks(proposed, "case")
        offsets = campaign.blocks(proposed, "wall")
        self.assertEqual(tuple(starts), campaign.EPOCHS)
        self.assertEqual(tuple(offsets), campaign.WALLS)
        self.assertEqual(int(campaign.field(proposed, "iterations")), 4575)
        seeds = {
            int(campaign.field(case, "seed")) + int(campaign.field(wall, "seed_offset")) + rank
            for case in starts.values() for wall in offsets.values() for rank in range(6)
        }
        self.assertEqual(seeds, set(range(campaign.FIRST_SEED, campaign.FIRST_SEED + 1800)))
        def blank_fields(text):
            import re

            return re.sub(r"(?m)^([ ]+(?:seed|seed_offset|iterations) = )\d+$", r"\g<1>VALUE", text)
        self.assertEqual(blank_fields(template), blank_fields(proposed))

    def test_pool_independent_of_unscored_force(self):
        f = lambda v, hits: {"force_N": v, "hits": hits}
        rows = [dict(first_move_1_based=1575 + 1000*i, last_move_1_based=2574 + 1000*i,
                     moves_exposed=1000, window_iterations=1000, hits=7+2*i) for i in range(4)]
        values = [[100, 100, 100], [1, 2, 3], [2, 4, 6], [3, 6, 9]]
        history = [dict(total=f(v, row["hits"]), frame="native body",
                        species=[dict(name="O", hits=row["hits"])]) for row, v in zip(rows, values)]
        components = [dict(total=dict(gas_translational_power_W=-i, wall_translational_power_W=i))
                      for i in range(4)]
        conditions = dict(along_grf=[1, 0, 0], mass_kg=1)
        with patch.object(campaign, "read_windows", return_value=rows):
            ledger, total = campaign.summarized_force(Path("."), history, components, conditions, 0.1, 2)
        self.assertEqual(len(ledger), 3)
        self.assertEqual(total["force_x_N"], 2.0)
        self.assertEqual(total["force_z_N"], 6.0)
        self.assertEqual(total["mean_wall_translational_power_W"], 2.0)
        self.assertEqual(total["sample_first_move"], 2575)
        self.assertEqual(total["sample_last_move"], 5574)
        self.assertEqual(total["total_model_hits"], 33)

    def test_standard_lanes_cover_unique_logical_cores(self):
        standard = [cpu for lane, cores in campaign.LANES.items() if lane != "transition" for cpu in cores]
        self.assertEqual(standard, list(range(18)))


if __name__ == "__main__":
    unittest.main()
