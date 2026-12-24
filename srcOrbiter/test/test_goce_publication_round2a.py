"""Check Round 2A queue safety and the frozen statistical conventions."""

import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from scipy.stats import chi2, t

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))

from goce_publication_round2a import (COHORTS, LANES, RANKS, SEED_FIRST, SEED_LIMIT,
                                      claim, job_id, process_identity, replace_deck, roster, schedule)
from goce_publication_round2a_report import (ALPHA, attribute, confirm, describe, paired_summary,
                                             reopen, scatter_summary)


class FrozenCampaignTests(unittest.TestCase):
    def test_roster_disjoint_seeds_and_schedules(self):
        manifest = roster()
        self.assertEqual(manifest[:3], [("013", 1), ("038", 1), ("025", 1)])
        self.assertEqual(len(manifest), 64)
        self.assertEqual(len({job_id(epoch, rep) for epoch, rep in manifest}), 64)
        for epoch, count in COHORTS.items():
            self.assertEqual([rep for case, rep in manifest if case == epoch], list(range(1, count + 1)))
            request, windows = schedule(epoch)
            self.assertEqual((request, sum(windows) - 1), (4575, 5574) if epoch == "025" else (6575, 7574))
        self.assertEqual(SEED_FIRST + len(manifest) * RANKS - 1, 2016000383)
        self.assertLessEqual(2016000383, SEED_LIMIT)
        self.assertEqual([cpu for cores in LANES.values() for cpu in cores], list(range(18)))

    def test_only_the_seed_and_iteration_lines_change(self):
        original = "header\n    iterations = 4575\n      seed = 123\n  ! unrelated seed 123\n"
        self.assertEqual(replace_deck(original, 123, 456, 6575),
                         "header\n    iterations = 6575\n      seed = 456\n  ! unrelated seed 123\n")
        self.assertEqual(replace_deck(original, 123, 456, 4575).count("4575"), 1)
        with self.assertRaisesRegex(ValueError, "exactly the two"):
            replace_deck(original + "      seed = 123\n", 123, 456, 6575)

    def test_job_lock_stays_owned_while_child_has_descriptor(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "launch.lock"
            with claim(path) as owner:
                self.assertIsNotNone(owner)
                with claim(path) as competing:
                    self.assertIsNone(competing)
                # A real child inherits the same open file description. The
                # supervisor can exit while MPI still prevents a second attempt.
                child = subprocess.Popen([sys.executable, "-c", "import sys; sys.stdin.read()"],
                                         stdin=subprocess.PIPE, pass_fds=(owner.fileno(),))
            with child:
                with claim(path) as competing:
                    self.assertIsNone(competing)
                child.communicate(b"")
            with claim(path) as resumed:
                self.assertIsNotNone(resumed)
            self.assertEqual(process_identity(os.getpid())["pid"], os.getpid())
            self.assertIsNone(process_identity(child.pid))

    def test_incomplete_native_cohort_refuses_scoring(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parents[2]) as directory:
            path = Path(directory)
            relative = path.relative_to(Path(__file__).resolve().parents[2])
            with self.assertRaisesRegex(ValueError, "complete and audited"):
                reopen({"jobs": [{"directory": str(relative)}]}, "unused")


class FixedAnalysisTests(unittest.TestCase):
    def test_t_intervals_and_bonferroni_directions(self):
        # The finite sample [1, 2, 3] has mean 2 and sample SD 1.
        stats = paired_summary([1, 2, 3])
        self.assertEqual(stats["difference_mean"], 2)
        self.assertEqual(stats["paired_sd"], 1)
        expected = t.ppf(1 - ALPHA / 2, 2) / math.sqrt(3)
        self.assertAlmostEqual(stats["family_97_5_half_width"], expected)
        self.assertGreater(expected, stats["pointwise_95_half_width"])
        self.assertEqual(confirm(ALPHA, 1, 1)["outcome"], "REPRODUCED_DIRECTION")
        self.assertEqual(confirm(ALPHA, 1, -1)["outcome"], "OPPOSITE_DIRECTION")
        self.assertEqual(confirm(ALPHA + 0.001, 1, 1)["outcome"], "UNRESOLVED")
        self.assertEqual(confirm(ALPHA, 1, 1)["bonferroni_p"], 0.05)

    def test_conditional_variance_scale_and_intervals(self):
        # Every seed window shares its seed's error. Each native window
        # variance is six so the assumed independent pool variance is two.
        # Pooled seed means [9, 10, 11] yield Q=1 and Q/df=0.5.
        values = np.array([[9, 9, 9], [10, 10, 10], [11, 11, 11]])
        result, cov = scatter_summary(values, np.full(values.shape, 6.0))
        self.assertAlmostEqual(result["chi_square"], 1.0)
        self.assertAlmostEqual(result["chi_square_per_dof"], 0.5)
        self.assertAlmostEqual(result["family_97_5_low"], 1 / chi2.ppf(1 - ALPHA / 2, 2))
        self.assertAlmostEqual(result["family_97_5_high"], 1 / chi2.ppf(ALPHA / 2, 2))
        self.assertAlmostEqual(result["empirical_marginal_contribution_um2_s4"], 1 / 3)
        self.assertAlmostEqual(result["empirical_cross_window_contribution_um2_s4"], 2 / 3)
        np.testing.assert_allclose(cov, np.ones((3, 3)))

    def test_late_attribution_pools_equal_exposures_and_closes(self):
        values = [(2, 6), (6, 6), (4, 20), (8, 16)]
        native = [{"O": dict(hits=hits, deceleration=force)} for hits, force in values]
        windows = [dict(hits=hits, deceleration_um_s2=force) for hits, force in values]
        rows = attribute({"id": "fixture", "epoch": "013", "seed": 1}, windows, native,
                         (0, 1), (2, 3), "late comparison")
        (row,) = rows
        self.assertAlmostEqual(row["delta_hits_per_move"], 4 / 2000)
        self.assertAlmostEqual(row["count_um_s2"], 4.5)
        self.assertAlmostEqual(row["mean_impulse_um_s2"], 7.5)
        self.assertFalse(row["empty_window"])
        windows[2]["hits"] += 1
        with self.assertRaisesRegex(ValueError, "audited total"):
            attribute({"id": "fixture", "epoch": "013", "seed": 1}, windows, native, (0, 1), (2, 3), "late")

    def test_families_emit_only_their_four_prespecified_endpoints(self):
        # These simple numeric histories exercise analysis shape only.
        # Treat them as unit test inputs and never as AMPS evidence.
        histories = {}
        for epoch, count in COHORTS.items():
            cohort = []
            for index in range(count):
                values = [(100 + index + 3*w, 11 + 0.002*index + 0.003*w + 0.0001*w*index)
                          for w in range(4 if epoch == "025" else 6)]
                native = [{"O": dict(hits=hits, deceleration=force)} for hits, force in values]
                windows = [dict(hits=hits, hits_per_move=hits / 1000, deceleration_um_s2=force,
                                hit_sigma_um_s2=0.05) for hits, force in values]
                cohort.append(({"id": f"test-{index}", "epoch": epoch, "seed": index}, windows, native))
            histories[epoch] = cohort
        tables = describe(histories)
        self.assertEqual({(row["epoch"], row["contrast"], row["quantity"]) for row in tables["means"]},
                         {("013", "W2-W0", "deceleration_um_s2"), ("038", "W1-W0", "hits_per_move")})
        self.assertEqual([row["epoch"] for row in tables["scatter"]], ["038", "025"])
        self.assertEqual(len(tables["legacy_matched"]), 18)
        self.assertEqual(len(tables["legacy_scatter"]), 3)
        self.assertEqual(len(tables["late_descriptive"]), 4)
        self.assertEqual(len(tables["precision"]), 4)
        self.assertEqual(len(tables["attribution"]), 104)


if __name__ == "__main__":
    unittest.main()
