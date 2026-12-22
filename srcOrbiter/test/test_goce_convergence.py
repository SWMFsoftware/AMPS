#!/usr/bin/env python3
"""Exercise statistical math and check rejection on mutated native receipts."""

from copy import deepcopy
import json
import math
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_burn_in import SCHEDULE, average_late_windows, paired_difference
from goce_convergence_compile import change_count
from goce_convergence_native import audit_native
from goce_convergence_report import (group_metrics, planned_replicates, scatter_check,
                                     read_windows, scaling, validate_plan)
from goce_control_convergence import combine_force_windows, particle_budget, slow_inflow_fraction
from goce_expanded_convergence import CASES, LEVELS, PILOT, WINDOWS, check_hash
from goce_sampling_convergence import RUN_ROOT, read_json, sha256


class StatisticsTest(unittest.TestCase):
    def test_burn_in_contrast_and_exposure_pooling(self):
        # Common seed offsets cancel in the paired differences, which are
        # 1, 2, 3. An unpaired contrast would include those offsets in its SE.
        contrast = paired_difference([11.0, 22.0, 33.0], [10.0, 20.0, 30.0])
        self.assertAlmostEqual(contrast["difference_mean"], 2.0)
        self.assertAlmostEqual(contrast["paired_se"], 1 / math.sqrt(3))
        self.assertEqual(contrast["two_se_screen"], "FAIL")
        rows = [dict(deceleration_um_s2=force, hit_sigma_um_s2=3.0, hits=20)
                for force in [100.0, 6.0, 9.0, 12.0]]
        pooled = average_late_windows(rows)
        self.assertEqual(pooled["deceleration_um_s2"], 9.0)
        self.assertAlmostEqual(pooled["hit_sigma_um_s2"], math.sqrt(3.0))
        self.assertEqual(pooled["hits"], 60)

    def test_weighted_scatter_and_sensitivity_to_sigma(self):
        q, dof = scatter_check(np.array([8.0, 10.0, 12.0]), np.array([1.0, 2.0, 1.0]))
        self.assertEqual(dof, 2)
        self.assertAlmostEqual(q, 8.0)
        q, _ = scatter_check(np.array([8.0, 10.0, 12.0]), np.array([2.0, 4.0, 2.0]))
        self.assertAlmostEqual(q, 2.0)

    def test_independent_impact_sd_and_observed_seed_sd(self):
        rows = [{"deceleration_um_s2": value, "hit_sigma_um_s2": 0.04, "hits": 10000}
                for value in (9.92, 10.0, 10.08)]
        metrics = group_metrics(rows)
        self.assertAlmostEqual(metrics["seed_rel_sd_pct"], 0.8)
        self.assertAlmostEqual(metrics["hit_mean_se_um_s2"], 0.04 / math.sqrt(3))
        self.assertAlmostEqual(metrics["seed_to_hit_variance_ratio"], 4)
        self.assertEqual(metrics["sizing_hit_1sd_total_runs"], 4)
        self.assertEqual(planned_replicates(0.38), 4)
        self.assertGreater(metrics["sizing_seed_1sd_upper95_total_runs"], metrics["sizing_seed_1sd_total_runs"])

    def test_predeclared_scaling_criterion(self):
        groups = {(CASES[0], level): {"replicates": 8, "mean_hits": float(level),
                                     "hit_rms_sd_um_s2": 1 / math.sqrt(float(level))} for level in LEVELS}
        result = scaling(CASES[0], groups)
        self.assertAlmostEqual(result["hit_rms_sigma_slope"], -0.5)
        self.assertAlmostEqual(result["mean_hit_count_slope"], 1)
        self.assertEqual(result["reported_sigma_slope_criterion"], "PASS")
        groups[CASES[0], LEVELS[0]]["replicates"] = 7
        self.assertEqual(scaling(CASES[0], groups)["reported_sigma_slope_criterion"], "PENDING")
        groups[CASES[0], LEVELS[0]].update(replicates=8, hit_rms_sd_um_s2=1)
        self.assertEqual(scaling(CASES[0], groups)["reported_sigma_slope_criterion"], "FAIL")

    def test_pooled_force_and_covariance(self):
        rows = [{"sample_length_iterations": n, "total": {"force_N": [force, 0, 0],
                  "force_covariance_N2": [[variance, 0, 0], [0, 0, 0], [0, 0, 0]]}}
                for n, force, variance in ((1000, 4, 16), (3000, 8, 4))]
        force, cov = combine_force_windows(rows, 2)
        self.assertAlmostEqual(force[0], 7)
        self.assertAlmostEqual(cov[0, 0], 16 * 0.25**2 + 4 * 0.75**2)

    def test_preprocessor_setting_is_unique(self):
        self.assertEqual(change_count(b"N=500\n", b"N=", "31.25"), b"N=31.25\n")
        with self.assertRaisesRegex(ValueError, "one original setting"):
            change_count(b"N=500\nN=500\n", b"N=", "31.25")

    def test_slow_flux_at_zero_normal_drift(self):
        self.assertAlmostEqual(slow_inflow_fraction(0, 3, 0), 0)
        self.assertAlmostEqual(slow_inflow_fraction(0, 3, 3), 1 - math.exp(-0.5))
        self.assertAlmostEqual(slow_inflow_fraction(0, 3, 30), 1)

    def test_shifted_slow_flux_against_quadrature(self):
        for mean, sigma, threshold in ((2, 1, 3), (-2, 1, 0.2), (5, 5, 1), (-8, 1, 0.05)):
            def flux(speed):
                return speed * math.exp(-0.5 * ((speed - mean) / sigma)**2)
            integral = quad(flux, 0, threshold, epsabs=1e-25)[0] / quad(flux, 0, np.inf, epsabs=1e-25)[0]
            self.assertAlmostEqual(slow_inflow_fraction(mean, sigma, threshold), integral, places=12)
        self.assertIsNone(slow_inflow_fraction(-11, 1, 1, support_sigma=10))

    def test_particle_and_reflected_bookkeeping(self):
        native = {"initial": 0, "injected": 25, "remaining": 5, "first_reflections": 4, "reflected_escapes": 3,
                  "reflected_absorbed": 0, "remaining_reflected": 1,
                  "species": [{"name": "O", "injected": 25, "escaped": 20, "absorbed": 0, "remaining": 5}]}
        history = [{"total": {"hits": 3}}, {"total": {"hits": 5}}]
        diagnostics = {"species_weights": {"O": 2e9}, "mover_errors": 0, "mover_counters": {
            "moves": 100, "absorbed": 0, "domain_boundary": 20, "surface_interactions": 9}}
        with TemporaryDirectory() as directory:
            log = Path(directory) / "test.log"
            def test_log():
                log.write_text("GOCE normal-flux injection enabled\n"
                               "GOCE_CONVERGENCE_SAMPLE_COUNT 0 3\nGOCE_CONVERGENCE_SAMPLE_COUNT 1 8\n"
                               f"GOCE_CONVERGENCE_INVENTORY {json.dumps(native)}\n")
                return particle_budget(log, history, diagnostics)
            result = test_log()
            self.assertTrue(result["particle_inventory_closes"])
            self.assertTrue(result["reflected_inventory_closes"])
            self.assertTrue(result["species_particle_budgets_close"])
            self.assertTrue(result["window_interactions_match_native_hits"])
            self.assertTrue(result["reflected_escapes_observed"])
            self.assertEqual(result["mover_interactions_after_last_sample"], 1)
            self.assertEqual(result["repeat_reflections_over_full_integration"], 5)
            native["reflected_escapes"] -= 1
            self.assertFalse(test_log()["reflected_inventory_closes"])


class NativeGateTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        root = Path(self.temp.name)
        pilot = read_json(PILOT / "pilot.json")
        case = pilot["case"]
        archived = PILOT / "N500-rep1"
        self.point = root / case
        native = self.point / case
        self.plots = native / "PT/plots"
        self.plots.mkdir(parents=True)
        for name in ("goce.bdf", "run.status"):
            shutil.copyfile(archived / case / case / name, native / name)
        for name in ("force-components.jsonl", "force-history.jsonl", "force.json", "drag-coefficient-test.dat"):
            shutil.copyfile(archived / case / case / "PT/plots" / name, self.plots / name)
        self.deck = root / "flight.in"
        shutil.copyfile(archived / "flight.in", self.deck)
        self.conditions = read_json(archived / case / "conditions.json")
        self.options = dict(wall=pilot["wall"], deck_path=self.deck, deck_sha256=sha256(self.deck),
                            mesh_sha256=self.conditions["mesh_sha256"], characteristic_speed_m_s=11000)

    def test_archive_survives_audit(self):
        result = audit_native(self.point, self.conditions, **self.options)
        self.assertEqual(tuple(record["sample_length_iterations"] for record in result), WINDOWS)

    def test_slots_and_moves_have_distinct_exposures(self):
        dt = 3.498008e-6
        (seed,) = self.conditions["cases"].values()
        windows = read_windows(self.plots, np.asarray(self.conditions["along_grf"]), self.conditions["mass_kg"], seed, dt)
        self.assertEqual(windows[0]["moves_exposed"], 24)
        self.assertEqual(windows[-1]["first_sampling_slot_1_based"], 1576)
        self.assertEqual(windows[-1]["first_move_1_based"], 1575)
        self.assertAlmostEqual(windows[-1]["start_s_rounded_dt"], 1574 * dt)
        self.assertAlmostEqual(windows[-1]["duration_s_rounded_dt"], 1000 * dt)

    def test_changed_schedule_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Incomplete sample windows"):
            audit_native(self.point, self.conditions, **self.options, sample_windows=(50, *WINDOWS[1:]))

    def test_repeated_window_lengths_keep_distinct_exposure(self):
        # Exercise only the window arithmetic with a local force-record
        # fixture. The linked campaign audits actual fresh native histories.
        path = self.plots / "force-history.jsonl"
        raw = path.read_text()
        path.write_text(raw + (raw.splitlines()[-1] + "\n") * 3)
        (seed,) = self.conditions["cases"].values()
        rows = read_windows(self.plots, np.asarray(self.conditions["along_grf"]),
                            self.conditions["mass_kg"], seed, 3.498008e-6, sample_windows=SCHEDULE)
        self.assertEqual([r["first_move_1_based"] for r in rows[-4:]], [1575, 2575, 3575, 4575])
        self.assertEqual([r["last_move_1_based"] for r in rows[-4:]], [2574, 3574, 4574, 5574])
        self.assertEqual([r["moves_exposed"] for r in rows[-4:]], [1000] * 4)

    def test_changed_force_is_rejected_even_with_matching_final_copy(self):
        path = self.plots / "force-history.jsonl"
        history = path.read_text().splitlines()
        bad = json.loads(history[-1])
        bad["total"]["force_N"][0] *= 1.2
        history[-1] = json.dumps(bad)
        path.write_text("\n".join(history) + "\n")
        (self.plots / "force.json").write_text(history[-1])
        with self.assertRaisesRegex(ValueError, "Species force"):
            audit_native(self.point, self.conditions, **self.options)

    def test_changed_deck_is_rejected(self):
        with self.deck.open("a") as stream:
            stream.write("! receipt tampering\n")
        with self.assertRaisesRegex(ValueError, "Hash mismatch"):
            check_hash(self.deck, self.options["deck_sha256"])

    def test_amended_design_rank_seed_uniqueness(self):
        plan = read_json(RUN_ROOT / "goce-convergence-20261221/plan.json")
        validate_plan(plan)
        changed = deepcopy(plan)
        changed["jobs"][1]["seed"] = changed["jobs"][0]["seed"]
        changed["jobs"][1]["rank_seeds"] = changed["jobs"][0]["rank_seeds"]
        with self.assertRaisesRegex(ValueError, "Duplicate or misidentified rank seeds"):
            validate_plan(changed)

    def test_corrected_plan_has_no_legacy_draws_or_legacy_injection(self):
        plan = read_json(RUN_ROOT / "goce-convergence-mt-20261221/plan.json")
        validate_plan(plan)
        self.assertTrue(all(job["provenance"] == "new" for job in plan["jobs"]))
        plan["injection_flux"] = "legacy-total-speed"
        with self.assertRaisesRegex(ValueError, "normal-flux MT"):
            validate_plan(plan)


if __name__ == "__main__":
    unittest.main()
