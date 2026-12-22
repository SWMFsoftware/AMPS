"""Unit controls for GOCE report identity, sign, statistics and qualification."""

import json
import math
from itertools import combinations
from pathlib import Path
import statistics
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_phase3_report import (CASES, LEVELS, NASA_CLOSURES, Inputs, flight_rows, laboratory_controls,
                               nasa_cases, nasa_closure_status, precision_status, production_statistics,
                               raw3d_frame_counts, read_case_plan, read_observations, validate_sample_exposure,
                               write_table)


class Phase3ReportTests(unittest.TestCase):
    def test_signed_comparison_and_both_pairs(self):
        case = CASES[0]
        epoch = "2013-10-28T21:02:20.192835+00:00"
        rows = flight_rows([{"case": case, "utc": epoch, "mean_deceleration_um_s2": 10,
                             "seed_mean_rel_t95_halfwidth_pct": 1.5}], {
            case: {"utc": epoch, "ccd_14_signed_um_s2": "-8", "ccd_36_signed_um_s2": "-12"}
        })
        self.assertEqual([row["signed_acceleration_residual_um_s2"] for row in rows], [-2, 2])
        self.assertAlmostEqual(rows[0]["signed_relative_error_percent"], 25)
        self.assertAlmostEqual(rows[1]["signed_relative_error_percent"], -100/6)
        self.assertAlmostEqual(rows[0]["seed_mean_pointwise_t95_halfwidth_um_s2"], 0.15)
        self.assertTrue(all(row["status"] == "DIAGNOSTIC_ONLY" for row in rows))

    def test_unknown_or_held_out_utc_rejected(self):
        case = CASES[0]
        epoch = "2013-10-30T10:00:00+00:00"
        with self.assertRaisesRegex(ValueError, "development"):
            flight_rows([{"case": case, "utc": epoch}], {case: {"utc": epoch}})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "metadata.json").write_text(json.dumps({
                "metadata_audit": "PASS", "candidate_eligible_epochs": 0,
                "candidate_eligibility": "SKIPPED", "observation_or_model_values_read": True,
            }))
            with self.assertRaisesRegex(ValueError, "metadata only"):
                read_observations(SimpleNamespace(metadata=root), Inputs())

    def test_uncertainty_summary(self):
        sequence = list(range(8, 16))
        metrics = production_statistics([{"deceleration_um_s2": value,
                                         "hit_sigma_um_s2": 0.5} for value in sequence])
        expected_sd = statistics.stdev(sequence)
        self.assertAlmostEqual(metrics["seed_sd_um_s2"], expected_sd)
        self.assertAlmostEqual(metrics["seed_mean_se_um_s2"], expected_sd/math.sqrt(8))
        self.assertAlmostEqual(metrics["hit_mean_se_um_s2"], 0.5/math.sqrt(8))
        self.assertAlmostEqual(metrics["seed_mean_rel_t95_halfwidth_pct"],
                               100 * 2.364624251 * expected_sd/math.sqrt(8)/11.5, places=8)
        with self.assertRaisesRegex(ValueError, "eight"):
            production_statistics([{"deceleration_um_s2": 9, "hit_sigma_um_s2": 1}])
        near_target = production_statistics([
            {"deceleration_um_s2": 10 + 0.023 * (-1)**i, "hit_sigma_um_s2": 0.021} for i in range(8)])
        self.assertEqual(precision_status(near_target["seed_rel_sd_pct"]), "FAIL")
        self.assertEqual(precision_status(near_target["seed_mean_rel_se_pct"]), "PASS")
        self.assertEqual(precision_status(near_target["hit_rel_sd_pct"]), "FAIL")
        self.assertEqual(precision_status(near_target["hit_mean_rel_se_pct"]), "PASS")
        self.assertEqual(precision_status(0.2), "PASS")

    def test_sample_slots_and_physical_moves(self):
        rows = [
            {"window_iterations": 25, "first_sampling_slot_1_based": 1, "last_sampling_slot_1_based": 25,
             "first_move_1_based": 1, "last_move_1_based": 24, "moves_exposed": 24, "begin": 0.0, "end": 2.4},
            {"window_iterations": 50, "first_sampling_slot_1_based": 26, "last_sampling_slot_1_based": 75,
             "first_move_1_based": 25, "last_move_1_based": 74, "moves_exposed": 50, "begin": 2.4, "end": 7.4},
        ]
        validate_sample_exposure(rows, (25, 50), 0.1, "window_iterations", "begin", "end", "test fixture")
        rows[0]["moves_exposed"] = 25
        with self.assertRaisesRegex(ValueError, "physical moves disagree"):
            validate_sample_exposure(rows, (25, 50), 0.1, "window_iterations", "begin", "end", "test fixture")

    def test_raw3d_requires_full_unique_partition_and_recomputes_checks(self):
        cells = [("marginal", i, -1) for i in range(8)]
        cells.extend(("reciprocal", i, j) for i, j in combinations(range(8), 2))
        rows = []
        for offset, (material, well) in enumerate((("FEP", 0), ("FEP", 2), ("Alodine", 0), ("Alodine", 2))):
            for statistic, i, j in cells:
                marginal = statistic == "marginal"
                rows.append(dict(material=material, well_kbt=well, seed=2026122101+offset,
                                 statistic=statistic, in_bin=i, out_bin=j, incidents=240000,
                                 count_forward=30000 if marginal else 500, count_reverse=0 if marginal else 500,
                                 probability_residual=0.0, standard_error=math.sqrt(
                                     (.125*.875/240000) if marginal else ((1000/240000)/239999)),
                                 **{"pass": "1"}))
        self.assertEqual(raw3d_frame_counts(rows), {"PASS": 144})
        with self.assertRaisesRegex(ValueError, "144 distinct"):
            raw3d_frame_counts(rows[:-1])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            raw3d_frame_counts(rows[:-1] + [rows[0]])
        rows[0]["pass"] = "0"
        with self.assertRaisesRegex(ValueError, "differs on replay"):
            raw3d_frame_counts(rows)

    def test_nasa_primary_and_supplementary_require_20k_and_closure(self):
        row = dict(case="numerical control", impacts=20000, max_moment_standard_errors=4.99,
                   status="PASS", pass_supplementary_6se=True, **dict.fromkeys(NASA_CLOSURES, 1e-12))
        self.assertEqual(nasa_closure_status(row), "PASS")
        with self.assertRaisesRegex(ValueError, "20,000 event impacts"):
            nasa_closure_status(dict(row, impacts=19999))
        with self.assertRaisesRegex(ValueError, "closure or moment"):
            nasa_closure_status(dict(row, momentum_closure_fraction=1.01e-10))
        self.assertEqual(nasa_closure_status(dict(row, status="FAIL", max_moment_standard_errors=5.1)), "FAIL")

    def test_combined_nasa_segment_checks_prior_native_directories(self):
        expected = nasa_cases()
        completed = "nocilla-solar-array-3180-00"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prior, current = root / "prior", root / "current"
            prior.mkdir()
            current.mkdir()
            rows = [{"case": name, "seed": seed, "model": case.model, "speed_m_s": case.speed,
                     "incidence_deg": case.angle, "status": "PASS" if name == completed else "SKIPPED",
                     "run_directory": str(prior / "runs" / name)} for name, (seed, case) in expected.items()]
            write_table(current / "n2-plate-controls.csv", rows)
            with patch("goce_phase3_report.nasa_provenance", side_effect=(
                    {"prior_attempts": [str(prior)]}, {})), patch(
                    "goce_phase3_report.nasa_native_readback") as readback, patch(
                    "goce_phase3_report.verify_nasa_summary"):
                _, counts, incomplete = laboratory_controls(current, Inputs(), expected, {}, preview=True)
                self.assertTrue(incomplete)
                self.assertEqual(counts, {"PASS": 1, "SKIPPED": 63})
                self.assertEqual(readback.call_args.args[0], prior / "runs" / completed)
            with patch("goce_phase3_report.nasa_provenance", return_value={}):
                with self.assertRaisesRegex(ValueError, "Undeclared native run directory"):
                    laboratory_controls(current, Inputs(), expected, {}, preview=True)

    def test_reject_partial_mixed_or_overlapping_plan(self):
        plan = {
            "rng": "mersenne-twister", "injection_flux": "normal-drift", "cases": CASES,
            "reference_injection_particle_numbers": LEVELS, "replicates": 8, "mpi_ranks": 6,
            "threads_per_rank": 1, "wall": {"model": "dria", "wall_temperature_k": 400,
                "species_parameters": {str(i): {"energy_accommodation": 0.82} for i in range(7)}},
            "jobs": [],
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "plan.json"
            path.write_text(json.dumps(plan))
            with self.assertRaisesRegex(ValueError, "Incomplete GOCE design"):
                read_case_plan(path, Inputs())
            plan["rng"] = "default"
            path.write_text(json.dumps(plan))
            with self.assertRaisesRegex(ValueError, "Incompatible GOCE MT"):
                read_case_plan(path, Inputs())
            plan["rng"] = "mersenne-twister"
            plan["jobs"] = [{"case": case, "level": level, "replicate": rep, "seed": 10,
                             "utc": "2013-10-28T00:00:00+00:00", "rank_seeds": list(range(10, 16)),
                             "provenance": "new"} for case in CASES for level in LEVELS for rep in range(1, 9)]
            path.write_text(json.dumps(plan))
            with self.assertRaisesRegex(ValueError, "duplicate or mismatched"):
                read_case_plan(path, Inputs())


if __name__ == "__main__":
    unittest.main()
