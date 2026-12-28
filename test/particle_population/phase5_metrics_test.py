#!/usr/bin/env python3
"""Analytic fixtures for the paired Phase 5 snapshot calculations."""

import csv
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase5_metrics as m
import phase5_metrics_stage as stage
import phase5_samples as samples


ABSENT = (0, 0., (math.nan,) * 3, math.nan, math.nan, math.nan)


def particles(number, ux, parallel=4., perpendicular=10.):
    return (1, number, (ux, 0., 0.), (parallel + 2 * perpendicular) / 3, parallel, perpendicular)


def cell(volume, ion, by=0., ez=0., jx=0.):
    return m.Cell(volume, 0., 0., ABSENT, ion, (0., by, 0.), (0., 0., ez), (jx, 0., 0.))


class MetricsTests(unittest.TestCase):
    def test_unequal_particle_weights_and_paired_field_difference(self):
        before = {1: cell(1., particles(1., 4.), 1.e-9, 1.e-3, 2.),
                  2: cell(3., particles(3., 8.), -1.e-9, 2.e-3, -1.)}
        after = {1: cell(1., particles(1., 4.), -1.e-9, 2.e-3, 1.),
                 2: cell(3., particles(3., 8.), 1.e-9, -2.e-3, 1.)}
        config = dict(density_m3=2., mass_kg={"proton": 3 * m.p4.KB})
        result = m.regional_comparison(before, after, [1, 2], config)
        upstream = result["baseline"]["proton"]
        self.assertEqual(upstream["mean_m_s"], (7., 0., 0.))
        self.assertEqual(upstream["temperature_K"], 11.)
        self.assertEqual(upstream["density_over_inlet"], .5)
        self.assertEqual(upstream["local_Tperp_over_Tparallel"], 2.5)
        self.assertIsNone(upstream["neff"])
        delta = result["active_minus_baseline"]
        self.assertEqual(delta["B_nT"], dict(mean=[0., 1., 0.], rms=2., peak=2.,
                                             component_peak_abs=[0., 2., 0.]))
        self.assertEqual(delta["E_mV_m"]["peak"], 4.)
        self.assertEqual(delta["J_A_m2"]["mean"], [1.25, 0., 0.])

    def test_cold_and_empty_cells(self):
        config = dict(density_m3=1., mass_kg={"proton": 1.})
        values = {1: cell(1., particles(1., 3., 0., 0.)), 2: cell(3., ABSENT)}
        result = m.regional_comparison(values, values, [1, 2], config)
        ion = result["baseline"]["proton"]
        self.assertEqual(ion["density_over_inlet"], .25)
        self.assertEqual(ion["temperature_K"], 0.)
        self.assertIsNone(ion["local_Tperp_over_Tparallel"])
        self.assertIsNone(result["baseline"]["electron"]["temperature_K"])
        empty = m.regional_comparison(values, values, [], config)
        self.assertIsNone(empty["active_minus_baseline"]["B_nT"])

    def test_input_moments_and_energy(self):
        parsed = m.particle_moments(["2", "0.25", "1", "0", "0", "0", "nan", "nan"], 8., (0., 0., 0.), "cell")
        self.assertEqual(parsed[:4], (2, 2., (1., 0., 0.), 0.))
        with self.assertRaisesRegex(ValueError, "temperature"):
            m.particle_moments(["2", "0.25", "1", "0", "0", "0", "0", "1"], 8., (0., 1., 0.), "cell")
        with self.assertRaisesRegex(ValueError, "density"):
            m.particle_moments(["0", "0.25", "nan", "nan", "nan", "nan", "nan", "nan"], 8., (0., 1., 0.), "cell")
        base = dict(zip(m.p4.ENERGY_KEYS, (1.e25, 2., 3., 4.)))
        value = m.energy_comparison(base, dict(base, electric_J=4.), math.fsum(base.values()))
        self.assertEqual(value["active_minus_baseline"]["total_J"], 1.)

    def test_window_has_no_fabricated_samples(self):
        empty_primary = dict.fromkeys(m.PRIMARY)
        available = dict.fromkeys(m.PRIMARY, 1.)
        history = [dict(step=410, primary=dict(baseline=available, active=empty_primary)),
                   dict(step=420, primary=dict(baseline=available, active=available))]
        window = m.primary_window(history, m.p4.WINDOW)
        self.assertEqual(window["steps"], [410, 420])
        self.assertTrue(all(v["status"] == "SKIPPED" and v["paired_samples"] == 1
                            for v in window["metrics"].values()))
        self.assertEqual(m.phase4_margins(None, {"thermal": "warm"}, window)["status"], "SKIPPED")

    def test_missing_duplicate_and_wrong_sample_time(self):
        configuration = dict(steps=2, sample_every=1, step_s=.1, ranks=4)
        rows = ([0, 0., 1., 2., 3., 4., "unavailable"], [1, .1, 1., 2., 3., 4., "unavailable"],
                [2, .2, 1., 2., 3., 4., "unavailable"])
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)

            def write(data):
                with (directory / "science-history.csv").open("w", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(m.HISTORY_HEADER)
                    writer.writerows(data)

            write(rows)
            self.assertEqual(list(m.histories(directory, configuration)), [0, 1, 2])
            write(rows[:2])
            with self.assertRaisesRegex(ValueError, "incomplete"):
                m.histories(directory, configuration)
            write((*rows, rows[2]))
            with self.assertRaisesRegex(ValueError, "duplicate"):
                m.histories(directory, configuration)
            write((rows[0], [1, .11, 1., 2., 3., 4., "unavailable"], rows[-1]))
            with self.assertRaisesRegex(ValueError, "physical clock"):
                m.histories(directory, configuration)
            with self.assertRaisesRegex(ValueError, "plasma output"):
                m.output_hashes(directory, configuration)

    def test_uses_matching_archived_margins(self):
        config = dict(thermal="warm", solver="native", wind_km_s=(-300., 0., 0.), imf_nT=(0., 1.5, 0.),
                      c_sim_m_s=3.e6, density_m3=200.27698558307637, mass_kg={"proton": 16., "electron": 1.},
                      inlet_temperature_K={"proton": 60000., "electron": 60000.}, markers_per_fine_cell=8)
        window = dict(steps=list(m.p4.WINDOW), metrics={k: dict(status="PASS", active_minus_baseline=.5)
                                                       for k in m.PRIMARY})
        scale = {k: dict(baseline_scale=dict(status="PASS", margin_abs=1.)) for k in m.PRIMARY}
        archive = dict(schema_version=1, selection=dict(base_cells=16, step_s=.1, sample_every=10,
                                                        times_s=list(range(41, 61))),
                       arms={"native-wind": dict(status="PASS", metrics=scale)})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "statistics.json"
            path.write_text(json.dumps(archive))
            result = m.phase4_margins(path, config, window)
            self.assertEqual(result["status"], "PASS")
            self.assertTrue(all(v["within_margin"] and v["fraction_of_margin"] == .5
                                for v in result["metrics"].values()))

    def test_stage_seed_scatter_and_directional_pressure_coverage(self):
        paired = stage.paired_stats([(1., 2., 1.), (2., 4., 2.), (3., 6., 3.)])
        self.assertEqual(paired["n"], 3)
        self.assertEqual(paired["active_minus_baseline"]["sample_sd"], 1.)
        self.assertAlmostEqual(paired["pearson"], 1.)
        self.assertIsNone(stage.paired_stats([(0., 0., 0.)])["pearson"])
        self.assertEqual(stage.summarize_value([1., None], [2., 3.])["n"], 1)
        ion = dict(density_over_inlet=.5, local_parallel_K=8., directional_weight_coverage=.25)
        pressure = stage.pressure({"proton": ion}, "proton", 4., "local_parallel_K")
        self.assertEqual(pressure, 4. * m.p4.KB)

    def test_stage_resolves_separate_baseline_directory(self):
        with patch.object(m, "compare", side_effect=m.p4.Unavailable("missing pair")) as compare:
            result = stage.stage_group(Path("lateral"), "native", "warm", [8301], "lateral", None, Path("earlier"))
        self.assertEqual(result["status"], "SKIPPED")
        compare.assert_called_once_with(Path("earlier/native-warm-8301-baseline"),
                                        Path("lateral/native-warm-8301-lateral"), None, False)

    def test_sampled_budget_counts_overflow_and_exact_zero(self):
        result = samples.budget((3, 12.), (3, 12.), [2., 7., 3.], "ion fixture")
        self.assertEqual(result["spectrum_number"], 12.)
        self.assertEqual(result["underflow_number"], 2.)
        self.assertEqual(result["overflow_number"], 3.)
        self.assertEqual(samples.budget((0, 0.), (0, 0.), [0., 0.], "empty")['spectrum_error'], 0.)
        with self.assertRaisesRegex(ArithmeticError, "spectrum sum"):
            samples.budget((3, 12.), (3, 12.), [2., 7., 0.], "lost overflow")
        with self.assertRaisesRegex(ArithmeticError, "sampled count"):
            samples.budget((3, 12.), (2, 12.), [2., 7., 3.], "lost marker")
        with self.assertRaisesRegex(ArithmeticError, "sampled number"):
            samples.budget((3, 12.), (3, 11.), [2., 7., 2.], "lost weight")


if __name__ == "__main__":
    unittest.main()
