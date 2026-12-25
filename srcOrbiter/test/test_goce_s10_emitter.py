"""Offline arithmetic and design tests for the SPARTA inlet diagnostic."""

import math
import unittest

import numpy as np
from scipy.integrate import quad

import goce_s10_emitter as probe
import goce_s10_emitter_report as report
import goce_sparta_slab as slab


class EmitterTests(unittest.TestCase):
    def test_analytical_target_by_quadrature(self):
        gas = dict(velocity=[-5500., 620., 470.], gas_temperature_k=293.,
                   mass_kg=2.6567628751341245e-26)
        velocity, acceptance = report.analytic_target(gas)
        scale = math.sqrt(2*slab.slab.KB*gas["gas_temperature_k"]/gas["mass_kg"])
        s = -gas["velocity"][0]/scale
        density = lambda b: (s+b)*math.exp(-b*b)
        integral = quad(density, -3, 3)[0]
        expected_x = quad(lambda b: density(b)*(gas["velocity"][0]-scale*b), -3, 3)[0]/integral
        self.assertAlmostEqual(velocity[0], expected_x, places=10)
        np.testing.assert_array_equal(velocity[1:], gas["velocity"][1:])
        mode = 1/(s+math.sqrt(s*s+2))
        self.assertAlmostEqual(acceptance, integral/(6*density(mode)), places=14)

    def test_unique_seed_allocations(self):
        avoid = [216220001, 216220002]
        seeds = [x for row in probe.select_seeds(avoid) for x in row]
        self.assertTrue(len(seeds) == len(set(seeds)) == 2*probe.N)
        self.assertFalse(set(avoid).intersection(seeds))
        self.assertTrue(all(0 < x <= 900000000 for x in seeds[::2]))
        self.assertTrue(all(0 < x < 2147483647 for x in seeds[1::2]))

    def test_holm_and_exact_tangent_x_invariance(self):
        np.testing.assert_allclose(report.holm([.04, .01, .03, .04]), [.09, .04, .09, .09])
        row = report.summary([0.]*512)
        self.assertEqual((row["mean"], row["se"], row["p"]), (0, 0, 1))

    def test_alias_partition_retains_observations_and_state_equality(self):
        def arms(last):
            streams = {}
            for order in probe.ORDERS:
                streams["native_init", order] = [
                    dict(starting_state=1, seed=1, tally_data_sha256="equal"),
                    dict(starting_state=1, seed=2, tally_data_sha256=last),
                    dict(starting_state=3, seed=3, tally_data_sha256="third"),
                ]
                streams["independent_init", order] = [
                    dict(starting_state=4+i, seed=4+i, tally_data_sha256=f"alternate{i}")
                    for i in range(3)]
            return streams
        clusters, aliases = report.alias_clusters(arms("equal"))
        self.assertEqual(clusters, [[0, 1], [2]])
        self.assertEqual(len(aliases), 1)
        row = report.summary([3., 3., 0.], clusters)
        self.assertEqual((row["n"], row["independent_clusters"], row["mean"]), (3, 2, 2))
        self.assertAlmostEqual(row["se"], 4/3)
        with self.assertRaisesRegex(ValueError, "do not reproduce"):
            report.alias_clusters(arms("distinct"))

    def test_guard_for_native_source_layout(self):
        with self.assertRaisesRegex(ValueError, "Expected one"):
            probe.sole_replace("a\na", "a", "b")
        raw = probe.replay.EMIT.read_text()
        changed = probe.instrument_emitter(raw)
        end = "void FixEmitFace::perform_task_twopass()"
        self.assertEqual(raw.split(end)[-1], changed.split(end)[-1])
        self.assertEqual(changed.count("emitter_observe(v, proposals)"), 1)


if __name__ == "__main__":
    unittest.main()
