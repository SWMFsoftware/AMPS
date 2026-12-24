"""Offline contract checks using arithmetic fixtures only. No flight input."""

import math
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.stats import ttest_ind

import goce_common_force as run
import goce_common_force_report as read


class CommonForceTests(unittest.TestCase):
    def test_normal_support(self):
        # Dimensionless speeds. Compare each signed face flux with an
        # independent numerical integral, including a suppressed outlet.
        gas = run.reservoir([-4.2, .55, -.78], [1]*3, 1, 1, 1)
        for row in gas["faces"]:
            s = [-4.2, .55, -.78][row["axis"]]*row["inward_sign"]
            def density(b):
                return (b+s)*math.exp(-b*b)/math.sqrt(math.pi)
            total = quad(density, -s, math.inf)[0]
            retained = quad(density, max(-3, -s), 3)[0] if -s < 3 else 0
            self.assertAlmostEqual(total, row["full_rate_s"], places=11)
            self.assertAlmostEqual(total-retained, row["outside_sparta_support_s"], places=11)

    def test_signed_drag(self):
        actual = read.with_drag(np.eye(3), [-4., 3., 0.])
        np.testing.assert_array_equal(actual[:, :3], np.eye(3))
        np.testing.assert_allclose(actual[:, 3], [-.8, .6, 0])

    def test_window_exposure(self):
        self.assertEqual(sum(read.SLOTS[:-3])-1, run.BURN)
        self.assertEqual(read.SLOTS[-3:], (run.BLOCK,)*run.BLOCKS)

    def test_averaging_unit_and_welch(self):
        # Equal observations within a seed must not triple the sample size.
        i = np.arange(1., 9.)[:, None, None]
        offset = np.array([1., 0., -1.])[None, :, None]
        v = np.array([1., -2., .7, 5.])[None, None, :]
        cubes = {"amps": i*(1+offset)*v, "sparta": i**2*(1-offset)*v}
        groups, startup, contrast = read.comparison(cubes, [4., 4., 4., 1.96])
        a, b = (x.mean(axis=1) for x in cubes.values())
        np.testing.assert_allclose(groups["amps"]["se"], np.std(a, axis=0, ddof=1)/math.sqrt(8))
        np.testing.assert_allclose(startup["amps"]["mean"], 2*a.mean(axis=0))
        result = ttest_ind(a, b, equal_var=False)
        np.testing.assert_allclose(contrast["standardized"], result.statistic)
        for bound in ("low95", "high95"):
            endpoint = ttest_ind(a-contrast[bound], b, equal_var=False)
            np.testing.assert_allclose(endpoint.pvalue, .05)
        with tempfile.TemporaryDirectory() as tmp:
            read.plot(Path(tmp), 1, groups, contrast)
            for ext in ("eps", "png"):
                self.assertGreater((Path(tmp)/("force-comparison."+ext)).stat().st_size, 1000)

    def test_missing_or_unresolved_comparison(self):
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            read.comparison({"amps": np.zeros((7, 3, 4))}, [4., 4., 4., 1.96])
        with self.assertRaisesRegex(ValueError, "Undefined"):
            read.comparison({k: np.zeros((8, 3, 4)) for k in read.ENGINES}, [4., 4., 4., 1.96])

    def test_block_readback_and_rejections(self):
        # Deliberately small integer arithmetic checks the hit ledger across
        # initialization, burn and all scored rows, independent of the solver.
        lines = ["0 0 0 0 0 0", "1000 1 10 0 0 1", "2000 2 10 0 0 1", "2574 3 10 0 0 1",
                 "0 0 10 0 0 0 0 0 0"]
        blocks = np.zeros((4, 5))
        for i in range(1, 4):
            lines.append(f"{i*1000} 1 10 0 0 1 {i} 2 3")
            blocks[i] = [i*1000, i, 2, 3, i/1000]
        lines.extend(["SurfColl occurs = 2", "SurfColl occurs = 6"])
        for field in ("Collide attempts", "Collide occurs", "Particles stuck", "Surf reactions",
                      "Gas reactions", "Boundary collides"):
            lines.extend(2*[field+" = 0"])
        log = "\n".join(lines)
        self.assertEqual(read.sparta_blocks(blocks, log)[1], [1, 2, 3])
        for i, j in ((0, 3), (1, 0), (2, 1), (3, 4)):
            changed = blocks.copy()
            changed[i, j] += 1
            with self.assertRaises(ValueError):
                read.sparta_blocks(changed, log)
        with self.assertRaises(ValueError):
            read.sparta_blocks(blocks, log.replace("Particles stuck = 0", "Particles stuck = 1"))

    def test_incorrect_seed_and_rank_rejected(self):
        plan = dict(jobs={f"{k}-{i+1:02d}": dict(engine=k, ranks=1, cpu=15, seed=start+100*i)
                          for k, start in zip(read.ENGINES, [2016200100, 216210100]) for i in range(8)},
                    burn_moves=2574, window_moves=1000, windows=3, seeds_per_solver=8,
                    reference_area_m2=1, combined_se_limits=[4, 4, 4, 1.96],
                    state=dict(mass_kg=1, number_density_m3=2, dynamic_pressure_pa=1, velocity=[1, 0, 0]))
        read.validate_design(plan)
        for field in ("ranks", "seed"):
            plan["jobs"]["amps-01"][field] += 1
            with self.assertRaises(ValueError):
                read.validate_design(plan)
            plan["jobs"]["amps-01"][field] -= 1


if __name__ == "__main__":
    unittest.main()
