"""Independent chronological and jump checks for separate piston compressions."""

from dataclasses import replace
import csv
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from piston_compression_tracks import (
    Zone, analyse_case, analyse_cut, classify, compare_states, match_cuts, track_speed,
    verified_zones,
)
from shock_state_readback import STENCILS, State


class PistonCompressionTracks(unittest.TestCase):
    def test_resolves_disjoint_regions_and_crowded_stencil(self):
        # Two Q/P excursions with a narrow quiet gap. Only cells outside
        # any viscosity region can supply the common-radius limits.
        pressure = 3.0e-6
        profile = []
        for i in range(30):
            left = 1.0e10 + 1.0e7*i
            profile.append({
                "cell": i, "left_m": left, "right_m": left+1.0e7,
                "center_m": left+5.0e6, "rho_kg_m3": 1.0e-17,
                "u_m_s": 6.0e5, "pressure_pa": pressure, "radial_b_t": 1.0e-7,
                "artificial_pressure_pa": pressure*.06 if i in (8, 9, 15, 16) else 0.,
                "total_pressure_pa": pressure,
            })
        zones = [
            Zone(0, 8, 9, 1.009e10, .06, 1.008e10, 1.010e10),
            Zone(1, 15, 16, 1.016e10, .06, 1.015e10, 1.017e10),
        ]
        exports = [dict(zone=z.index, first_cell=z.first_cell, last_cell=z.last_cell,
                        radius_m=z.radius_m, q_over_p_max=z.q_over_p_max) for z in zones]
        verified = verified_zones(profile, exports)
        self.assertEqual(verified, zones)
        for i, zone in enumerate(verified):
            limit = analyse_cut(profile, verified, i)
            self.assertIn("states", limit["near"])
            self.assertIn("reason", limit["separated"])
        # Dropping one zone or shifting its weighted radius is detectable
        # independently of the solver's selected outermost centroid.
        with self.assertRaises(ValueError):
            verified_zones(profile, exports[1:])
        with self.assertRaises(ValueError):
            verified_zones(profile, [dict(exports[0], radius_m=zones[0].right_m), exports[1]])

    def test_refuses_split_merge_and_missing_cut(self):
        # Two-sided SI interval association may follow unique disjoint
        # centroids but must stop when a split or merger loses identity.
        def zone(i, r):
            return Zone(i, 0, 0, r, .03, r-1.0e6, r+1.0e6)
        left = [zone(0, 1.1e10), zone(1, 1.3e10)]
        right = [zone(0, 1.11e10), zone(1, 1.31e10)]
        self.assertEqual(match_cuts(left, right, 100., 120.)[0], {0: 0, 1: 1})
        split = [zone(0, 1.11e10), zone(1, 1.12e10), zone(2, 1.31e10)]
        self.assertEqual(match_cuts(left, split, 100., 120.)[0], {2: 1})
        self.assertEqual(match_cuts(split, left, 100., 120.)[0], {1: 2})
        self.assertEqual(match_cuts(left, right, 150., 120.)[0], {})
        # A second predecessor compatible only under the wider speed
        # bound is enough to invalidate the narrow-bound assignment.
        distant = [zone(0, 1.1e10), zone(1, 1.16e10)]
        self.assertEqual(match_cuts(distant, right[:1], 100., 120.)[0], {})

    def test_independent_nonuniform_speed_and_known_mhd_jump(self):
        # Quadratic trajectory, differentiated analytically at the three
        # nonuniform cuts. Independent planar gas jump with B normal and
        # Mach 3 gives rho2/rho1=3, p2/p1=11 for gamma=5/3.
        samples = [(t, 1.0e10+2.4e6*t+8.5*t*t) for t in (0., 53., 91.)]
        for i, (t, r) in enumerate(samples):
            speed, secants = track_speed(samples, i)
            self.assertAlmostEqual(speed, 2.4e6+17.*t)
            self.assertTrue(all(s > 0. for s in secants))
        with self.assertRaises(ValueError):
            track_speed(samples[:2], 0)
        before = State(1.e-17, 2.16e-6, 6.e5, 1.e-7)
        after = State(3.e-17, 2.376e-5, 1.8e6, 1.e-7)
        for inner, outer, speed, side in (
                (after, before, 2.4e6, "outer"),
                (replace(before, velocity=4.2e6), replace(after, velocity=3.0e6),
                 2.4e6, "inner")):
            # The second case has an outward lab-frame speed and an inward
            # propagation sense in the bulk plasma. Inside is its upstream.
            result = compare_states(inner, outer, speed, 5/3)
            self.assertEqual(result["upstream_side"], side)
            self.assertAlmostEqual(result["upstream_sonic_mach"], 3.)
            self.assertAlmostEqual(result["log_entropy_ratio"], math.log(11/3**(5/3)))
            for name in ("mass_flux_relative_jump", "normal_momentum_flux_relative_jump",
                         "energy_flux_relative_jump", "normal_field_relative_jump"):
                self.assertAlmostEqual(result[name], 0., delta=1.e-12)
            self.assertEqual(classify({s: [result]*3 for s in STENCILS}),
                             "consistent_radial_fast_shock")
        altered = compare_states(replace(after, pressure=1.2*after.pressure), before, 2.4e6, 5/3)
        self.assertEqual(classify({s: [altered]*3 for s in STENCILS}), "jump_residual")
        crossing = compare_states(after, before, 1.0e6, 5/3)
        self.assertEqual(crossing["reason"], "flow_not_throughgoing")

    def test_timeline_join_does_not_replace_a_missing_cut(self):
        # One cell suffices to check ingestion. A valid zero-zone reset
        # cut must be represented explicitly even when there is a carried
        # cut at exactly the same epoch.
        with TemporaryDirectory() as folder:
            case = Path(folder)
            (case/"inputs.txt").write_text("1 120\n0 0 1.6666666666666667\n")
            (case/"timeline.csv").write_text(
                "arm,epoch_s,zone_count\ncarried,120,0\nreset,120,0\n")
            (case/"zones.csv").write_text(
                "arm,epoch_s,zone,first_cell,last_cell,radius_m,q_over_p_max\n")
            with (case/"cells.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("arm", "epoch_s", "cell", "left_m", "right_m", "center_m",
                                 "rho_kg_m3", "u_m_s", "pressure_pa", "radial_b_t",
                                 "artificial_pressure_pa", "total_pressure_pa"))
                for arm in ("carried", "reset"):
                    writer.writerow((arm, 120, 0, 1.e10, 1.01e10, 1.005e10,
                                     1.e-17, 6.e5, 3.e-6, 1.e-7, 0., 3.e-6))
            self.assertEqual(analyse_case(case)["cut_count"], 2)
            path = case/"cells.csv"
            path.write_text("\n".join(path.read_text().splitlines()[:2])+"\n")
            with self.assertRaisesRegex(ValueError, "diagnostic cell cut"):
                analyse_case(case)


if __name__ == "__main__":
    unittest.main()
