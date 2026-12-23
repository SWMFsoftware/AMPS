#!/usr/bin/env python3
"""Analytic clock controls and rejection tests, independent of flight data."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_impact_delay import INVENTORY_PREFIX, SAMPLE_PREFIX, check_clock, delay_distribution, lag_weights, read_events


class ImpactDelayTests(unittest.TestCase):
    def test_known_source_response(self):
        # In an ideal deterministic stream, each move injects the same
        # cohort. It contributes one impulse immediately and four later
        # returns with mixed signs. Compare a direct time-domain sum
        # with reconstruction from all observed lags, including edge lags.
        end, early, late = 16, (4, 8), (9, 12)
        history = np.zeros(end)
        observed = []
        for birth in range(1, end+1):
            for delay, impulse in ((0, 1), (3, 2), (7, -1), (12, 4), (15, 1)):
                if birth+delay <= end:
                    history[birth+delay-1] += impulse
                    observed.append((delay, impulse))
        expected = history[8:12].mean() - history[3:8].mean()
        delay, impulse = np.array(observed).T
        self.assertAlmostEqual(float(lag_weights(delay, end, early, late) @ impulse), expected)

    def test_limits(self):
        # Lags up to 1,574 moves are already represented at the beginning
        # of both windows. At 2,574 only the later window receives hits.
        lag = np.array([0, 1574, 1575, 2574, 3573, 3574, 5573])
        exposure = 5574-lag
        result = lag_weights(lag, 5574, (1575, 2574), (2575, 3574))
        np.testing.assert_allclose(result * exposure, [0, 0, .001, 1, .001, 0, 0])
        for invalid in (-1, 5574):
            with self.assertRaises(ValueError):
                lag_weights(np.array([invalid]), 5574, (1575, 2574), (2575, 3574))

    def test_delay_histogram(self):
        # Consecutive hits may share an injection instant. Include one
        # immediate first hit and a repeated hit in the final possible bin.
        events = np.array([(1, 1, 0), (3, 1, 1), (4, 2, 0), (6, 1, 1)],
                          dtype=[("move", "i8"), ("birth", "i8"), ("repeat", "i8")])
        rows = delay_distribution(events, 6, (2, 3), (4, 5))
        self.assertEqual([r["first_at_or_above"] for r in rows], [2, 1, 1, 0, 0, 0])
        self.assertEqual([r["repeat_at_or_above"] for r in rows], [2, 2, 2, 1, 1, 1])
        self.assertEqual([r["window_fraction_change"] for r in rows], [0, 0, .5, 1, .5, 0])
        self.assertEqual(rows[2]["per_hit_weight"], .125)
        self.assertEqual(rows[5]["exposed_birth_moves"], 1)

    def test_invalid_clock_and_extra_mover_call(self):
        # Include an empty rank and one event after the last output.
        header = "move,birth,repeat,species,dpx_N,dpy_N,dpz_N\n"
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            (directory / "delay-0.csv").write_text(header)
            path = directory / "delay-1.csv"
            path.write_text(header + "257,1,1,HE,1,2,3\n")
            entries, hashes = read_events(directory, 256, ["HE"], 2)
            self.assertEqual(len(hashes), 2)
            self.assertEqual(entries["move"][0]-entries["birth"][0], 256)
            for bad in ("2,3,0,HE", "2,0,1,HE", "258,1,1,HE", "2,1,2,HE",
                        "2,1,1,O", "1.5,1,0,HE", "2,1.2,0,HE", "2,1,0.7,HE"):
                path.write_text(header + bad + ",1,2,3\n")
                with self.assertRaises(ValueError):
                    read_events(directory, 256, ["HE"], 2)

    def test_signed_and_absolute_accounting(self):
        # The synthetic clock fixture tests only accounting identities.
        # One particle makes two hits with cancelling x components before
        # the second output. A second particle arrives during the extra
        # advance. It affects the particle budget but no force window.
        events = np.array([(1, 0, "O", [2., 1., 0.]), (2, 1, "O", [-2., 3., 0.]),
                           (3, 0, "O", [8., 0., 0.])],
                          dtype=[("move", "i8"), ("repeat", "i8"), ("name", "U1"), ("dp", "f8", (3,))])
        inventory = dict(initial=0, injected=2, remaining=1, first_reflections=2,
                         reflected_escapes=1, remaining_reflected=1, reflected_absorbed=0,
                         species=[dict(name="O", injected=2, absorbed=0, escaped=1, remaining=1)])
        history = []
        for number, hits, signed, absolute in [(0, 0, [0., 0., 0.], [0., 0., 0.]),
                                                (1, 2, [0., 4., 0.], [4., 4., 0.])]:
            species = dict(name="O", hits=hits, momentum_rate_sum_N=signed, abs_momentum_rate_sum_N=absolute)
            history.append(dict(total=dict(hits=hits), species=[species], output_number=number,
                                sample_length_iterations=number+1))
        with TemporaryDirectory() as folder:
            path = Path(folder) / "amps.log"
            path.write_text(f"{SAMPLE_PREFIX}0 0\n{SAMPLE_PREFIX}1 2\n{INVENTORY_PREFIX}{json.dumps(inventory)}\n")
            self.assertEqual(check_clock(events, history, path), 0)
            for field in ("momentum_rate_sum_N", "abs_momentum_rate_sum_N"):
                species[field][0] += .01
                with self.assertRaises(ValueError):
                    check_clock(events, history, path)
                species[field][0] -= .01
            events[1]["repeat"] = 0
            with self.assertRaises(ValueError):
                check_clock(events, history, path)
