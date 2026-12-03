"""Manufactured checks for the SW-1 translated-rest scorer, without MPI."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from sw1_closure import (across_time_steps, check_diagonal, compact_filter_factor, freeze, model_factors, parse_observer, report,
                         push_current_error, signed_fields, time_record, translated_step)


def decoded(rows):
    return np.asarray(rows)[..., 0]+1j*np.asarray(rows)[..., 1]


class TranslatedClosureTest(unittest.TestCase):
    dt = 2.5
    theta = .5
    c = 1.
    h = .5
    u = np.asarray([.05, 0., 0.])
    k = np.asarray([np.pi, 0., 0.])
    b = np.asarray([0., .7-.2j, .1+.3j])
    e = np.asarray([.008j, .006, -.004j])

    def pair(self, dt, origin=0.):
        t = time_record(1, dt, self.theta)+origin
        d = model_factors(self.k, self.h, self.u)[0]
        e_m = np.exp(-1j*(self.k @ self.u)*t[1])*self.e-np.cross(self.u, self.b)
        r0 = self.b
        m0 = np.exp(-1j*(self.k @ self.u)*origin)*r0
        moving = {"B_OLD": m0, "B_NEW": m0-1j*dt*np.cross(d, e_m), "E_SOLVED": e_m, "E_OLD": e_m}
        rest = {"B_OLD": r0, "B_NEW": r0-1j*dt*np.cross(d, self.e), "E_SOLVED": self.e, "E_OLD": self.e}
        result = translated_step(moving, rest, t, self.theta, self.c, self.k, self.h, self.u, 1e-14)
        return result, moving, rest

    def test_modal_current_detects_a_push_with_raw_midpoint_e(self):
        # An affine ion response at m=8 changes by M(E-F E) if the push
        # reads the raw E. A separate GC magnetization current belongs
        # on the solver side of the velocity-current comparison.
        f = compact_filter_factor(self.k, self.h)
        self.assertAlmostEqual(f, .75)
        mass = np.array([[2., -1., 0.], [.5, 1., .25], [0., 0., 1.]])
        ion_hat = np.asarray([1e-5, 2e-5j, 0.])
        electron = np.asarray([-1e-5, -1e-5j, 2e-6])
        magnetization = np.asarray([0., 3e-6j, 1e-6])
        good_ion = ion_hat + mass @ (f*self.e)
        raw_current = electron + good_ion + magnetization
        fields = {"PUSH_electron": electron, "PUSH_ion": good_ion, "J_M": magnetization,
                  "J_THETA_RAW": raw_current, "J_THETA_VISIBLE": f*raw_current}
        self.assertLess(push_current_error(fields, .01), 1.)
        fields["PUSH_ion"] = ion_hat + mass @ self.e
        self.assertGreater(push_current_error(fields, .01), 1.)

    def test_exact_ledger_from_complex_fields_includes_endpoint_shift(self):
        result, _, _ = self.pair(self.dt, origin=1.23)
        faraday = result["faraday"]
        self.assertLess(faraday["defect_norm"], 3e-16)
        self.assertGreater(np.linalg.norm(decoded(faraday["rest_shift"])), .1)
        np.testing.assert_allclose(decoded(faraday["induction"]),
            decoded(faraday["motional_induction"])+decoded(faraday["remainder_induction"]), atol=1e-15)
        self.assertLess(result["raw_gain_bias_defect"], 3e-16)
        self.assertGreater(abs(decoded(result["expected_raw_gain_bias"])), .01)

    def test_pure_curl_is_independent_of_scalar_model(self):
        k = 2*np.pi*np.asarray([15, 1, 1])/[16, 16, 8]
        d, t1, a, s = model_factors(k, self.h, self.u)
        self.assertAlmostEqual(-(d @ self.u)*self.dt, -.486, places=3)
        self.assertAlmostEqual(t1*a, .0636, places=3)
        self.assertAlmostEqual(t1*s, .4426, places=3)
        # At staggered Nyquist in two axes all components of D vanish.
        d, *_ = model_factors(np.asarray([np.pi/self.h, np.pi/self.h, 0.]), self.h, self.u)
        self.assertLess(np.linalg.norm(d), 1e-15)

    def test_compact_filter_prediction_against_direct_periodic_stencil(self):
        n = np.array([16, 10, 8])
        mode = np.array([5, 2, 3])
        k = 2*np.pi*mode/(n*self.h)
        positions = self.h*np.moveaxis(np.indices(n), 0, -1)
        raw = np.exp(1j*(positions @ k))
        def smooth(lattice):
            for axis in range(3):
                lattice = (np.roll(lattice, 1, axis) + 2*lattice + np.roll(lattice, -1, axis))/4
            return lattice
        once = smooth(raw)
        expected = 2*once-smooth(once)
        np.testing.assert_allclose(compact_filter_factor(k, self.h)*raw, expected, atol=2e-15)
        self.assertEqual(compact_filter_factor(np.zeros(3), self.h), 1)

    def test_near_zero_motional_direction_does_not_produce_gain_or_phase(self):
        moving = {name: np.zeros(3, dtype=complex) for name in ("B_OLD", "B_NEW", "E_SOLVED", "E_OLD")}
        result = translated_step(moving, moving, time_record(1, self.dt, self.theta), self.theta,
                                 self.c, self.k, self.h, self.u, 1e-14)
        self.assertIsNone(result["gain"])
        self.assertIsNone(result["moving_magnetic_advance"]["phase_rad"])

    def test_signed_projection_and_zero_background(self):
        odd = np.asarray([.1+.2j, .2-.4j, -.2+.8j])
        even = np.asarray([.01, .02, .03])
        p, m, z = ({"B_NEW": self.b+even+odd}, {"B_NEW": self.b+even-odd}, {"B_NEW": self.b})
        observed_odd, observed_even = signed_fields(p, m, z)
        np.testing.assert_allclose(observed_odd["B_NEW"], odd)
        np.testing.assert_allclose(observed_even["B_NEW"], even)
        with self.assertRaisesRegex(ValueError, "different channels"):
            signed_fields(p, m, {})

    def test_shared_endpoint_and_independent_midpoint_for_ideal_translation(self):
        template = {"mode": (8, 0, 0), "ranks": 1, "polarization": 1, "variant": "primary"}
        phases = lambda t: np.exp(-1j*(self.k @ self.u)*t)
        groups, traces = [], []
        for scale in (1, 2):
            group, trace = {**template, "measurements": []}, {"moving": [], "rest": []}
            for step in range(1, scale+1):
                ts = time_record(step, self.dt/scale, self.theta)
                r = {"B_OLD": self.b, "B_NEW": self.b, "E_OLD": np.zeros(3), "E_SOLVED": np.zeros(3)}
                moving = {"B_OLD": phases(ts[0])*self.b, "B_NEW": phases(ts[2])*self.b,
                          "E_OLD": -phases(ts[0])*np.cross(self.u, self.b),
                          "E_SOLVED": -phases(ts[1])*np.cross(self.u, self.b)}
                group["measurements"].append(translated_step(moving, r, ts, self.theta, self.c, self.k,
                                                             self.h, self.u, 1e-14))
                trace["moving"].append(moving)
                trace["rest"].append(r)
            groups.append(group)
            traces.append(trace)
        comparison = across_time_steps(groups[0], traces[0], groups[1], traces[1], self.dt, self.u, self.k,
                                       self.c, self.theta, 1e-14)
        expected = 1/np.cos((self.k @ self.u)*self.dt/2)
        self.assertAlmostEqual(comparison["full_step_reference_gain_using_translated_rest_normalizer"][0], expected)
        self.assertLess(comparison["translated_endpoint_defect_difference_norm"], 1e-16)
        self.assertEqual(comparison["half_solve_times"], [.625, 1.875])
        groups[1]["measurements"][1]["time"]["new"] += .1
        with self.assertRaisesRegex(ValueError, "common magnetic endpoint"):
            across_time_steps(groups[0], traces[0], groups[1], traces[1], self.dt, self.u, self.k,
                              self.c, self.theta, 1e-14)

    def test_observer_rejects_duplicate_records_and_nonfinite_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"log"
            path.write_text("APP_CLOSURE_TIME 1 0 1.25 2.5\nAPP_CLOSURE_TIME 1 0 1.25 2.5\n")
            with self.assertRaisesRegex(ValueError, "duplicate"):
                parse_observer(path)
            path.write_text("APP_CLOSURE_FIELD 1 0 E_SOLVED 0 0 0 0 nan 0\n")
            with self.assertRaisesRegex(ValueError, "finite complex components"):
                parse_observer(path)

    def test_combined_diagonal_requires_all_seam_pairs_and_a_step_one_witness(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"log"
            path.write_text("APP_FILTER_DIAGONAL 1 2e-15 0.002 2197\n")
            rows = parse_observer(path)["DIAGONAL"]
            self.assertEqual(check_diagonal(rows, True)["tap_pairs"], 2197)
            with self.assertRaisesRegex(ValueError, "unexpected compact filter"):
                check_diagonal(rows, False)
            with self.assertRaisesRegex(ValueError, "step 1"):
                check_diagonal({}, True)
            rows[1,][-1] -= 1
            with self.assertRaisesRegex(ValueError, "invalid combined filter diagonal"):
                check_diagonal(rows, True)

    def test_full_sweep_counts_and_explicit_prerun_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"frozen"
            predictions = freeze(path, "full", 101, 1e-3)
            packet = json.loads(predictions.read_text())
            self.assertEqual(len(packet["cases"]), 106)
            self.assertEqual(len(packet["phase_and_transport_predictions"]), 10)
            self.assertEqual(len(packet["groups"]), 25)
            self.assertEqual(report(path)["run_counts"], {"PASS": 0, "FAIL": 0, "ERROR": 0, "SKIPPED": 106})


if __name__ == "__main__":
    unittest.main()
