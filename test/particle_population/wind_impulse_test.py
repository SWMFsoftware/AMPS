#!/usr/bin/env python3
"""Analytic bookkeeping checks for the one-sweep transmission diagnostic."""
import math
import unittest

from wind_impulse import peak, exposure


class Transmission(unittest.TestCase):
    def test_sampled_peak(self):
        # A later equal maximum cannot move the time of the first peak.
        self.assertEqual(peak([0., 1., 2., 3.], [0., 1.e-19, 2., 2.]),
                         dict(first_nonzero_s=1., peak_abs=2., peak_time_s=2.,
                              history=[0., 1.e-19, 2., 2.]))

    def test_unresolved(self):
        result = peak([0., 1.], [0., 0.])
        self.assertIsNone(result['first_nonzero_s'])
        self.assertIsNone(result['peak_time_s'])
        self.assertEqual(result['peak_abs'], 0.)

    def test_invalid_series(self):
        for times, values in [([], []), ([0., 1.], [2.]), ([1., 1.], [0., 2.]),
                              ([0.], [-1.]), ([math.nan], [1.]), ([0.], [math.inf])]:
            with self.subTest(times=times, values=values), self.assertRaises(ValueError):
                peak(times, values)

    def test_require_one_edit_with_a_subsequent_solve(self):
        record = dict(mode='impulse', scope='downstream-coarse', removed=10, solved=600,
                      edit_pushes=[2], prepared_edit_pushes=[2], live_edit_exposure='PASS')
        self.assertEqual(exposure(dict(status='PASS', active=record)), 2)
        for change in [dict(removed=0), dict(edit_pushes=[2,3]), dict(mode='continuous'),
                       dict(solved=2), dict(prepared_edit_pushes=[]), dict(live_edit_exposure='SKIPPED')]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                exposure(dict(status='PASS', active={**record, **change}))


if __name__ == '__main__':
    unittest.main()
