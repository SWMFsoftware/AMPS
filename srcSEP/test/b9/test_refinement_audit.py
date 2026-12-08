"""Regression checks for the development audit's cohort and time-cut rules."""
import tempfile
import unittest
from pathlib import Path

from analyze_feedback_refinements import summarize
from audit_refinement_histories import work_history


class RefinementAudit(unittest.TestCase):
    def test_refusal_preserves_denominator(self):
        rows = [dict(live=None, frozen=1.), dict(live=3., frozen=2.)]
        result = summarize(rows, 2., 1.)
        self.assertEqual(result['frozen']['n'], 2)
        self.assertIsNone(result['contrast'])
        self.assertIsNone(result['live'])
        self.assertEqual(result['refused'], 1)

    def test_covariance_is_preserved(self):
        rows = [dict(live=i+2., frozen=i, seconds=1.) for i in range(8)]
        result = summarize(rows, 4., 2.)
        self.assertEqual(result['contrast']['SE_J'], 0.)
        self.assertEqual(result['contrast']['error_J'], 0.)
        self.assertAlmostEqual(result['refusal_upper99_marginal'], 1.-.01**(1/8))

    def test_history_rejects_missing_interval_and_frozen_work_on_waves(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)/'intervals.csv'
            def write(rows):
                path.write_text('interval,particle_change_total_j,wave_change_magnetic_j\n'+rows)
            write('0,1,0\n1,-2,0\n2,3,0\n')
            self.assertEqual(work_history(path, 800, 'feedback-growth-frozen'),
                             {800: 1., 1600: -1., 2400: 2.})
            for bad in ('0,1,0\n2,3,0\n', '0,1,0\n1,-2,1\n2,3,0\n'):
                write(bad)
                with self.assertRaises(ValueError):
                    work_history(path, 800, 'feedback-growth-frozen')


if __name__ == '__main__':
    unittest.main()
