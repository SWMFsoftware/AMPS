#!/usr/bin/env python3
"""Analytical and input-fault checks for the Phase 6 numerical analysis."""
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

from phase4_metrics import CELL_HEADER, sha256
from phase6_sensitivity import analyze, report_error
from phase6_sensitivity_io import Grid, TRANSACTION_FILE, independent_control, read_edits, snapshot
from phase6_sensitivity_stats import compare, magnetic_plant, summarize


class SpatialStatistics(unittest.TestCase):
    def setUp(self):
        self.weights = np.array([.25, .75])
        self.background = np.array([[0., 1.5e-9, 0.], [0., 1.5e-9, 0.]])

    def test_uniform_shift_and_balanced_spatial_change_have_different_metrics(self):
        uniform = self.background + np.array([0., 2.e-10, 0.])
        result = compare(self.background, uniform, self.weights, 1e9)
        self.assertAlmostEqual(result['difference']['signed_mean_y'], .2)
        self.assertEqual(result['difference']['centered_vector_rms'], 0.)
        self.assertIsNone(result['spatial_shape_distance'])
        balanced = self.background + np.array([[0., 3.e-10, 0.], [0., -1.e-10, 0.]])
        result = compare(self.background, balanced, self.weights, 1e9)
        self.assertAlmostEqual(result['difference']['signed_mean_y'], 0.)
        self.assertAlmostEqual(result['difference']['centered_vector_rms'], np.sqrt(.03))
        self.assertAlmostEqual(result['difference']['vector_peak'], .3)
        self.assertIsNone(result['spatial_shape_distance'])

    def test_shape_reversal_and_positive_rescaling(self):
        left = np.array([[0., 1.e-9, 0.], [0., 3.e-9, 0.]])
        uniform = left * 2. + np.array([0., 2.e-9, 0.])
        self.assertLess(compare(left, uniform, self.weights, 1e9)['spatial_shape_distance'], 1e-30)
        self.assertAlmostEqual(compare(left, -left, self.weights, 1e9)['spatial_shape_distance'], 2.)

    def test_ulp_control_cannot_establish_repeatability(self):
        left = self.background
        tiny = left.copy()
        tiny[0, 1] = np.nextafter(tiny[0, 1], np.inf)
        point = dict(step=3, **compare(left, tiny, self.weights, 1e9))
        self.assertLess(point['difference']['vector_peak'], point['storage_resolution']['vector_peak'])
        calibration = summarize([point], .1, None, 2)['vector_peak']
        self.assertEqual(calibration['status'], 'SKIPPED')
        self.assertIsNone(calibration['over_floor_samples'])

    def test_floor_selection_uses_duplicate_and_edit_clock(self):
        point = dict(step=1, **compare(self.background, -self.background, self.weights, 1e9))
        post = dict(point, step=3)
        control = {key: 0. for key in point['difference']}
        control['vector_peak'] = 3.
        result = summarize([point, post], .1, control, 2)['vector_peak']
        self.assertEqual(result['over_floor_samples'], 0)
        self.assertEqual(result['duplicate_off_abs_max'], 3.)
        control['vector_peak'] = 1.
        result = summarize([point, post], .1, control, 2)['vector_peak']
        self.assertEqual(result['over_floor_samples'], 1)
        self.assertEqual(result['first_over_floor_time_s'], .3)
        self.assertEqual(result['first_crossing_floor'], 1.)
        result = summarize([point, post], .1, control, 3)['signed_mean_y']
        self.assertLess(result['signed_difference_at_peak'], 0.)

    def test_plant_control_uses_fixed_amplitudes_and_a_known_balanced_shape(self):
        control = dict(signed_mean_y=1e-5, centered_rms_y=1e-4)
        result = magnetic_plant(self.background, self.weights, control)
        self.assertEqual(result['status'], 'PASS')
        balanced = result['patterns']['balanced']['trials']
        self.assertEqual([item['multiple'] for item in balanced], [.25, 1., 4., 16.])
        self.assertFalse(balanced[0]['over_floor'])
        self.assertTrue(balanced[-1]['over_floor'])
        self.assertAlmostEqual(balanced[-1]['recovered_signed_mean_nT'], 0.)
        self.assertAlmostEqual(balanced[-1]['recovered_centered_rms_nT'], 16e-4)
        self.assertEqual(magnetic_plant(self.background[:1], self.weights[:1], None)['status'], 'SKIPPED')


class InputChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)

    def test_edit_receipt_clock_and_disabled_tail(self):
        path = self.directory / TRANSACTION_FILE
        header = 'push\tenabled\tremoved\n'
        path.write_text(header + '1\t1\t2\n2\t0\t0\n')
        self.assertEqual(read_edits(self.directory, {path.name: sha256(path)}, 'impulse', 2),
                         [{'push': 1, 'ions_removed': 2}])
        path.write_text(header + '1\t1\t2\n2\t0\t3\n')
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            read_edits(self.directory, {path.name: 'f' * 64}, 'impulse', 2)
        with self.assertRaisesRegex(ValueError, 'removal with population disabled'):
            read_edits(self.directory, {path.name: sha256(path)}, 'impulse', 2)
        path.write_text(header + '1\t1\t0\n3\t1\t0\n')
        with self.assertRaisesRegex(ValueError, 'invalid transaction clock'):
            read_edits(self.directory, {path.name: sha256(path)}, 'impulse', 2)
        path.write_text(header + '1\t1\t0\n')
        with self.assertRaisesRegex(ValueError, 'incomplete transaction clock'):
            read_edits(self.directory, {path.name: sha256(path)}, 'impulse', 2)

    def test_reused_launch_receipt_cannot_be_a_duplicate(self):
        runs = []
        for name, timestamp in (('a', 1.), ('b', 2.), ('control', 1.)):
            path = self.directory / name
            path.mkdir()
            manifest = path / 'run_manifest.json'
            manifest.write_text(name)
            runs.append(SimpleNamespace(path=path, mode='ordinary', manifest=dict(start_unix_s=timestamp),
                                        hashes={'run_manifest.json': sha256(manifest)}))
        with self.assertRaisesRegex(ValueError, 'duplicate needs a separate launch receipt'):
            independent_control(runs[2], runs[0], runs[1])
        runs[2].manifest['start_unix_s'] = 3.
        independent_control(runs[2], runs[0], runs[1])
        runs[2].mode = 'impulse'
        with self.assertRaisesRegex(ValueError, 'duplicate must be OFF'):
            independent_control(runs[2], runs[0], runs[1])
        result = report_error(analyze, runs[0].path, runs[0].path)
        self.assertEqual(result['status'], 'ERROR')

    def test_rank_snapshot_refuses_duplicate_leaf_nonfinite_field_and_incomplete_rows(self):
        indexes = np.full((2, 2, 2, 3), -1, dtype=int)
        indexes[0, 0, 0, 1], indexes[1, 0, 0, 1] = 0, 1
        config = dict(box_width_m=2., fine_width_m=1., geometry='sphere', ranks=1)
        grid = Grid(config, indexes, np.ones(2), {})
        run = SimpleNamespace(config=config, path=self.directory)
        path = self.directory / 'plasma-1-r0.csv'
        header = ','.join(CELL_HEADER) + '\n'
        left = ['-0.5', '-0.5', '-0.5', '1'] + ['0'] * (len(CELL_HEADER) - 4)
        right = ['0.5', *left[1:]]

        def write(rows):
            path.write_text(header + ''.join(','.join(values) + '\n' for values in rows))

        write([right, left])
        values, owner = snapshot(run, grid, 1)
        self.assertEqual(values.shape, (2, 3, 3))
        self.assertEqual(list(owner), [0, 0])
        write([left, left])
        with self.assertRaisesRegex(ValueError, 'multiply owned leaf'):
            snapshot(run, grid, 1)
        write([left])
        with self.assertRaisesRegex(ValueError, 'missing owned leaf'):
            snapshot(run, grid, 1)
        write([left, right[:-1]])
        with self.assertRaisesRegex(ValueError, 'incorrect plasma row width'):
            snapshot(run, grid, 1)
        right[4] = 'nan'
        write([left, right])
        with self.assertRaisesRegex(ValueError, 'nonfinite plasma field'):
            snapshot(run, grid, 1)
        right[4], right[11] = '0', 'nan'
        write([left, right])
        with self.assertRaisesRegex(ValueError, 'inconsistent signed store'):
            snapshot(run, grid, 1)


if __name__ == '__main__':
    unittest.main()
