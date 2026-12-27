#!/usr/bin/env python3
"""Arithmetic and orchestration controls. No generated record is a science result."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase4_keys as keys
import phase4_pipeline as pipe
import phase4_launch as run
import phase4_status as status


class Baseline(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_deck(self):
        for arm in run.LANES:
            for seed in run.SEEDS:
                _, text = run.make_deck(arm, str(seed))
                self.assertIn(f'seed = {seed}\n', text)
                self.assertIn('body = '+('on' if arm.endswith('sphere') else 'off')+'\n', text)
                self.assertIn('particle_population = none\n', text)
                self.assertEqual('current = bounded-relative' in text, arm.startswith('native'))
                self.assertEqual('particle_geometry = trajectory' in text, arm.endswith('sphere'))
                self.assertEqual('method = composite-nodal' in text, arm.startswith('nodal'))
            _, recorded = run.make_deck(arm, '8101')
            _, repeat = run.make_deck(arm, 'duplicate')
            self.assertEqual(recorded.replace('population_observer_steps = 600\n',''), repeat)
        with self.assertRaises(ValueError):
            run.make_deck('native-wind', '8054')

    def test_input_overlap(self):
        self.assertEqual(keys.audit((8101, 8102), 4, 4)['collisions'], 0)
        duplicate = keys.audit((8101, 8101), 4, 4)
        self.assertEqual(duplicate['collisions']*2, duplicate['total'])

    def test_receipt_gaps(self):
        prefix = 'WIND_TUPLES launch 0 123 a b\n'
        steps = ''.join(f'WIND_TUPLES inlet {i} 10 a{i} b{i}\nWIND_NODAL_SOLVE {i} 0 40\n'
                        for i in range(1, 601))
        path = self.root/'stdout.log'
        path.write_text(prefix+steps)
        self.assertEqual(len(run.receipts(path, 'nodal')), 601)
        for bad in (steps, prefix+prefix+steps, prefix+steps.replace('inlet 31 ', 'inlet 32 '),
                    prefix+steps.replace('WIND_NODAL_SOLVE 400 ', 'OTHER 400 ')):
            path.write_text(bad)
            with self.assertRaises(ValueError):
                run.receipts(path, 'nodal')

    def test_cross_checks(self):
        # Tiny distinct fingerprints exercise equality logic, never thermal
        # or electromagnetic correctness. Both geometries share injections.
        with patch.object(pipe,'SEEDS',(8101,8102)), patch.object(pipe,'PUSHES',2):
            for i in pipe.LANES:
                lane = self.root/i
                for s in pipe.SEEDS:
                    (lane/str(s)).mkdir(parents=True)
                    pipe.save(lane/str(s)/'rng.json', [[s,i.split('-')[1]], [s,1], [s,2]])
            self.assertEqual(pipe.stream_crosscheck(self.root)['unique_receipts'], 8)
            path = self.root/'nodal-wind/8101/rng.json'
            pipe.save(path, [[8101,'wind'], [8101,1], [8102,2]])
            with self.assertRaises(pipe.GateStop):
                pipe.stream_crosscheck(self.root)

    def test_scratch_boundary(self):
        # An unrelated file, a symbolic link, a failed replay, the anchor
        # seed and any unsealed tape must survive the bounded scratch stage.
        result = dict(status='PASS', master_diagnostic='PASS', windows=1400, steps=600,
                      worst_ratio_witnesses=[dict(site_kind='leaf',trial='M1b-reset',
                                              ratio_lower_ratio='1e-15',ratio_P_step='3',ratio_D_step='5')])
        for label in ('8101','8201'):
            path = self.root/label
            output = path/'charge'
            output.mkdir(parents=True)
            bulk = path/'population_particles_v1-r2-s30.bin'
            preserved = [path/name for name in ('population_particles_v1-r2-s2.bin',
                         'population_ids_v1-r3-s5.bin','population_other_v1-r1.tsv','run.in')]
            for item in [bulk]+preserved:
                item.write_bytes(b'test')
            hashes = output/'input.sha256'
            hashes.write_text('')
            if label == '8101':
                pipe.compact(path, output, result)
                self.assertTrue(bulk.exists())
                continue
            with self.assertRaises(ValueError):
                pipe.compact(path, output, result)
            hashes.write_text(f'{run.digest(bulk)}  {bulk.name}\n')
            pipe.compact(path, output, {**result, 'status':'FAIL'})
            self.assertTrue(bulk.exists())
            link = path/'population_current_v1-r2.tsv'
            link.symlink_to(preserved[0])
            with self.assertRaises(ValueError):
                pipe.compact(path, output, result)
            link.rename(path/'retained-link')
            pipe.compact(path, output, result)
            self.assertFalse(bulk.exists())
            self.assertTrue(all(f.exists() for f in preserved))

    def test_partial_status(self):
        path = self.root/'runs/native-wind/8101'
        path.mkdir(parents=True)
        (path/'stdout.log').write_text('WIND_NATIVE_AMR_SOLVE 15 20 30\n')
        snap = status.snapshot(self.root)
        self.assertEqual(snap['arms'][0]['completed'], 0)
        self.assertEqual(snap['verdict'], 'pending')
        self.assertIn('15/600', status.markdown(snap))


if __name__ == '__main__':
    unittest.main(verbosity=2)
