#!/usr/bin/env python3
"""Programmatic negative controls for the Phase 5 decision code.

These are tiny software fixtures, never validation data or an AMPS outcome.
The actual campaign uses linked jobs and independent observed OFF pushes.
"""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import phase5_gate as g


def fixture(x=0, y=0, z=0, t=1, edits=1):
    # Exercise the reader at both signs of an asymmetric interval.
    return [t, x, y, z, edits] + [0., -2.e-19, 1.e-19]*8


class GateTests(unittest.TestCase):
    def read(self, data, arm='downstream', edits=1):
        with TemporaryDirectory() as folder:
            path = Path(folder)
            with (path/'population_wind_charge_v1_r0.tsv').open('w') as stream:
                w = csv.writer(stream, delimiter='\t')
                w.writerow(['push','i','j','k','removed']+[f'{n}{c}' for c in range(8) for n in ('d','lo','hi')])
                w.writerows(data)
            return g.corner_envelope(path, 1, [dict(active_cells=1,removed=edits)], arm)

    def test_reject_protected_and_off_mask(self):
        for x,y,z in ((2,0,0),(11,14,0),(15,0,0),(-1,2,3)):
            with self.assertRaises(ArithmeticError):
                self.read([fixture(x,y,z)])
        for x,y,z in ((3,2,2),(11,13,13),(12,0,0)):
            with self.assertRaises(ArithmeticError):
                self.read([fixture(x,y,z)], 'lateral')
        for x,y,z in ((0,8,7),(2,0,1),(11,14,13)):
            self.assertEqual(self.read([fixture(x,y,z)], 'lateral'), [2.e-19])

    def test_reject_bad_receipts(self):
        with self.assertRaises(ArithmeticError):
            self.read([])
        with self.assertRaises(ArithmeticError):
            self.read([fixture()], edits=2)
        with self.assertRaises(ValueError):
            self.read([fixture(),fixture()])
        with self.assertRaises(ValueError):
            self.read([fixture(t=2)])
        for v in (1.,float('inf'),float('nan')):
            item = fixture()
            item[5] = v
            with self.assertRaises(ValueError):
                self.read([item])

    def test_late_history_is_independent(self):
        # A long-history underestimate would allow the signed-channel
        # limit to be spent twice. A single push in the late interval
        # must still be checked independently of 400 earlier edits.
        with patch.object(g,'anchor',return_value=(2.,{'ion':2.,'signed':1.},7680)):
            history = [1.]*400+[.006]+[0.]*199
            full = g.certify(history, 1, '.', 'native', 8301, None)
            late = g.certify(history, 401, '.', 'native', 8301, None)
            self.assertEqual(full['status'], 'SKIPPED')
            self.assertEqual(late['status'], 'PASS')
            self.assertAlmostEqual(late['P_upper_C'], .096, places=11)
            history[400] = .007
            self.assertEqual(g.certify(history,401,'.','native',8301,None)['status'], 'SKIPPED')
            self.assertEqual(g.certify(history,401,None,'native',8301,None)['status'], 'SKIPPED')
            history[400] = 0.
            self.assertEqual(g.certify(history,401,None,'native',8301,None)['P_upper_C'], 0.)

    def test_frozen_window_and_denominator(self):
        # At(push) 76 OFF contains 100 times as many markers as on other
        # pushes, making an average of fractions visibly wrong. Force
        # later pushes and the startup interval to disagree with the gate.
        def layers(path):
            for t in range(1,601):
                if path.name == 'population_wind_v1.tsv':
                    yield dict(ion_after=100, electron_after=100)
                    continue
                for i in range(2):
                    off = 100 if t==76 else 1
                    yield dict(push=t,region='downstream',i=i,cells=256,
                               after=off if str(path).startswith('off') or 77<=t<=150 else 0)
        with patch.object(g,'rows',side_effect=layers):
            result = g.inventories(Path('off'),Path('on'),'downstream',
                                   [dict(triggered_cells=2,idle_cells=1,ion_after=95,electron_after=100)]*600)
        self.assertAlmostEqual(result['reduction'],100/174)
        self.assertAlmostEqual(result['whole_box_marker_reduction'],.025)
        self.assertEqual(result['idle_fraction'],.5)

    def test_cold_noop(self):
        off = ({}, {'plasma.csv':'a'}, [], ['solve'])
        self.assertEqual(g.unchanged(off,off),1)
        with self.assertRaises(ArithmeticError):
            g.unchanged(off,({}, {'plasma.csv':'a'}, [], ['different solve']))
        with self.assertRaises(ArithmeticError):
            g.unchanged(off,({}, {'plasma.csv':'b'}, [], ['solve']))


if __name__ == '__main__':
    unittest.main()
