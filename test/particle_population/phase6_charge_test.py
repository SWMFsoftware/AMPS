#!/usr/bin/env python3
"""Arithmetic and input controls, independent of any measured plasma values."""
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import phase5_metrics as metrics
import phase6_charge as charge
from phase5_cases import case


def record(step, x, value, corner):
    """Two coarse neighbors can both deposit on master 1."""
    sample = dict(push=step, i=x, j=0, k=0)
    for index in range(8):
        for side in ('lo', 'hi'):
            sample[f'{side}{index}'] = str(value if index == corner else 0)
    return sample


class Prefix(unittest.TestCase):
    edits = {(0, 0, 0): tuple(range(8)), (1, 0, 0): tuple(range(1, 9))}

    def test_shared_master_order(self):
        rows = [record(1, 0, 1, 1), record(1, 1, -1, 0)]
        for sequence in (rows, list(reversed(rows))):
            lo, hi = charge.enclosed_prefix(sequence, self.edits, 1, 2)[1]
            self.assertEqual(lo, 0)
            self.assertLessEqual(hi, Decimal('2e-18'))

    def test_earlier_peak_survives_late_cancellation(self):
        rows = [record(1, 0, 4, 1), record(2, 1, -3, 0)]
        for start, expected in ((1, 4), (2, 3)):
            lo, hi = charge.enclosed_prefix(reversed(rows), self.edits, start, 2)[1]
            self.assertLess(lo, expected)
            self.assertGreater(hi, expected)

    def test_refuse_invalid_and_off_mask(self):
        row = record(1, 0, 1, 0)
        for bad in ([row, row], [dict(row, i=8)], [dict(row, push=0)],
                    [dict(row, hi0='nan')], [dict(row, hi0='-1')]):
            with self.assertRaises(ValueError):
                charge.enclosed_prefix(bad, self.edits, 1, 2)

    def test_collection_uses_physical_weight(self):
        # Proton hit increments have equal integer counts but distinct
        # weights. A count-based implementation would miss the factor two.
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/'stdout.log').write_text(
                "LUNAR_PILOT_SETUP marker_weight_unit=10\n"
                "WIND_SPHERE_STEP 0 0 0 0 0 0\n"
                "WIND_SPHERE_STEP 1 1 1 -1 1 0\n"
                "WIND_SPHERE_STEP 2 2 2 -2 3 1\n")
            rates = metrics.impacts(folder, dict(steps=2, sample_every=1, step_s=.1))
            self.assertIsNone(rates[0]['rates']['proton_collection_rate_s'])
            self.assertEqual(rates[1]['rates']['proton_collection_rate_s'], 100.)
            self.assertEqual(rates[2]['rates']['proton_collection_rate_s'], 200.)
            self.assertEqual(rates[2]['rates']['electron_collection_rate_s'], 100.)

    def test_ordinary_is_explicit_opt_out(self):
        for method in ('native', 'nodal'):
            off = case(method, 'ordinary', 'warm', 8054, 2, sphere=True)
            self.assertIn('particle_population = none', off)
            self.assertNotIn('population_experiment', off)
            active = case(method, 'downstream', 'warm', 8054, 2, sphere=True)
            self.assertIn('mode = sphere-continuous', active)
            self.assertIn('particle_geometry = trajectory', active)
            with self.assertRaises(ValueError):
                case(method, 'uniform-control', 'warm', 8054, 2, sphere=True)


if __name__ == '__main__':
    unittest.main()
