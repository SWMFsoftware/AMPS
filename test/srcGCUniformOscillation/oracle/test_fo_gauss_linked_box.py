"""Fault controls for the linked pilot record reader and exposure scorer."""
from copy import deepcopy
import math
import unittest

import numpy as np

from fo_gauss_linear_audit import moment_rows
from fo_gauss_linked_box import (REGIONS, check_event, group_regions, regional_decision,
                                 trajectories, trial_decision)


MOMENT = ('FO_GAUSS_PILOT_MOMENTS step={} Rhalf=0 Rgamma=0 '
          's0_W=24 ux=1 uy=2 uz=3 variance=4 s1_W=24 ux=5 uy=6 uz=7 variance=8')


def sample():
    # A scalar-norm reader fixture. Allocate an extensive region norm squared
    # proportional to its number of cells. Absolute budgets are illustrative.
    regions = []
    budgets = dict.fromkeys(REGIONS, 1.)
    for name, (lo, hi) in REGIONS.items():
        n = (hi-lo)*256
        regions.append(dict(phase='linear', region=name, decision='0', request=str(math.sqrt(n)),
                            unsupported='0', request_error='0', unsupported_error='0',
                            excluded='0', signed='0', active=str(n), total=str(n)))
    data = {'FO_GAUSS_PILOT_REQUEST': [dict(event='1', norm='64', error='0', committed='1')],
            'FO_GAUSS_EVENT': [dict(step='1', status='applied', scale='1')],
            'FO_GAUSS_BOX': [dict(status='proposed', iterations='1', iteration_cap='600', interior='.98',
                                  cap=str(1/64), peak_fraction=str(1/64), peak_budget_ratio='0')],
            'FO_GAUSS_BUDGET': regions+[dict(r, phase='endpoint') for r in regions],
            'FO_GAUSS_TRIAL': [dict(s='1', predicted='[1,1]', actual='[.5,.5]', full='[1,1]', ratio='.5', decision='0')]}
    return data, budgets


class TestLinkedBox(unittest.TestCase):
    def test_repeated_columns_keep_species_order(self):
        row, = moment_rows([MOMENT.format(0)])
        self.assertEqual([row[f's{s}_{key}'] for s in (0, 1) for key in ('ux', 'uy', 'uz', 'variance')],
                         list(range(1, 9)))
        with self.assertRaisesRegex(ValueError, 'species moment columns'):
            list(moment_rows([MOMENT.format(0).replace('uz=3 ', '')]))

    def test_incomplete_or_nonfinite_trace(self):
        trace = [MOMENT.format(i) for i in range(129)]
        self.assertEqual(len(trajectories(trace)), 129)
        with self.assertRaisesRegex(ValueError, 'physical steps'):
            trajectories(trace[:57]+trace[58:])
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            trajectories([trace[0].replace('ux=1', 'ux=nan'), *trace[1:]])

    def test_absolute_and_relative_ball_with_errors(self):
        r = dict(request='1', unsupported='.02', request_error='0', unsupported_error='0')
        self.assertEqual(regional_decision(r, .02), 0)
        self.assertEqual(regional_decision(r, .01), 2)
        self.assertEqual(regional_decision(dict(r, unsupported='.06'), 1.), 2)
        self.assertEqual(regional_decision(dict(r, unsupported='.05', request_error='1e-9'), 1.), 3)
        self.assertEqual(regional_decision(dict(r, request='0', unsupported='0'), 1.), 1)

    def test_complete_event_and_cap(self):
        data, budgets = sample()
        self.assertEqual(check_event(1, data, 'box', budgets)['status'], 'applied')
        bad = deepcopy(data)
        bad['FO_GAUSS_BOX'][0]['peak_fraction'] = str(np.nextafter(1/64, np.inf))
        with self.assertRaisesRegex(ValueError, 'box direction'):
            check_event(1, bad, 'box', budgets)

    def test_false_commit_and_missing_gap(self):
        data, budgets = sample()
        bad = deepcopy(data)
        bad['FO_GAUSS_EVENT'][0]['status'] = 'pilot-refusal'
        with self.assertRaisesRegex(ValueError, 'unjustified event'):
            check_event(1, bad, 'box', budgets)
        rows = data['FO_GAUSS_BUDGET'][:6]
        with self.assertRaisesRegex(ValueError, 'regional material'):
            group_regions(rows[:3]+rows[4:], budgets, 'linear')
        rows[3]['unsupported'] = '5'
        with self.assertRaisesRegex(ValueError, 'material decision'):
            group_regions(rows, budgets, 'linear')

    def test_trial_false_admission(self):
        data, _ = sample()
        trial, = data['FO_GAUSS_TRIAL']
        for mutated, material in [(dict(trial, actual='[-.5,.5]'), True),
                                  (dict(trial, full='[-2,-1]'), True), (trial, False)]:
            with self.assertRaisesRegex(ValueError, 'trial decision'):
                trial_decision(mutated, material)

    def test_full_request_in_empty_active_set(self):
        data, budgets = sample()
        for tag in ('FO_GAUSS_BOX', 'FO_GAUSS_BUDGET', 'FO_GAUSS_TRIAL'):
            data[tag] = []
        data['FO_GAUSS_PILOT_REQUEST'][0]['committed'] = '0'
        data['FO_GAUSS_EVENT'][0].update(status='no-active-request', scale='0')
        result = check_event(1, data, 'box', budgets)
        self.assertTrue(result['resolved'])
        self.assertEqual(result['status'], 'no-active-request')


if __name__ == '__main__':
    unittest.main(verbosity=2)
