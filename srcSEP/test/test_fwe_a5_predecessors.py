#!/usr/bin/env python3
"""Exercise membership, rank and byte-level corruption paths in the A5 comparator."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compare_fwe_predecessors import a5_layouts, compare_a5
from test_fwe_a4_predecessors import write_report


class A5Predecessors(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.indices = []
        for role, include_a5 in [('baseline', False), ('candidate', True)]:
            root = Path(tmp.name) / role
            index = {}
            for label, ids in a5_layouts(include_a5).items():
                report = root / label / 'results.json'
                ranks = int(label[-1]) if 'native-' in label else 0
                write_report(report, ids, ranks)
                index[label] = str(report.relative_to(root))
            self.indices.append(root / 'index.json')
            self.indices[-1].write_text(json.dumps(index))

    def compare(self):
        with redirect_stdout(io.StringIO()):
            compare_a5(*self.indices)

    def test_valid(self):
        self.compare()

    def test_altered_sources_and_rank_csv(self):
        for label, case, relative in [('shared-strict','FWE23','result.csv'),
                                      ('extended-sanitized','FWE22','result.csv'),
                                      ('extended-native-2','FWE22','rank-1/result.csv')]:
            target = self.indices[1].parent / label / case / relative
            original = target.read_bytes()
            target.write_bytes(original + b' ')
            with self.subTest(label=label), self.assertRaisesRegex(ValueError, case):
                self.compare()
            target.write_bytes(original)

    def test_altered_extended_metric(self):
        target = self.indices[1].parent / 'extended-native-2/results.json'
        target.write_text(target.read_text().replace('1.25', '1.250'))
        with self.assertRaisesRegex(ValueError, 'FWE22'):
            self.compare()

    def test_missing_duplicate_or_misplaced_case(self):
        for label in ['shared-sanitized','chronology-strict','native-2','extended-strict']:
            target = self.indices[1].parent / label / 'results.json'
            original = target.read_text()
            rows = json.loads(original)['results']
            for changed in [rows[:-1], rows + [rows[-1]], [dict(rows[-1], id='FWE99')]+rows[1:]]:
                target.write_text(json.dumps({'results':changed}))
                with self.subTest(label=label), self.assertRaises(ValueError):
                    self.compare()
            target.write_text(original)

    def test_missing_report(self):
        index = self.indices[0]
        paths = json.loads(index.read_text())
        del paths['extended-native-2']
        index.write_text(json.dumps(paths))
        with self.assertRaisesRegex(ValueError, 'layout set'):
            self.compare()


if __name__ == '__main__':
    unittest.main()
