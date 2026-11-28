"""Regression checks for the public Python entry point and paired result verification."""
import csv
from pathlib import Path
import tempfile
import unittest

import numpy as np

from software.h13 import fill_gap
from verify_results import ROOT, summarize, summarize_continuity


class ChartTests(unittest.TestCase):
    def setUp(self):
        self.mesh = np.zeros((63, 9, 3), dtype='<f4')
        self.mesh[:, :, 0] = np.arange(56, 73, 2)
        self.mesh[:, :, 1] = (16 + 3 * np.arange(63))[:, None]
        self.mesh[:, :, 2] = 52
        self.mesh[21:41] = np.nan

    def test_correctors_work_through_normal_import(self):
        x = np.arange(128)
        sheet = np.rint(225 * np.exp(-0.5 * ((x - 52) / 1.1) ** 2))
        ct = np.broadcast_to(sheet, (128, 224, 128)).astype(np.uint8)
        for method in ('R094', 'R103'):
            with self.subTest(method=method):
                chart, status = fill_gap(ct, self.mesh, 21, 41, method)
                self.assertEqual(status, 'ACCEPTED')
                np.testing.assert_array_equal(chart[:21], self.mesh[:21])
                np.testing.assert_array_equal(chart[41:], self.mesh[41:])
                np.testing.assert_allclose(chart[21:41, :, 2], 52, atol=1e-4)
                self.assertTrue(np.isnan(self.mesh[21:41]).all())

    def test_rejects_off_grid_coordinates_outside_gap(self):
        for row, column, axis in [(0, 3, 0), (50, 4, 1)]:
            with self.subTest(row=row, axis=axis):
                chart = self.mesh.copy()
                chart[row, column, axis] += 0.25
                with self.assertRaisesRegex(ValueError, 'Z grid'):
                    fill_gap(None, chart, 21, 41, 'GEOMETRY')


class PairedResultTests(unittest.TestCase):
    def test_case_counts_are_checked_before_aggregation(self):
        with (ROOT / 'evidence' / 'cases.csv').open(newline='', encoding='utf-8') as stream:
            rows = list(csv.DictReader(stream))
        first = rows[0]
        for changes in (
            {'target_proxy_2': '-1', 'missing_2': str(int(first['planned']) + 1)},
            {'filled': '2'},
            {'eligible_emitted': '-1'},
            {'hidden_emitted': str(int(first['planned']) + 1)},
            {'sum_abs_proxy_error': 'nan'},
            {'sum_abs_hidden_error': '-1'},
        ):
            with self.subTest(changes=changes), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / 'cases.csv'
                with path.open('w', newline='', encoding='utf-8') as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(first))
                    writer.writeheader()
                    writer.writerow({**first, **changes})
                    writer.writerows(rows[1:])
                with self.assertRaises(ValueError):
                    summarize(path)

    def test_case_identity_is_checked_even_when_scores_match(self):
        with (ROOT / 'evidence' / 'cases.csv').open(newline='', encoding='utf-8') as stream:
            rows = list(csv.DictReader(stream))
        fields = list(rows[0])
        for column, changed in [('case', 'unregistered-gap'), ('region', 'incorrect-region'),
                                ('direction', 'unknown-direction')]:
            with self.subTest(column=column), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / 'cases.csv'
                with path.open('w', newline='', encoding='utf-8') as stream:
                    writer = csv.DictWriter(stream, fieldnames=fields)
                    writer.writeheader()
                    writer.writerow({**rows[0], column: changed})
                    writer.writerows(rows[1:])
                with self.assertRaisesRegex(ValueError, 'panel specification'):
                    summarize(path)


    def test_blind_twins_must_have_identical_observations(self):
        source = ROOT / 'evidence' / 'continuity'
        with (source / 'scenarios.csv').open(newline='', encoding='utf-8') as stream:
            cases = list(csv.DictReader(stream))
        twin = next(r for r in cases if r['condition'] == 'BLIND_END')
        twin['ct_sha256'] = '0' * 64
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory)
            with (target / 'scenarios.csv').open('w', newline='', encoding='utf-8') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(cases[0]))
                writer.writeheader()
                writer.writerows(cases)
            (target / 'decisions.csv').write_bytes((source / 'decisions.csv').read_bytes())
            with self.assertRaisesRegex(ValueError, 'Blind pair mismatch'):
                summarize_continuity(target)


if __name__ == '__main__':
    unittest.main()
