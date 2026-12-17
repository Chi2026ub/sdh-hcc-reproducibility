"""Check the build tools with fixtures that require no study data."""

import tempfile
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import t

from reproduce import add_table, records, sha256, verify_inputs


class SmokeTest(unittest.TestCase):
    def test_input_checksum_rejects_mutation(self):
        with tempfile.TemporaryDirectory() as directory:
            input_dir = Path(directory)
            fixture = input_dir / 'fixture.tsv'
            fixture.write_bytes(b'letter\tn\nA\t3\n')
            entry = {
                'file': fixture.name,
                'bytes': fixture.stat().st_size,
                'sha256': sha256(fixture),
            }
            lock = {'inputs': [entry]}
            verify_inputs(input_dir, lock)

            fixture.write_bytes(b'letter\tn\nA\t4\n')
            with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
                verify_inputs(input_dir, lock)

    def test_one_table_written_in_both_formats(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            markdown = add_table(output, 'example', ['letter', 'n'], [['A', 3]])
            table = output / 'tables/Table_example.tsv'
            self.assertEqual(records(table), [{'letter': 'A', 'n': '3'}])
            self.assertIn('| A | 3 |', markdown)

    def test_scientific_runtime(self):
        matplotlib.use('Agg')
        from matplotlib import pyplot as plt

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'example.png'
            figure, axes = plt.subplots()
            axes.plot(np.array([0, 1]), np.array([0, 1]))
            figure.savefig(path)
            plt.close(figure)
            self.assertEqual(path.read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
        self.assertAlmostEqual(float(t.sf(0, 32)), 0.5)
