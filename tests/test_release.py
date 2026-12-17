"""Structural checks using code and metadata only."""
from hashlib import sha256
import json
from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parents[1]


class ReleaseTests(unittest.TestCase):
    def test_inventory(self):
        spec = json.loads((ROOT / 'inputs.lock.json').read_text(encoding='utf-8'))
        entries = spec['inputs']
        names = {r['file'] for r in entries}
        self.assertEqual(len(entries), len(names))
        self.assertEqual(len(names), 61)
        self.assertEqual(len([s for s in names if not s.startswith('templates/')]), 59)
        self.assertTrue(all(len(r['sha256']) == 64 and r['bytes'] > 0 for r in entries))
        tables = spec['supplement_tables']
        self.assertEqual(len({r['id'] for r in tables}), 53)
        self.assertEqual({r['input'] for r in tables}, {s for s in names if s.startswith('tables/')})

    def test_protocol_integrity(self):
        checks = list((ROOT / 'upstream').rglob('*.sha256'))
        self.assertGreaterEqual(len(checks), 3)
        for f in checks:
            with self.subTest(path=f.name):
                expected = f.read_text(encoding='utf-8-sig').split()[0]
                self.assertEqual(sha256(f.with_suffix('.md').read_bytes()).hexdigest(), expected)
