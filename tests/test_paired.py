import math
import unittest

from paired_checks import opposed, selection_bounds, sign, summary, unique


class PairedTests(unittest.TestCase):
    def test_strict_margin_and_unchanged_denominator(self):
        rows = [dict(RNA=1, CDAP=-.2, MaxQuant=.7),
                dict(RNA=-1, CDAP=.6, MaxQuant=-.4),
                dict(RNA=1, CDAP=.5, MaxQuant=-.6)]
        a = summary(rows)
        self.assertEqual((a['opposite_with_CDAP_only'],a['opposite_with_MaxQuant_only']), (2,1))
        self.assertAlmostEqual(a['net_reduction_pp'],100/3)
        b = summary(rows,.2)
        self.assertEqual((b['n_complete'],b['n_passing_protein_margin']), (3,2))
        self.assertEqual(b['net_reduction_pp'], 0)
        self.assertEqual(b['opposite_with_neither'], 1)

    def test_zero_and_invalid_data(self):
        self.assertEqual(sign(-1e-12), 0)
        self.assertFalse(opposed(-1e-13, 1))
        with self.assertRaises(ValueError):
            sign(math.nan)
        with self.assertRaises(ValueError):
            unique(['a','a'], str)

    def test_bounds(self):
        self.assertEqual(selection_bounds(10,7,3,2), [20,40])
        with self.assertRaises(ValueError):
            selection_bounds(10,7,9,2)

    def test_protocol_is_packaged(self):
        import hashlib
        from pathlib import Path
        path = Path(__file__).resolve().parents[1] / 'upstream/tmt/gap_order_protocol.md'
        expected = path.with_suffix('.sha256').read_text(encoding='utf-8-sig').strip().split()[0]
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)
