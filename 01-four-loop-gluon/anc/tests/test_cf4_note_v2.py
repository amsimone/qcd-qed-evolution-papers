"""Regression tests for the additional checks quoted in reports/lux-note-v2/note.tex."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import cf4_note_v2_checks as checks  # noqa: E402


class NoteV2Checks(unittest.TestCase):
    def test_form_attachment_equals_paper_at_N2(self):
        result = checks.form_vs_paper_N2()
        for row in result['rows']:
            self.assertEqual(row['full_minus_paper_residual'], '0')
            # reading only the delta(N-2) rows gives an apparent, spurious difference
            self.assertNotEqual(row['delta_only_minus_paper']['z3'], '0')

    def test_endpoint_logs_match_published_projections(self):
        result = checks.endpoint_literature()
        self.assertEqual(len(result['rows']), 6)
        self.assertTrue(all(row['residual'] == '0' for row in result['rows']))
        self.assertTrue(all(a['max_relative_difference'] < 2e-7 for a in result['anchors']))

    def test_lower_order_control(self):
        result = checks.lower_order_control()
        self.assertEqual(len(result['rows']), 18)

    def test_distributed_file_reproduces_published_moments(self):
        result = checks.distributed_file_moments()
        self.assertEqual([r['N'] for r in result['rows']], list(range(2, 23, 2)))

    def test_numerator_structure(self):
        self.assertEqual(len(checks.numerator_structure()['growing_terms']), 8)

    def test_moment_fraction(self):
        rows = checks.moment_fraction()['rows']
        self.assertEqual([r['N'] for r in rows], list(range(2, 23, 2)))
        self.assertAlmostEqual(rows[0]['full_nf4'], -2555.563162573089, places=6)
        self.assertTrue(all(abs(r['ratio_nf4']) < 0.08 for r in rows if r['N'] >= 6))

    def test_quadrature_moment(self):
        result = checks.quadrature_moments(ns=(6,), dps=20)
        self.assertEqual(result['rows'][0]['N'], 6)


if __name__ == '__main__':
    unittest.main()
