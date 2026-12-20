"""Fast regression tests for the polarized checks of the v3 note (scripts/cf4_note_v3_polarized_checks.py)."""
from pathlib import Path
import sys
import unittest
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import cf4_note_v3_polarized_checks as C   # noqa: E402


class PolarizedNoteChecks(unittest.TestCase):
    def test_first_moment_target(self):
        record = C.first_moment_target()
        self.assertEqual(record['colour_stripped_P_moments'], ['3', '-9', '63/2', '-9/2'])

    def test_first_moment_blind_inputs(self):
        record = C.sensitivity()
        self.assertEqual(record['not_tested_by_first_moment'], ['b1', 'p3', 'r2', 't21'])
        self.assertEqual(record['q0_at_N1'], '0')

    def test_distributed_file_at_N3(self):
        terms = C.parse_form(C.POL/'Dggq3-CF4.h', 'Dggq3CF4')
        expected = (s.Rational(258369665, 2239488)+s.Rational(2285, 324)*C.Z3+s.Rational(25, 2)*C.Z4
                    + s.Rational(100, 3)*C.Z5)
        self.assertEqual(s.expand(C.evaluate_form(terms, 3)-expected), 0)

    def test_nested_sums(self):
        self.assertEqual(C.nested((1,), 3), s.Rational(11, 6))
        self.assertEqual(C.nested((-2, 1), 2), -1+s.Rational(3, 8))

    def test_infrared_evolution_projection(self):
        record = C.small_x_infrared_evolution()
        self.assertEqual(record['ns_LL_by_loop'][2], '-10/3')
        self.assertEqual(record['gq_LL_by_loop_IREE'][2], '-4/3')


if __name__ == '__main__':
    unittest.main()
