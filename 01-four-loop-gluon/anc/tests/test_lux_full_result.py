"""Full-sector controls independent of the original zeta3 projection."""
import json
from pathlib import Path
import sys
import unittest
import sympy as s
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from lux_full_result import (linear, integral, full_reference, row_value,
                             published_zeta4, published_zeta5)
from lux_full_inputs import quark
from lux_full_feasibility import benchmark, formal_full_poles, logarithmic_integral, ZS
from qed_symmetry import N, H, expressions, evaluate


class FullSector(unittest.TestCase):
    def test_full_quark_inputs_match_independent_transcriptions_and_official_file(self):
        for j in range(2):
            self.assertFalse(linear(quark(j)-expressions()['q'+str(j)])[1])
        self.assertFalse(linear(quark(2).coeff(ZS[3])-expressions()['q2z'])[1])
        for j in range(3):
            self.assertEqual(s.expand(quark(j)-quark(j, source=ROOT/'external/official-vogt-hepres.h')), 0)
        q = quark(2)
        value = s.Rational(evaluate(q.coeff(ZS[3], 0), 2))+ZS[3]*s.Rational(evaluate(q.coeff(ZS[3]), 2))
        self.assertEqual(s.expand(value-quark(2, special=True)), 0)

    def test_full_general_pole_hierarchy_and_beta_derivative_kernels(self):
        formal_full_poles()  # asserts every RGE identity through the required order
        for n in [2, 4, 8]:
            for k in range(4):
                for a in [-1, 0, 1]:
                    self.assertEqual(s.Rational(evaluate(integral(k, a), n)), logarithmic_integral(n+a, k))

    def test_full_N2_direct_published_benchmark(self):
        result = benchmark()
        self.assertEqual(result['full_residual'], '0')
        self.assertEqual(s.expand(s.sympify(result['derived'])-full_reference(2)), 0)

    def test_all_known_full_moments_and_published_zeta_functions(self):
        result = json.loads((ROOT/'reports/lux-full-v1/full-result.json').read_text())
        self.assertEqual(set(result['sectors']), {'rational', 'Z3', 'Z4', 'Z5'})
        factors = {'rational': 1, 'Z3': ZS[3], 'Z4': ZS[4], 'Z5': ZS[5]}
        for n in range(4, 23, 2):
            value = sum(factors[k]*row_value(rows, n) for k, rows in result['sectors'].items())
            self.assertEqual(s.expand(value-full_reference(n)), 0, n)
        for label, reference in [('Z4', published_zeta4()), ('Z5', published_zeta5())]:
            value = sum(s.sympify(row['prefactor'], locals={'N': N})*H(tuple(row['indices']))
                        for row in result['sectors'][label])
            self.assertFalse(linear(value-reference)[1], label)


if __name__ == '__main__': unittest.main()
