"""Branch, input-selection and independent-anomaly regression checks."""
from pathlib import Path
import sys
import unittest
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from lux_polarized_xspace import normalize
from lux_polarized_inputs import shifted_odd, finite, bare, published
from lux_polarized import exact_linear_zero, inputs
from lux_full_result import linear
from qed_symmetry import N,H


class Polarized(unittest.TestCase):
    def test_denominator_removal_on_odd_branch_with_external_parity(self):
        for idx in [(),(-2,),(-2,1),(1,-2)]:
            for a in [-1,1]:
                for parity in [0,1]:
                    values=normalize(1/(N+a)**2,idx,0,parity)
                    rebuilt=sum(c*N**k*shifted_odd(j,b) for (j,b,k),c in values.items())
                    self.assertFalse(linear(s.expand(rebuilt-(-1 if parity else 1)*H(idx)/(N+a)**2))[1])

    def test_finite_input_parser_selects_complete_perturbative_order(self):
        self.assertTrue(exact_linear_zero(finite(1,'MS')-bare('cg1q10',1)-8/(N*(N+1))))
        v=inputs()
        self.assertTrue(exact_linear_zero(v['t20']-v['a1']*v['q0']-finite(2,'Larin')))
        # Extracting only the first CF2 block would select a logarithmic
        # term in the MS ancillary expression and fail this comparison.
        z1=-8/(N*(N+1));z2=finite(2,'Larin')-finite(2,'MS')-finite(1,'MS')*z1
        expected=(16*(1+2*N)*H((1,))/(N**2*(N+1)**2)+16*H((2,))/(N*(N+1))
                  +8*(2*N**4+N**3+8*N**2+5*N+2)/(N**3*(N+1)**3)+32*H((-2,))/(N*(N+1)))
        self.assertTrue(exact_linear_zero(z2-expected))

    def test_published_LO_normalization_and_first_moment(self):
        self.assertEqual(published('gq',0),4/N-2/(N+1))
        self.assertEqual(published('gq',0).subs(N,1),3)


if __name__=='__main__':unittest.main()
