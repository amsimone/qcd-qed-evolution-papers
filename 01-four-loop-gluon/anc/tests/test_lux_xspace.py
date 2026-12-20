"""Independent elementary controls for inverse-Mellin and endpoint algebra."""
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from lux_full_check_v2 import finite_conversion_identity
from lux_xspace import normalize, derivative, hp, X, form_expr, parse_form_body
from lux_endpoints import hpl_series, endpoint_value, hv, L, expand_expression, rational_series
from qed_symmetry import shifted, N, H
from lux_full_result import linear


class FullTransform(unittest.TestCase):
    def test_actual_CLI_expands_HPLs_with_the_shared_registry(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'build') as tmp:
            folder=Path(tmp)
            for name in ['F0','gamma-regular']:(folder/(name+'.txt')).write_text('H(R(2),x)/x^2')
            for name in ['F1','delta0','delta1']:(folder/(name+'.txt')).write_text('0')
            run=subprocess.run([sys.executable,str(ROOT/'scripts/lux_xspace.py'),'reduce','--folder',str(folder)],
                               cwd=ROOT,capture_output=True,text=True)
            self.assertEqual(run.returncode,0,run.stderr)
            value=parse_form_body((folder/'Small-raw.txt').read_text())
            self.assertEqual(s.expand(value-1/s.Symbol('t')-s.Rational(1,4)),0)

    def test_FORM_export_parenthesizes_every_polynomial_numerator(self):
        for expr in [(X+2)/(3*X**2),(X**3+3*X+7)/(5*X*(X+1)*(X-1)),
                     hp((0,))*(X+2)/(3*X**2)]:
            self.assertEqual(s.cancel(parse_form_body(form_expr(expr))-expr),0)

    def test_full_conversion_and_UV_routes_are_formally_identical(self):
        self.assertEqual(finite_conversion_identity()['residual'],'0')

    def test_denominator_removal_keeps_alternating_shift_parity(self):
        for idx in [(1,),(-2,),(-2,1),(1,-2),(-2,-2,1)]:
            for a in [-2,-1,0,1]:
                prefactor=1/(N+a)**2
                values=normalize(prefactor,idx)
                rebuilt=sum(c*N**k*shifted(j,b) for (j,b,k),c in values.items())
                self.assertFalse(linear(s.expand(rebuilt-prefactor*H(idx)))[1],(idx,a))

    def test_HPL_derivatives_match_logs_and_dilogarithms(self):
        self.assertEqual(derivative(hp((0,))),1/X)
        self.assertEqual(derivative(hp((1,))),1/(1-X))
        self.assertEqual(derivative(hp((-1,))),1/(1+X))
        self.assertEqual(derivative(hp((2,))),hp((1,))/X)
        self.assertEqual(derivative(hp((-2,))),hp((-1,))/X)

    def test_local_HPL_series_match_elementary_definitions(self):
        for word,alternating in [((1,),False),((-1,),True)]:
            series=hpl_series(word,False,5)
            self.assertEqual(series,{(n,0):s.Rational((-1)**(n+1) if alternating else 1,n) for n in range(1,6)})
        self.assertEqual(hpl_series((0,1),False,5),{(n,0):s.Rational(1,n*n) for n in range(1,6)})
        t=s.Symbol('t')
        value=sum(c*t**n*L**k for (n,k),c in hpl_series((0,1),True,2).items())
        self.assertEqual(s.expand(value-(hv((0,1))+t*(L-1)+t**2*(L/2-s.Rational(1,4)))),0)
        self.assertEqual(hpl_series((1,1),True,1),{(0,2):s.Rational(1,2)})
        self.assertEqual(endpoint_value((1,0,1)),-2*hv((0,1,1)))

    def test_streamed_endpoint_expansion_handles_apparent_poles(self):
        t=s.Symbol('t')
        expr=hp((2,))/X**2
        self.assertEqual(expand_expression(expr,False,1),1/t+s.Rational(1,4)+t/9)
        expr=hp((1,))/(1-X)+hp((0,))*X
        value=expand_expression(expr,True,1).subs(hv((0,)),0)
        self.assertEqual(s.expand(value-(-L/t-t)),0)
        for at_one in [False,True]:
            expr=(X+3)/(X**2*(X-1)**2*(X+1))
            ours=sum(c*t**n for n,c in rational_series(expr,at_one,2))
            expected=s.series(expr.subs(X,1-t if at_one else t),t,0,3).removeO()
            self.assertEqual(s.expand(ours-expected),0)


if __name__=='__main__':unittest.main()
