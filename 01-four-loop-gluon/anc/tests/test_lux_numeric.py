"""Analytic controls for the independent numerical HPL and moment engine."""
from pathlib import Path
import sys
import unittest
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from lux_numeric import (expand_indices,initial_hpls,taylor_hpls,horner,
                         panel_moment,endpoint_polynomial,endpoint_moment,parse_kernel)


def suffixes(words):
    return sorted({w[j:] for w in words for j in range(len(w)+1)},key=lambda w:(len(w),w))


class IndependentNumerics(unittest.TestCase):
    def setUp(self):mp.mp.dps=65
    def test_initial_integrals_match_logs_and_polylogs_through_weight_six(self):
        words=suffixes([expand_indices((k,)) for k in range(1,7)]+[expand_indices((-k,)) for k in range(1,7)]+
                       [(0,)*6,(1,)*6,(-1,)*6,(-1,0),(1,0)])
        x=mp.mpf('0.1');values=initial_hpls(words,x,degree=70)
        for k in range(1,7):
            self.assertLess(abs(values[expand_indices((k,))]-mp.polylog(k,x)),mp.mpf('1e-60'))
            self.assertLess(abs(values[expand_indices((-k,))]+mp.polylog(k,-x)),mp.mpf('1e-60'))
        for word,log in [((0,)*6,mp.log(x)),((1,)*6,-mp.log(1-x)),((-1,)*6,mp.log(1+x))]:
            self.assertLess(abs(values[word]-log**6/mp.factorial(6)),mp.mpf('1e-60'))
        self.assertLess(abs(values[-1,0]-mp.log(x)*mp.log(1+x)-mp.polylog(2,-x)),mp.mpf('1e-60'))
        self.assertLess(abs(values[1,0]+mp.log(x)*mp.log(1-x)+mp.polylog(2,x)),mp.mpf('1e-60'))

    def test_Taylor_transport_matches_analytic_functions_and_shuffle(self):
        words=suffixes([(0,)*6,(1,)*6,expand_indices((6,)),expand_indices((-6,)),
                        (-1,),(0,1),(-1,0,1),(0,-1,1),(0,1,-1)])
        center=mp.mpf('0.2');x=mp.mpf('0.225')
        values=initial_hpls(words,center,degree=100)
        rows=taylor_hpls(words,values,center,70)
        out={w:horner(row,x-center) for w,row in rows.items()}
        self.assertLess(abs(out[expand_indices((6,))]-mp.polylog(6,x)),mp.mpf('1e-59'))
        self.assertLess(abs(out[expand_indices((-6,))]+mp.polylog(6,-x)),mp.mpf('1e-59'))
        self.assertLess(abs(out[-1,]*out[0,1]-out[-1,0,1]-out[0,-1,1]-out[0,1,-1]),mp.mpf('1e-59'))

    def test_panel_moments_match_direct_polynomial_integration(self):
        center=mp.mpf('.4');half=mp.mpf('.1');coeff=[mp.mpf(1),mp.mpf(2),mp.mpf(3)]
        for n in [2,4,24]:
            actual=panel_moment(coeff,center,half,n)
            expected=mp.quad(lambda x:x**(n-1)*(1+2*(x-center)+3*(x-center)**2),[center-half,center+half])
            self.assertLess(abs(actual-expected),mp.mpf('1e-60'))

    def test_endpoint_moments_match_independent_quadrature(self):
        poly=endpoint_polynomial('3/t - 2*ell**3 + 5*Z3')
        cut=mp.mpf('0.01')
        for n in [2,4,24]:
            value=endpoint_moment(poly,n,cut)
            expected=mp.quad(lambda x:x**(n-1)*(3/x-2*mp.log(x)**3+5*mp.zeta(3)),[0,cut])
            self.assertLess(abs(value-expected),mp.mpf('1e-60'))
        poly=endpoint_polynomial('ell**5 + 2*Z2')
        value=endpoint_moment(poly,4,cut,right=True)
        expected=mp.quad(lambda u:(1-u)**3*(mp.log(u)**5+2*mp.zeta(2)),[0,cut])
        self.assertLess(abs(value-expected),mp.mpf('1e-55'))

    def test_parser_reads_the_real_kernel(self):
        groups=parse_kernel()
        self.assertGreater(len(groups),5)
        self.assertEqual(max(len(w) for terms in groups.values() for w in terms),6)


if __name__=='__main__':unittest.main()
