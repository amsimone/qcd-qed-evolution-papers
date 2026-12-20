"""Highest-CF photon-from-gluon structural candidate from archived QCD.

The diagonal QCD endpoint must be removed. Both off-diagonal gauge
channels have identical single-trace Abelian kinematics and MS forests.
Six known exact photon moments and a fresh marked-operator N=2 result
provide independent controls; the CA channel is not supplied here.
"""

from functools import lru_cache
from pathlib import Path
import re
import sympy as sp
from mvv_input import (CF,CA,NF,H,X,DM,DP,DELTA_X,_parse,integer_moment)
from hpl_numeric import HPLSystem,expand_word
from numeric_kernels import NumericDistribution

SOURCE=Path(__file__).resolve().parents[1]/'external/mvv2004/hepres2.h'


@lru_cache(None)
def gg_cf2_nf(name):
    text='\n'.join(line for line in SOURCE.read_text().splitlines() if not line.startswith('*'))
    match=re.search(r'\bL\s+'+re.escape(name)+r'\s*=\s*(.*?);',text,re.S)
    if not match:raise ValueError('Missing QCD channel '+name)
    # EX prevents costly automatic rational-function-domain construction
    # in the harmonic-sum coefficients. Colour extraction remains exact.
    return sp.Poly(_parse(match.group(1)),CF,CA,NF,domain=sp.EX).coeff_monomial(CF**2*NF)


@lru_cache(None)
def kernel_expression():
    source=gg_cf2_nf('Pgg2');endpoint=DELTA_X(1-X)
    assert sp.expand(source).coeff(endpoint)==1
    expression=sp.expand((source-endpoint)/4)
    assert not expression.has(DELTA_X,DM,DP)
    return expression


def cf_moment(n):
    return sp.simplify(-(2*integer_moment(gg_cf2_nf('ggg2'),n)+2)/8)


class PhotonFromGluonCFEvaluator:
    """Coefficient of CF TF sum_i Qi^2, in the project's 2*pi convention."""
    def __init__(self,rtol=3e-13,atol=2e-14):
        expression=kernel_expression()
        self.hpls=sorted(expression.atoms(H),key=str)
        self.hpl=HPLSystem([tuple(h.args[0]) for h in self.hpls],rtol=rtol,atol=atol)
        variables=sp.symbols(f'h0:{len(self.hpls)}')
        expression=expression.xreplace({z:sp.Float(z.evalf(18),18) for z in expression.atoms(sp.zeta)})
        self.function=sp.lambdify((X,*variables),expression.xreplace(dict(zip(self.hpls,variables))),'numpy',cse=True)

    def distribution(self):
        def regular(x):
            hs=self.hpl.values(x)
            return float(self.function(x,*[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]))
        return NumericDistribution(regular,0.0,0.0)
