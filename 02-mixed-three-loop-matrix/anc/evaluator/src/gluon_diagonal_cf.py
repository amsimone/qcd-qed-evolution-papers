"""All-x Abelian gluon-diagonal sector and an incoming-photon control.

The outgoing/incoming photon functions are kept distinct. The incoming
nf coefficient below has TF=1/2 absorbed, as in the MVV photon tables.
"""

from functools import lru_cache
from pathlib import Path
import re
import sympy as sp
from mvv_input import CF,CA,NF,H,X,DELTA_X,DM,DP,_parse,integer_moment
from numeric_kernels import NumericDistribution
from hpl_numeric import HPLSystem,expand_word
from photon_gluon_cf_kernel import PhotonFromGluonCFEvaluator,cf_moment

SOURCE=Path(__file__).resolve().parents[1]/'external/mvv2004/hepres2.h'


def gluon_diagonal_cf_distribution():
    """Coefficient of CF TF sum Qi^2 P_gg^(2,1), including delta/2.

    The proper Abelian diagrams and regular MS forests coincide with the
    outgoing-photon CF sector. The additional gluon-field MS residue is
    4/(3*epsilon), giving +delta(1-x)/2 in the project convention.
    """
    evaluator=PhotonFromGluonCFEvaluator();d=evaluator.distribution()
    return NumericDistribution(d.regular,0.5,0.0)


def gluon_diagonal_cf_moment(n):return sp.simplify(cf_moment(n)+sp.Rational(1,2))


@lru_cache(None)
def source_cf_nf2(name):
    text='\n'.join(line for line in SOURCE.read_text().splitlines() if not line.startswith('*'))
    body=re.search(r'\bL\s+'+re.escape(name)+r'\s*=\s*(.*?);',text,re.S).group(1)
    return sp.Poly(_parse(body),CF,CA,NF,domain=sp.EX).coeff_monomial(CF*NF**2)


@lru_cache(None)
def incoming_gluon_nf_expression():
    """Candidate coefficient of CF nf Nc sum Qi^2 P_g,gamma^(2,1).

    NF here is the authors' physical flavour count, with TF absorbed.
    This is an incoming-photon control, not the outgoing-photon nf sector,
    whose new simple pole vanishes.
    """
    expression=source_cf_nf2('Pgg2');endpoint=DELTA_X(1-X)
    assert sp.expand(expression).coeff(endpoint)==sp.Rational(11,9)
    expression=sp.expand((expression-sp.Rational(11,9)*endpoint)/4)
    assert not expression.has(DELTA_X,DM,DP)
    return expression


def incoming_gluon_nf_moment(n):
    return sp.simplify(-(integer_moment(source_cf_nf2('ggg2'),n)+sp.Rational(11,9))/4)


class IncomingPhotonGluonNfEvaluator:
    def __init__(self,rtol=3e-13,atol=2e-14):
        expression=incoming_gluon_nf_expression();self.hpls=sorted(expression.atoms(H),key=str)
        self.hpl=HPLSystem([tuple(h.args[0]) for h in self.hpls],rtol=rtol,atol=atol)
        variables=sp.symbols(f'h0:{len(self.hpls)}')
        expression=expression.xreplace({z:sp.Float(z.evalf(18),18) for z in expression.atoms(sp.zeta)})
        self.function=sp.lambdify((X,*variables),expression.xreplace(dict(zip(self.hpls,variables))),'numpy',cse=True)

    def distribution(self):
        def regular(x):
            hs=self.hpl.values(x)
            return float(self.function(x,*[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]))
        return NumericDistribution(regular,0.0,0.0)
