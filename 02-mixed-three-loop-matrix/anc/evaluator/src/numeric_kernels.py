"""Numerical diagonal mixed kernels with explicit endpoint distributions.

The four charge-stripped sectors use alpha_s/(2*pi), alpha/(2*pi).
The exact archived author formulas are parsed by the restricted parser;
they are never read from generated expression strings with Python eval.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.special import expit
import sympy as sp

from hpl_numeric import HPLSystem,expand_word
from mvv_input import DELTA_X,DM,DP,H,X,colour_coeff,integer_moment
from vacuum_polarization import SHIFT

SECTORS=('CF2_Qi2','CF_CA_Qi2','CF_TF_nf_Qi2','CF_TF_sum_Qj2')


@lru_cache(None)
def symbolic_sectors(branch):
    if branch not in ('p','m'):raise ValueError('Branch must be p or m')
    b=sp.expand(6*colour_coeff('Pqq1'+branch,1,0,1)+SHIFT*colour_coeff('Pqq0',1))
    return {'CF2_Qi2':3*colour_coeff('Pqq2'+branch,3)/8,
            'CF_CA_Qi2':colour_coeff('Pqq2'+branch,2,1)/8,
            'CF_TF_nf_Qi2':sp.expand(2*colour_coeff('Pqq2'+branch,2,0,1)-b)/8,
            'CF_TF_sum_Qj2':b/8}


def exact_sector_moments(branch,n):
    if (n%2==0)!=(branch=='p'):
        raise ValueError('Use even N for plus and odd N for minus')
    b=6*colour_coeff('gqq1'+branch,1,0,1)+SHIFT*colour_coeff('gqq0',1)
    expressions={'CF2_Qi2':3*colour_coeff('gqq2'+branch,3)/8,
                 'CF_CA_Qi2':colour_coeff('gqq2'+branch,2,1)/8,
                 'CF_TF_nf_Qi2':(2*colour_coeff('gqq2'+branch,2,0,1)-b)/8,
                 'CF_TF_sum_Qj2':b/8}
    return {key:-integer_moment(expr,n) for key,expr in expressions.items()}


@dataclass
class NumericDistribution:
    regular: object
    delta: float
    plus: float

    def moment(self,n,cutoff=1e-14,epsabs=3e-7):
        # The omitted regular tails are monitored by cutoff variation in
        # the validation runner. Plus and delta pieces are integrated exactly.
        lo=np.log(cutoff)-np.log1p(-cutoff);hi=-lo
        def integrand(y):
            x=expit(y)
            return x**n*(1-x)*self.regular(x)
        value,error=quad(integrand,lo,hi,epsabs=epsabs,epsrel=2e-9,limit=250,
                         points=[-10,-5,0,5,10])
        harmonic=sum(1/k for k in range(1,n))
        return value+self.delta-self.plus*harmonic,error

    def convolve(self,pdf,x,cutoff=1e-14,epsabs=1e-7):
        """(P tensor f)(x), with the plus prescription applied analytically."""
        if not 0<x<1-cutoff:raise ValueError('x must lie below 1-cutoff')
        fx=pdf(x)
        lo=np.log(x)-np.log1p(-x);hi=-np.log(cutoff)+np.log1p(-cutoff)
        def integrand(y):
            z=expit(y)
            return self.regular(z)*pdf(x/z)*(1-z)
        regular,error=quad(integrand,lo,hi,epsabs=epsabs,epsrel=2e-8,limit=200,
                           points=[y for y in (-5,0,5,10) if lo<y<hi])
        plus_integral,plus_error=quad(lambda z:(pdf(x/z)/z-fx)/(1-z),x,1,
                                     epsabs=epsabs,epsrel=2e-9,limit=150)
        return regular+self.delta*fx+self.plus*(plus_integral+fx*np.log1p(-x)),error+abs(self.plus)*plus_error


class MixedKernelEvaluator:
    """Both parity branches and all four exact symbolic coefficient sectors.

    Double-precision ODE errors and endpoint tails must be checked for the
    intended observable. The validation report quantifies the tested domain.
    """
    def __init__(self,rtol=3e-13,atol=2e-14):
        self.expressions={b:symbolic_sectors(b) for b in ('p','m')}
        hpls=sorted(set().union(*(expr.atoms(H) for d in self.expressions.values()
                                 for expr in d.values())),key=str)
        self.hpls=hpls
        self.hpl=HPLSystem([tuple(h.args[0]) for h in hpls],rtol=rtol,atol=atol)
        symbols=sp.symbols(f'h0:{len(hpls)}')
        replacements=dict(zip(hpls,symbols))
        self.functions={};self.endpoints={}
        cusp=(-sp.Rational(220,3)+64*sp.zeta(3))/8
        for branch,d in self.expressions.items():
            self.functions[branch]={};self.endpoints[branch]={}
            for sector,expr in d.items():
                expr=sp.expand(expr)
                delta=expr.coeff(DELTA_X(1-X))
                plus=cusp if sector=='CF_TF_sum_Qj2' else sp.S.Zero
                regular=expr.xreplace({DELTA_X(1-X):sp.S.Zero}).subs({DM:1/(1-X),DP:1/(1+X)})-plus/(1-X)
                regular=regular.xreplace({z:sp.Float(z.evalf(18),18) for z in regular.atoms(sp.zeta)})
                self.functions[branch][sector]=sp.lambdify((X,*symbols),regular.xreplace(replacements),'numpy',cse=True)
                self.endpoints[branch][sector]=(float(delta.evalf(18)),float(plus.evalf(18)))
        self._last_x=None;self._last_h=None

    def hpl_values(self,x):
        if self._last_x!=x:
            values=self.hpl.values(x)
            self._last_h=[values[expand_word(tuple(h.args[0]))] for h in self.hpls]
            self._last_x=x
        return self._last_h

    def sector(self,branch,sector):
        delta,plus=self.endpoints[branch][sector]
        return NumericDistribution(lambda x:float(self.functions[branch][sector](x,*self.hpl_values(x))),delta,plus)

    def full(self,branch,charge,active_charges,nc=3):
        cf=(nc*nc-1)/(2*nc);tf=0.5
        weights={'CF2_Qi2':cf**2*charge**2,'CF_CA_Qi2':cf*nc*charge**2,
                 'CF_TF_nf_Qi2':cf*tf*len(active_charges)*charge**2,
                 'CF_TF_sum_Qj2':cf*tf*sum(q*q for q in active_charges)}
        distributions={s:self.sector(branch,s) for s in SECTORS}
        def regular(x):
            h=self.hpl_values(x)
            return float(sum(weights[s]*self.functions[branch][s](x,*h) for s in SECTORS))
        return NumericDistribution(regular,sum(weights[s]*distributions[s].delta for s in SECTORS),
                                    sum(weights[s]*distributions[s].plus for s in SECTORS))
