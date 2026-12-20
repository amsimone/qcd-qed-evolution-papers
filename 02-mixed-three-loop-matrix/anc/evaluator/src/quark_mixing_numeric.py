"""Candidate mixed quark/antiquark block, with charge-even and odd sea.

This is the quark block of the parton matrix. The charge-even evolution
also needs gluon and photon rows/columns, which remain incomplete.
"""

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import sympy as sp

from hpl_numeric import HPLSystem,expand_word
from mvv_input import H,X,DM,DP,DELTA_X,integer_moment
from numeric_kernels import MixedKernelEvaluator,NumericDistribution,exact_sector_moments
from pure_singlet_insertion import insertion_result
from pure_singlet_reconstruction import qcd_coeff
from sea_mixing import mixed_sea_coefficient,sea_integer_gamma

ROOT=Path(__file__).resolve().parents[1]


@lru_cache(None)
def sea_expressions():
    path=ROOT/'results/pure_singlet_separation.json';report=json.loads(path.read_text())
    assert report['all_N_Mellin_identity'] is True
    for name,expected in report['input_sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==expected,(name,'stale PS input')
    closed=sp.S.Zero
    for row in report['closed_kernel_positive_HPL_terms']:
        if not re.fullmatch(r'-?\d+(?:/\d+)?',row['coefficient']):raise ValueError('Invalid rational coefficient')
        power=row['x_power'];word=tuple(row['word']);z=row['zeta_weight']
        assert power in (-1,0,1,2) and all(a in (0,1) for a in word) and z in (0,2,3,4)
        closed+=sp.Rational(row['coefficient'])*X**power*(H(sp.Tuple(*word),X) if word else 1)*(sp.zeta(z) if z else 1)
    return {'closed':sp.expand(closed),
            'external':sp.expand(qcd_coeff('Pqqps2',2,0,1)/4-closed),
            'odd':mixed_sea_coefficient('x')}


@lru_cache(None)
def sea_moments(branch,n):
    if branch=='p':
        if n<2 or n%2:raise ValueError('Use even N>=2 for the charge-even block')
        gqg=2*integer_moment(qcd_coeff('gqg1',1,0,1),n)
        closed=-insertion_result(sp.Integer(n),gqg)['gamma_closed']/8
        total=-integer_moment(qcd_coeff('gqqps2',2,0,1),n)/4
        return {'closed':sp.simplify(closed),'external':sp.simplify(total-closed)}
    if branch=='m':return {'odd':-sea_integer_gamma(n)}
    raise ValueError('Branch must be p or m')


def quark_matrix_moment(branch,n,charges,nc=3):
    q=list(map(sp.Rational,charges));nf=len(q)
    cf=sp.Rational(nc*nc-1,2*nc);tf=sp.Rational(1,2)
    diagonal=exact_sector_moments(branch,n);sea=sea_moments(branch,n)
    matrix=sp.zeros(nf,nf)
    for i in range(nf):
        for j in range(nf):
            matrix[i,j]=cf*tf*(q[i]**2*sea['closed']+q[j]**2*sea['external']
                               if branch=='p' else q[i]*q[j]*sea['odd'])
        matrix[i,i]+=(cf**2*q[i]**2*diagonal['CF2_Qi2']
                       +cf*nc*q[i]**2*diagonal['CF_CA_Qi2']
                       +cf*tf*nf*q[i]**2*diagonal['CF_TF_nf_Qi2']
                       +cf*tf*sum(a*a for a in q)*diagonal['CF_TF_sum_Qj2'])
    return matrix


class QuarkMixingEvaluator:
    def __init__(self,rtol=3e-13,atol=2e-14):
        expressions=sea_expressions()
        self.hpls=sorted(set().union(*(e.atoms(H) for e in expressions.values())),key=str)
        self.hpl=HPLSystem([tuple(h.args[0]) for h in self.hpls],rtol=rtol,atol=atol)
        variables=sp.symbols(f'h0:{len(self.hpls)}');replacements=dict(zip(self.hpls,variables))
        self.functions={}
        for sector,expr in expressions.items():
            assert not expr.has(DELTA_X)
            expr=expr.subs({DM:1/(1-X),DP:1/(1+X)})
            expr=expr.xreplace({z:sp.Float(z.evalf(18),18) for z in expr.atoms(sp.zeta)})
            self.functions[sector]=sp.lambdify((X,*variables),expr.xreplace(replacements),'numpy',cse=True)
        self.diagonal=MixedKernelEvaluator(rtol=rtol,atol=atol)
        self._last_x=None

    def values(self,x):
        if self._last_x!=x:
            hs=self.hpl.values(x);args=[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]
            self._last_values={name:float(f(x,*args)) for name,f in self.functions.items()}
            self._last_x=x
        return self._last_values

    def sector(self,name):
        if name not in self.functions:raise ValueError('Unknown sea sector')
        return NumericDistribution(lambda x:self.values(x)[name],0.0,0.0)

    def entry(self,branch,i,j,charges,nc=3):
        if branch not in ('p','m'):raise ValueError('Branch must be p or m')
        q=list(map(float,charges));cf=(nc*nc-1)/(2*nc);tf=0.5
        diag=self.diagonal.full(branch,q[i],q,nc) if i==j else None
        def regular(x):
            v=self.values(x)
            sea=cf*tf*(q[i]**2*v['closed']+q[j]**2*v['external'] if branch=='p'
                        else q[i]*q[j]*v['odd'])
            return sea+(diag.regular(x) if diag else 0)
        return NumericDistribution(regular,diag.delta if diag else 0,diag.plus if diag else 0)
