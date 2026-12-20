"""Complement a quark-from-gluon channel with known incoming-photon data.

The single-fermion-trace relation retains the external gauge mark:
P_(q_i+qbar_i),g + P_(q_i+qbar_i),gamma/(Nc^2-1)
equals the full one-photon colour map of the corresponding QCD channel.
The photon term here excludes additional fermion traces. The x-space
photon input is a published Nc=3 parametrization, not an exact formula.
"""

from functools import lru_cache
import sympy as sp

from hpl_numeric import HPLSystem,expand_word
from mvv_input import H,X,DM,DP,DELTA_X,integer_moment
from numeric_kernels import NumericDistribution
from photon_initiated import photon_shapes_4pi
from photon_moments import photon_coefficients
from pure_singlet_reconstruction import qcd_coeff


@lru_cache(None)
def single_trace_ms_identity():
    s,a,c,ca,t,q,eps=sp.symbols('as ae CF CA TF Qi2 epsilon')
    q0,q1,qA,g0,g1,u0,u1,v1,u2,v2,w2,b0,b1,u,v,f,h=sp.symbols(
        'q0 q1 qA g0 g1 u0 u1 v1 u2 v2 w2 b0 b1 u v f h')
    def gamma(mixed):
        gs=[sp.zeros(3) for _ in range(4)]
        gs[1][0,0]=s*c*q0+(a*q*q0 if mixed else 0)
        gs[1][1,1]=s*ca*g0;gs[1][0,1]=s*t*u0
        gs[2][0,0]=s*s*(c*c*q1+c*ca*qA)+(2*s*a*c*q*q1 if mixed else 0)
        gs[2][1,1]=s*s*ca*ca*g1
        gs[2][0,1]=s*s*t*(c*u1+ca*v1)+(s*a*t*q*u1 if mixed else 0)
        gs[3][0,1]=s**3*t*(c*c*u2+c*ca*v2+ca*ca*w2)
        if mixed:
            # Photon column rescaled by the external adjoint-state count.
            gs[1][0,2]=a*t*q*u0/c;gs[2][0,2]=s*a*t*q*u1
            gs[3][0,1]+=s*s*a*t*q*(c*u+ca*v)
            gs[3][0,2]=s*s*a*t*q*(c*f+ca*h)
        return gs
    def solve(gs):
        zs=[sp.eye(3)]
        for n in (1,2,3):
            numerator=sum((gs[k]*zs[n-k] for k in range(1,n+1)),sp.zeros(3))
            numerator-=b0*ca*s*s*zs[n-1].diff(s)
            if n>=2:numerator-=b1*ca*ca*s**3*zs[n-2].diff(s)
            zs.append(numerator.applyfunc(lambda x:sp.expand(x/(n*eps))))
        return zs
    pure,mixed=solve(gamma(False)),solve(gamma(True));rows=[]
    for n in (2,3):
        coefficient=sp.expand(pure[n][0,1]).coeff(s,n)/t
        poly=sp.Poly(coefficient,c,ca)
        mapped=(2*t*q*poly.coeff_monomial(c) if n==2 else
                t*q*(3*c*poly.coeff_monomial(c*c)+ca*poly.coeff_monomial(c*ca)))
        direct=sp.expand(mixed[n][0,1]+mixed[n][0,2]).coeff(s,n-1).coeff(a,1)
        residual=sp.expand(mapped-direct)
        higher=[sp.factor(residual.coeff(eps,-k)) for k in range(2,n+1)]
        assert all(r==0 for r in higher)
        if n==2:assert residual==0
        else:assert sp.expand(residual-t*q*(c*(3*u2-u-f)+ca*(v2-v-h))/(3*eps))==0
        rows.append({'degree':n,'higher_pole_residuals':list(map(str,higher)),
                     'simple_pole_difference':str(sp.factor(residual.coeff(eps,-1)))})
    return {'rows':rows,'scope':'One closed fermion trace; the gauge diagonals and beta functions are quenched. Additional-matter-trace forests are excluded.',
            'meaning':'The graphwise total-mark relation is compatible with noncommuting MS operator mixing; RG consistency does not by itself fix the new single pole.'}


def single_trace_qg_moment(n):
    """Return project-convention coefficients of CF TF Qi^2 and CA TF Qi^2.

    The observed distribution is q_i+qbar_i. A single-quark entry is half.
    Additional matter-trace sectors are not asserted to vanish here.
    """
    photon=photon_coefficients(n)
    u=2*integer_moment(qcd_coeff('gqg2',2,0,1),n)
    v=2*integer_moment(qcd_coeff('gqg2',1,1,1),n)
    assert sp.simplify(u-photon['q2_CF2'])==0
    return {'CF_TF_Qi2':sp.simplify(-(3*u-photon['q2_CF2'])/8),
            'CA_TF_Qi2':sp.simplify(-(v-photon['q2_CFCA'])/8)}


class QuarkFromGluonSingleTraceEvaluator:
    """Nc=3 numerical candidate with published photon-parametrization error.

    Subtraction can amplify relative errors near zeroes. This class does
    not assign a uniform relative error to the reconstructed qg function.
    """
    def __init__(self,rtol=3e-13,atol=2e-14):
        cf=sp.Rational(4,3);ca=3
        expr=sp.expand((3*cf*qcd_coeff('Pqg2',2,0,1)+ca*qcd_coeff('Pqg2',1,1,1))/8)
        assert not expr.has(DELTA_X)
        expr=expr.subs({DM:1/(1-X),DP:1/(1+X)})
        self.hpls=sorted(expr.atoms(H),key=str)
        self.hpl=HPLSystem([tuple(h.args[0]) for h in self.hpls],rtol=rtol,atol=atol)
        variables=sp.symbols(f'h0:{len(self.hpls)}')
        expr=expr.xreplace({z:sp.Float(z.evalf(18),18) for z in expr.atoms(sp.zeta)})
        self.qcd=sp.lambdify((X,*variables),expr.xreplace(dict(zip(self.hpls,variables))),'numpy',cse=True)

    def distribution(self,charge=1):
        charge=float(charge)
        def regular(x):
            hs=self.hpl.values(x);values=[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]
            # nf=0 extracts the single-trace photon NS shape; this does
            # not set the physical active-flavour count to zero.
            photon=float(photon_shapes_4pi(x,0)['NS'])
            return charge**2*(float(self.qcd(x,*values))-3*photon/64)
        return NumericDistribution(regular,0.0,0.0)
