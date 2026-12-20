#!/usr/bin/env python3
"""Polarized maximal-Abelian LUX construction; lower-loop controls first."""
from collections import defaultdict
from functools import lru_cache
from math import factorial
import argparse
import json
import sympy as s
from direct_abelian import ROOT
from qed_symmetry import N, HARMONICS
from lux_full_feasibility import ZS, reduce_even_zetas
from lux_full_result import linear, integral, rows, row_value
from lux_polarized_inputs import published, bare, finite, finite_conversion

OUT=ROOT/'reports/lux-polarized-v1'


@lru_cache(None)
def formal():
    e=s.Symbol('e')
    q0,q1,q2,c1,a1,b1,t20,t21,c3=s.symbols('q0 q1 q2 c1 a1 b1 t20 t21 c3')
    p=s.symbols('p0:4');r=s.symbols('r0:3')
    T=[1,q0/e+c1+e*a1+e**2*b1,
       q0**2/(2*e**2)+(q1/2+c1*q0)/e+t20+e*t21]
    T.append(q0**3/(6*e**3)+(q0*q1+c1*q0**2)/(2*e**2)
             +(q2/3+c1*q1/2+q0*t20-a1*q0**2/2)/e
             +c3+q0*t21+a1*q1/2-b1*q0**2/2)
    inverse=[1,-q0/e,q0**2/(2*e**2)-q1/(2*e),
             -q0**3/(6*e**3)+q0*q1/(2*e**2)-q2/(3*e)]
    def kernel(j):
        return sum(p[k]*(j*e)**k/factorial(k) for k in range(4))+sum(e**a for a in range(1,4))*sum(r[k]*(j*e)**k/factorial(k) for k in range(3))
    A=1-ZS[2]*e**2/2-ZS[3]*e**3/3
    poles=[]
    for n in range(4):
        value=s.expand(A*sum(kernel(j)*T[j]*inverse[n-j]/((j+1)*e) for j in range(n+1)))
        poles.append({k:value.coeff(e,-k) for k in range(1,n+2)})
    for n in range(1,4):
        for k in range(1,n+1):
            assert s.expand((n+1)*poles[n][k+1]+sum(poles[j].get(k,0)*[q0,q1,q2][n-j-1] for j in range(n)))==0
    env={str(v):v for v in [q0,q1,q2,c1,a1,b1,t20,t21,c3]+list(p)+list(r)}
    return env,poles


@lru_cache(None)
def inputs():
    values={'q'+str(k):-published('qq',k) for k in range(3)}
    values.update(c1=bare('cg1q10',1),a1=-2*bare('cg1q11',1),b1=4*bare('cg1q12',1),
                  t20=bare('cg1qNS20',2),t21=-2*bare('cg1qNS21',2))
    values.update({'p'+str(k):2*integral(k,0)-integral(k,1) for k in range(4)})
    values.update({'r'+str(k):2*integral(k,0)-2*integral(k,1) for k in range(3)})
    return values


@lru_cache(None)
def larin(n):
    variables,poles=formal();values=dict(inputs())
    if n==3:values['c3']=finite(3,'Larin')
    return reduce_even_zetas(-2*(n+1)*poles[n][1].xreplace({variables[k]:v for k,v in values.items()}))


@lru_cache(None)
def standard(n):
    # Only the qq entry of the standard finite matrix is nontrivial in
    # this colour sector. Thus gamma_gq^M = gamma_gq^L / Zqq.
    z=finite_conversion(n) if n>=2 else [1,-8/(N*(N+1))]
    return s.expand(larin(n)-sum(standard(j)*z[n-j] for j in range(n)))


def exact_linear_zero(expr):
    expr=reduce_even_zetas(expr)
    for powers,c in s.Poly(expr,ZS[2],ZS[3],ZS[4],ZS[5],domain='EX').terms():
        if linear(c)[1]:return False
    return True


def controls():
    OUT.mkdir(exist_ok=True)
    records=[]
    for n in range(3):
        print('Polarized lower-loop comparison',n+1,flush=True)
        value=standard(n); residual=value+published('gq',n)
        passed=exact_linear_zero(residual)
        print('all-N residual zero:',passed,flush=True)
        detail={}
        if not passed:
            for number in [3,5,7]:
                subs={a:s.Rational(str(__import__('moment_algebra').harmonic(idx,number))) for a,idx in HARMONICS.items()}
                detail[str(number)]=str(s.cancel(residual.xreplace(subs).subs(N,number)))
        records.append(dict(loops=n+1,all_N_residual='0' if passed else 'NONZERO',sample_residuals=detail))
    record=dict(convention='gamma=-Mellin(P), a_s=alpha_s/(4*pi), odd-N branch',lower_loop_controls=records,
                kernel='2-z + 2*epsilon*(1-z)/(1-epsilon), after g1 Born factor 1/2',
                LUX_source='1708.01256v2 eq. (6.13b)',scheme_source='1409.5131v1 Appendix A and 2208.14325v1 Nspace.m')
    (OUT/'lower-loop-controls.json').write_text(json.dumps(record,indent=2)+'\n')
    assert all(row['all_N_residual']=='0' for row in records),record
    return record


def build():
    controls()
    value=reduce_even_zetas(standard(3))
    print('Linearizing polarized four-loop result',flush=True)
    sectors={}
    poly=s.Poly(value,ZS[2],ZS[3],ZS[4],ZS[5],domain='EX')
    for powers,c in poly.terms():
        name='*'.join('Z'+str(k)+(('^'+str(p)) if p>1 else '') for k,p in zip([2,3,4,5],powers) if p) or 'rational'
        domain,result=linear(c)
        if result:sectors[name]=rows(domain,result)
        print(name,len(result),flush=True)
    record=dict(convention='CF4 stripped from gamma_gq^(3); a_s=alpha_s/(4*pi); gamma=-Mellin(P); standard M MSbar scheme',
                domain='generic odd N >= 3; N=1 requires a separate removable-pole analysis',sectors=sectors,
                construction='polarized photon operator relation, through epsilon^3, with finite qq scheme conversion')
    record['predictions']={str(n):{key:str(s.factor(row_value(v,n))) for key,v in sectors.items()} for n in [3,5,7,9,11]}
    (OUT/'full-result.json').write_text(json.dumps(record,indent=2)+'\n')
    lines=['* CF^4 stripped; standard polarized M scheme; a_s=alpha_s/(4*pi).',
           '* gamma=-Mellin(P). Odd-N branch, generic N>=3.', 'L Dggq3CF4 =']
    for name,values in sectors.items():
        z='1' if name=='rational' else name.lower()
        for row in values:
            idx=row['indices'];h='S(R('+','.join(map(str,idx))+'),N)' if idx else '1'
            lines.append(' + ('+row['prefactor'].replace('**','^')+')*'+z+'*'+h)
    lines.append(';')
    (OUT/'Dggq3-CF4.h').write_text('\n'.join(lines)+'\n')
    print('Polarized result saved:',sum(map(len,sectors.values())),'terms',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['controls','build']);args=parser.parse_args()
    {'controls':controls,'build':build}[args.action]()
