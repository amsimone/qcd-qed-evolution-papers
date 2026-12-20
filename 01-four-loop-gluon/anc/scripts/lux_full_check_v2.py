#!/usr/bin/env python3
"""Stronger full-sector checks, including a separate finite-conversion route."""
from functools import lru_cache
import json
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic, finite_three
from lux_full_feasibility import ZS, formal_full_poles, reduce_even_zetas
from lux_full_result import linear, split_zetas
from qed_symmetry import N, shifted


def finite_conversion_identity():
    v, poles = formal_full_poles()
    B,q0,q1,q2,c1,a1,b1,t20,t21,c3 = [v[k] for k in ['B','q0','q1','q2','c1','a1','b1','t20','t21','c3']]
    p = [v['p'+str(k)] for k in range(4)]; r = [v['r'+str(k)] for k in range(3)]
    e = s.Symbol('e'); A = 1-ZS[2]*e**2/2-ZS[3]*e**3/3
    T = [B,B*q0/e+c1+e*a1+e**2*b1,
         B*q0**2/(2*e**2)+(B*q1/2+c1*q0)/e+t20+e*t21]
    inv = [1,-q0/e,q0**2/(2*e**2)-q1/(2*e)]
    conversions = []
    for n in range(3):
        expression = 0
        for j in range(n+1):
            kernel = sum(p[k]*(j*e)**k/s.factorial(k) for k in range(4))
            kernel += e*sum(r[k]*(j*e)**k/s.factorial(k) for k in range(3))
            expression += A*kernel*T[j]*inv[n-j]/((j+1)*e)
        conversions.append(s.expand(expression).coeff(e,0))
    # Boundary of the physical four-dimensional LUX integral, with
    # coefficient evolution exp[gamma_qq*ln(1-z)]. c2=t20-a1*q0.
    source = (p[0]*c3+p[1]*(q0*(t20-a1*q0)+q1*c1+B*q2)
              +p[2]*(q0**2*c1/2+B*q0*q1)+p[3]*B*q0**3/6)
    second_route = -2*source+2*(q0*conversions[2]+q1*conversions[1]+q2*conversions[0])
    residual = s.expand(-8*poles[3][1]-second_route)
    assert residual == 0, residual
    return dict(residual='0', source=str(source), conversions=[str(c) for c in conversions],
                description='Independent organization of the same photon identity (second route).')


@lru_cache(None)
def old_full_three(name):
    path = ROOT/'external/arxiv-hep-ph-0504242v1/hepres3.h'
    body = re.search(r'^L\s+'+name+r'\s*=\s*(.*?);',path.read_text(),re.M|re.S)[1]
    rows = [row for row in body.splitlines() if re.search(r'\bcf\^3\b',row)
            and not any(re.search(r'\b'+word+r'\b',row) for word in ['ca','nf','fl11'])]
    env = dict(N=N, **{'z'+str(k): value for k,value in ZS.items()})
    def harmonic(match):
        idx = tuple(map(int,match[1].split(',')))
        argument = match[2]
        assert re.fullmatch(r'[N\d+\-\s]+', argument)
        shift = s.expand(s.sympify(argument,locals={'N':N})-N)
        assert shift.is_Integer
        key = 'h'+str(len(env)); env[key] = shifted(idx,int(shift))
        return key
    output = []
    for row in rows:
        row = re.sub(r'S\(R\(([-\d,]+)\),([^()]*)\)',harmonic,row)
        row = re.sub(r'theta\(\s*-\s*3\s*\+\s*N\s*\)','1',row)
        row = re.sub(r'delta\(\s*-\s*2\s*\+\s*N\s*\)','0',row)
        row = re.sub(r'\bcf\^3\b','1',row)
        row = re.sub(r'den\(([^()]*)\)',r'(1/(\1))',row)
        output.append(Arithmetic(row,env).parse())
    return s.expand(s.Add(*output))


def source_comparisons():
    controls = {}
    for old, new in [('c2qq3','CqF2NS'),('cLqq3','CqFLNS')]:
        residual = reduce_even_zetas(old_full_three(old)-finite_three(new))
        zetas, parts = split_zetas(residual)
        sectors = {}
        for powers, expr in parts:
            domain, values = linear(expr)
            sectors[str(powers)] = len(values)
            assert not values, (old,powers,len(values))
        controls[old] = dict(all_N_residual='0', compared_explicit_zeta_sectors=sectors)
        print(old,'full 2005/2022 general-N identity passed',flush=True)
    return controls


if __name__ == '__main__':
    record = dict(finite_conversion=finite_conversion_identity(), primary_finite_three=source_comparisons())
    folder = ROOT/'reports/lux-full-check-v2'; folder.mkdir(exist_ok=True)
    (folder/'second-route-and-sources.json').write_text(json.dumps(record,indent=2)+'\n')
    print('Full finite-conversion / UV-residue formal identity passed',flush=True)
