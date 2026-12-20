#!/usr/bin/env python3
"""Formal pole structure of the full CF4 residue and the N=2 benchmark.

benchmark() derives G(2) from the printed N=2 coefficient functions and
compares it with the published moment; no zeta3 projection is used.
"""
from functools import lru_cache
from math import factorial
import json
from pathlib import Path
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import bare, Z, paper_special_three, Arithmetic
from qed_symmetry import N, HARMONICS
from moment_algebra import harmonic

ZS = {**Z, 4: s.Symbol('Z4'), 6: s.Symbol('Z6')}


def reduce_even_zetas(expr):
    return s.expand(s.expand(expr).subs(ZS[2]**2, s.Rational(5, 2)*ZS[4]))


def depth_one_jet(idx, order, x):
    result = s.Rational(str(harmonic(idx, 2)))
    if not order: return result
    if len(idx) != 1: raise ValueError('A nested sum occurs with a removable pole: '+str(idx))
    a = idx[0]; r = abs(a)
    for k in range(1, order+1):
        z = ZS[r+k]
        if a > 0:
            c = (-1)**(k+1)*s.rf(r, k)/factorial(k)*(z-s.Rational(str(harmonic((r+k,), 2))))
        else:
            c = (-1)**k*s.rf(r, k)/factorial(k)*((1-s.Rational(1, 2)**(r+k-1))*z-1+s.Rational(1, 2)**(r+k))
        result += c*x**k
    return result


@lru_cache(None)
def full_special_two(label, loops):
    expr = bare(label, loops); atoms = sorted(expr.free_symbols & HARMONICS.keys(), key=str)
    gens = atoms+[ZS[2], ZS[3], ZS[5]]; domain = s.QQ.frac_field(N)
    poly = s.Poly(expr, *gens, domain=domain)
    x = s.Symbol('x'); total = s.Integer(0); residues = {1: s.Integer(0), 2: s.Integer(0)}
    for powers, raw in poly.rep.to_dict().items():
        num, den = s.fraction(s.cancel(domain.to_sympy(raw))); den = s.Poly(den, N); pole = 0
        while den.eval(2) == 0:
            den = den.exquo(s.Poly(N-2, N)); pole += 1
        if pole > 2: raise ValueError('Unexpected pole order')
        regular = num/den.as_expr()
        rjet = sum(s.diff(regular, N, k).subs(N, 2)/factorial(k)*x**k for k in range(pole+1))
        hjet = s.prod(z**k for z, k in zip(gens[-3:], powers[-3:]))
        for atom, power in zip(atoms, powers):
            if power: hjet *= depth_one_jet(HARMONICS[atom], pole, x)**power
        term = s.expand(rjet*hjet)
        total += term.coeff(x, pole)
        for degree in range(1, pole+1): residues[degree] += term.coeff(x, pole-degree)
    assert all(s.cancel(reduce_even_zetas(v)) == 0 for v in residues.values()), residues
    return s.cancel(reduce_even_zetas(total))


@lru_cache(None)
def formal_full_poles():
    e = s.Symbol('e')
    B, q0, q1, q2, c1, a1, b1, t20, t21, c3 = s.symbols('B q0 q1 q2 c1 a1 b1 t20 t21 c3')
    p = s.symbols('p0:4'); r = s.symbols('r0:3')
    T = [B, B*q0/e+c1+e*a1+e**2*b1,
         B*q0**2/(2*e**2)+(B*q1/2+c1*q0)/e+t20+e*t21]
    T.append(B*q0**3/(6*e**3)+(B*q0*q1+c1*q0**2)/(2*e**2)
             +(B*q2/3+c1*q1/2+q0*t20-a1*q0**2/2)/e
             +c3+q0*t21+a1*q1/2-b1*q0**2/2)
    inverse = [1, -q0/e, q0**2/(2*e**2)-q1/(2*e),
               -q0**3/(6*e**3)+q0*q1/(2*e**2)-q2/(3*e)]
    def kernel(j):
        return sum(p[k]*(j*e)**k/factorial(k) for k in range(4))+e*sum(r[k]*(j*e)**k/factorial(k) for k in range(3))
    A = 1-ZS[2]*e**2/2-ZS[3]*e**3/3
    poles = []
    for n in range(4):
        expression = s.expand(A*sum(kernel(j)*T[j]*inverse[n-j]/((j+1)*e) for j in range(n+1)))
        poles.append({k: expression.coeff(e, -k) for k in range(1, n+2)})
    for n in range(1, 4):
        for k in range(1, n+1):
            residual = (n+1)*poles[n][k+1]+sum(poles[j].get(k, 0)*[q0, q1, q2][n-j-1] for j in range(n))
            assert s.expand(residual) == 0, (n, k, residual)
    symbols = {str(v): v for v in [B, q0, q1, q2, c1, a1, b1, t20, t21, c3]+list(p)+list(r)}
    return symbols, poles


def logarithmic_integral(m, k):
    """Integral z^(m-1)*log(1-z)^k via the exact integer-m beta function."""
    x = s.Symbol('x'); beta = factorial(m-1)/s.prod(j+x for j in range(1, m+1))
    return s.diff(beta, x, k).subs(x, 0)


def channel_kernel(at_n, longitudinal=False):
    if longitudinal:
        return ([-logarithmic_integral(at_n+1, k) for k in range(4)],
                [logarithmic_integral(at_n+1, k) for k in range(3)])
    return ([2*logarithmic_integral(at_n-1, k)-2*logarithmic_integral(at_n, k)+logarithmic_integral(at_n+1, k) for k in range(4)],
            [-logarithmic_integral(at_n+1, k) for k in range(3)])


def benchmark():
    variables, poles = formal_full_poles(); total = s.Integer(0); inputs = {}
    for prefix, three, B in [('cF2q', 'c2qq3', 1), ('cFLq', 'cLqq3', 0)]:
        pars = dict(B=s.Integer(B), q0=s.Rational(8, 3), q1=-s.Rational(112, 27),
                    q2=-s.Rational(560, 243)+s.Rational(128, 3)*ZS[3],
                    c1=full_special_two(prefix+'10', 1),
                    a1=-2*full_special_two(prefix+'11', 1), b1=4*full_special_two(prefix+'12', 1),
                    t20=full_special_two(prefix+'NS20', 2), t21=-2*full_special_two(prefix+'NS21', 2),
                    c3=paper_special_three(three))
        p, r = channel_kernel(2, longitudinal=not bool(B))
        pars.update({'p'+str(k): v for k, v in enumerate(p)})
        pars.update({'r'+str(k): v for k, v in enumerate(r)})
        total += poles[3][1].xreplace({variables[k]: v for k, v in pars.items()})
        inputs[prefix] = {k: str(v) for k, v in pars.items()}
    derived = s.cancel(reduce_even_zetas(-8*total))
    source = ROOT/'external/arxiv-2404.09701v1/anc/FHMPVgq-anc.h'
    text = source.read_text(); body = re.search(r'L\s+ggq3N2\s*=\s*(.*?);', text, re.S)[1]
    target = re.search(r'cf\^4\s*\*\s*\((.*?)\)', body, re.S)[1]
    reference = Arithmetic(target, {'z3': ZS[3], 'z4': ZS[4], 'z5': ZS[5]}).parse()
    residual = s.expand(derived-reference)
    assert residual == 0, residual
    return dict(scope='Known N=2 benchmark for feasibility of the complete CF4 extension; no new all-N full-sector result.',
                complete_CF4_all_N_established=False, N=2, derived=str(derived), reference=str(reference),
                full_residual='0', inputs=inputs,
                formal_general_N_simple_pole=str(poles[3][1]),
                all_full_pole_RGE_residuals='0', pure_zeta3_projection_used=False)


if __name__ == '__main__':
    folder = ROOT/'reports/lux-extension-feasibility-v1'; folder.mkdir(exist_ok=True)
    path = folder/'full-N2-benchmark.json'
    if path.exists(): raise ValueError('Refusing to replace the full-sector pilot')
    result = benchmark(); path.write_text(json.dumps(result, indent=2)+'\n')
    print(result['scope'], flush=True)
    print('Full derived coefficient:', result['derived'], flush=True)
    print('Exact full-moment residual:', result['full_residual'], flush=True)
