#!/usr/bin/env python3
"""Complete maximal-Abelian gq UV residue from published DIS inputs.

Even-branch generic N>=4. N=2 must use the full removable-pole limit,
which is computed separately by lux_full_feasibility.benchmark.
"""
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import re
import time
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import bare, finite_three, Arithmetic
from harmonic_reciprocity import linearize
from lux_full_feasibility import ZS, formal_full_poles, reduce_even_zetas
from lux_full_inputs import quark
from moment_algebra import harmonic
from qed_symmetry import N, H, shifted


def linear(expr):
    if not expr.free_symbols.intersection(__import__('qed_symmetry').HARMONICS):
        domain = s.QQ.frac_field(N)
        value = domain.from_sympy(expr)
        return domain, {(): value} if value else {}
    return linearize(expr)


def integral(k, offset):
    h = [None]+[shifted((j,), offset) for j in range(1, 4)]
    numerator = [1, -h[1], h[1]**2+h[2],
                 -h[1]**3-3*h[1]*h[2]-2*h[3]][k]
    return numerator/(N+offset)


def kernel(longitudinal):
    p = [-integral(k, 1) if longitudinal else
         2*integral(k, -1)-2*integral(k, 0)+integral(k, 1) for k in range(4)]
    r = [(1 if longitudinal else -1)*integral(k, 1) for k in range(3)]
    return {**{'p'+str(k): v for k, v in enumerate(p)},
            **{'r'+str(k): v for k, v in enumerate(r)}}


@lru_cache(None)
def raw_result():
    variables, poles = formal_full_poles()
    total = s.Integer(0)
    common = {'q'+str(j): quark(j) for j in range(3)}
    for prefix, three, born in [('cF2q', 'CqF2NS', 1), ('cFLq', 'CqFLNS', 0)]:
        values = dict(common, B=s.Integer(born), c1=bare(prefix+'10', 1),
                      a1=-2*bare(prefix+'11', 1), b1=4*bare(prefix+'12', 1),
                      t20=bare(prefix+'NS20', 2), t21=-2*bare(prefix+'NS21', 2),
                      c3=finite_three(three), **kernel(not born))
        total += poles[3][1].xreplace({variables[k]: v for k, v in values.items()})
    return reduce_even_zetas(-8*total)


def full_reference(n):
    source = (ROOT/'external/arxiv-2404.09701v1/anc/FHMPVgq-anc.h' if n <= 20 else
              ROOT/'external/arxiv-2512.10783v1/anc/gij3N22.h')
    body = re.search(r'^L\s+ggq3N'+str(n)+r'\s*=\s*(.*?);', source.read_text(), re.M|re.S)[1]
    match = re.search(r'\bcf\^4\s*\*\s*\(', body)
    start = match.end()-1; level = 0
    for end in range(start, len(body)):
        if body[end] == '(': level += 1
        elif body[end] == ')': level -= 1
        if not level: break
    return Arithmetic(body[start:end+1], {'z'+str(k): v for k, v in ZS.items()}).parse()


def rows(domain, values):
    return [dict(indices=list(idx), prefactor=str(s.factor(domain.to_sympy(c))))
            for idx, c in sorted(values.items())]


def row_value(values, n):
    return sum(s.sympify(row['prefactor'], locals={'N': N}).subs(N, n)
               *s.Rational(str(harmonic(tuple(row['indices']), n))) for row in values)


def published_zeta5():
    """Independent transcription: 2404.09701 eq. (13), CF^4 block."""
    p = 2/(N-1)-2/N+1/(N+1)
    return 160*((N+2)/12-28/(N-1)-s.Rational(239, 3)/N
                +s.Rational(473, 6)/(N+1)+52/N**2+26/(N+1)**2+14*p*H((1,)))


def published_zeta4():
    """Independent CF^4 projection: 1711.05267 eq. (19).

    The outer (CA-CF) multiplies three nf-independent colour structures.
    All three, including the CF^3 block, contribute to CF^4.
    """
    d = lambda a: 1/(N+a)
    first = (88*d(1)+34*d(1)**2+6*d(1)**3-25*d(-1)-12*d(-1)**2
             -92*d(0)+50*d(0)**2-12*d(0)**3-4*d(2)
             +(24*d(0)-24*d(-1)-12*d(1))*H((1,1))
             +(12*d(-1)-12*d(0)+6*d(1))*H((2,))
             +(37*d(-1)+12*d(-1)**2-20*d(0)+10*d(1)+4*d(2))*H((1,)))
    second = (15*d(-1)-9*d(0)+s.Rational(9,2)*d(1)
              +(s.Rational(33,2)*d(1)-24*d(-1)-6*d(0)+18*d(0)**2+9*d(1)**2)*H((1,))
              +(12*d(0)-12*d(-1)-6*d(1))*H((2,))
              +(12*d(-1)-12*d(0)+6*d(1))*H((-2,))
              +(24*d(-1)-24*d(0)+12*d(1))*H((1,1)))
    third = (10*d(-1)+12*d(-1)**2+101*d(0)-50*d(0)**2+12*d(0)**3
             -s.Rational(185,2)*d(1)-34*d(1)**2-6*d(1)**3+4*d(2)
             +(26*d(0)-13*d(-1)-12*d(-1)**2-18*d(0)**2-s.Rational(53,2)*d(1)
               -9*d(1)**2-4*d(2))*H((1,))
             +(12*d(0)-12*d(-1)-6*d(1))*H((-2,)))
    return -16*(first-second+third)


def split_zetas(raw):
    """Group explicit zeta monomials without a giant inferred coefficient field."""
    zetas = [ZS[k] for k in [2, 3, 4, 5, 6]]
    groups = defaultdict(list)
    for term in s.Add.make_args(s.expand(raw)):
        powers = term.as_powers_dict()
        key = tuple(powers.get(z, 0) for z in zetas)
        assert all(k.is_Integer and k >= 0 if isinstance(k, s.Basic) else k == 0 for k in key)
        coefficient = term/s.prod(z**k for z, k in zip(zetas, key))
        assert not coefficient.free_symbols.intersection(zetas)
        groups[key].append(coefficient)
    return zetas, [(key, s.Add(*terms)) for key, terms in sorted(groups.items(), reverse=True)]


def build(folder):
    folder.mkdir(parents=True, exist_ok=True)
    if (folder/'full-result.json').exists():
        raise ValueError('Refusing to replace a completed full result; use a new output directory')
    start = time.monotonic()
    def progress(message): print(f'{time.monotonic()-start:.1f}s {message}', flush=True)
    progress('Loading full DIS and quark inputs')
    raw = raw_result()
    progress('Expanded full residue')
    zetas, parts = split_zetas(raw)
    sectors = {}
    for powers, expr in parts:
        label = 'rational' if not any(powers) else '*'.join(str(z)+(f'^{k}' if k != 1 else '')
                    for z, k in zip(zetas, powers) if k)
        progress('Reducing '+label)
        domain, values = linear(expr)
        sectors[label] = rows(domain, values)
        (folder/(label.replace('*', '_')+'.json')).write_text(json.dumps(sectors[label], indent=2)+'\n')
        progress(label+': '+str(len(values))+' harmonic terms')
    assert all(not sectors.get(label) for label in sectors if label not in ['rational', 'Z3', 'Z4', 'Z5']), sectors.keys()
    sectors = {k: v for k, v in sectors.items() if v}
    result = dict(conventions='CF^4 coefficient of gamma_gq^(3), MSbar, a_s=alpha_s/(4*pi), gamma=-Mellin(P)',
                  domain='Generic even N>=4; signed sums continued from the even branch. N=2 separately derived.',
                  sectors=sectors, known_moments={}, predictions={})
    for n in range(4, 23, 2):
        value = sum(row_value(values, n)*({'rational': 1, 'Z3': ZS[3], 'Z4': ZS[4], 'Z5': ZS[5]}[key])
                    for key, values in sectors.items())
        residual = s.expand(value-full_reference(n))
        assert residual == 0, (n, residual)
        result['known_moments'][str(n)] = dict(value=str(value), residual='0')
        progress('Exact full N='+str(n)+' control passed')
    for n in [24, 26, 28]:
        result['predictions'][str(n)] = {key: str(row_value(values, n)) for key, values in sectors.items()}
    (folder/'full-result.json').write_text(json.dumps(result, indent=2)+'\n')
    progress('Full result and predictions saved')
    return result


if __name__ == '__main__':
    build(ROOT/'reports/lux-full-v1')
