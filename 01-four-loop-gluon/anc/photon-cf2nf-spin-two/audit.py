#!/usr/bin/env python3
"""Repeat the N=2 renormalization from the FORM output in reductions.zip.

No FORM installation is needed. The script checks the recorded hashes
of the FORM inputs, reads the Laurent expansions from the logs and
solves three finiteness conditions order by order, with bookkeeping
symbols C for C_F and n for T_F n_f. The comparison with the value from
the structure-function route comes last.
"""
import hashlib
import io
import json
import re
import zipfile
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
EP = sp.Symbol('ep')
ZETA = {sp.Symbol(f'z{k}'): sp.zeta(k) for k in range(2, 8)}


def laurent(log):
    text = re.sub(r'\s+', '', re.search(r'^\s*F\s*=\s*(.*?);', log, re.M | re.S)[1])
    total = sp.S.Zero
    for monomial in re.split(r'(?<!\^)(?=[+-])', text):
        if not monomial or monomial == '0':
            continue
        coefficient = Fraction(-1 if monomial.startswith('-') else 1)
        factors = []
        for token in monomial.lstrip('+-').split('*'):
            if re.fullmatch(r'\d+(?:/\d+)?', token):
                coefficient *= Fraction(token)
                continue
            name, power, denominator = re.fullmatch(r'(ep|z\d)(?:\^(-?\d+))?(?:/(\d+))?', token).groups()
            coefficient /= int(denominator or 1)
            factors.append(sp.Symbol(name)**int(power or 1))
        total += sp.Rational(coefficient.numerator, coefficient.denominator)*sp.Mul(*factors)
    return sp.expand(total.xreplace(ZETA))


def pole(value):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(value)) if t.as_powers_dict().get(EP, 0) < 0))


def main():
    archive = zipfile.ZipFile(io.BytesIO((HERE/'reductions.zip').read_bytes()))
    read = lambda name: archive.read(name).decode()
    sums, count = {}, 0
    for name in sorted(n for n in archive.namelist() if n.startswith('runs/') and n.endswith('.json')):
        label = name[5:-5]
        row = json.loads(read(name))
        for key, part in (('trace_sha256', 'trace'), ('reduction_sha256', 'reduce')):
            source = read(f'runs/{label}-{part}.frm')
            assert source.startswith('#-\n') and hashlib.sha256(source[3:].encode()).hexdigest() == row[key], label
        family = label.rsplit('-', 1)[0]
        kind = row['spec'].get('kind', 'field') if family.startswith('Q') else 'photon'
        sums[family, kind] = sums.get((family, kind), 0) + laurent(read(f'runs/{label}-reduce.log'))
        count += 1
    assert count == 179
    photon = lambda *names: sp.expand(sum(sums[k, 'photon'] for k in names))
    vertex = lambda *names: sp.expand(sum(sums[k, 'vertex'] - sums[k, 'sail'] for k in names))
    field = lambda *names: sp.expand(sum(sums[k, 'field'] for k in names))
    assert field('Q1') == 0

    a, C, n = sp.symbols('a C n')
    Za = 1 + n*sp.Rational(4, 3)/EP*a + n*C*2/EP*a**2
    aB = a*Za

    def trunc(expr):
        expr = sp.expand(expr)
        return sp.expand(sum(a**k*(expr.coeff(a, k).coeff(n, 0) + n*expr.coeff(a, k).coeff(n, 1)) for k in range(4)))

    Om = trunc(photon('O1') + aB*C*photon('O2') + aB**2*(C**2*photon('O3cc') + C*n*photon('O3b'))
               + aB**3*C**2*n*photon('O4b', 'O4p'))
    G = trunc(aB*C*vertex('Q1') + aB**2*(C**2*vertex('Q2') + C*n*vertex('Qb')) + aB**3*C**2*n*vertex('Q3b', 'Q3p'))
    F = trunc(aB**2*(C**2*field('Q2') + C*n*field('Qb')) + aB**3*C**2*n*field('Q3b', 'Q3p'))
    mono = {'1': (0, 0, 0), 'C': (1, 1, 0), 'CC': (2, 2, 0), 'Cn': (2, 1, 1), 'CCn': (3, 2, 1)}

    def coefficient(expr, key):
        k, i, j = mono[key]
        return sp.expand(expr).coeff(a, k).coeff(C, i).coeff(n, j)

    def solve(condition, unknowns):
        values = {}
        for key, symbol in unknowns:
            rest = coefficient(trunc(condition.subs(values)), key)
            assert sp.expand(rest.coeff(symbol, 1)) == 1
            values[symbol] = -pole(rest.subs(symbol, 0))
        return values

    y2, yb, y3, q1, q2, qb, q3, z1, z2, z3c, z3b, z4 = sp.symbols('y2 yb y3 q1 q2 qb q3 z1 z2 z3c z3b z4')
    Z2 = 1 + a**2*(C**2*y2 + C*n*yb) + a**3*C**2*n*y3
    Zqq = 1 + a*C*q1 + a**2*(C**2*q2 + C*n*qb) + a**3*C**2*n*q3
    Zg = z1 + a*C*z2 + a**2*(C**2*z3c + C*n*z3b) + a**3*C**2*n*z4
    Z2 = Z2.subs(solve(Z2*(1 - F), [('CC', y2), ('Cn', yb), ('CCn', y3)]))
    vq = solve(Zqq*Z2*(1 + G), [('C', q1), ('CC', q2), ('Cn', qb), ('CCn', q3)])
    Zqq = Zqq.subs(vq)
    vg = solve(Z2*(Om + Zg*(1 + G)), [('1', z1), ('C', z2), ('CC', z3c), ('Cn', z3b), ('CCn', z4)])
    Zg = Zg.subs(vg)

    # Lower orders: published QCD moments and the three-loop photon moments of the companion paper.
    z3 = sp.zeta(3)
    assert vq[q1] == sp.Rational(8, 3)/EP and vg[z1] == -sp.Rational(8, 3)/EP
    assert 2*vq[q2].coeff(EP, -1) == -sp.Rational(112, 27) and 2*vq[qb].coeff(EP, -1) == -sp.Rational(128, 27)
    assert sp.expand(-3*vg[z3c].coeff(EP, -1)/8 - (sp.Rational(16, 3)*z3 - sp.Rational(70, 243))) == 0
    assert -3*vg[z3b].coeff(EP, -1)/8 == -sp.Rational(439, 486)
    print('Lower orders verified.')

    # Gate 1: three-loop QCD non-singlet CF^2 TF nf moment at N=2.
    assert sp.expand(3*vq[q3].coeff(EP, -1) - (-sp.Rational(6824, 243) + sp.Rational(128, 3)*z3)) == 0
    print('Gate 1: QCD control verified.')

    # Gate 2: all poles cancel in the anomalous dimensions.
    beta = sp.series(-EP*a*Za/(Za + a*sp.diff(Za, a)), a, 0, 4).removeO()
    gq = trunc(sp.series(beta*sp.diff(Zqq, a)/Zqq, a, 0, 4).removeO())
    gg = trunc(sp.series((beta*sp.diff(Zg, a) - EP*Zg)/Zqq, a, 0, 4).removeO())
    assert all(pole(coefficient(gq, k)) == 0 for k in ('C', 'CC', 'Cn', 'CCn'))
    assert all(pole(coefficient(gg, k)) == 0 for k in mono)
    print('Gate 2: pole cancellation verified.')

    simple = sp.expand(vg[z4].coeff(EP, -1))
    assert simple.coeff(sp.pi, 2) == 0
    print('No zeta(2) in the simple pole.')
    moment = sp.expand(-4*simple/16)
    target = -sp.Rational(18025, 2916) - sp.Rational(560, 81)*z3 + sp.Rational(64, 9)*sp.zeta(4)
    print('Z4 =', vg[z4])
    print('Direct moment:', moment)
    assert sp.simplify(moment - target) == 0
    print('Agrees with the structure-function value.')


if __name__ == '__main__':
    main()
