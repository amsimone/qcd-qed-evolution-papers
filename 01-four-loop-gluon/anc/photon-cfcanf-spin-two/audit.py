#!/usr/bin/env python3
"""Repeat the N=2 renormalization of the C_F C_A T_F n_f term from FORM output.

No FORM installation is needed. The script checks the recorded hashes of
the FORM inputs, reads the Laurent expansions from the reduction logs,
applies the colour weights of weights.json, repeats the renormalization
and compares with the spin-two table of the paper.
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
R = sp.Rational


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


def upto(value, power):
    value = sp.expand(value)
    return sp.expand(sum(value.coeff(EP, k)*EP**k for k in range(-8, power+1)))


def main():
    archive = zipfile.ZipFile(io.BytesIO((HERE/'reductions.zip').read_bytes()))
    read = lambda name: archive.read(name).decode()
    weights = json.loads(read('weights.json'))
    assert len(weights) == 289
    sums, raw = {}, {}
    for label, row in weights.items():
        record = json.loads(read(f'runs/{label}.json'))
        for field, part in (('trace_sha256', 'trace'), ('reduction_sha256', 'reduce')):
            source = read(f'runs/{label}-{part}.frm')
            assert source.startswith('#-\n') and hashlib.sha256(source[3:].encode()).hexdigest() == record[field], label
        raw[label] = laurent(read(f'runs/{label}-reduce.log'))
        key = (row['family'], row['kind'])
        sums[key] = sums.get(key, 0) + sp.Rational(row['colour_weight'])*raw[label]
    plain = {}
    for label, row in weights.items():
        key = (row['family'], row['kind'])
        plain[key] = plain.get(key, 0) + raw[label]

    # The two orientations of each fermion triangle are opposite (Furry).
    for family in ('O4t', 'Q3t'):
        labels = sorted(l for l in weights if l.startswith(family))
        assert all(sp.expand(raw[a]+raw[b]) == 0 for a, b in zip(labels[::2], labels[1::2]))
    # Two-loop polarization with one fermion loop: transverse in both colour factors.
    assert sp.expand(sums['pol-F', 'longitudinal']) == 0 and sp.expand(sums['pol-A', 'longitudinal']) == 0
    SA, SF = sp.expand(sums['pol-A', 'transverse']), sp.expand(sums['pol-F', 'transverse'])
    assert SA.coeff(EP, -2) == -3 and SF.coeff(EP, -2) == 0
    f0 = SF.coeff(EP, -1)
    u = sp.expand(SF*EP/f0 - 1)
    R2 = upto(sp.expand(SA*EP**2*sum((-u)**k for k in range(6)))/(f0*EP), 3)
    assert R2.coeff(EP, -1) == R(1, 2)
    # The Landau-gauge vertex graph enters with colour -1/2 relative to the C_F T_F sum.
    Av = sp.expand(sum(sp.Rational(weights[l]['colour_weight'])*raw[l] for l in ('pol-A_v-transverse',)))
    assert Av.coeff(EP, -1) == -SF.coeff(EP, -1)/2
    # One-loop gauge-plus-ghost over fermion polarization in Landau gauge, exact in epsilon.
    r1 = sp.series((14*EP**2 - 37*EP + 26)/(16*(EP - 1)), EP, 0, 7).removeO()

    def get(family, kinds, weighted=True):
        table = sums if weighted else plain
        return sp.expand(sum(table.get((family, kind), 0) for kind in kinds))
    P = lambda family, weighted=True: get(family, ('photon',), weighted)
    Vx = lambda family, weighted=True: sp.expand(get(family, ('vertex',), weighted) - get(family, ('sail',), weighted))
    Fd = lambda family, weighted=True: get(family, ('field',), weighted)

    def assemble(fn, names):
        o2, ob, occ, os_, o4b, o4s, o4t, obb, op = names
        cA = fn(occ) + fn(os_) + r1*fn(ob)
        cAn = fn(o4b) + fn(o4s) + fn(o4t) + 2*r1*fn(obb) + R2*fn(op)
        return fn(o2, False), fn(ob), sp.expand(cA), sp.expand(cAn)
    photon_names = ('O2', 'O3b', 'O3cc', 'O3s', 'O4b', 'O4s', 'O4t', 'O4bb', 'O4p')
    quark_names = ('Q1', 'Qb', 'Q2', 'Q2s', 'Q3b', 'Q3s', 'Q3t', 'Qbb', 'Q3p')

    a, C, n, A = sp.symbols('a C n A')
    c, cA = R(4, 3)/EP, -R(11, 3)/EP
    Za = 1 + (n*c + A*cA)*a + n*A*(2*c*cA + R(10, 3)/EP)*a**2
    aB = a*Za

    def trunc(expr):
        expr = sp.expand(expr)
        out = sp.S.Zero
        for k in range(4):
            part = expr.coeff(a, k)
            for i in (0, 1):
                for j in (0, 1):
                    out += a**k*A**i*n**j*part.coeff(A, i).coeff(n, j)
        return sp.expand(out)

    def series(parts, lowest=0):
        x1, xn, xA, xAn = parts
        return trunc(lowest + aB*C*x1 + aB**2*(C*n*xn + C*A*xA) + aB**3*C*A*n*xAn)
    Om = series(assemble(P, photon_names), P('O1'))
    G = series(assemble(Vx, quark_names))
    F = series(assemble(Fd, quark_names))
    mono = {'1': (0, 0, 0, 0), 'C': (1, 1, 0, 0), 'Cn': (2, 1, 1, 0), 'CA': (2, 1, 0, 1), 'CAn': (3, 1, 1, 1)}

    def coefficient(expr, key):
        k, i, j, l = mono[key]
        return sp.expand(expr).coeff(a, k).coeff(C, i).coeff(n, j).coeff(A, l)

    def solve(condition, unknowns):
        found = {}
        for key, symbol in unknowns:
            rest = coefficient(trunc(condition.subs(found)), key)
            assert sp.expand(rest.coeff(symbol, 1)) == 1
            found[symbol] = -pole(rest.subs(symbol, 0))
        return found
    yb, yA, y3, q1, qb, qA, q3, z1, z2, z3b, z3A, z4 = sp.symbols('yb yA y3 q1 qb qA q3 z1 z2 z3b z3A z4')
    Z2 = 1 + a**2*(C*n*yb + C*A*yA) + a**3*C*A*n*y3
    Zqq = 1 + a*C*q1 + a**2*(C*n*qb + C*A*qA) + a**3*C*A*n*q3
    Zg = z1 + a*C*z2 + a**2*(C*n*z3b + C*A*z3A) + a**3*C*A*n*z4
    Z2 = Z2.subs(solve(Z2*(1 - F), [('Cn', yb), ('CA', yA), ('CAn', y3)]))
    vq = solve(Zqq*Z2*(1 + G), [('C', q1), ('Cn', qb), ('CA', qA), ('CAn', q3)])
    Zqq = Zqq.subs(vq)
    vg = solve(Z2*(Om + Zg*(1 + G)), [('1', z1), ('C', z2), ('Cn', z3b), ('CA', z3A), ('CAn', z4)])
    Zg = Zg.subs(vg)

    z3 = sp.zeta(3)
    # Published QCD non-singlet anomalous dimensions at N=2, two and three loops.
    assert 2*vq[qA].coeff(EP, -1) == R(376, 27)
    assert sp.expand(3*vq[q3].coeff(EP, -1) - (-R(6256, 243) - R(128, 3)*z3)) == 0
    # Three-loop photon moments of the companion paper, C_F C_A and C_F T_F n_f.
    assert sp.expand(-3*vg[z3A].coeff(EP, -1)/8 - (R(7469, 1944) - 8*z3)) == 0
    assert -3*vg[z3b].coeff(EP, -1)/8 == -R(439, 486)
    beta = sp.series(-EP*a*Za/(Za + a*sp.diff(Za, a)), a, 0, 4).removeO()
    gq = trunc(sp.series(beta*sp.diff(Zqq, a)/Zqq, a, 0, 4).removeO())
    gg = trunc(sp.series((beta*sp.diff(Zg, a) - EP*Zg)/Zqq, a, 0, 4).removeO())
    assert all(pole(coefficient(gq, k)) == 0 for k in mono if k != '1')
    assert all(pole(coefficient(gg, k)) == 0 for k in mono)
    simple = sp.expand(vg[z4].coeff(EP, -1))
    assert simple.coeff(sp.pi, 2) == 0
    print('Polarization, Furry, QCD controls, pole cancellation and zeta(2) cancellation verified.')
    moment = sp.expand(-4*simple/16)
    print('Z31 =', vg[z4])
    print('Direct moment:', moment)
    table = R(8375, 8748) + R(1024, 81)*z3 - R(80, 9)*sp.zeta(4)
    assert sp.simplify(moment - table) == 0
    print('The direct moment equals the C_F C_A T_F n_f entry of the spin-two table.')


if __name__ == '__main__':
    main()
