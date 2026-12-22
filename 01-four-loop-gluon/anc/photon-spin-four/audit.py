#!/usr/bin/env python3
"""Repeat the N=4 renormalization of three colour terms from FORM output.

Sectors: C_F^2 T_F n_f and C_F T_F^2 n_f^2 of source A, and
C_F T_F^2 n_f of source B. No FORM installation is needed. The script
checks the recorded hashes of the FORM trace inputs and of the
reduction inputs, reads the Laurent expansions from the logs, repeats
the renormalization, and finally compares with the general-N
expressions in ../Pgamma31-N.frm evaluated at N=4.
"""
import hashlib
import io
import json
import re
import zipfile
from fractions import Fraction
from functools import lru_cache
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


@lru_cache(None)
def harmonic(indices, n):
    if not indices:
        return Fraction(1)
    head, rest = indices[0], indices[1:]
    return sum(Fraction((-1)**k if head < 0 else 1, k**abs(head))*harmonic(rest, k) for k in range(1, n+1))


def general_formula(name, n=4):
    body = re.search(r'^L '+name+r' =(.*?);', (HERE.parent/'Pgamma31-N.frm').read_text(), re.M | re.S)[1]
    body = re.sub(r'S\(R\(([-0-9,]*)\),N\)',
                  lambda m: '('+str(harmonic(tuple(int(i) for i in m[1].split(',')), n))+')', body)
    body = re.sub(r'den\(([^()]*)\)', r'(1/(\1))', body).replace('^', '**')
    return sp.expand(sp.sympify(re.sub(r'\s+', '', body),
                                locals={'N': sp.Integer(n), 'z3': sp.zeta(3), 'z4': sp.zeta(4), 'z5': sp.zeta(5)}))


def load(archive, folder, key):
    read = lambda name: archive.read(name).decode()
    sums, count = {}, 0
    for name in sorted(n for n in archive.namelist() if n.startswith(folder+'/') and n.endswith('.json')):
        label = name[len(folder)+1:-5]
        row = json.loads(read(name))
        for field, part in (('trace_sha256', 'trace'), ('reduction_sha256', 'reduce')):
            source = read(f'{folder}/{label}-{part}.frm')
            assert source.startswith('#-\n') and hashlib.sha256(source[3:].encode()).hexdigest() == row[field], label
        k = key(label, row)
        sums[k] = sums.get(k, 0) + laurent(read(f'{folder}/{label}-reduce.log'))
        count += 1
    return sums, count


def source_a(archive):
    sums, count = load(archive, 'runs-A', lambda label, row: (label.rsplit('-', 1)[0], row['kind']))
    assert count == 205
    get = lambda k, kind: sums.get((k, kind), sp.S.Zero)
    photon = lambda *names: sp.expand(sum(get(k, 'photon') for k in names))
    vertex = lambda *names: sp.expand(sum(get(k, 'vertex') - get(k, 'sail') + get(k, 'contact') for k in names))
    field = lambda *names: sp.expand(sum(get(k, 'field') for k in names))
    assert field('Q1') == 0
    a, C, n = sp.symbols('a C n')
    c = R(4, 3)/EP
    Za = 1 + n*c*a + (n**2*c**2 + n*C*2/EP)*a**2
    aB = a*Za

    def trunc(expr):
        expr = sp.expand(expr)
        return sp.expand(sum(a**k*sum(n**j*expr.coeff(a, k).coeff(n, j) for j in range(3)) for k in range(4)))

    Om = trunc(photon('O1') + aB*C*photon('O2') + aB**2*(C**2*photon('O3cc') + C*n*photon('O3b'))
               + aB**3*(C**2*n*photon('O4b', 'O4p') + C*n**2*photon('O4bb')))
    G = trunc(aB*C*vertex('Q1') + aB**2*(C**2*vertex('Q2', 'Q2c') + C*n*vertex('Qb'))
              + aB**3*(C**2*n*vertex('Q3b', 'Q3bc', 'Q3p') + C*n**2*vertex('Qbb')))
    F = trunc(aB**2*(C**2*field('Q2') + C*n*field('Qb'))
              + aB**3*(C**2*n*field('Q3b', 'Q3p') + C*n**2*field('Qbb')))
    mono = {'1': (0, 0, 0), 'C': (1, 1, 0), 'CC': (2, 2, 0), 'Cn': (2, 1, 1), 'CCn': (3, 2, 1), 'Cnn': (3, 1, 2)}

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

    y2, yb, y3, y3n, q1, q2, qb, q3, q3n, z1, z2, z3c, z3b, z4, z4n = sp.symbols(
        'y2 yb y3 y3n q1 q2 qb q3 q3n z1 z2 z3c z3b z4 z4n')
    Z2 = 1 + a**2*(C**2*y2 + C*n*yb) + a**3*(C**2*n*y3 + C*n**2*y3n)
    Zqq = 1 + a*C*q1 + a**2*(C**2*q2 + C*n*qb) + a**3*(C**2*n*q3 + C*n**2*q3n)
    Zg = z1 + a*C*z2 + a**2*(C**2*z3c + C*n*z3b) + a**3*(C**2*n*z4 + C*n**2*z4n)
    Z2 = Z2.subs(solve(Z2*(1 - F), [('CC', y2), ('Cn', yb), ('CCn', y3), ('Cnn', y3n)]))
    vq = solve(Zqq*Z2*(1 + G), [('C', q1), ('CC', q2), ('Cn', qb), ('CCn', q3), ('Cnn', q3n)])
    Zqq = Zqq.subs(vq)
    vg = solve(Z2*(Om + Zg*(1 + G)), [('1', z1), ('C', z2), ('CC', z3c), ('Cn', z3b), ('CCn', z4), ('Cnn', z4n)])
    Zg = Zg.subs(vg)

    # Published QCD non-singlet anomalous dimensions at N=4 and the three-loop photon moments
    # of the companion paper.
    z3 = sp.zeta(3)
    assert vq[q1] == R(157, 30)/EP and vg[z1] == -R(11, 15)/EP
    assert 2*vq[qb].coeff(EP, -1) == -R(13271, 1350)
    assert -3*vg[z3b].coeff(EP, -1)/8 == -R(5490191, 9720000)
    assert sp.expand(-3*vg[z3c].coeff(EP, -1)/8 - (-R(110687611, 48600000) + R(236, 75)*z3)) == 0
    assert sp.expand(3*vq[q3].coeff(EP, -1) - (-R(165237563, 2430000) + R(1256, 15)*z3)) == 0
    assert 3*vq[q3n].coeff(EP, -1) == -R(384277, 60750)
    beta = sp.series(-EP*a*Za/(Za + a*sp.diff(Za, a)), a, 0, 4).removeO()
    gq = trunc(sp.series(beta*sp.diff(Zqq, a)/Zqq, a, 0, 4).removeO())
    gg = trunc(sp.series((beta*sp.diff(Zg, a) - EP*Zg)/Zqq, a, 0, 4).removeO())
    assert all(pole(coefficient(gq, k)) == 0 for k in mono if k != '1')
    assert all(pole(coefficient(gg, k)) == 0 for k in mono)
    simple = {'PACF2TFNFN': sp.expand(vg[z4].coeff(EP, -1)), 'PACFTF2NF2N': sp.expand(vg[z4n].coeff(EP, -1))}
    assert all(v.coeff(sp.pi, 2) == 0 for v in simple.values())
    print('Source A: QCD controls, pole cancellation and zeta(2) cancellation verified.')
    return {k: sp.expand(-4*v/16) for k, v in simple.items()}


def source_b(archive):
    sums, count = load(archive, 'runs-B', lambda label, row: label.rsplit('-', 1)[0])
    assert count == 24
    A1, A2, S2, S3, P3, P4 = (sp.expand(sums[k]) for k in ('A1', 'A2', 'S2', 'S3', 'P3', 'P4'))
    c = R(4, 3)/EP
    z1 = -pole(A1)
    assert z1 == -R(11, 15)/EP
    # Literature inputs at N=4: the one-loop quark-from-gluon counterterm (T_F stripped) and the
    # mixed two-loop photon-from-gluon counterterm (T_F sum_i e_i^2 stripped).
    Zqg1 = -R(11, 15)/EP
    Zgam_g = R(2951, 9000)/EP + R(121, 450)/EP**2
    Zint3 = -pole(P3 + z1*S2 + Zgam_g*A1)
    assert -3*Zint3.coeff(EP, -1)/8 == -R(803201, 48600000)   # three-loop moment of the companion paper
    Zps2 = -pole(S2 + Zqg1*A1)
    Zgq2 = -pole(A2 + 2*c*A1)
    Zps3 = -pole(S3 + 2*c*S2 + Zqg1*(A2 + 2*c*A1))
    assert 2*Zps2.coeff(EP, -1) == -R(2147, 13500) and 2*Zgq2.coeff(EP, -1) == R(626, 675)
    assert 3*Zps3.coeff(EP, -1) == -R(618673, 303750)
    Zint4 = -pole(P4 + 2*c*P3 + z1*(S3 + 2*c*S2) + Zgam_g*(A2 + 2*c*A1))
    a, C, n, s = sp.symbols('a C n s')
    Z = sp.Matrix([[1, s*a*Zgam_g*(1 + a*n*c), s*z1, s*(a**2*C*Zint3 + a**3*C*n*Zint4)],
                   [0, 1 + a*n*c, 0, a*C*z1 + a**2*C*n*Zgq2],
                   [0, a*Zqg1*(1 + a*n*c), 1, a**2*C*Zps2 + a**3*C*n*Zps3],
                   [0, 0, 0, 1]])
    beta = -EP*a + R(4, 3)*n*a**2
    DZ = Z.applyfunc(lambda e: beta*sp.diff(e, a))
    DZ[0, :] = DZ[0, :] - EP*Z[0, :]
    DZ[0, 0] = 0
    Zinv, term, X = sp.eye(4), sp.eye(4), sp.eye(4) - Z
    for _ in range(4):
        term = (term*X).applyfunc(sp.expand)
        Zinv = Zinv + term
    Gamma = (DZ*Zinv).applyfunc(sp.expand)
    pick = lambda e, k, i, j, m=0: sp.expand(e).coeff(a, k).coeff(C, i).coeff(n, j).coeff(s, m)
    checks = [pick(Gamma[0, 1], 2, 0, 1, 1), pick(Gamma[1, 3], 2, 1, 1), pick(Gamma[2, 3], 2, 1, 0),
              pick(Gamma[2, 3], 3, 1, 1), pick(Gamma[0, 3], 2, 1, 0, 1), pick(Gamma[0, 3], 3, 1, 1, 1)]
    assert all(pole(v) == 0 for v in checks)
    simple = sp.expand(Zint4.coeff(EP, -1))
    assert simple.coeff(sp.pi, 2) == 0
    print('Source B: QCD controls, pole cancellation and zeta(2) cancellation verified.')
    return {'PBCFTF2NFN': sp.expand(-4*simple/16)}


def main():
    archive = zipfile.ZipFile(io.BytesIO((HERE/'reductions.zip').read_bytes()))
    moments = {**source_a(archive), **source_b(archive)}
    for name, moment in moments.items():
        target = general_formula(name)
        print(name, 'direct:', moment)
        assert sp.simplify(moment - target) == 0, name
    print('All three direct N=4 moments equal the general-N formula.')


if __name__ == '__main__':
    main()
