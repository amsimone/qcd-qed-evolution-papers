#!/usr/bin/env python3
"""Repeat the N=2 subtraction for the closed-loop photon term from FORM output.

No FORM installation is needed. The script checks the recorded hashes
of the FORM inputs in reductions.zip, reads the Laurent expansions from
the logs and repeats the subtraction. Two one- and two-loop counterterms
that involve gluon states are taken from the literature and are marked
below. The comparison with the structure-function value comes last.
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
        sums[family] = sums.get(family, 0) + laurent(read(f'runs/{label}-reduce.log'))
        count += 1
    assert count == 24
    A1, A2, S2, S3, P3, P4 = (sp.expand(sums[k]) for k in ('A1', 'A2', 'S2', 'S3', 'P3', 'P4'))
    c = sp.Rational(4, 3)/EP
    z1 = -pole(A1)
    assert z1 == -sp.Rational(8, 3)/EP
    # Literature inputs: the one-loop quark-from-gluon counterterm at N=2 (T_F stripped) and the
    # mixed two-loop photon-from-gluon counterterm at N=2 (T_F sum_i e_i^2 stripped).
    Zqg1 = -sp.Rational(4, 3)/EP
    Zgam_g = sp.Rational(20, 27)/EP + sp.Rational(16, 9)/EP**2

    Zint3 = -pole(P3 + z1*S2 + Zgam_g*A1)
    assert -3*Zint3.coeff(EP, -1)/8 == -sp.Rational(179, 243)   # three-loop moment of the companion paper
    Zps2 = -pole(S2 + Zqg1*A1)
    Zgq2 = -pole(A2 + 2*c*A1)
    Zps3 = -pole(S3 + 2*c*S2 + Zqg1*(A2 + 2*c*A1))
    # Published QCD anomalous dimensions at N=2, alpha_s/(4 pi), T_F explicit.
    assert 2*Zps2.coeff(EP, -1) == -sp.Rational(80, 27)
    assert 2*Zgq2.coeff(EP, -1) == sp.Rational(208, 27)
    assert 3*Zps3.coeff(EP, -1) == -sp.Rational(2512, 243)
    print('QCD controls verified.')

    Zint4 = -pole(P4 + 2*c*P3 + z1*(S3 + 2*c*S2) + Zgam_g*(A2 + 2*c*A1))

    a, C, n, s = sp.symbols('a C n s')
    Z = sp.Matrix([[1, s*a*Zgam_g*(1 + a*n*c), s*z1, s*(a**2*C*Zint3 + a**3*C*n*Zint4)],
                   [0, 1 + a*n*c, 0, a*C*z1 + a**2*C*n*Zgq2],
                   [0, a*Zqg1*(1 + a*n*c), 1, a**2*C*Zps2 + a**3*C*n*Zps3],
                   [0, 0, 0, 1]])
    beta = -EP*a + sp.Rational(4, 3)*n*a**2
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
    print('Pole cancellation verified.')

    simple = sp.expand(Zint4.coeff(EP, -1))
    assert simple.coeff(sp.pi, 2) == 0
    moment = sp.expand(-4*simple/16)
    target = -sp.Rational(11503, 6561) + sp.Rational(32, 27)*sp.zeta(3)
    print('Z4 =', Zint4)
    print('Direct moment:', moment)
    assert sp.simplify(moment - target) == 0
    print('Agrees with the structure-function value.')


if __name__ == '__main__':
    main()
