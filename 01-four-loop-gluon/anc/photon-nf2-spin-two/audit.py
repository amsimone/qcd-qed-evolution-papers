#!/usr/bin/env python3
"""Repeat the N=2 subtraction from the FORM output in reductions.zip.

No FORM installation is needed. The script checks the recorded hashes
of the FORM inputs, reads the Laurent expansions from the logs, and
passes the gates in order before it compares with the value obtained
from the structure-function route.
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
    names = archive.namelist()
    read = lambda name: archive.read(name).decode()
    value = {}
    for name in sorted(n for n in names if n.startswith('runs/') and n.endswith('.json')):
        label = name[5:-5]
        row = json.loads(read(name))
        for kind in ('trace', 'reduction'):
            source = read(f'runs/{label}-{"trace" if kind == "trace" else "reduce"}.frm')
            assert source.startswith('#-\n')
            assert hashlib.sha256(source[3:].encode()).hexdigest() == row[kind+'_sha256'], (label, kind)
        value[label] = laurent(read(f'runs/{label}-reduce.log'))
    assert len(value) == 25

    def family(prefix, kinds=None):
        return sp.expand(sum(v for k, v in value.items()
                             if k.startswith(prefix) and (kinds is None or k.rsplit('-', 1)[1] in kinds)))

    def quark(b):
        vertex = family(f'quark-B{b}-', ('vertex',)) - family(f'quark-B{b}-', ('sail',))
        return sp.expand(vertex), family(f'quark-B{b}-', ('field',))

    omega1 = value['photon-L1']
    omega2, omega3, omega4 = (family(f'photon-B{b}-') for b in (0, 1, 2))
    (g1, f1), (gb, fb), (gbb, fbb) = quark(0), quark(1), quark(2)
    c = sp.Rational(4, 3)/EP
    z1 = -pole(omega1)
    assert z1 == -sp.Rational(8, 3)/EP and f1 == 0 and -pole(g1) == sp.Rational(8, 3)/EP

    # Lower orders: published two-loop nf moment and the three-loop photon counterterm.
    zqb = pole(fb)
    zqq2 = -pole(gb + c*g1 + zqb)
    assert 2*zqq2.coeff(EP, -1) == -sp.Rational(128, 27)
    z2 = -pole(omega2 + z1*g1)
    z3 = -pole(omega3 + c*omega2 + zqb*omega1 + z1*(gb + c*g1 + zqb))
    assert z3.coeff(EP, -3) == -sp.Rational(8, 9)*zqq2.coeff(EP, -2) + sp.Rational(4, 9)*z2.coeff(EP, -2)
    assert -3*z3.coeff(EP, -1)/8 == -sp.Rational(439, 486)
    print('Lower orders verified.')

    # Gate 1: three-loop QCD non-singlet CF TF^2 nf^2 moment at N=2.
    zqbb = pole(fbb + 2*c*fb)
    zqq3 = -pole(gbb + 2*c*gb + c**2*g1 + zqbb)
    assert 3*zqq3.coeff(EP, -1) == -sp.Rational(896, 243)
    assert all(zqq3.coeff(EP, -k) == sp.Rational(8, 9)*zqq2.coeff(EP, -(k-1)) for k in (2, 3))
    print('Gate 1: QCD double-bubble control verified.')

    # Gate 2: higher poles of the four-loop counterterm.
    z4 = -pole(omega4 + 2*c*omega3 + c**2*omega2 + zqbb*omega1
               + z1*(gbb + 2*c*gb + c**2*g1 + zqbb))
    assert z4.coeff(EP, -5) == 0
    assert all(z4.coeff(EP, -k) == sp.Rational(2, 3)*(z3 - zqq3).coeff(EP, -(k-1)) for k in (2, 3, 4))
    print('Gate 2: four-loop higher poles verified.')

    moment = sp.expand(-4*z4.coeff(EP, -1)/16)
    target = -sp.Rational(2035, 2187) + sp.Rational(128, 81)*sp.zeta(3)
    print('Z4 =', z4)
    print('Direct moment:', moment)
    assert sp.simplify(moment - target) == 0
    print('Agrees with the structure-function value.')


if __name__ == '__main__':
    main()
