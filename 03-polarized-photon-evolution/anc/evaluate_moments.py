#!/usr/bin/env python3
"""Evaluate the supplied charge- and colour-stripped photon kernel moments."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import sympy as sp

ANC = Path(__file__).resolve().parent
N = sp.Symbol('N')


@lru_cache(None)
def harmonic(indices, n):
    if not indices:
        return sp.S.One
    k = indices[0]
    return sum(sp.Rational((-1)**j if k < 0 else 1, j**abs(k))*harmonic(indices[1:], j)
               for j in range(1, n+1))


def read(directory, name):
    return json.loads((ANC/directory/name).read_text())


def moments(order, scheme, n):
    if order == 2 and scheme != 'M':
        raise ValueError('The order (2,1) export uses the M scheme')
    if n < 1 or n % 2 == 0:
        raise ValueError('The polarized exports use positive odd N')
    if n == 1:
        values = read('21', 'first-moments.json') if order == 2 else read('31', 'spin-one.json')[scheme]
        return {key: sp.sympify(value) for key, value in values.items()}, None
    if order == 2:
        source = read('21', 'alln-result.json')
    else:
        source = read('31', 'M-result.json' if scheme == 'M' else 'larin-result.json')
    sectors = source['sectors'] | source.get('pure_singlet_known_terms', {})
    values = {}
    for key, blocks in sectors.items():
        value = 0
        for zeta, terms in blocks.items():
            constant = sp.S.One if zeta == 'rational' else sp.sympify(zeta)
            value += constant*sum(
                sp.sympify(term['prefactor'], locals={'N': N}).subs(N, n)
                * harmonic(tuple(term['indices']), n) for term in terms)
        values[key] = sp.expand(value)
    return values, source.get('missing_additive_B_term')


def check():
    for n, expected in read('21', 'alln-result.json')['moments'].items():
        actual, _ = moments(2, 'M', int(n))
        assert actual == {key: sp.sympify(value) for key, value in expected.items()}, n
    for n, expected in read('31', 'gluon-moments.json').items():
        for scheme in ('Larin', 'M'):
            actual, _ = moments(3, scheme, int(n))
            for key, value in expected.items():
                assert sp.expand(actual[key]-sp.sympify(value)) == 0, (scheme, n, key)
    for scheme in ('Larin', 'M'):
        actual, missing = moments(3, scheme, 1)
        assert len(actual) == 16 and missing is None
        assert all(value == 0 for key, value in actual.items() if key.startswith(('G:', 'Dg:')))
    print('Verified the archived odd moments and the four-loop gluon spin-one limits.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order', type=int, choices=(2, 3), default=3)
    parser.add_argument('--scheme', choices=('Larin', 'M'), default='M')
    parser.add_argument('--N', type=int, default=3)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if args.check:
        check()
        return
    try:
        values, missing = moments(args.order, args.scheme, args.N)
    except ValueError as error:
        parser.error(str(error))
    result = dict(order=[args.order, 1], scheme=args.scheme, N=args.N,
                  convention='Mellin(P), coefficient of (alpha_s/2pi)^m*(alpha/2pi)',
                  sectors={key: str(value) for key, value in values.items()})
    if missing:
        result['additional_B_term_at_this_N'] = str(sp.sympify(missing, locals={'N': N}).subs(N, args.N))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
