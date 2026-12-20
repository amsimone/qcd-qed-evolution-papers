"""Exact interior Stieltjes inversion with explicit regularized HPL endpoints.

Conventions follow H(1,x)=-log(1-x), H(-1,x)=log(1+x). The upper
continuation has H(1,1/x+i0)=H(1,x)+H(0,x)+i*pi. General inversion
uses the differential kernels and shuffle-regularized boundary at x=1.
See Remiddi--Vermaseren, https://arxiv.org/abs/hep-ph/9905237.
Endpoint constants left symbolic are defined HPL values, not fitted data.
"""

from collections import Counter
from functools import lru_cache
import sympy as sp

X = sp.Symbol('x', positive=True)
Z = sp.Symbol('z')
L = sp.Symbol('endpoint_log')
ENDPOINT_WORDS = {}


@lru_cache(None)
def shuffles(a, b):
    if not a: return {b: 1}
    if not b: return {a: 1}
    result = Counter()
    for w, c in shuffles(a[1:], b).items(): result[(a[0],)+w] += c
    for w, c in shuffles(a, b[1:]).items(): result[(b[0],)+w] += c
    return dict(result)


@lru_cache(None)
def regularized_endpoint(word):
    if not word: return sp.S.One
    if all(a == 0 for a in word): return sp.S.Zero
    if word[0] == 1:
        tail = word[1:]
        expansion = shuffles((1,), tail)
        multiplicity = expansion[word]
        return sp.expand((L*regularized_endpoint(tail)-sum(
            c*regularized_endpoint(w) for w, c in expansion.items() if w != word))/multiplicity)
    if word[-1] == 0:
        expansion = shuffles((0,), word[:-1])
        return sp.expand(-sum(c*regularized_endpoint(w) for w, c in expansion.items()
                              if w != word)/expansion[word])
    if all(a == -1 for a in word):
        return sp.log(2)**len(word)/sp.factorial(len(word))
    if all(a == 0 for a in word[:-1]):
        if word[-1] == 1: return sp.zeta(len(word))
        return (1-sp.Rational(2)**(1-len(word)))*sp.zeta(len(word))
    if word[0] == 0 and all(a == 1 for a in word[1:]):
        return sp.zeta(len(word))
    name = 'HPL_at_one_'+'_'.join('m1' if a == -1 else str(a) for a in word)
    symbol = sp.Symbol(name, real=True)
    ENDPOINT_WORDS[symbol] = word
    return symbol


def add(target, word, value):
    target[word] = sp.expand(target.get(word, 0)+value)
    if target[word] == 0: del target[word]


@lru_cache(None)
def invert_word_upper(word):
    if not word: return {(): sp.S.One}
    first, tail = word[0], word[1:]
    kernels = {0: ((0, -1),), 1: ((0, 1), (1, 1)), -1: ((0, -1), (-1, 1))}[first]
    primitive = {}
    for w, c in invert_word_upper(tail).items():
        for letter, factor in kernels:
            add(primitive, (letter,)+w, factor*c)
    boundary = regularized_endpoint(word).subs(L, sp.I*sp.pi)
    primitive_boundary = sum(c*regularized_endpoint(w).subs(L, 0) for w, c in primitive.items())
    add(primitive, (), sp.expand(boundary-primitive_boundary))
    return primitive


def product(a, b):
    result = {}
    for u, c in a.items():
        for v, d in b.items():
            for w, m in shuffles(u, v).items(): add(result, w, c*d*m)
    return result


def stieltjes_even_interior(rows):
    """G_even(z)=integral x*f(x)/(1-z^2*x^2): return interior f(x).

    The cut jump is Disc G_even(1/x)=i*pi*x^2*f(x). Rational or
    endpoint-distribution pieces invisible to this jump remain a separate gate.
    """
    result = {}
    env = {'z': Z, 'pi': sp.pi, 'zeta': sp.zeta}
    for row in rows:
        coefficient = sp.sympify(row['coefficient'], locals=env).subs(Z, 1/X)
        assert not coefficient.has(sp.I)
        for w, c in invert_word_upper(tuple(row['word'])).items():
            imaginary_part = sp.expand((c-c.xreplace({sp.I: -sp.I}))/(2*sp.I))
            if imaginary_part:
                result[w] = result.get(w, 0)+2*coefficient*imaginary_part/(sp.pi*X**2)
    return {w: sp.cancel(c) for w, c in result.items() if sp.cancel(c) != 0}


def to_json(value):
    return [{'word': list(w), 'coefficient': str(c)} for w, c in sorted(value.items())]
