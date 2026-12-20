"""Exact local HPL expansions using the defining iterated integrals."""
from collections import defaultdict
from functools import lru_cache
from math import factorial
import sympy as s
from lux_xspace import X, HPL, hp, hv

L = s.Symbol('ell')


def letters(idx):
    return tuple(a for n in idx for a in ([0]*(abs(n)-1)+[1 if n>0 else -1] if n else [0]))


@lru_cache(None)
def endpoint_value(word):
    """Shuffle finite part at x=1; avoid divergent MZV table conventions."""
    if not word: return s.Integer(1)
    if word[0] != 1: return hv(word)
    if all(a == 1 for a in word): return s.Integer(0)
    tail = word[1:]; shuffled = defaultdict(int)
    for j in range(len(tail)+1): shuffled[tail[:j]+(1,)+tail[j:]] += 1
    multiplicity = shuffled.pop(word)
    return -sum(c*endpoint_value(w) for w,c in shuffled.items())/multiplicity


def integrate_term(n, k):
    """Integral of t^(n-1)*log(t)^k with zero finite integration constant."""
    if n == 0: return {(0,k+1):s.Rational(1,k+1)}
    return {(n,k-j):s.Rational((-1)**j*factorial(k),factorial(k-j)*n**(j+1)) for j in range(k+1)}


@lru_cache(None)
def hpl_series(word, at_one, degree):
    if not word: return {(0,0):s.Integer(1)}
    if not at_one and all(a == 0 for a in word):
        return {(0,len(word)):s.Rational(1,factorial(len(word)))}
    first, tail = word[0], word[1:]
    derivative = defaultdict(lambda:s.Integer(0))
    for (n,k),c in hpl_series(tail, at_one, degree).items():
        if (at_one and first == 1) or (not at_one and first == 0):
            derivative[n,k] += (-1 if at_one else 1)*c
        else:
            for j in range(degree-n):
                if at_one: coefficient = -s.Rational(1,2**(j+1)) if first == -1 else -s.Integer(1)
                else: coefficient = s.Integer(-1)**j if first == -1 else s.Integer(1)
                derivative[n+j+1,k] += c*coefficient
    output = defaultdict(lambda:s.Integer(0))
    if at_one: output[0,0] = endpoint_value(word)
    for (n,k),c in derivative.items():
        for key,v in integrate_term(n,k).items():
            if key[0] <= degree: output[key] += c*v
    return {key:s.expand(c) for key,c in output.items() if c}


@lru_cache(None)
def rational_series(expr, at_one, order):
    """Laurent coefficients by exact polynomial division over QQ."""
    t=s.Symbol('t');num,den=s.fraction(s.cancel(expr))
    sub=1-t if at_one else t
    num=s.Poly(num.subs(X,sub),t);den=s.Poly(den.subs(X,sub),t)
    valuation=min(k[0] for k,c in den.terms())
    d0=den.nth(valuation);coefficients=[]
    for n in range(max(0,order+valuation+1)):
        value=num.nth(n)-sum(den.nth(valuation+j)*coefficients[n-j] for j in range(1,n+1))
        coefficients.append(value/d0)
    return tuple((n-valuation,c) for n,c in enumerate(coefficients) if c)


def expand_expression(expr, at_one=False, order=2):
    assert not {a for a in expr.free_symbols if str(a).startswith('hp_') and a not in HPL}, 'Unregistered HPL symbols'
    total=defaultdict(list);t=s.Symbol('t')
    for term in s.Add.make_args(s.expand(expr)):
        atoms=term.free_symbols-{X};powers=term.as_powers_dict()
        h=atoms.intersection(HPL)
        assert len(h)<=1 and all(powers[a]==1 for a in h)
        word=letters(HPL[next(iter(h))]) if h else ()
        constant=s.prod(a**powers[a] for a in atoms-h)
        rational=term.xreplace({a:s.Integer(1) for a in atoms})
        expansion=rational_series(rational,at_one,order)
        if not expansion:continue
        local=hpl_series(word,at_one,order-min(n for n,c in expansion))
        for power,c in expansion:
            for (n,k),value in local.items():
                if power+n<=order:total[power+n,k].append(constant*c*value)
    result=s.expand(s.Add(*(s.expand(s.Add(*items))*t**n*L**k for (n,k),items in total.items())))
    assert not result.free_symbols.intersection(HPL)
    return result
