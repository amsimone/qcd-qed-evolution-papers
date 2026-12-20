"""Real harmonic polylogarithms on 0<x<1, alphabet {-1,0,1}.

A suffix-closed ODE system is integrated in y=log[x/(1-x)], with
power/log-series initial data. The series implementation also supplies
an arbitrary-precision reference inside its disk of convergence.
Compressed MVV indices, e.g. -3 -> (0,0,-1), are expanded explicitly.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit


def expand_word(word):
    output=[]
    for a in word:
        a=int(a)
        output.extend((0,)*(abs(a)-1)+(1 if a>0 else -1,) if a else (0,))
    return tuple(output)


def suffix_closure(words):
    return sorted({w[j:] for word in words for w in (expand_word(word),)
                   for j in range(len(w)+1)},key=lambda w:(len(w),w))


def _integrate_log_polynomial(poly,power):
    if power==0:
        return (Fraction(0),)+tuple(value/Fraction(k+1) for k,value in enumerate(poly))
    answer=[Fraction(0)]*len(poly)
    for k,value in enumerate(poly):
        for r in range(k+1):
            answer[k-r]+=value*Fraction((-1)**r*factorial(k),factorial(k-r)*power**(r+1))
    return tuple(answer)


@lru_cache(None)
def power_log_coefficients(word,order):
    """Exact rational coefficients of sum x^n polynomial_n(log x)."""
    word=expand_word(word)
    if not word:
        return ((Fraction(1),),)+((Fraction(0),),)*(order-1)
    first,tail=word[0],word[1:]
    previous=power_log_coefficients(tail,order)
    if first==0:
        return tuple(_integrate_log_polynomial(poly,n) for n,poly in enumerate(previous))
    output=[(Fraction(0),)]
    accumulated=[]
    sign=1 if first==1 else -1
    for n in range(1,order):
        poly=previous[n-1]
        size=max(len(accumulated),len(poly))
        accumulated=[sign*(accumulated[k] if k<len(accumulated) else Fraction(0))
                     +(poly[k] if k<len(poly) else Fraction(0)) for k in range(size)]
        output.append(_integrate_log_polynomial(accumulated,n))
    return tuple(output)


def series_hpl(word,x,dps=50,order=None):
    """Independent power/log series; callers control the truncation order."""
    with mp.workdps(dps):
        x=mp.mpf(x)
        if not 0<x<1:
            raise ValueError('HPL series requires 0<x<1')
        order=order or max(12,int((dps+8)*mp.log(10)/(-mp.log(x)))+4)
        coefficients=power_log_coefficients(expand_word(word),order)
        lx=mp.log(x)
        terms=[]
        for n,poly in enumerate(coefficients):
            value=mp.mpf(0)
            for c in reversed(poly):
                value=value*lx+mp.mpf(c.numerator)/c.denominator
            terms.append(x**n*value)
        return +mp.fsum(terms)


def _elementary(word,x,lx,l1):
    if not word:
        return 1.0
    if len(set(word))==1:
        letter=word[0]
        log=lx if letter==0 else -l1 if letter==1 else np.log1p(x)
        return log**len(word)/factorial(len(word))
    return None


class HPLSystem:
    def __init__(self,words,rtol=3e-13,atol=2e-14,y_min=-40.0,y_max=34.0):
        self.words=suffix_closure(words)
        self.dynamic=[w for w in self.words if len(set(w))>1]
        self.index={w:i for i,w in enumerate(self.dynamic)}
        self.y_min,self.y_max=y_min,y_max
        self.rtol,self.atol=rtol,atol
        x0=mp.mpf(str(expit(y_min)))
        initial=[float(series_hpl(w,x0,dps=55,order=8)) for w in self.dynamic]
        def rhs(y,values):
            x=expit(y); lx=-np.logaddexp(0,-y); l1=-np.logaddexp(0,y)
            kernels={0:1-x,1:x,-1:x*(1-x)/(1+x)}
            out=np.empty(len(self.dynamic))
            for i,w in enumerate(self.dynamic):
                tail=w[1:]
                value=(values[self.index[tail]] if tail in self.index
                       else _elementary(tail,x,lx,l1))
                out[i]=kernels[w[0]]*value
            return out
        self.solution=solve_ivp(rhs,(y_min,y_max),initial,method='DOP853',
                                rtol=rtol,atol=atol,dense_output=True,max_step=0.5)
        if not self.solution.success:
            raise RuntimeError(self.solution.message)

    def values(self,x):
        x=float(x)
        if not 0<x<1:
            raise ValueError('Real HPL evaluation requires 0<x<1')
        lx=np.log(x);l1=np.log1p(-x); y=lx-l1
        if y<self.y_min or y>self.y_max:
            raise ValueError(f'HPL x outside configured logit domain [{self.y_min},{self.y_max}]')
        dynamic=self.solution.sol(y)
        return {w:(float(dynamic[self.index[w]]) if w in self.index
                   else _elementary(w,x,lx,l1)) for w in self.words}

    def __call__(self,word,x):
        return self.values(x)[expand_word(word)]


def shuffle_words(a,b):
    """Multiset of shuffles, including multiplicities for repeated letters."""
    if not a:return Counter({tuple(b):1})
    if not b:return Counter({tuple(a):1})
    output=Counter()
    for w,m in shuffle_words(a[1:],b).items():output[(a[0],)+w]+=m
    for w,m in shuffle_words(a,b[1:]).items():output[(b[0],)+w]+=m
    return output
