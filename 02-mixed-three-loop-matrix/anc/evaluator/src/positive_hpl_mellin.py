"""Exact Mellin transforms of positive-letter HPLs through weight four.

For a leading zero, integration by parts gives
M_N[H_0w]=(H_0w(1)-M_N[H_w])/N. For a leading one it gives
M_N[H_1w]=sum_(k=1)^N M_k[H_w]/N, using x^N-1 at the endpoint.
No numerical quadrature or moment fitting enters these identities.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import product
import sympy as sp

N=sp.Symbol('N',integer=True,positive=True)
# H_0w(1); zeta_2^2 is expressed as 5*zeta_4/2.
ENDPOINTS={
    (0,):{},(0,0):{},(0,1):{2:sp.S.One},
    (0,0,0):{},(0,0,1):{3:sp.S.One},(0,1,0):{3:-sp.Integer(2)},
    (0,1,1):{3:sp.S.One},
    (0,0,0,0):{},(0,0,0,1):{4:sp.S.One},(0,0,1,0):{4:-sp.Integer(3)},
    (0,0,1,1):{4:sp.Rational(1,4)},(0,1,0,0):{4:sp.Integer(3)},
    (0,1,0,1):{4:sp.Rational(3,4)},(0,1,1,0):{4:-sp.Rational(5,4)},
    (0,1,1,1):{4:sp.S.One}}


@lru_cache(None)
def word_moment(word):
    """Map (denominator power, harmonic indices, zeta weight) to rationals."""
    if not word:return {(1,(),0):sp.S.One}
    result=defaultdict(lambda:sp.S.Zero)
    tail=word_moment(word[1:])
    if word[0]==0:
        for z,c in ENDPOINTS[word].items():result[(1,(),z)]+=c
        for (p,indices,z),c in tail.items():result[(p+1,indices,z)]-=c
    else:
        for (p,indices,z),c in tail.items():result[(1,(p,)+indices,z)]+=c
    return dict(result)


@lru_cache(None)
def shifted_sum(indices,shift):
    """Express S_indices(N+shift) in unshifted positive harmonic sums."""
    if not indices:return {():sp.S.One}
    result=defaultdict(lambda:sp.S.Zero);result[indices]=sp.S.One
    a,tail=indices[0],indices[1:]
    if shift>=0:
        for k in range(1,shift+1):
            for idx,c in shifted_sum(tail,k).items():result[idx]+=c/(N+k)**a
    elif shift==-1:
        result[tail]-=1/N**a
    else:raise ValueError('Only shifts >=-1 supported')
    return dict(result)


def zeta_product(a,b):
    if a==0:return b,sp.S.One
    if b==0:return a,sp.S.One
    if a==b==2:return 4,sp.Rational(5,2)
    raise ValueError('Zeta product beyond weight four')


def basis_moment(shift,word,zeta_weight=0):
    result=defaultdict(lambda:sp.S.Zero)
    for (p,indices,z),c in word_moment(word).items():
        zz,factor=zeta_product(z,zeta_weight)
        for idx,coefficient in shifted_sum(indices,shift).items():
            result[(idx,zz)]+=c*factor*coefficient/(N+shift)**p
    return {key:sp.factor(value) for key,value in result.items() if value!=0}


def basis():
    return [(shift,word,z) for shift in (-1,0,1,2) for z in (0,2,3,4)
            for weight in range(5-z) for word in product((0,1),repeat=weight)]


@lru_cache(None)
def stuffle(a,b):
    if not a:return {b:sp.S.One}
    if not b:return {a:sp.S.One}
    out=defaultdict(lambda:sp.S.Zero)
    for idx,c in stuffle(a[1:],b).items():out[(a[0],)+idx]+=c
    for idx,c in stuffle(a,b[1:]).items():out[(b[0],)+idx]+=c
    for idx,c in stuffle(a[1:],b[1:]).items():out[(a[0]+b[0],)+idx]-=c
    return dict(out)


def polynomial_to_sums(expression):
    h1,h2,h3,h21,z3=sp.symbols('h1 h2 h3 h21 z3')
    polynomial=sp.expand(expression).xreplace({sp.harmonic(N):h1,sp.harmonic(N,2):h2,
                   sp.harmonic(N,3):h3,sp.Function('S21')(N):h21,sp.zeta(3):z3})
    out=defaultdict(lambda:sp.S.Zero)
    for powers,c in sp.Poly(polynomial,h1,h2,h3,h21,z3).terms():
        if powers[-1]>1:raise ValueError('Unexpected zeta product')
        terms={():sp.S.One}
        for idx,power in zip(((1,),(2,),(3,),(2,1)),powers[:-1]):
            for _ in range(power):
                new=defaultdict(lambda:sp.S.Zero)
                for a,c1 in terms.items():
                    for b,c2 in stuffle(a,idx).items():new[b]+=c1*c2
                terms=dict(new)
        for idx,v in terms.items():out[(idx,3 if powers[-1] else 0)]+=c*v
    return {key:sp.factor(value) for key,value in out.items() if value!=0}


def modular_tables(indices,max_n,prime):
    cache={():[1]*(max_n+1)}
    def get(idx):
        if idx in cache:return cache[idx]
        a,tail=idx[0],get(idx[1:]);values=[0]*(max_n+1)
        for n in range(1,max_n+1):values[n]=(values[n-1]+pow(n,-a,prime)*tail[n])%prime
        cache[idx]=values;return values
    for idx in indices:get(idx)
    return cache


def rational_reconstruct(value,modulus):
    bound=sp.integer_nthroot(modulus//2,2)[0]
    r0,r1=modulus,int(value);t0,t1=0,1
    while abs(r1)>bound:
        quotient=r0//r1;r0,r1=r1,r0-quotient*r1;t0,t1=t1,t0-quotient*t1
    if t1<0:r1,t1=-r1,-t1
    if not (0<t1<=bound and sp.gcd(r1,t1)==1 and (r1-value*t1)%modulus==0):
        raise ValueError('Rational reconstruction failed')
    return sp.Rational(r1,t1)
