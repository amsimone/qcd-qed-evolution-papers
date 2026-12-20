"""Restricted QCD input and exact positive-HPL reconstruction utilities."""

from functools import lru_cache
import re
import numpy as np
import sympy as sp

from mvv_input import CA,CF,NF,N as SOURCE_N,S,THETA,DELTA,_parse
from singlet_input import SOURCE
from pure_singlet_insertion import N
from positive_hpl_mellin import modular_tables,rational_reconstruct


@lru_cache(None)
def qcd_coeff(name,cf=0,ca=0,nf=0):
    # Parse the requested expression with the existing restricted parser.
    # The complete unchanged author source is hashed by the runner.
    source=SOURCE.read_text()
    match=re.search(r'\bL\s+'+re.escape(name)+r'\s*=\s*(.*?);',source,re.S)
    if not match:raise ValueError('Missing QCD channel '+name)
    return sp.Poly(_parse(match.group(1)),CF,CA,NF).coeff_monomial(CF**cf*CA**ca*NF**nf)


@lru_cache(None)
def qg_gamma_expression():
    expr=(2*qcd_coeff('gqg1',1,0,1)).subs(SOURCE_N,N)
    expr=expr.replace(lambda x:x.func==THETA,lambda x:sp.S.One)
    expr=expr.replace(lambda x:x.func==DELTA,lambda x:sp.S.Zero)
    def replace_sum(x):
        idx=tuple(x.args[0]);shift=int(sp.expand(x.args[1]-N))
        if shift<0 or shift>2:raise ValueError('Unexpected QCD harmonic-sum shift')
        def h(k):return sp.harmonic(N,k)+sum(1/(N+j)**k for j in range(1,shift+1))
        if idx==(1,1):return (h(1)**2+h(2))/2
        if len(idx)==1 and idx[0] in (1,2):return h(int(idx[0]))
        raise ValueError('Unexpected QCD two-loop harmonic sum')
    return sp.factor(expr.replace(lambda x:x.func==S,replace_sum))


def compile_rational(expression):
    num,den=sp.fraction(sp.cancel(expression))
    return tuple(tuple(sp.Poly(p,N,domain=sp.QQ).all_coeffs()) for p in (num,den))


def rational_mod(coefficients,n,prime):
    values=[]
    for poly in coefficients:
        v=0
        for c in poly:
            v=(v*n+int(c.p)*pow(int(c.q),-1,prime))%prime
        values.append(v)
    return values[0]*pow(values[1],-1,prime)%prime


def reconstruct(target,transforms,ns=range(2,242)):
    """Find rationals using two finite fields; exact proof is separate."""
    ns=tuple(ns);all_dicts=[*transforms,target]
    indices={idx for d in all_dicts for idx,z in d}
    compiled=[{key:compile_rational(c) for key,c in d.items()} for d in all_dicts]
    solutions=[];pivots_saved=None
    primes=(1000000007,1000000009)
    for prime in primes:
        hs=modular_tables(indices,max(ns),prime);rows=[]
        for n in ns:
            block=np.zeros((4,len(all_dicts)),dtype=np.int64)
            for col,d in enumerate(compiled):
                for (idx,z),coeff in d.items():
                    row=(0,2,3,4).index(z)
                    block[row,col]=(int(block[row,col])+rational_mod(coeff,n,prime)*hs[idx][n])%prime
            rows.extend(block)
        matrix=np.array(rows,dtype=np.int64);pivot_row=0;pivots=[]
        for col in range(len(transforms)):
            candidates=np.flatnonzero(matrix[pivot_row:,col])
            if not len(candidates):continue
            row=pivot_row+int(candidates[0]);matrix[[pivot_row,row]]=matrix[[row,pivot_row]]
            matrix[pivot_row]=(matrix[pivot_row]*pow(int(matrix[pivot_row,col]),-1,prime))%prime
            others=np.flatnonzero(matrix[:,col]);others=others[others!=pivot_row]
            matrix[others]=(matrix[others]-matrix[others,col,None]*matrix[pivot_row])%prime
            pivots.append(col);pivot_row+=1
        if np.any(matrix[pivot_row:,-1]):raise ValueError('Positive-HPL basis does not span target')
        if pivots_saved is None:pivots_saved=pivots
        assert pivots_saved==pivots
        solution=[0]*len(transforms)
        for row,col in enumerate(pivots):solution[col]=int(matrix[row,-1])
        solutions.append(solution)
    p,q=primes;inverse=pow(p,-1,q)
    values=[rational_reconstruct(a+p*((b-a)*inverse%q),p*q)
            for a,b in zip(*solutions)]
    return values,{'primes':primes,'sample_N':[min(ns),max(ns)],
                   'rank':len(pivots_saved),'basis_size':len(transforms)}
