#!/usr/bin/env python3
"""Independent multiprecision real-x evaluator for the CF4 kernel.

HPL values come from their defining differential equations, not FORM or
inverse-Mellin tables. Taylor panels retain cancellations before rounding.
"""
import argparse
import ast
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import comb, factorial
from pathlib import Path
import re
import time
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'reports/lux-xspace-v1/Pgq3-CF4.h'
ENDPOINTS=ROOT/'reports/lux-xspace-v1/endpoints-and-checks.json'


def constants():
    return {**{'z'+str(k):mp.zeta(k) for k in range(2,7)},
            'ln2':mp.log(2),'li4half':mp.polylog(4,mp.mpf('0.5'))}


def expand_indices(indices):
    return tuple(a for n in indices for a in ([0]*(abs(n)-1)+[1 if n>0 else -1] if n else [0]))


def parse_kernel():
    manifest={name:digest for digest,name in (line.split('  ',1) for line in
              (ROOT/'MANIFEST.sha256').read_text().splitlines())}
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==manifest[str(SOURCE.relative_to(ROOT))]
    body=re.search(r'L Pgq3CF4\s*=\s*-\((.*?)\);',SOURCE.read_text(),re.S)[1]
    cvals=constants();groups=defaultdict(lambda:defaultdict(lambda:mp.mpf(0)))
    for term in re.split(r'(?m)(?=^\s*[+-])',body):
        term=re.sub(r'\s+','',term)
        if not term:continue
        h=re.search(r'H\(R\(([-\d,]+)\),x\)',term)
        word=expand_indices(tuple(map(int,h[1].split(',')))) if h else ()
        if h:term=term[:h.start()]+'1'+term[h.end():]
        sign=-1 if term.startswith('-') else 1
        term=term.lstrip('+-');coefficient=mp.mpf(-sign)  # gamma -> P
        xp=dp=dm=0
        for factor in term.split('*'):
            if re.fullmatch(r'\d+(?:/\d+)?',factor):
                q=Fraction(factor);coefficient*=mp.mpf(q.numerator)/q.denominator
            elif re.fullmatch(r'x(?:\^-?\d+)?',factor):xp+=int(factor.split('^')[1]) if '^' in factor else 1
            elif re.fullmatch(r'\[1-x\]\^-\d+',factor):dp+=int(factor.split('^-')[1])
            elif re.fullmatch(r'\[1\+x\]\^-\d+',factor):dm+=int(factor.split('^-')[1])
            else:
                match=re.fullmatch(r'([a-z0-9]+)(?:\^(\d+))?',factor)
                if not match or match[1] not in cvals:raise ValueError('Unsupported kernel factor '+factor)
                coefficient*=cvals[match[1]]**int(match[2] or 1)
        groups[xp,dp,dm][word]+=coefficient
    return {key:{w:c for w,c in values.items() if c} for key,values in groups.items()}


def endpoint_polynomial(expression):
    env={'Z'+str(k):mp.zeta(k) for k in range(2,7)}
    def visit(node):
        if isinstance(node,ast.Constant) and type(node.value)==int:return {(0,0):mp.mpf(node.value)}
        if isinstance(node,ast.Name):
            if node.id in env:return {(0,0):env[node.id]}
            if node.id=='t':return {(1,0):mp.mpf(1)}
            if node.id=='ell':return {(0,1):mp.mpf(1)}
        if isinstance(node,ast.UnaryOp):
            value=visit(node.operand)
            if isinstance(node.op,ast.USub):return {k:-c for k,c in value.items()}
            if isinstance(node.op,ast.UAdd):return value
        if isinstance(node,ast.BinOp):
            a=visit(node.left);b=visit(node.right);out=defaultdict(lambda:mp.mpf(0))
            if isinstance(node.op,(ast.Add,ast.Sub)):
                for k,c in a.items():out[k]+=c
                for k,c in b.items():out[k]+=c*(-1 if isinstance(node.op,ast.Sub) else 1)
            elif isinstance(node.op,ast.Mult):
                for (i,j),c in a.items():
                    for (k,l),d in b.items():out[i+k,j+l]+=c*d
            elif isinstance(node.op,ast.Div) and len(b)==1:
                (k,l),d=next(iter(b.items()))
                for (i,j),c in a.items():out[i-k,j-l]+=c/d
            elif isinstance(node.op,ast.Pow) and len(b)==1 and (0,0) in b:
                power=int(b[0,0]);assert b[0,0]==power and 0<=power<=12
                out={(0,0):mp.mpf(1)}
                for _ in range(power):
                    nxt=defaultdict(lambda:mp.mpf(0))
                    for (i,j),c in out.items():
                        for (k,l),d in a.items():nxt[i+k,j+l]+=c*d
                    out=nxt
            else:raise ValueError('Unsupported endpoint arithmetic')
            return dict(out)
        raise ValueError('Unsupported endpoint syntax')
    return visit(ast.parse(expression,mode='eval').body)


def log_integral(power,k,upper):
    """Integral_0^upper t^power log(t)^k dt; power > -1."""
    a=power+1;assert a>0;ell=mp.log(upper)
    return upper**a*sum(mp.mpf((-1)**j*factorial(k))/factorial(k-j)*ell**(k-j)/a**(j+1) for j in range(k+1))


def initial_hpls(words,x,degree=12):
    """Convergent power-log series from the defining iterated integrals at 0."""
    series={():{(0,0):mp.mpf(1)}};values={():mp.mpf(1)};ell=mp.log(x)
    for word in words:
        if not word:continue
        weight=len(word)
        if all(a==0 for a in word):result={(0,weight):mp.mpf(1)/factorial(weight)}
        else:
            first=word[0];tail=series[word[1:]];derivative=defaultdict(lambda:mp.mpf(0))
            if first==0:
                for (n,k),c in tail.items():derivative[n-1,k]+=c
            else:
                for k in range(weight):
                    previous=mp.mpf(0)
                    for n in range(degree):
                        previous=tail.get((n,k),0)+(previous if first==1 else -previous)
                        if previous:derivative[n,k]=previous
            result=defaultdict(lambda:mp.mpf(0))
            for (n,k),c in derivative.items():
                a=n+1
                if a>degree:continue
                if a==0:result[0,k+1]+=c/(k+1)
                else:
                    for j in range(k+1):
                        result[a,k-j]+=c*((-1)**j*factorial(k))/factorial(k-j)/a**(j+1)
            result=dict(result)
        series[word]=result
        values[word]=sum(c*x**n*ell**k for (n,k),c in result.items())
    return values


def taylor_hpls(words,values,center,order):
    coefficients={():[mp.mpf(1)]+[mp.mpf(0)]*order}
    for word in words:
        if not word:continue
        first=word[0];tail=coefficients[word[1:]];row=[values[word]]
        denominator=center if first==0 else 1-center if first==1 else 1+center
        sign=1 if first==1 else -1;previous=mp.mpf(0)
        for n in range(order):
            previous=(tail[n]+sign*previous)/denominator
            row.append(previous/(n+1))
        coefficients[word]=row
    return coefficients


def horner(coefficients,x):
    total=mp.mpf(0)
    for c in reversed(coefficients):total=total*x+c
    return total


def divide_series(values,constant,sign):
    output=[];previous=mp.mpf(0)
    for value in values:
        previous=(value-sign*previous)/constant;output.append(previous)
    return output


def kernel_taylor(groups,hpls,center,order):
    result=[mp.mpf(0)]*(order+1)
    for (xp,dp,dm),terms in groups.items():
        row=[mp.mpf(0)]*(order+1)
        for word,c in terms.items():
            for n,v in enumerate(hpls[word]):
                if v:row[n]+=c*v
        for _ in range(max(xp,0)):row=[center*v+(row[n-1] if n else 0) for n,v in enumerate(row)]
        for _ in range(max(-xp,0)):row=divide_series(row,center,1)
        for _ in range(dp):row=divide_series(row,1-center,-1)
        for _ in range(dm):row=divide_series(row,1+center,1)
        for n,v in enumerate(row):result[n]+=v
    return result


def mesh(lower,upper,ratio):
    boundaries=[lower]
    factor=(1+ratio)/(1-ratio)
    while boundaries[-1]<mp.mpf('0.5'):boundaries.append(min(mp.mpf('0.5'),boundaries[-1]*factor))
    right=[1-upper]
    while right[-1]<mp.mpf('0.5'):right.append(min(mp.mpf('0.5'),right[-1]*factor))
    return boundaries+[1-u for u in reversed(right[:-1])]


def panel_moment(coefficients,center,halfwidth,n):
    value=mp.mpf(0)
    for k in range(n):
        weight=comb(n-1,k)*center**(n-1-k)
        value+=weight*sum(2*c*halfwidth**(j+k+1)/(j+k+1) for j,c in enumerate(coefficients) if (j+k)%2==0)
    return value


def endpoint_moment(polynomial,n,cut,right=False):
    if not right:return sum(c*log_integral(n-1+p,k,cut) for (p,k),c in polynomial.items())
    return sum(c*comb(n-1,j)*(-1)**j*log_integral(p+j,k,cut)
               for (p,k),c in polynomial.items() for j in range(n))


def reference_moment(n):
    result=json.loads((ROOT/'reports/lux-full-v1/full-result.json').read_text())
    if n==2:expression=re.search(r'delta\(N-2\) \* \((.*?)\);',(ROOT/'reports/lux-full-v1/ggq3-CF4.h')
                                 .read_text())[1].replace('z3','Z3').replace('z5','Z5')
    elif str(n) in result['known_moments']:expression=result['known_moments'][str(n)]['value']
    else:
        pieces=result['predictions'][str(n)]
        expression='+'.join('('+value+')'+('' if key=='rational' else '*'+key) for key,value in pieces.items())
    poly=endpoint_polynomial(expression)
    assert set(poly)<= {(0,0)}
    return -poly.get((0,0),0)


def build(folder,dps=70,order=90,ratio='0.1',lower='1e-8',upper_gap='1e-12'):
    mp.mp.dps=dps;start=time.monotonic();folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    if (folder/'evaluation.json').exists():raise ValueError('Refusing to replace a completed numerical run')
    groups=parse_kernel();needed={w for terms in groups.values() for w in terms}
    words=sorted({w[j:] for w in needed for j in range(len(w)+1)},key=lambda w:(len(w),w))
    endpoint=json.loads(ENDPOINTS.read_text());left=endpoint_polynomial(endpoint['small_x']['expression']);right=endpoint_polynomial(endpoint['large_x']['expression'])
    boundaries=mesh(mp.mpf(lower),1-mp.mpf(upper_gap),mp.mpf(ratio));panels=[];moments={n:mp.mpf(0) for n in [2,4,24]}
    values=None;previous=None;coefficients=None
    for i,(a,b) in enumerate(zip(boundaries,boundaries[1:])):
        center=(a+b)/2;halfwidth=(b-a)/2
        if values is None:values=initial_hpls(words,center)
        else:values={w:horner(coefficients[w],center-previous) for w in words}
        coefficients=taylor_hpls(words,values,center,order)
        p=kernel_taylor(groups,coefficients,center,order)
        for n in moments:moments[n]+=panel_moment(p,center,halfwidth,n)
        panels.append(dict(a=mp.nstr(a,dps),b=mp.nstr(b,dps),center=mp.nstr(center,dps),coefficients=[mp.nstr(v,dps) for v in p]))
        previous=center
        if i%20==0:print(f'{time.monotonic()-start:.1f}s panel {i+1}/{len(boundaries)-1}; x={mp.nstr(center,6)}',flush=True)
    results={}
    for n,value in moments.items():
        l=endpoint_moment(left,n,mp.mpf(lower));r=endpoint_moment(right,n,mp.mpf(upper_gap),right=True)
        actual=value+l+r;target=reference_moment(n)
        results[str(n)]=dict(numerical_P_moment=mp.nstr(actual,dps),reference_P_moment=mp.nstr(target,dps),
                             difference=mp.nstr(actual-target,dps),left_tail=mp.nstr(l,dps),right_tail=mp.nstr(r,dps))
        print('N='+str(n),'difference',mp.nstr(actual-target,10),flush=True)
    record=dict(dps=dps,order=order,ratio=ratio,lower=lower,upper_gap=upper_gap,panel_count=len(panels),
                HPL_nodes=len(words),source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                method='Independent power-log initialization and Taylor transport of the HPL defining differential equations; direct integration of the x-space kernel.',
                moments=results,seconds=time.monotonic()-start,
                endpoint_tails='Leading-power endpoint expansions; cutoff convergence must be checked separately.')
    (folder/'panels.json').write_text(json.dumps(panels)+'\n')
    (folder/'evaluation.json').write_text(json.dumps(record,indent=2)+'\n')
    return record


class Evaluator:
    def __init__(self,folder):
        self.folder=Path(folder);self.record=json.loads((self.folder/'evaluation.json').read_text())
        mp.mp.dps=self.record['dps'];self.panels=json.loads((self.folder/'panels.json').read_text())
        self.bounds=[mp.mpf(p['b']) for p in self.panels]
        endpoint=json.loads(ENDPOINTS.read_text())
        self.left=endpoint_polynomial(endpoint['small_x']['expression']);self.right=endpoint_polynomial(endpoint['large_x']['expression'])
    def __call__(self,x):
        with mp.workdps(self.record['dps']):
            return self._evaluate(x)
    def _evaluate(self,x):
        import bisect
        x=mp.mpf(x)
        if not 0<x<1:raise ValueError('Require 0 < x < 1')
        if x<mp.mpf(self.record['lower']):return sum(c*x**p*mp.log(x)**k for (p,k),c in self.left.items())
        if x>1-mp.mpf(self.record['upper_gap']):
            t=1-x;return sum(c*t**p*mp.log(t)**k for (p,k),c in self.right.items())
        panel=self.panels[min(bisect.bisect_left(self.bounds,x),len(self.panels)-1)]
        return horner([mp.mpf(c) for c in panel['coefficients']],x-mp.mpf(panel['center']))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('folder');parser.add_argument('--dps',type=int,default=70)
    parser.add_argument('--order',type=int,default=90);parser.add_argument('--ratio',default='0.1')
    parser.add_argument('--lower',default='1e-8');parser.add_argument('--upper-gap',default='1e-12')
    args=parser.parse_args();build(args.folder,args.dps,args.order,args.ratio,args.lower,args.upper_gap)
