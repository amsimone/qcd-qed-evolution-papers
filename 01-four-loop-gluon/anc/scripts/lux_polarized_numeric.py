#!/usr/bin/env python3
"""Independent HPL-ODE integration of the polarized CF4 x-space kernel."""
from collections import defaultdict
from fractions import Fraction
import argparse
import hashlib
import json
from pathlib import Path
import re
import time
import mpmath as mp
from lux_numeric import (ROOT, constants, expand_indices, endpoint_polynomial,
    mesh, initial_hpls, taylor_hpls, horner, kernel_taylor, panel_moment,
    endpoint_moment, Evaluator)

SOURCE=ROOT/'reports/lux-polarized-v1/DPgq3-CF4.h'
ENDPOINTS=ROOT/'reports/lux-polarized-v1/xspace-and-endpoints.json'


def parse_kernel():
    body=re.search(r'L DPgq3CF4\s*=\s*-\((.*?)\);',SOURCE.read_text(),re.S)[1]
    cvals=constants();groups=defaultdict(lambda:defaultdict(lambda:mp.mpf(0)))
    for term in re.split(r'(?m)(?=^\s*[+-])',body):
        term=re.sub(r'\s+','',term)
        if not term:continue
        h=re.search(r'H\(R\(([-\d,]+)\),x\)',term)
        word=expand_indices(tuple(map(int,h[1].split(',')))) if h else ()
        if h:term=term[:h.start()]+'1'+term[h.end():]
        coefficient=mp.mpf(1 if term.startswith('-') else -1)
        term=term.lstrip('+-');xp=dp=dm=0
        for factor in term.split('*'):
            if re.fullmatch(r'\d+(?:/\d+)?',factor):
                q=Fraction(factor);coefficient*=mp.mpf(q.numerator)/q.denominator
            elif re.fullmatch(r'x(?:\^-?\d+)?',factor):xp+=int(factor.split('^')[1]) if '^' in factor else 1
            elif re.fullmatch(r'\[1-x\]\^-\d+',factor):dp+=int(factor.split('^-')[1])
            elif re.fullmatch(r'\[1\+x\]\^-\d+',factor):dm+=int(factor.split('^-')[1])
            else:
                match=re.fullmatch(r'([a-z0-9]+)(?:\^(\d+))?',factor)
                if not match or match[1] not in cvals:raise ValueError('Unsupported polarized kernel factor '+factor)
                coefficient*=cvals[match[1]]**int(match[2] or 1)
        groups[xp,dp,dm][word]+=coefficient
    return {key:{w:c for w,c in values.items() if c} for key,values in groups.items()}


def reference(n):
    if n==1:return -mp.mpf(9)/2
    result=json.loads((ROOT/'reports/lux-polarized-v1/full-result.json').read_text())
    expression='+'.join('('+value+')'+('' if key=='rational' else '*'+key) for key,value in result['predictions'][str(n)].items())
    values=endpoint_polynomial(expression);assert set(values)<={(0,0)}
    return -values.get((0,0),0)


def build(folder,dps,order,ratio,lower,upper_gap):
    mp.mp.dps=dps;start=time.monotonic();folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
    assert not (folder/'evaluation.json').exists(),'Refusing to replace completed numerical run'
    groups=parse_kernel();needed={w for terms in groups.values() for w in terms}
    words=sorted({w[j:] for w in needed for j in range(len(w)+1)},key=lambda w:(len(w),w))
    endpoint=json.loads(ENDPOINTS.read_text())
    left=endpoint_polynomial(endpoint['small_x']['expression']);right=endpoint_polynomial(endpoint['large_x']['expression'])
    boundaries=mesh(mp.mpf(lower),1-mp.mpf(upper_gap),mp.mpf(ratio));panels=[]
    moments={n:mp.mpf(0) for n in [1,3,11]};values=previous=coefficients=None
    for i,(a,b) in enumerate(zip(boundaries,boundaries[1:])):
        center=(a+b)/2;halfwidth=(b-a)/2
        values=initial_hpls(words,center) if values is None else {w:horner(coefficients[w],center-previous) for w in words}
        coefficients=taylor_hpls(words,values,center,order);p=kernel_taylor(groups,coefficients,center,order)
        for n in moments:moments[n]+=panel_moment(p,center,halfwidth,n)
        panels.append(dict(a=mp.nstr(a,dps),b=mp.nstr(b,dps),center=mp.nstr(center,dps),coefficients=[mp.nstr(v,dps) for v in p]))
        previous=center
        if i%20==0:print(f'{time.monotonic()-start:.1f}s panel {i+1}/{len(boundaries)-1}; x={mp.nstr(center,6)}',flush=True)
    results={}
    for n,value in moments.items():
        l=endpoint_moment(left,n,mp.mpf(lower));r=endpoint_moment(right,n,mp.mpf(upper_gap),right=True)
        actual=value+l+r;target=reference(n)
        results[str(n)]=dict(numerical_P_moment=mp.nstr(actual,dps),reference_P_moment=mp.nstr(target,dps),
                            difference=mp.nstr(actual-target,dps),left_tail=mp.nstr(l,dps),right_tail=mp.nstr(r,dps),
                            reference_source='2201.01797v2 eq.(10), anomaly relation 1409.5131 eq.(4.16)' if n==1 else 'N-space prediction')
        print('N='+str(n),'difference',mp.nstr(actual-target,12),flush=True)
    record=dict(dps=dps,order=order,ratio=ratio,lower=lower,upper_gap=upper_gap,panel_count=len(panels),HPL_nodes=len(words),
                source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),moments=results,seconds=time.monotonic()-start,
                method='HPL defining ODE with power-log initialization and Taylor transport; panel integrals plus endpoint tails through power one.',
                endpoints_sha256=hashlib.sha256(ENDPOINTS.read_bytes()).hexdigest())
    (folder/'panels.json').write_text(json.dumps(panels)+'\n');(folder/'evaluation.json').write_text(json.dumps(record,indent=2)+'\n')


class PolarizedEvaluator(Evaluator):
    def __init__(self,folder):
        self.folder=Path(folder);self.record=json.loads((self.folder/'evaluation.json').read_text())
        assert self.record['source_sha256']==hashlib.sha256(SOURCE.read_bytes()).hexdigest()
        assert self.record['endpoints_sha256']==hashlib.sha256(ENDPOINTS.read_bytes()).hexdigest()
        mp.mp.dps=self.record['dps'];self.panels=json.loads((self.folder/'panels.json').read_text())
        self.bounds=[mp.mpf(p['b']) for p in self.panels]
        endpoints=json.loads(ENDPOINTS.read_text())
        self.left=endpoint_polynomial(endpoints['small_x']['expression']);self.right=endpoint_polynomial(endpoints['large_x']['expression'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder');p.add_argument('--dps',type=int,default=70)
    p.add_argument('--order',type=int,default=90);p.add_argument('--ratio',default='.12')
    p.add_argument('--lower',default='1e-8');p.add_argument('--upper-gap',default='1e-10')
    args=p.parse_args();build(args.folder,args.dps,args.order,args.ratio,args.lower,args.upper_gap)
