#!/usr/bin/env python3
"""Exact inverse Mellin transform on the polarized odd-N branch."""
from collections import defaultdict
from functools import lru_cache
import argparse
import json
import re
import sympy as s
from direct_abelian import ROOT
from qed_symmetry import N, H
from lux_full_result import linear
from lux_polarized_inputs import shifted_odd
from lux_xspace import X, PARITY, parse_kernels, form_expr, parse_form_body, derivative, VALUES
from lux_endpoints import expand_expression

BUILD=ROOT/'build/lux-polarized-xspace-v1'
OUT=ROOT/'reports/lux-polarized-v1'


@lru_cache(None)
def normalize(prefactor, idx, argument=0, parity=0):
    out=defaultdict(lambda:s.Integer(0))
    for term in s.Add.make_args(s.apart(prefactor,N)):
        num,den=s.fraction(term)
        if not den.has(N):
            for (power,),c in s.Poly(term,N).terms():out[idx,argument,power] += (-1 if parity else 1)*c
            continue
        factors=s.factor_list(den,N)[1];assert len(factors)==1
        base,power=factors[0];a=s.Poly(base,N).eval(0)
        assert s.Poly(base,N).LC()==1 and a.is_Integer
        a=int(a);c=s.cancel(term*(N+a)**power);assert c.is_Rational
        current_parity=parity
        if not idx:
            c *= -1 if current_parity else 1
            current_parity=0
        new=((-1 if current_parity else 1)*power,)+idx
        coefficient=c*s.Integer(-1)**(current_parity*a)
        out[new,a,0] += coefficient;out[new,a-1,0] -= coefficient
        if not idx:continue
        first,tail=idx[0],idx[1:];direction=1 if argument>a else -1
        for j in range(min(argument,a)+1,max(argument,a)+1):
            correction=direction*c*s.Integer(-1)**(j if first<0 else 0)/(N+a)**power/(N+j)**abs(first)
            for key,value in normalize(correction,tail,j,current_parity^(first<0)).items():out[key] += value
    return {key:value for key,value in out.items() if value}


def prepare():
    BUILD.mkdir(exist_ok=True)
    result=json.loads((OUT/'full-result.json').read_text());normalized={}
    for sector,rows in result['sectors'].items():
        values=defaultdict(lambda:s.Integer(0))
        for row in rows:
            for key,value in normalize(s.sympify(row['prefactor'],locals={'N':N}),tuple(row['indices'])).items():values[key] += value
        values={key:value for key,value in values.items() if value}
        original=sum(s.sympify(row['prefactor'],locals={'N':N})*H(tuple(row['indices'])) for row in rows)
        rebuilt=sum(value*N**power*shifted_odd(idx,shift) for (idx,shift,power),value in values.items())
        assert not linear(s.expand(rebuilt-original))[1],sector
        normalized[sector]=[dict(indices=list(map(int,idx)),shift=int(shift),power=int(power),coefficient=str(value)) for (idx,shift,power),value in sorted(values.items())]
        print(sector,len(values),'odd-branch exact rewrite passed',flush=True)
    (BUILD/'normalized.json').write_text(json.dumps(normalized,indent=2)+'\n')
    indices=sorted({tuple(row['indices']) for rows in normalized.values() for row in rows if row['indices']})
    (BUILD/'kernel-indices.json').write_text(json.dumps(indices)+'\n')
    lines=['#-','Off Statistics;','#include harmpol.h','#define SKIPVALUES "1"','CF K;','L F=']
    lines += [' + K('+str(i)+')*S(R('+','.join(map(str,idx))+'),N)' for i,idx in enumerate(indices)]
    lines += [';','#call invmel(S,N,H,x)','Format nospaces;','Format 255;','Print +s;','.end']
    (BUILD/'kernels.frm').write_text('\n'.join(lines)+'\n')


def assemble():
    images=parse_kernels(BUILD);normalized=json.loads((BUILD/'normalized.json').read_text())
    pieces=[[],[]];ends=[[],[]]
    for sector,rows in normalized.items():
        z=s.Integer(1) if sector=='rational' else s.sympify(sector)
        for row in rows:
            idx=tuple(row['indices']);shift=row['shift'];power=row['power'];assert power in [0,1]
            regular,endpoint=images[idx] if idx else (s.Integer(0),s.Integer(1))
            c=s.Rational(row['coefficient'])*z
            # The transform library's sign_(N) refers to the shifted
            # argument. At base odd N this is (-1)^(shift+1).
            pieces[power].append(c*X**(shift+1)*regular.subs(PARITY,s.Integer(-1)**(shift+1)))
            ends[power].append(c*endpoint.subs(PARITY,s.Integer(-1)**(shift+1)))
    f=[s.expand(s.Add(*part)) for part in pieces]
    expressions={'F0':f[0],'F1':f[1],'D0':s.expand(s.Add(*ends[0])),'D1':s.expand(s.Add(*ends[1]))}
    expressions['G']=s.expand(f[0]-X*derivative(f[1]))
    for name,expr in expressions.items():(BUILD/(name+'.txt')).write_text(form_expr(expr)+'\n')
    for name,value,at_one,order in [('Small',expressions['G'],False,1),('Threshold',expressions['G'],True,1),('Boundary',f[1],True,0)]:
        print('Polarized endpoint expansion',name,flush=True)
        expressions[name]=expand_expression(value,at_one,order)
    lines=['#-','Off Statistics;','#include harmpol.h','S ell,t;']
    lines += ['L ['+name+'] = '+form_expr(expr)+';' for name,expr in expressions.items()]
    lines += constant_reduction()
    (BUILD/'reduce.frm').write_text('\n'.join(lines)+'\n')
    expected=[]
    for sector,rows in normalized.items():
        z='1' if sector=='rational' else sector.lower()
        for row in rows:
            shift=row['shift'];arg='N'+('+'+str(shift) if shift>0 else str(shift) if shift<0 else '')
            h='S(R('+','.join(map(str,row['indices']))+'),'+arg+')' if row['indices'] else '1'
            expected.append('('+row['coefficient']+')*'+z+'*N^'+str(row['power'])+'*'+h)
    lines=['#-','Off Statistics;','#include harmpol.h',
           'L [Roundtrip]=Mel*(('+form_expr(f[0])+')+N*('+form_expr(f[1])+'))/x-('+ '+'.join(expected)+');',
           'id 1/[1-x]/[1+x]=1/2/[1-x]+1/2/[1+x];','#call hmellin(H,x,S,N)','id sign_(N)=-1;','.sort']
    lines += constant_reduction()
    (BUILD/'roundtrip.frm').write_text('\n'.join(lines)+'\n')


def constant_reduction():
    lines=['repeat id H(R(?a,n?!{0,1,-1},?b),1)=H(R(?a,0,n-sig_(n),?b),1);','.sort','#call htables(6)']
    for k in range(1,7):
        args=','.join('n'+str(i) for i in range(1,k+1));patterns=','.join('n'+str(i)+'?' for i in range(1,k+1))
        lines.append('id H(R('+patterns+'),1)=Htab'+str(k)+'('+args+');')
    return lines+['id z4=2/5*z2^2;','id z6=8/35*z2^3;','Format nospaces;','Format 255;','Print +s;','.end']


def check():
    from dis_epsilon_inputs import Arithmetic
    from lux_full_feasibility import ZS
    text=(BUILD/'roundtrip.log').read_text();body=re.search(r'\[Roundtrip\]\s*=\s*(.*?);',text,re.S)[1]
    env=dict(N=N,**{'z'+str(k):v for k,v in ZS.items()},**{k:s.Symbol(k) for k in ['ln2','li4half','li5half','li6half','s6','Sinf']})
    constants=[v for k,v in env.items() if k!='N'];grouped=defaultdict(list)
    def harmonic(match):
        idx=tuple(map(int,match[1].split(','))) if match[1] else ()
        offset=s.expand(s.sympify(match[2],locals={'N':N})-N);assert offset.is_Integer
        key='h'+str(len(env));env[key]=shifted_odd(idx,int(offset));return key
    for term in re.split(r'(?m)(?=^\s*[+-])',body):
        if not term.strip():continue
        term=re.sub(r'S\(R(?:\(([-\d,]+)\))?,([^()]*)\)',harmonic,term)
        value=Arithmetic(term,env).parse();raw=value.as_powers_dict();powers=tuple(raw.get(v,0) for v in constants)
        grouped[powers].append(value/s.prod(v**k for v,k in zip(constants,powers)))
    for powers,terms in grouped.items():
        domain=s.QQ.frac_field(N);values=defaultdict(lambda:domain.zero)
        for term in terms:
            for idx,c in linear(s.expand(term))[1].items():values[idx] += c
        assert not {idx:c for idx,c in values.items() if c},powers
    print('Complete polarized odd-branch forward Mellin residual = 0',flush=True)
    bodies=dict(re.findall(r'^\s*\[([A-Za-z0-9]+)\]\s*=\s*(.*?);',(BUILD/'reduce.log').read_text(),re.M|re.S))
    for name in ['D0','D1','Boundary']:assert s.expand(parse_form_body(bodies[name]))==0,name
    small=-s.expand(parse_form_body(bodies['Small']));threshold=-s.expand(parse_form_body(bodies['Threshold']))
    t=s.Symbol('t');assert all(term.as_powers_dict().get(t,0)>=0 for term in s.Add.make_args(small)),'Unexpected polarized 1/x pole'
    assert all(term.as_powers_dict().get(t,0)>=0 for term in s.Add.make_args(threshold))
    g=bodies['G'].strip();assert not re.search(r'\b(?:Sinf|Mel|parity)\b',g)
    assert not re.search(r'H\(R(?:\([-\d,]*\))?,1\)',g)
    (OUT/'DPgq3-CF4.h').write_text('* Polarized CF4 coefficient of P_gq^(3), standard M scheme.\n* a_s=alpha_s/(4*pi), gamma=-Mellin(P); 0<x<1.\n* [1-x] and [1+x] are ordinary denominators.\nL DPgq3CF4 = -(\n'+g+'\n);\n')
    record=dict(all_N_forward_inverse_residual='0',branch='odd',distribution_and_boundary_residuals=['0','0','0'],
                small_x=dict(expression=str(small),through_power=1,variable='t=x, ell=ln(x)'),
                large_x=dict(expression=str(threshold),through_power=1,variable='t=1-x, ell=ln(1-x)'),
                no_small_x_inverse_power=True,no_threshold_inverse_power=True)
    (OUT/'xspace-and-endpoints.json').write_text(json.dumps(record,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','assemble','check']);args=p.parse_args()
    {'prepare':prepare,'assemble':assemble,'check':check}[args.action]()
