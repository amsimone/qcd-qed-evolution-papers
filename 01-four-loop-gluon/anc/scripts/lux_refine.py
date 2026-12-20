#!/usr/bin/env python3
"""Shuffle reduction and next-power endpoints of the CF4 inverse.

The linear HPL representation (Pgq3-CF4.h) and the numerical evaluator
remain independent controls.
"""
from collections import Counter, defaultdict
from functools import lru_cache
import argparse
import json
import re
import sympy as s
from direct_abelian import ROOT
from lux_xspace import X, HPL, hp, parse_form_body, form_expr
from lux_endpoints import letters, expand_expression

OUT = ROOT/'reports/lux-refined-v1'
BUILD = ROOT/'build/lux-refined-v1'


def group(expr):
    domain = s.QQ.frac_field(X)
    result = defaultdict(lambda: domain.zero)
    for term in s.Add.make_args(s.expand(expr)):
        atoms = term.free_symbols-{X}
        powers = term.as_powers_dict()
        key = tuple(sorted(((a, int(powers[a])) for a in atoms), key=lambda a: str(a[0])))
        result[key] += domain.from_sympy(term.xreplace({a:s.Integer(1) for a in atoms}))
    return domain, {key:c for key,c in result.items() if c}


def expression(domain, groups):
    return s.Add(*(domain.to_sympy(c)*s.prod(a**k for a,k in key) for key,c in groups.items()))


@lru_cache(None)
def shuffle(a, b):
    if not a: return {b:1}
    if not b: return {a:1}
    out = Counter()
    for w,c in shuffle(a[1:], b).items(): out[(a[0],)+w] += c
    for w,c in shuffle(a, b[1:]).items(): out[(b[0],)+w] += c
    return dict(out)


def factors(word):
    """Duval factorization into nonincreasing Lyndon words, -1 < 0 < 1."""
    result=[]; i=0
    while i < len(word):
        j=i+1; k=i
        while j < len(word) and word[k] <= word[j]:
            k=i if word[k] < word[j] else k+1
            j += 1
        while i <= k:
            result.append(word[i:i+j-k]); i += j-k
    assert tuple(a for part in result for a in part)==word
    assert result==sorted(result, reverse=True)
    return tuple(result)


def product_words(words):
    out={():1}
    for word in words:
        new=defaultdict(lambda:s.Integer(0))
        for a,c in out.items():
            for b,d in shuffle(a,word).items():new[b] += c*d
        out=dict(new)
    return out


@lru_cache(None)
def lyndon(word):
    if not word:return s.Integer(1)
    parts=factors(word)
    if len(parts)==1:return hp(word)
    shuffled=product_words(parts)
    leading=shuffled.pop(word)
    assert all(w < word for w in shuffled)
    return s.expand((s.prod(lyndon(w) for w in parts)-sum(c*lyndon(w) for w,c in shuffled.items()))/leading)


def source():
    text=(ROOT/'reports/lux-xspace-v1/Pgq3-CF4.h').read_text()
    body=text.split('L Pgq3CF4 = -(',1)[1].rsplit(');',1)[0]
    return -parse_form_body(body)


def compact():
    OUT.mkdir(exist_ok=True); BUILD.mkdir(exist_ok=True)
    original=source(); domain, grouped=group(original)
    simple=expression(domain,grouped)
    before={letters(HPL[a]) for a in original.free_symbols.intersection(HPL)}
    active={letters(HPL[a]) for a in simple.free_symbols.intersection(HPL)}
    print('Rational collection:',len(before),'to',len(active),'HPL words',flush=True)
    reduced=s.expand(simple.xreplace({a:lyndon(letters(HPL[a])) for a in simple.free_symbols.intersection(HPL)}))
    domain, reduced_groups=group(reduced)
    reduced=expression(domain,reduced_groups)
    # Independent exact shuffle re-expansion of the complete result.
    rebuilt=defaultdict(lambda:domain.zero)
    for key,c in reduced_groups.items():
        words=[]; constants=[]
        for a,k in key:
            if a in HPL:words += [letters(HPL[a])]*k
            else:constants.append((a,k))
        for w,m in product_words(words).items():
            rebuilt[tuple(constants),w] += c*domain.from_sympy(m)
    expected=defaultdict(lambda:domain.zero)
    for key,c in grouped.items():
        constants=[]; word=()
        for a,k in key:
            if a in HPL:assert k==1; word=letters(HPL[a])
            else:constants.append((a,k))
        expected[tuple(constants),word] += c
    assert all(rebuilt.get(k,domain.zero)==expected.get(k,domain.zero) for k in rebuilt.keys()|expected.keys())
    primitives=sorted({letters(HPL[a]) for a in reduced.free_symbols.intersection(HPL)})
    assert all(len(factors(w))==1 for w in primitives)
    record=dict(original_HPL_words=len(before),collected_HPL_words=len(active),
                Lyndon_primitives=len(primitives),nonlogarithmic_primitives=sum(len(w)>1 for w in primitives),
                primitive_words=primitives,linear_monomials=len(grouped),product_monomials=len(reduced_groups),
                complete_exact_shuffle_residual='0',alphabet_order=[-1,0,1],
                convention='CF4 stripped from P_gq^(3), a_s=alpha_s/(4*pi)')
    (OUT/'Pgq3-CF4-collected.h').write_text('* Exact rational collection of reports/lux-xspace-v1/Pgq3-CF4.h.\nL Pgq3CF4 = '+form_expr(simple)+';\n')
    (OUT/'Pgq3-CF4-Lyndon.h').write_text('* Exact shuffle reduction; H_0=ln(x), H_1=-ln(1-x), H_-1=ln(1+x).\nL Pgq3CF4 = '+form_expr(reduced)+';\n')
    (OUT/'shuffle-check.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({k:v for k,v in record.items() if k!='primitive_words'}),flush=True)
    return simple


def endpoints():
    OUT.mkdir(exist_ok=True); BUILD.mkdir(exist_ok=True)
    expr=source()
    domain,groups=group(expr); expr=expression(domain,groups)
    values={}
    for name,at_one in [('Small',False),('Threshold',True)]:
        print('Expanding',name,'through first subleading power',flush=True)
        values[name]=expand_expression(expr,at_one,1)
    lines=['#-','Off Statistics;','#include harmpol.h','S ell,t;']
    lines += ['L ['+name+'] = '+form_expr(value)+';' for name,value in values.items()]
    lines += ['repeat id H(R(?a,n?!{0,1,-1},?b),1)=H(R(?a,0,n-sig_(n),?b),1);','.sort','#call htables(6)']
    for k in range(1,7):
        args=','.join('n'+str(i) for i in range(1,k+1))
        patterns=','.join('n'+str(i)+'?' for i in range(1,k+1))
        lines.append('id H(R('+patterns+'),1)=Htab'+str(k)+'('+args+');')
    lines += ['id z4=2/5*z2^2;','id z6=8/35*z2^3;','Format nospaces;','Format 255;','Print +s;','.end']
    (BUILD/'endpoints.frm').write_text('\n'.join(lines)+'\n')
    print('FORM endpoint input prepared',flush=True)


def finish_endpoints():
    bodies=dict(re.findall(r'^\s*\[([A-Za-z]+)\]\s*=\s*(.*?);',(BUILD/'endpoints.log').read_text(),re.M|re.S))
    assert set(bodies)=={'Small','Threshold'}
    previous=json.loads((ROOT/'reports/lux-xspace-v1/endpoints-and-checks.json').read_text())
    t=s.Symbol('t'); ell=s.Symbol('ell'); result={}
    for name,key in [('Small','small_x'),('Threshold','large_x')]:
        expr=s.expand(parse_form_body(bodies[name]))
        assert not any(str(a).startswith('hv_') for a in expr.free_symbols)
        old=s.sympify(previous[key]['expression'])
        assert s.expand(expr-t*expr.coeff(t,1)-old)==0
        result[key]=dict(through_power=1,expression=str(expr),power_one_polynomial=str(expr.coeff(t,1)),
                         previous_power_zero_residual='0',variable=previous[key]['variable'])
    (OUT/'endpoints-order1.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['compact','endpoints','finish-endpoints'])
    args=parser.parse_args()
    {'compact':compact,'endpoints':endpoints,'finish-endpoints':finish_endpoints}[args.action]()
