#!/usr/bin/env python3
"""Exact denominator removal and FORM inverse Mellin transform.

Never changes the N-space result. Signed sums retain their
integer recurrences, including parity changes when their argument shifts.
"""
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re
import subprocess
import sys
import sympy as s
from direct_abelian import ROOT, FORM
from dis_epsilon_inputs import Arithmetic
from qed_symmetry import N, H, shifted
from lux_full_result import linear

if __name__ == '__main__':
    # Endpoint helpers share these symbol registries when this file is the CLI.
    sys.modules['lux_xspace'] = sys.modules[__name__]

X = s.Symbol('x')
PARITY = s.Symbol('parity')
HPL = {}; VALUES = {}


def hp(idx):
    idx = tuple(idx)
    if not idx: return s.Integer(1)
    symbol = s.Symbol('hp_'+'_'.join('m'+str(-i) if i < 0 else str(i) for i in idx))
    HPL[symbol] = idx
    return symbol


def hv(idx):
    idx = tuple(idx)
    if not idx: return s.Integer(1)
    symbol = s.Symbol('hv_'+'_'.join('m'+str(-i) if i < 0 else str(i) for i in idx))
    VALUES[symbol] = idx
    return symbol


@lru_cache(None)
def normalize(prefactor, idx, argument=0, parity=0):
    """Remove rational denominators using exact finite-sum differences.

    Returns (indices, argument shift, numerator power of N) -> rational.
    The input is (-1)^(parity*N)*prefactor*S_idx(N+argument), at even N.
    """
    out = defaultdict(lambda: s.Integer(0))
    for term in s.Add.make_args(s.apart(prefactor, N)):
        num, den = s.fraction(term)
        if not den.has(N):
            assert not parity or not idx, ('Unexpected parity polynomial', idx)
            for (power,), c in s.Poly(term, N).terms(): out[idx, argument, power] += c
            continue
        factors = s.factor_list(den, N)[1]
        assert len(factors) == 1
        base, power = factors[0]
        a = s.Poly(base, N).eval(0)
        assert s.Poly(base, N).LC() == 1 and a.is_Integer
        a = int(a)
        c = s.cancel(term*(N+a)**power)
        assert c.is_Rational
        if not idx: parity = 0  # an external (-1)^N equals +1 on the input even branch
        sign = -1 if parity else 1
        new = (sign*power,)+idx
        coefficient = c*s.Integer(-1)**(parity*a)
        out[new, a, 0] += coefficient
        out[new, a-1, 0] -= coefficient
        if not idx: continue
        first, tail = idx[0], idx[1:]
        direction = 1 if argument > a else -1
        for j in range(min(argument, a)+1, max(argument, a)+1):
            correction = direction*c*s.Integer(-1)**(j if first < 0 else 0)/(N+a)**power/(N+j)**abs(first)
            for key, value in normalize(correction, tail, j, parity ^ (first < 0)).items():
                out[key] += value
    return {key: value for key, value in out.items() if value}


def prepare(folder):
    folder.mkdir(parents=True, exist_ok=True)
    result = json.loads((ROOT/'reports/lux-full-v1/full-result.json').read_text())
    normalized = {}
    for sector, rows in result['sectors'].items():
        values = defaultdict(lambda: s.Integer(0))
        for row in rows:
            for key, value in normalize(s.sympify(row['prefactor'], locals={'N': N}), tuple(row['indices'])).items():
                values[key] += value
        values = {key: value for key, value in values.items() if value}
        original = sum(s.sympify(row['prefactor'], locals={'N': N})*H(tuple(row['indices'])) for row in rows)
        rebuilt = sum(value*N**power*shifted(idx, shift) for (idx, shift, power), value in values.items())
        assert not linear(s.expand(rebuilt-original))[1], sector
        normalized[sector] = [dict(indices=list(map(int,idx)), shift=int(shift), power=int(power), coefficient=str(value))
                              for (idx, shift, power), value in sorted(values.items())]
        print(sector, len(values), 'denominator-free terms; exact all-N rewrite passed', flush=True)
    (folder/'normalized.json').write_text(json.dumps(normalized, indent=2)+'\n')
    indices = sorted({tuple(row['indices']) for rows in normalized.values() for row in rows if row['indices']})
    (folder/'kernel-indices.json').write_text(json.dumps(indices)+'\n')
    lines = ['#-', 'Off Statistics;', '#include harmpol.h', '#define SKIPVALUES "1"', 'CF K;', 'L F=']
    lines += [' + K('+str(i)+')*S(R('+','.join(map(str, idx))+'),N)' for i, idx in enumerate(indices)]
    lines += [';', '#call invmel(S,N,H,x)', 'Format nospaces;', 'Format 255;', 'Print +s;', '.end']
    (folder/'kernels.frm').write_text('\n'.join(lines)+'\n')
    return normalized


def parse_form_body(text):
    env = dict(x=X, t=s.Symbol('t'), ell=s.Symbol('ell'), parity=PARITY, Sinf=s.Symbol('Sinf'),
               **{'z'+str(k): s.Symbol('Z'+str(k)) for k in range(2, 10)},
               ln2=s.Symbol('LN2'), s6=s.Symbol('s6'), li4half=s.Symbol('LI4'), li5half=s.Symbol('LI5'), li6half=s.Symbol('LI6'))
    def harmonic(match):
        idx = tuple(map(int, match[1].split(','))) if match[1] else ()
        key = 'h'+str(len(env)); env[key] = hp(idx) if match[2] == 'x' else hv(idx)
        return key
    text = text.replace('sign_(N)', 'parity')
    text = re.sub(r'H\(R(?:\(([-\d,]+)\))?,(x|1)\)', harmonic, text)
    text = text.replace('[1-x]', '(1-x)').replace('[1+x]', '(1+x)')
    text = text.replace('^(-', '^(-')
    # The bounded arithmetic parser deliberately rejects negative exponents;
    # FORM inverse denominators are first rewritten as explicit divisions.
    text = re.sub(r'\(1([+-])x\)\^-(\d+)', r'(1/((1\1x)^\2))', text)
    text = re.sub(r'\b([xt])\^-(\d+)',r'(1/(\1^\2))',text)
    return Arithmetic(text, env).parse()


def parse_kernels(folder):
    text = (folder/'kernels.log').read_text()
    bodies = re.findall(r'^\s*F\s*=\s*(.*?);', text, re.M|re.S)
    assert bodies, text[-1000:]
    body = bodies[-1]
    images = defaultdict(lambda: [s.Integer(0), s.Integer(0)])
    terms = re.split(r'(?=[+-])(?![^\[]*\])', body.replace('\n','').replace(' ',''))
    # Split only at top-level signs: signs in H indices, powers and (1+-x)
    # are part of a factor.
    terms = []; start = 0; level = 0; brackets = 0
    for i, char in enumerate(body):
        if char == '(': level += 1
        elif char == ')': level -= 1
        elif char == '[': brackets += 1
        elif char == ']': brackets -= 1
        elif char in '+-' and not level and not brackets and body[:i].rstrip()[-1:] != '^':
            if body[start:i].strip(): terms.append(body[start:i])
            start = i
    if body[start:].strip(): terms.append(body[start:])
    for term in terms:
        match = re.search(r'K\((\d+)\)', term); assert match, term
        key = int(match[1]); term = term[:match.start()]+'1'+term[match.end():]
        regular = '[1-x]' in term or '[1+x]' in term
        if not regular: assert not re.search(r'H\(R.*?,x\)', term), term
        images[key][0 if regular else 1] += parse_form_body(term)
    indices = json.loads((folder/'kernel-indices.json').read_text())
    return {tuple(idx): tuple(images[i]) for i, idx in enumerate(indices)}


def derivative(expr):
    total = s.diff(expr, X)
    for atom in expr.free_symbols.intersection(HPL):
        idx = HPL[atom]; first = idx[0]
        if abs(first) > 1:
            diff = hp(((first-1) if first > 0 else (first+1),)+idx[1:])/X
        else:
            diff = hp(idx[1:])/(X if first == 0 else (1-X if first == 1 else 1+X))
        total += s.diff(expr, atom)*diff
    return total


def form_expr(expr):
    # Combine coefficients in QQ(x), keeping zetas and HPLs as monomials.
    # This avoids factoring a large multivariate expression or emitting
    # inverse powers of polynomial sums, which FORM does not normalize.
    domain = s.QQ.frac_field(X)
    grouped = defaultdict(lambda: domain.zero)
    for term in s.Add.make_args(s.expand(expr)):
        atoms = sorted(term.free_symbols-{X}, key=str)
        powers = term.as_powers_dict()
        key = tuple((a,powers[a]) for a in atoms)
        assert all(k.is_Integer for a,k in key)
        coefficient = term.xreplace({a:s.Integer(1) for a in atoms})
        grouped[key] += domain.from_sympy(coefficient)
    output = []
    for key, c in grouped.items():
        if not c: continue
        num, den = s.fraction(domain.to_sympy(c))
        constant, factors = s.factor_list(den, X)
        monomial = s.prod(a**k for a,k in key)
        part = '('+str(monomial*num/constant).replace('**','^')+')'
        for base, power in factors:
            if base == X: part += '/x^'+str(power)
            elif base == X+1: part += '/[1+x]^'+str(power)
            elif base == X-1:
                part = ('-' if power % 2 else '')+'('+part+')/[1-x]^'+str(power)
            else: raise ValueError('Unexpected x-space denominator '+str(base))
        output.append('('+part+')')
    text = '+'.join(output) if output else '0'
    for atom in sorted(HPL, key=lambda x: -len(str(x))):
        text = re.sub(r'\b'+str(atom)+r'\b', 'H(R('+','.join(map(str,HPL[atom]))+'),x)', text)
    for atom in sorted(VALUES, key=lambda x: -len(str(x))):
        text = re.sub(r'\b'+str(atom)+r'\b', 'H(R('+','.join(map(str,VALUES[atom]))+'),1)', text)
    for k in range(2, 10): text = text.replace('Z'+str(k), 'z'+str(k))
    return text.replace('LN2','ln2').replace('LI4','li4half').replace('LI5','li5half').replace('LI6','li6half')


def assemble(folder):
    print('Parsing 375 published-library inverse kernels',flush=True)
    images = parse_kernels(folder)
    print('Kernel parsing complete',flush=True)
    normalized = json.loads((folder/'normalized.json').read_text())
    pieces = [[],[]]; endpoints = [[],[]]
    for sector, rows in normalized.items():
        z = s.Integer(1) if sector == 'rational' else s.Symbol(sector)
        for row in rows:
            idx = tuple(row['indices']); shift = row['shift']; power = row['power']
            assert power in [0,1]
            regular, endpoint = images[idx] if idx else (s.Integer(0), s.Integer(1))
            coefficient = s.Rational(row['coefficient'])*z
            pieces[power].append(coefficient*X**(shift+1)*regular.subs(PARITY, s.Integer(-1)**shift))
            endpoints[power].append(coefficient*endpoint.subs(PARITY, s.Integer(-1)**shift))
    f = [s.expand(s.Add(*v)) for v in pieces]; delta = [s.expand(s.Add(*v)) for v in endpoints]
    print('Shifted kernels assembled; writing the rational coefficients',flush=True)
    for k in range(2):
        (folder/('F'+str(k)+'.txt')).write_text(form_expr(f[k])+'\n')
        (folder/('delta'+str(k)+'.txt')).write_text(form_expr(delta[k])+'\n')
    # The regular inverse of N*F1 is -x*dF1/dx; its possible boundary
    # delta is checked from F1(1) after endpoint expansion, not discarded.
    gamma = s.expand(f[0]-X*derivative(f[1]))
    (folder/'gamma-regular.txt').write_text(form_expr(gamma)+'\n')
    print('Regular inverse and boundary coefficients saved',flush=True)
    return f, delta, gamma


def reduction_input(folder):
    from lux_endpoints import expand_expression
    expressions = {name:parse_form_body((folder/(file+'.txt')).read_text())
                   for name,file in [('F0','F0'),('F1','F1'),('D0','delta0'),('D1','delta1'),('G','gamma-regular')]}
    for label, value, at_one, order in [('Small',expressions['G'],False,0),
                                       ('Threshold',expressions['G'],True,0),
                                       ('Boundary',expressions['F1'],True,0)]:
        print('Expanding '+label,flush=True)
        expressions[label] = expand_expression(value,at_one,order)
        (folder/(label+'-raw.txt')).write_text(form_expr(expressions[label])+'\n')
    lines = ['#-', 'Off Statistics;', '#include harmpol.h', 'S ell,t;']
    lines += ['L ['+name+'] = '+form_expr(expr)+';' for name,expr in expressions.items()]
    lines += ['repeat id H(R(?a,n?!{0,1,-1},?b),1)=H(R(?a,0,n-sig_(n),?b),1);',
              '.sort', '#call htables(6)']
    for k in range(1,7):
        args = ','.join('n'+str(i) for i in range(1,k+1))
        patterns = ','.join('n'+str(i)+'?' for i in range(1,k+1))
        lines.append('id H(R('+patterns+'),1)=Htab'+str(k)+'('+args+');')
    lines += ['id z4=2/5*z2^2;', 'id z6=8/35*z2^3;', 'Format nospaces;', 'Format 255;', 'Print +s;', '.end']
    (folder/'reduce.frm').write_text('\n'.join(lines)+'\n')
    print('Endpoint and constant reduction program prepared',flush=True)


def roundtrip_input(folder):
    normalized=json.loads((folder/'normalized.json').read_text())
    expected=[]
    for sector,rows in normalized.items():
        z={'rational':'1','Z3':'z3','Z4':'z4','Z5':'z5'}[sector]
        for row in rows:
            a=row['shift'];arg='N'+('+'+str(a) if a>0 else str(a) if a<0 else '')
            h='S(R('+','.join(map(str,row['indices']))+'),'+arg+')' if row['indices'] else '1'
            expected.append('('+row['coefficient']+')*'+z+'*N^'+str(row['power'])+'*'+h)
    integrand='('+ (folder/'F0.txt').read_text()+')+N*('+ (folder/'F1.txt').read_text()+')'
    lines=['#-','Off Statistics;','#include harmpol.h',
           'L [Roundtrip]=Mel*('+integrand+')/x-('+ '+'.join(expected)+');',
           'id 1/[1-x]/[1+x]=1/2/[1-x]+1/2/[1+x];',
           '#call hmellin(H,x,S,N)','id sign_(N)=1;','.sort',
           'repeat id H(R(?a,n?!{0,1,-1},?b),1)=H(R(?a,0,n-sig_(n),?b),1);',
           '.sort','#call htables(6)']
    for k in range(1,7):
        args=','.join('n'+str(i) for i in range(1,k+1))
        patterns=','.join('n'+str(i)+'?' for i in range(1,k+1))
        lines.append('id H(R('+patterns+'),1)=Htab'+str(k)+'('+args+');')
    lines+=['id z4=2/5*z2^2;','id z6=8/35*z2^3;','Format nospaces;','Format 255;','Print +s;','.end']
    (folder/'roundtrip.frm').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare','assemble','reduce','roundtrip'])
    parser.add_argument('--folder', default='build/lux-xspace-v1')
    args = parser.parse_args(); folder = ROOT/args.folder
    {'prepare':prepare,'assemble':assemble,'reduce':reduction_input,'roundtrip':roundtrip_input}[args.action](folder)
