#!/usr/bin/env python3
"""Feasibility gate for the O(alpha alpha_s^3) photon row (P_gamma q^(3,1), P_gamma g^(3,1)) from LUX.

Input inventory and validation only; no assembly of the (3,1) result.

Checks:
  1. 2208.14325 anc/Nspace.m renormalised coefficient functions (F2, FL; NS, PS, gluon, d_abc) against the
     independent MVV results hep-ph/0504242 hepres3.h, orders a_s^1..a_s^3, exact at even N = 4, 6, 8.
     hepres3.h has theta(N-3)/delta(N-2) terms; only the generic branch (theta -> 1, delta -> 0) is used, and only
     at N >= 4 (its explicit N = 2 values are known to disagree with the paper; cf. paper_special_three).
     nf_MVV -> 2 T_F N_F.  d_abc sectors are compared up to a
     single normalisation constant (different flavour-factor conventions), required to be N-independent.
  2. 2208 printed c_{F_L,g}^{(2,1)} (cFLg21): one operator is missing at a line break in the C_F N_F T_F
     block. The paper states that all 1/(N-2) poles cancel; only '+' achieves that. tex_fixed() inserts it,
     after asserting the exact source context.  A scan of eqs_l1.tex / eqs_l2-F2uFL.tex finds no other case.
Output: reports/lux-photon-row-31-gate-v1/inputs-check.json
"""
import json
import re
from functools import lru_cache
from math import factorial
from pathlib import Path
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic
from qed_symmetry import N, H, shifted
import photon_row_inputs as I
from photon_row_inputs import CF, CA, TF, NF, ZS, AS, LQ, value, reduce_zetas, at_two

OUT = ROOT/'reports/lux-photon-row-31-gate-v1'
HEPRES3 = ROOT/'external/arxiv-hep-ph-0504242v1/hepres3.h'
D33, FL11, FLG11, DABC, NA, NR, NC = s.symbols('D33 FL11 FLG11 DABC NA NR NC')
COLOUR = (CF, CA, TF, NF, D33, FL11, FLG11, DABC, NA, NR)


@lru_cache(None)
def nspace_full(name, order):
    """Coefficient of as^order of Nspace.m rule `name` at Q^2 = mu^2 (D33 allowed; else as I.nspace)."""
    body = I._nspace_rules()[name].replace('as[MS]', 'AS').replace('Log[Q2/mu2]', 'LQ')
    env = {}
    def harm(m):
        idx = tuple(int(v) for v in re.sub(r'\s+', '', m[1]).split(','))
        key = 'HH'+str(len(env)); env[key] = H(idx); return key
    body = re.sub(r'S\[\s*([-\d,\s]+?),\s*n\s*\]', harm, body)
    if '[' in body: raise ValueError('Unparsed Mathematica head in '+name)
    env.update(dict(n=N, AS=AS, LQ=LQ, CF=CF, CA=CA, NF=NF, TF=TF, D33=D33, NC=NC, NA=NA, z2=ZS[2], z3=ZS[3], z5=ZS[5]))
    if not re.fullmatch(r'[\sA-Za-z0-9_+\-*/^()]*', body): raise ValueError('Unexpected characters in '+name)
    unknown = set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', body))-set(env)
    if unknown: raise ValueError('Unexpected names in '+name+': '+str(sorted(unknown)))
    expr = s.sympify(body, locals=env)
    return s.expand((s.diff(expr, AS, order).subs(AS, 0)/factorial(order)).subs(LQ, 0))


@lru_cache(None)
def mvv3(name):
    """MVV coefficient function from hepres3.h (generic N; nf -> 2 TF NF)."""
    m = re.search(r'^L\s+'+name+r'\s*=\s*(.*?);', HEPRES3.read_text(), re.S | re.M)
    if not m: raise ValueError('Missing '+name)
    body = m[1].replace('[dabc^2/n]', 'DABC').replace('cOlNA', 'NA').replace('cOlNR', 'NR')
    # generic even-N branch, used here only at N >= 4: theta(N-3) -> 1, delta(N-2) -> 0
    body = body.replace('theta( - 3 + N)', '1').replace('delta( - 2 + N)', '0')
    if re.search(r'theta|delta', body): raise ValueError('Unexpected theta/delta in '+name)
    env = dict(N=N, ca=CA, cf=CF, nf=2*TF*NF, fl11=FL11, flg11=FLG11, DABC=DABC, NA=NA, NR=NR,
               **{'z'+str(k): ZS[k] for k in [2, 3, 4, 5]})
    def harm(mm):
        if not re.fullmatch(r'[N\d+\-\s]+', mm[2]): raise ValueError('Unexpected harmonic argument')
        idx = tuple(map(int, mm[1].split(','))); off = s.expand(s.sympify(mm[2], locals={'N': N})-N)
        if not off.is_Integer: raise ValueError('Unexpected harmonic shift')
        key = 'h'+str(len(env)); env[key] = shifted(idx, int(off)); return key
    body = re.sub(r'S\(R\(([-\d,]+)\),([^()]*)\)', harm, body)
    body = re.sub(r'den\(([^()]*)\)', r'(1/(\1))', body)
    body = re.sub(r'\b(NA|NR)\^-(\d+)', r'(1/\1^\2)', body)   # FORM negative powers of colour symbols
    return s.expand(Arithmetic(body, env).parse())


def colour_split(expr):
    out = {}
    for term in s.Add.make_args(s.expand(expr)):
        p = term.as_powers_dict(); mono = tuple(int(p.get(c, 0)) for c in COLOUR)
        out[mono] = out.get(mono, 0)+term/s.prod([c**k for c, k in zip(COLOUR, mono)])
    return out


def mono_str(mono):
    return '*'.join(str(c)+(f'^{k}' if k != 1 else '') for c, k in zip(COLOUR, mono) if k) or '1'


def compare(ours, theirs, n):
    """Exact per-colour-monomial difference at N = n; returns {monomial: residual} for non-zero ones."""
    a = colour_split(value(ours, n)); b = colour_split(value(theirs, n)); bad = {}
    for mono in set(a) | set(b):
        r = reduce_zetas(s.expand(a.get(mono, 0)-b.get(mono, 0)))
        if r != 0: bad[mono_str(mono)] = str(r)
    return bad


PAIRS = [  # (Nspace.m rule, order, MVV name, d_abc symbol to drop on the MVV side)
    ('CqF2NS', 1, 'c2qq1', None), ('CqFLNS', 1, 'cLqq1', None), ('CgF2A', 1, 'c2gg1', None), ('CgFLA', 1, 'cLgg1', None),
    ('CqF2NS', 2, 'c2qq2', None), ('CqFLNS', 2, 'cLqq2', None), ('CgF2A', 2, 'c2gg2', None), ('CgFLA', 2, 'cLgg2', None),
    ('CqF2PS', 2, 'c2qqps2', None), ('CqFLPS', 2, 'cLqqps2', None),
    ('CqF2NS', 3, 'c2qq3', FL11), ('CqFLNS', 3, 'cLqq3', FL11), ('CgF2A', 3, 'c2gg3', FLG11), ('CgFLA', 3, 'cLgg3', FLG11),
    ('CqF2PS', 3, 'c2qqps3', None), ('CqFLPS', 3, 'cLqqps3', None)]
DABC_PAIRS = [('CqF2D33', 'c2qq3', FL11), ('CqFLD33', 'cLqq3', FL11), ('CgF2D33', 'c2gg3', FLG11), ('CgFLD33', 'cLgg3', FLG11)]


def check_coefficient_functions(ns=(4, 6, 8)):
    out = {}
    for rule, order, name, drop in PAIRS:
        theirs = mvv3(name)
        if drop is not None: theirs = s.expand(theirs.subs(drop, 0))
        res = {str(n): compare(nspace_full(rule, order), theirs, n) for n in ns}
        out[f'{rule} a^{order} vs {name}'] = res or {}
        print(rule, order, name, {n: ('ok' if not v else v) for n, v in res.items()}, flush=True)
    ratios = {}
    for rule, name, sym in DABC_PAIRS:
        ours = nspace_full(rule, 3); theirs = s.expand(mvv3(name).coeff(sym, 1))
        r = {str(n): str(s.nsimplify(s.simplify(reduce_zetas(value(ours, n))/reduce_zetas(value(theirs, n))))) for n in ns}
        ratios[f'{rule} / [{sym}] {name}'] = r
        print(rule, name, 'ratio', r, flush=True)
    return out, ratios


# ----------------------------------------------------------------------------- cFLg21 missing operator

def _cflg21_body():
    text = (I.SRC2208/'formulae'/'eqs_l2-F2uFL.tex').read_text()
    return text.split('%%%texparser:LHS:cFLg21%%%', 1)[1].split('%%%texparser:LHS:', 1)[0].split('&=&', 1)[1]


def _parse(body):
    body = re.sub(r'\\(?:end|begin)\{eqnarray\}', '', body)
    body = re.sub(r'\\textcolor\{blue\}\{([^}]*)\}', I._colour, body)
    env = dict(N=N, CF=CF, CA=CA, NF=NF, TF=TF, **{'Z'+str(k): ZS[k] for k in [2, 3, 5]}, **I.polynomials(2))
    return s.expand(Arithmetic(body, env).parse())


def tex_fixed(label):
    """2208 coefficient as printed, except cFLg21 with the missing '+' restored (see module docstring)."""
    if label != 'cFLg21': return I.tex(label)
    body = _cflg21_body(); i = body.index('\\frac{16 P_{53}}')
    assert body.count('\\frac{16 P_{53}}') == 1
    before = re.sub(r'\s+', ' ', body[:i]).rstrip()
    assert before.endswith('-\\frac{16 (5+3 N) S_2}{(1+N) (2+N) (3+N)} \\nonumber\\\\ &&'), before[-90:]
    return _parse(body[:i]+'+'+body[i:])


def check_cflg21():
    body = _cflg21_body(); i = body.index('\\frac{16 P_{53}}')
    out = {}
    for label, text in [('as printed (juxtaposition = product)', body), ('missing +', body[:i]+'+'+body[i:]),
                        ('missing -', body[:i]+'-'+body[i:])]:
        try: out[label] = 'removable at N=2; value '+str(at_two(_parse(text)))
        except ValueError as exc: out[label] = 'NOT removable: '+str(exc)
        print('cFLg21', label, '->', out[label][:160], flush=True)
    assert s.expand(tex_fixed('cFLg21')-_parse(body[:i]+'+'+body[i:])) == 0
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cf, ratios = check_coefficient_functions()
    record = dict(nspace_vs_mvv=cf, dabc_ratios=ratios, cflg21=check_cflg21(),
                  conventions='a_s = alpha_s/(4 pi) in both sources; nf_MVV -> 2 T_F N_F; Q^2 = mu^2.')
    record['nspace_vs_mvv_all_agree'] = all(not v for r in cf.values() for v in r.values())
    record['dabc_ratio_N_independent'] = all(len(set(r.values())) == 1 for r in ratios.values())
    (OUT/'inputs-check.json').write_text(json.dumps(record, indent=1, sort_keys=True)+'\n')
    print('Nspace.m = MVV (non-d_abc, orders 1-3, N = 4, 6, 8):', record['nspace_vs_mvv_all_agree'],
          '| d_abc ratios N-independent:', record['dabc_ratio_N_independent'], flush=True)


if __name__ == '__main__':
    main()
