#!/usr/bin/env python3
"""Primary-source inputs for the full-colour LUX photon row (P_gamma q, P_gamma g).

Exact values at integer (even) N, with colour factors symbolic:
  CF, CA, TF, NF (NF = internal flavour number; see the struck-flavour convention below)
  Z2, Z3, Z4, Z5 (zeta values)

Sources (all read as data):
  * 2208.14325 formulae/eqs_l1.tex, eqs_l2-F2uFL.tex (+ poly_*.tex): DIS coefficient functions
    c^{(1,0)}, c^{(1,1)}, c^{(1,2)}, c^{(2,0)}, c^{(2,1)}; 2208 uses eps = D - 4.
  * 2208.14325 anc/Nspace.m: renormalised N-space coefficient functions incl. Log[Q2/mu2]
    (used as an independent transcription and RGE-log cross-check).
  * hep-ph/0403192 hepres.h and hep-ph/0404111 hepres2.h: one- and two-loop anomalous dimensions
    gamma = -P (MVV; a_s = alpha_s/(4 pi); nf with T_F = 1/2 implicit -> nf = 2 TF NF here).

Struck-flavour convention.  Per flavour k, with q_k^+ = q_k + qbar_k, a row (A, B, G) means
    quark k coefficient  e_k^2 A + (sum_i e_i^2) B,      gluon coefficient (sum_i e_i^2) G.
The objects whose single NF power is a struck-flavour sum (C_ps, C_g, P_ps, P_qg) are divided by
NF once ("hat" quantities); every remaining NF is an internal flavour loop.

The even-N analytic continuation is used throughout (F2, FL and the + combinations are C-even).
N = 2 needs care: the 2208 N-space expressions have removable (N-2) poles; they are evaluated by
the depth-one Taylor jets of lux_full_feasibility (extended to full colour). The MVV FORM files
carry the explicit N = 2 values through delta(N-2).
"""
from functools import lru_cache
from math import factorial
from pathlib import Path
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic, clean
from qed_symmetry import N, H, HARMONICS, shifted
from moment_algebra import harmonic

EXT = ROOT/'external'
SRC2208 = EXT/'arxiv-2208.14325v1'
HEPRES = EXT/'arxiv-hep-ph-0403192v1/hepres.h'
HEPRES2 = EXT/'arxiv-hep-ph-0404111v1/hepres2.h'

CF, CA, TF, NF = s.symbols('CF CA TF NF')
ZS = {k: s.Symbol('Z'+str(k)) for k in [2, 3, 4, 5, 6]}
COLOURS = [CF, CA, TF, NF]


def reduce_zetas(expr):
    return s.expand(s.expand(expr).subs({ZS[2]**3: s.Rational(35, 8)*ZS[6]}).subs(ZS[2]**2, s.Rational(5, 2)*ZS[4]))


# ----------------------------------------------------------------------------- evaluation at N

def rat(q):
    return s.Rational(q.numerator, q.denominator)


def depth_one_jet(idx, order, x):
    """Taylor jet of S_idx(2 + x), even-N continuation (from lux_full_feasibility, unchanged)."""
    result = rat(harmonic(idx, 2))
    if not order: return result
    if len(idx) != 1: raise ValueError('A nested sum occurs with a removable pole: '+str(idx))
    a = idx[0]; r = abs(a)
    for k in range(1, order+1):
        z = ZS[r+k]
        if a > 0:
            c = (-1)**(k+1)*s.rf(r, k)/factorial(k)*(z-rat(harmonic((r+k,), 2)))
        else:
            c = (-1)**k*s.rf(r, k)/factorial(k)*((1-s.Rational(1, 2)**(r+k-1))*z-1+s.Rational(1, 2)**(r+k))
        result += c*x**k
    return result


def at_two(expr):
    """Value at N = 2 of an expression with removable (N-2) poles (full colour)."""
    expr = s.expand(expr)
    atoms = sorted(expr.free_symbols & HARMONICS.keys(), key=str)
    others = sorted(expr.free_symbols - set(atoms) - {N}, key=str)
    gens = atoms+others; domain = s.QQ.frac_field(N)
    if not gens: gens = [s.Symbol('dummy')]
    poly = s.Poly(expr, *gens, domain=domain)
    x = s.Symbol('x'); total = s.Integer(0); residues = {}
    for powers, raw in poly.rep.to_dict().items():
        num, den = s.fraction(s.cancel(domain.to_sympy(raw))); den = s.Poly(den, N); pole = 0
        while den.eval(2) == 0:
            den = den.exquo(s.Poly(N-2, N)); pole += 1
        regular = num/den.as_expr()
        rjet = sum(s.diff(regular, N, k).subs(N, 2)/factorial(k)*x**k for k in range(pole+1))
        hjet = s.prod([g**p for g, p in zip(gens[len(atoms):], powers[len(atoms):])])
        for atom, power in zip(atoms, powers[:len(atoms)]):
            if power: hjet *= depth_one_jet(HARMONICS[atom], pole, x)**power
        term = s.expand(rjet*hjet)
        total += term.coeff(x, pole)
        for degree in range(1, pole+1):
            residues[degree] = residues.get(degree, 0)+term.coeff(x, pole-degree)
    bad = {k: v for k, v in residues.items() if reduce_zetas(v) != 0}
    if bad: raise ValueError('Non-removable pole at N=2: '+str(bad))
    return reduce_zetas(total)


def value(expr, n):
    """Exact value at integer n >= 2 (even-N continuation)."""
    expr = s.sympify(expr)
    if n == 2: return at_two(expr)
    env = {N: s.Integer(n)}
    env.update({sym: rat(harmonic(idx, n)) for sym, idx in HARMONICS.items() if sym in expr.free_symbols})
    return reduce_zetas(expr.subs(env))


# ----------------------------------------------------------------------------- 2208 TeX (full colour)

@lru_cache(None)
def polynomials(loops):
    name = 'poly_l1.tex' if loops == 1 else 'poly_l2-F2uFL.tex'
    text = (SRC2208/'formulae'/name).read_text()
    pieces = list(re.finditer(r'P_\{?(\d+)\}?\s*&=&', text))
    out = {}
    for i, match in enumerate(pieces):
        body = text[match.end():pieces[i+1].start() if i+1 < len(pieces) else len(text)]
        body = re.sub(r'\\end\{eqnarray\}', '', body)
        out['P'+match[1]] = Arithmetic(body, {'N': N}).parse()
    return out


def _colour(match):
    inner = match[1].replace('C_F', 'CF').replace('C_A', 'CA').replace('N_F', 'NF').replace('T_F', 'TF')
    return ' ('+inner+') '


@lru_cache(None)
def tex(label):
    """Full-colour 2208 coefficient c_{I,a}^{(n,k)} as printed (label e.g. cF2qNS20, cFLg11)."""
    loops = int(re.search(r'(\d)\d$', label)[1])
    name = 'eqs_l1.tex' if loops == 1 else 'eqs_l2-F2uFL.tex'
    text = (SRC2208/'formulae'/name).read_text()
    marker = '%%%texparser:LHS:'+label+'%%%'
    if marker not in text: raise ValueError('Missing DIS coefficient '+label)
    body = text.split(marker, 1)[1].split('%%%texparser:LHS:', 1)[0].split('&=&', 1)[1]
    body = re.sub(r'\\(?:end|begin)\{eqnarray\}', '', body)
    body = re.sub(r'\\textcolor\{blue\}\{([^}]*)\}', _colour, body)
    env = dict(N=N, CF=CF, CA=CA, NF=NF, TF=TF, **{'Z'+str(k): ZS[k] for k in [2, 3, 5]}, **polynomials(loops))
    return s.expand(Arithmetic(body, env).parse())


# ----------------------------------------------------------------------------- 2208 anc/Nspace.m

AS, LQ = s.symbols('AS LQ')


@lru_cache(None)
def _nspace_rules():
    text = (SRC2208/'anc/Nspace.m').read_text()
    text = text[text.index('{CqF2NS[N] ->'):]
    heads = list(re.finditer(r'(\w+)\[N(?:, (\w+))?\] ->', text))
    out = {}
    for i, h in enumerate(heads):
        body = text[h.end():heads[i+1].start() if i+1 < len(heads) else len(text)]
        body = body.strip().rstrip('}').strip().rstrip(',')
        out[h[1]+('_'+h[2] if h[2] else '')] = body
    return out


@lru_cache(None)
def nspace(name, order):
    """Coefficient of as^order of 2208 anc/Nspace.m rule `name`, as a polynomial in LQ = ln(Q^2/mu^2)."""
    body = _nspace_rules()[name]
    body = body.replace('as[MS]', 'AS').replace('Log[Q2/mu2]', 'LQ')
    env = {}
    def harm(m):
        idx = tuple(int(v) for v in re.sub(r'\s+', '', m[1]).split(','))
        key = 'HH'+str(len(env)); env[key] = H(idx); return key
    body = re.sub(r'S\[\s*([-\d,\s]+?),\s*n\s*\]', harm, body)
    if '[' in body: raise ValueError('Unparsed Mathematica head in '+name)
    env.update(dict(n=N, AS=AS, LQ=LQ, CF=CF, CA=CA, NF=NF, TF=TF, z2=ZS[2], z3=ZS[3], z5=ZS[5]))
    # Source text is data: only arithmetic characters and known names may reach sympify.
    if not re.fullmatch(r'[\sA-Za-z0-9_+\-*/^()]*', body):
        raise ValueError('Unexpected characters in '+name)
    unknown = set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', body))-set(env)
    if unknown: raise ValueError('Unexpected names in '+name+': '+str(sorted(unknown)))
    expr = s.sympify(body, locals=env)
    coeff = s.diff(expr, AS, order).subs(AS, 0)/factorial(order)
    return s.expand(coeff)


# ----------------------------------------------------------------------------- MVV FORM anomalous dimensions

TH, DL = s.symbols('TH DL')


@lru_cache(None)
def form(name):
    """MVV N-space gamma (as printed) with nf -> 2 TF NF; theta(N-3) -> TH, delta(N-2) -> DL."""
    found = [m for path in (HEPRES, HEPRES2)
             for m in [re.search(r'^L\s+'+name+r'\s*=\s*(.*?);', Path(path).read_text(), re.S | re.M)] if m]
    if len(found) != 1: raise ValueError('FORM expression not found uniquely: '+name)
    body = found[0][1]
    env = dict(N=N, ca=CA, cf=CF, nf=2*TF*NF, TH=TH, DL=DL, **{'z'+str(k): ZS[k] for k in [2, 3, 4, 5]})
    def harm(m):
        if not re.fullmatch(r'[N\d+\-\s]+', m[2]): raise ValueError('Unexpected harmonic argument')
        idx = tuple(map(int, m[1].split(','))); off = s.expand(s.sympify(m[2], locals={'N': N})-N)
        if not off.is_Integer: raise ValueError('Unexpected harmonic shift')
        key = 'h'+str(len(env)); env[key] = shifted(idx, int(off)); return key
    body = re.sub(r'S\(R\(([-\d,]+)\),([^()]*)\)', harm, body)
    body = body.replace('theta( - 3 + N)', 'TH').replace('delta( - 2 + N)', 'DL')
    body = re.sub(r'den\(([^()]*)\)', r'(1/(\1))', body)
    if 'theta' in body or 'delta' in body: raise ValueError('Unexpected theta/delta in '+name)
    return s.expand(Arithmetic(body, env).parse())


def form_value(name, n):
    expr = form(name).subs({TH: 1 if n >= 3 else 0, DL: 1 if n == 2 else 0})
    return value(expr, n)


# ----------------------------------------------------------------------------- assembled inputs at N

def strip_nf(expr, what):
    expr = s.expand(expr)
    if expr != 0 and any(s.Poly(t, NF).degree() < 1 for t in s.Add.make_args(expr)):
        raise ValueError(what+' is not proportional to NF')
    return s.expand(expr/NF)


@lru_cache(None)
def inputs(n):
    """All ingredients at even N = n (exact), in a_s = alpha_s/(4 pi) normalisation."""
    P0 = dict(ns=-form_value('gqq0', n), qg=-form_value('gqg0', n), gq=-form_value('ggq0', n),
              gg=-form_value('ggg0', n), ps=s.Integer(0))
    P1 = dict(ns=-form_value('gqq1p', n), qg=-form_value('gqg1', n), ps=-form_value('gqqps1', n),
              gq=-form_value('ggq1', n), gg=-form_value('ggg1', n))
    for P in (P0, P1):
        P['qg_hat'] = strip_nf(P['qg'], 'P_qg'); P['ps_hat'] = strip_nf(P['ps'], 'P_ps')
    c = {}
    for I in ['F2', 'FL']:
        for k in [0, 1, 2]:
            c[(I, 1, k)] = (value(tex('c'+I+'q1'+str(k)), n), s.Integer(0),
                            strip_nf(value(tex('c'+I+'g1'+str(k)), n), 'C_g^(1)'))
        for k in [0]:   # c^{(2,1)} (needed only beyond alpha alpha_s^2) not evaluated here
            c[(I, 2, k)] = (value(tex('c'+I+'qNS2'+str(k)), n),
                            strip_nf(value(tex('c'+I+'qPS2'+str(k)), n), 'C_ps^(2)'),
                            strip_nf(value(tex('c'+I+'g2'+str(k)), n), 'C_g^(2)'))
    beta0 = s.Rational(11, 3)*CA-s.Rational(4, 3)*TF*NF
    return dict(P0=P0, P1=P1, c=c, beta0=beta0)
