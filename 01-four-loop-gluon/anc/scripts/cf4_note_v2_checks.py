#!/usr/bin/env python3
"""Additional checks quoted in the v2 CF^4 quark-to-gluon note.

Every check reads the shipped results and the primary sources and modifies
neither. Output: reports/lux-note-v2/additional-checks.json (refuses to
overwrite unless --force; --out selects another path).

1. hep-ph/0504242 N=2 consistency: the FORM attachment, evaluated in full at
   N=2 (delta rows plus theta-less den(1+N) rows), equals the printed paper.
2. Lower-order control: the same master formula at QCD orders 1 and 2
   reproduces the published [CF^2] gamma_gq^(1) and [CF^3] gamma_gq^(2)
   moments N=4..20.
3. The distributed FORM-style file ggq3-CF4.h, re-evaluated with a separate
   exact nested-sum evaluator, reproduces all published CF^4 moments N<=22.
4. Endpoint logarithms vs the CF^4 projections of published predictions
   (arXiv:2202.10362v1 eq. 5.11; arXiv:0912.0369v1 eq. 5.16), with the
   transcriptions anchored to the SU(3) numbers in arXiv:2404.09701.
5. Extra x-space moments (N=2,6,26) by adaptive tanh-sinh quadrature of the
   numerical evaluator.
6. Size of (4/3)^4 p(x) relative to the published nf=4 approximations of the
   full P_gq^(3) (arXiv:2512.10783v1 anc/xPgq3a.f, transcribed).
7. The terms of G(N) growing with N are exactly (8/3)(N+2) f(N), with f(N) from
   arXiv:2609.34837v1, including its non-zeta part.
8. (4/3)^4 G(N) relative to the complete published SU(3) gamma_gq^(3)(N), N=2..22.
"""
import argparse
import json
import re
import sys
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
EXT = ROOT / 'external'
z2, z3, z4, z5, z6 = s.symbols('z2 z3 z4 z5 z6')
ZETA = {z2: s.zeta(2), z3: s.zeta(3), z4: s.zeta(4), z5: s.zeta(5), z6: s.zeta(6)}
ZLOC = {'z2': z2, 'z3': z3, 'z4': z4, 'z5': z5, 'z6': z6,
        'Z2': z2, 'Z3': z3, 'Z4': z4, 'Z5': z5, 'Z6': z6}
CF, CA, NF = s.symbols('cf ca nf')


def zeta_sectors(expr):
    poly = s.Poly(s.expand(expr), z3, z4, z5)
    out = {'1': s.Integer(0), 'z3': s.Integer(0), 'z4': s.Integer(0), 'z5': s.Integer(0)}
    names = {(0, 0, 0): '1', (1, 0, 0): 'z3', (0, 1, 0): 'z4', (0, 0, 1): 'z5'}
    for mon, c in poly.terms():
        out[names[mon]] = s.nsimplify(c)
    return out


def paren_block(text, open_index):
    depth = 0
    for k in range(open_index, len(text)):
        depth += {'(': 1, ')': -1}.get(text[k], 0)
        if depth == 0:
            return text[open_index + 1:k]
    raise ValueError('unbalanced parentheses')


# ---------------------------------------------------------------- check 1
def form_vs_paper_N2():
    form = (EXT / 'arxiv-hep-ph-0504242v1/hepres3.h').read_text()
    tex = (EXT / 'arxiv-hep-ph-0504242v1/MVV6.tex').read_text()
    rows = []
    for name in ['c2qq3', 'cLqq3']:
        body = re.search(r'^L\s+' + name + r'\s*=\s*(.*?);', form, re.S | re.M)[1]
        body = re.sub(r'S\(R\([-\d,]+\),N\)', 'HS', body)
        body = re.sub(r'theta\(\s*-\s*3\s*\+\s*N\)', 'TH', body)
        body = re.sub(r'delta\(\s*-\s*2\s*\+\s*N\)', 'DL', body)
        body = body.replace('[dabc^2/n]', 'dabc').replace('den(', 'DEN(')
        TH, DL, HS, dabc, fl11, N = s.symbols('TH DL HS dabc fl11 N')
        expr = s.sympify(body, locals=dict(TH=TH, DL=DL, HS=HS, dabc=dabc, fl11=fl11, N=N,
                                           cf=CF, ca=CA, nf=NF, DEN=lambda a: 1 / a, **ZLOC))
        at2 = s.expand(expr.subs(TH, 0)).subs({N: 2, DL: 1})
        theta_less = s.expand(expr.subs({TH: 0, DL: 0})).subs(N, 2)
        cf3 = lambda e: s.expand(e).coeff(CF, 3).subs({CA: 0, NF: 0, fl11: 0, dabc: 0})
        form_full = zeta_sectors(cf3(at2))
        form_delta_only = zeta_sectors(cf3(at2 - theta_less))
        # printed paper: the CF^3 entry of the delta(N-2) block
        start = tex.index('%%L %%tex' + name + ' =')
        delta_block = tex[start:tex.index(r'\theta(N-4)', start)]
        m = re.search(r'\\colour4colour\{\\cf\^3\}\s*\\\*\s*\\biggl\((.*?)\\biggr\)', delta_block, re.S)
        latex = m[1]
        latex = re.sub(r'%%.*', '', latex)
        latex = latex.replace(r'\nonumber', '').replace(r'\\&&', '').replace(r'\mbox{}', '')
        latex = re.sub(r'\{\s*(\d+)\s*\\over\s*(\d+)\s*\}', r'(\1/\2)', latex)
        latex = re.sub(r'\\z(\d)', r'z\1', latex).replace(r'\*', '*')
        paper = zeta_sectors(s.sympify(latex, locals=ZLOC))
        rows.append(dict(coefficient=name, colour='CF^3', N=2,
                         paper=str(sum(v * ({'1': 1}.get(k) or ZLOC[k]) for k, v in paper.items())),
                         form_full_expression_at_N2={k: str(v) for k, v in form_full.items()},
                         form_delta_rows_only={k: str(v) for k, v in form_delta_only.items()},
                         full_minus_paper_residual=str(sum(abs(form_full[k] - paper[k]) for k in paper)),
                         delta_only_minus_paper={k: str(form_delta_only[k] - paper[k]) for k in paper}))
        assert all(form_full[k] == paper[k] for k in paper), (name, form_full, paper)
    return dict(statement='The FORM attachment of hep-ph/0504242, evaluated in full at N=2 (theta(N-3)=0, '
                          'delta rows plus theta-less den(1+N) rows), equals the printed paper in every sector. '
                          'Reading only the delta rows produces an apparent difference; it is not a source '
                          'discrepancy.',
                rows=rows, passed=True)


# ---------------------------------------------------------------- check 2
def lower_order_control():
    from lux_full_feasibility import formal_full_poles, ZS
    from lux_full_result import kernel
    from lux_full_inputs import quark
    from dis_epsilon_inputs import bare
    from qed_symmetry import N, HARMONICS
    from moment_algebra import harmonic
    variables, poles = formal_full_poles()
    common = {'q' + str(j): quark(j) for j in range(3)}
    fh = (EXT / 'arxiv-2404.09701v1/anc/FHMPVgq-anc.h').read_text()
    zmap = {'z%d' % k: v for k, v in ZS.items()}
    rows = []
    for order, name, colour in [(1, 'ggq1', 'cf^2'), (2, 'ggq2', 'cf^3')]:
        total = s.Integer(0)
        for prefix, born in [('cF2q', 1), ('cFLq', 0)]:
            values = dict(common, B=s.Integer(born), c1=bare(prefix + '10', 1),
                          a1=-2 * bare(prefix + '11', 1), b1=4 * bare(prefix + '12', 1),
                          t20=bare(prefix + 'NS20', 2), t21=-2 * bare(prefix + 'NS21', 2),
                          c3=s.Integer(0), **kernel(not born))
            total += poles[order][1].xreplace({variables[k]: v for k, v in values.items() if k in variables})
        gamma = -2 * (order + 1) * total
        for n in range(4, 21, 2):
            body = re.search(r'L\s+%sN%d\s*=(.*?);' % (name, n), fh, re.S)[1]
            k = re.search(r'\+\s*' + re.escape(colour) + r'\s*\*\s*', body)
            ref = s.sympify(paren_block(body, k.end()).replace('\n', ' '), locals=zmap)
            env = {N: n}
            env.update({sym: s.Rational(str(harmonic(idx, n))) for sym, idx in HARMONICS.items()})
            residual = s.simplify(s.expand(gamma.xreplace(env)) - ref)
            assert residual == 0, (name, n, residual)
            rows.append(dict(quantity='[' + colour.upper() + '] gamma_gq^(%d)' % order, N=n, residual='0'))
    return dict(statement='Master formula at QCD orders 1 and 2 (coefficient -2(n+1) times the simple pole) '
                          'reproduces the published lower-order moments exactly. These orders exercise '
                          'c1, a1, t20, q0, q1, the kernels and Phi(e); b1, t21 and c3 first enter at order 3.',
                rows=rows, passed=True)


# ---------------------------------------------------------------- check 3
@lru_cache(maxsize=None)
def nested_sum(idx, n):
    if not idx:
        return Fraction(1)
    a, rest = idx[0], idx[1:]
    total = Fraction(0)
    for j in range(1, n + 1):
        term = Fraction(1, j ** abs(a)) * nested_sum(rest, j)
        total += -term if (a < 0 and j % 2) else term
    return total


def published_cf4(n):
    if n <= 20:
        text = (EXT / 'arxiv-2404.09701v1/anc/FHMPVgq-anc.h').read_text()
    else:
        text = (EXT / 'arxiv-2512.10783v1/anc/gij3N22.h').read_text()
    m = re.search(r'L\s+ggq3N%d\s*=' % n, text)
    seg = text[m.end():text.index(';', m.end())]
    k = re.search(r'\+\s*cf\^4\s*\*\s*', seg)
    return s.sympify(paren_block(seg, k.end()).replace('\n', ' '), locals=ZLOC)


def distributed_file_moments():
    txt = (ROOT / 'reports/lux-full-v1/ggq3-CF4.h').read_text()
    body = txt.split('theta(N-4) * (', 1)[1].rsplit(') + delta(N-2)', 1)[0]
    special = txt.rsplit('delta(N-2) * (', 1)[1].rsplit(');', 1)[0]
    words = {}
    def repl(m):
        w = tuple(int(t) for t in m[1].split(','))
        words.setdefault(w, s.Symbol('HS%d' % len(words)))
        return str(words[w])
    N = s.Symbol('N')
    expr = s.sympify(re.sub(r'S\(R\(([-0-9,]+)\),N\)', repl, body),
                     locals={'N': N, **ZLOC, **{str(v): v for v in words.values()}})
    rows = []
    for n in range(2, 23, 2):
        if n == 2:
            got = s.sympify(special, locals=ZLOC)
        else:
            env = {N: n}
            env.update({sym: s.Rational(f.numerator, f.denominator)
                        for w, sym in words.items() for f in [nested_sum(w, n)]})
            got = expr.xreplace(env)
        a, b = zeta_sectors(got), zeta_sectors(published_cf4(n))
        assert all(a[k] == b[k] for k in a), n
        rows.append(dict(N=n, source='2404.09701' if n <= 20 else '2512.10783', residual='0'))
    return dict(statement='reports/lux-full-v1/ggq3-CF4.h re-evaluated with an independent exact nested-sum '
                          'evaluator; every published CF^4 moment agrees in each zeta sector.',
                distinct_sum_words=len(words), rows=rows, passed=True)


# ---------------------------------------------------------------- check 4
def endpoint_literature():
    CF_, CA_, nf_ = s.symbols('CF CA nf')
    # arXiv:2202.10362v1 eq. (5.11): P_gq^(3)(N) = CF*{n7/N^7 + n6/N^6 + n5/N^5} + O(N^-4)
    n7 = 1280*CA_**3 - 640*CF_*CA_**2 + 320*CF_**2*CA_ - 160*CF_**3 - 1280*nf_*CF_*CA_ + 640*nf_*CF_**2
    n6 = (s.Rational(4160, 3)*CA_**3 - 1280*CF_*CA_**2 + s.Rational(2800, 3)*CF_**2*CA_ - 320*CF_**3
          + s.Rational(640, 3)*nf_*CA_**2 - 640*nf_*CF_*CA_ + s.Rational(800, 3)*nf_*CF_**2)
    n5 = (s.Rational(64, 9)*nf_**2*CA_ - s.Rational(12256, 27)*nf_**2*CF_ - s.Rational(4, 3)*(25 - 1248*z2)*CF_**3
          + s.Rational(64, 27)*(542 + 81*z2)*nf_*CA_**2 - s.Rational(16, 3)*(817 + 164*z2)*nf_*CF_*CA_
          + s.Rational(16, 27)*(1969 + 936*z2)*CF_*CA_**2 + s.Rational(16, 27)*(3871 + 2340*z2)*CA_**3
          + s.Rational(8, 27)*(7747 - 2448*z2)*nf_*CF_**2 - s.Rational(4, 27)*(8633 + 12672*z2)*CF_**2*CA_)
    # Mellin[ln^k(1/x)] = k!/N^(k+1)  ->  coefficients of ln^k(x)
    small = {6: CF_*n7/720, 5: -CF_*n6/120, 4: CF_*n5/24}
    # arXiv:0912.0369v1 eq. (5.16) at x -> 1 (leading power), CAF = CA - CF
    CAF = CA_ - CF_
    large = {6: s.Integer(0),
             5: CAF**3*CF_*s.Rational(70, 27) - CAF**2*CF_**2*s.Rational(14, 27) - CAF**2*CF_*nf_*s.Rational(4, 27),
             4: (CAF**3*CF_*(s.Rational(3280, 81) + s.Rational(16, 9)*z2) + CAF**2*CF_**2*(s.Rational(637, 18) - 8*z2)
                 - CAF**2*CF_*nf_*s.Rational(256, 27) - CAF*CF_**3*s.Rational(49, 81)
                 + CAF*CF_**2*nf_*s.Rational(17, 81) + CAF*CF_*nf_**2*s.Rational(32, 81))}
    # anchors: SU(3) numbers printed in 2404.09701 eq. (Pgq30-nf) and coded in 2512.10783 anc/xPgq3a.f
    fortran = (EXT / 'arxiv-2512.10783v1/anc/xPgq3a.f').read_text()
    def fortran_poly(name):
        rhs = re.search(r'^\s*' + name + r'\s*=\s*(.*)$', fortran, re.M)[1]
        rhs = rhs.replace('E', 'e').replace('nf2', 'nf**2')
        return s.nsimplify(s.sympify(rhs, locals={'nf': nf_}), rational=False)
    anchors = {('small', 6): 'x0L6cff', ('small', 5): 'x0L5cff', ('small', 4): 'x0L4cff',
               ('large', 5): 'x1L5cff', ('large', 4): 'x1L4cff'}
    su3 = {CF_: s.Rational(4, 3), CA_: 3, z2: s.pi**2/6}
    anchor_rows = []
    for (side, k), name in anchors.items():
        ours = s.Poly(s.expand((small if side == 'small' else large)[k].subs(su3)), nf_)
        ref = s.Poly(fortran_poly(name), nf_)
        oc, rc = ours.all_coeffs()[::-1], ref.all_coeffs()[::-1]
        rel = max(abs(float(a) - float(b)) / max(abs(float(b)), 1) for a, b in zip(oc, rc))
        assert len(oc) == len(rc) and rel < 2e-7, (side, k, oc, rc)
        anchor_rows.append(dict(term=('ln(x)^%d' if side == 'small' else 'ln(1-x)^%d') % k, fortran_name=name,
                                transcription_su3=[str(s.N(c, 9)) for c in oc],
                                published=[str(s.N(c, 9)) for c in rc], max_relative_difference=rel))
    ep = json.loads((ROOT / 'reports/lux-xspace-v1/endpoints-and-checks.json').read_text())
    t, ell = s.symbols('t ell')
    rows = []
    for side, key, pred in [('small', 'small_x', small), ('large', 'large_x', large)]:
        e = s.expand(s.sympify(ep[key]['expression'], locals={'t': t, 'ell': ell, **ZLOC}))
        e0 = sum(term for term in s.Add.make_args(e) if not term.has(t))
        for k, p in pred.items():
            projected = s.expand(p).coeff(CF_, 4).subs({CA_: 0, nf_: 0})
            ours = s.expand(e0).coeff(ell, k)
            assert s.simplify(ours - projected) == 0, (side, k, ours, projected)
            rows.append(dict(term=('ln(x)^%d' if side == 'small' else 'ln(1-x)^%d') % k,
                             result=str(ours), published_projection=str(projected), residual='0'))
    return dict(statement='CF^4 projections of the published small-x (2202.10362v1 eq. 5.11) and threshold '
                          '(0912.0369v1 eq. 5.16) predictions equal the endpoint coefficients of the result. The '
                          'transcribed colour-resolved formulas reproduce the SU(3) nf-dependent coefficients coded '
                          'in 2512.10783 anc/xPgq3a.f (and printed in 2404.09701).',
                rows=rows, anchors=anchor_rows, passed=True)


# ---------------------------------------------------------------- check 5
def exact_value(n):
    if n <= 22:
        expr = published_cf4(n)
    else:
        pred = json.loads((ROOT / 'reports/lux-full-v1/full-result.json').read_text())['predictions'][str(n)]
        expr = sum(s.sympify(v) * {'rational': 1, 'Z3': z3, 'Z4': z4, 'Z5': z5}[k] for k, v in pred.items())
    return expr


def quadrature_moments(ns=(2, 6, 26), dps=25):
    from lux_numeric import Evaluator
    ev = Evaluator(ROOT / 'build/lux-numeric-b-v1')
    mp.mp.dps = dps
    rows = []
    for n in ns:
        f = lambda x: x**(n - 1) * ev(x) if 0 < x < 1 else mp.mpf(0)
        val = mp.quad(f, [0, mp.mpf('1e-6'), mp.mpf('0.01'), mp.mpf('0.5'), mp.mpf('0.99'), 1 - mp.mpf('1e-6'), 1])
        exact = mp.mpf(str(s.N(exact_value(n).subs(ZETA), dps + 5)))
        diff = abs(-val - exact)
        assert diff < mp.mpf('1e-18') * max(1, abs(exact)), (n, val, exact)
        rows.append(dict(N=n, quadrature_G=mp.nstr(-val, 22), exact_G=mp.nstr(exact, 22),
                         absolute_difference=mp.nstr(diff, 3)))
    return dict(statement='G(N) = -int_0^1 x^(N-1) p(x) dx by tanh-sinh quadrature of the numerical evaluator '
                          '(25 working digits); N=6 and 26 are not in the note table.', rows=rows, passed=True)


# ---------------------------------------------------------------- check 6
def p3gq_approx_nf4(y):
    """Transcription of P3GQA(y, nf=4, IMOD=1,2) from 2512.10783v1 anc/xPgq3a.f."""
    nf = 4
    ym, y1, dl, dl1 = 1 / y, 1 - y, mp.log(y), mp.log(1 - y)
    x1L5 = 1.3443073e1 - 5.4869684e-1*nf
    x1L4 = 3.7539831e2 - 3.4494742e1*nf + 8.7791495e-1*nf**2
    y1L5 = 2.2222222e1 - 5.4869684e-1*nf
    y1L4 = 6.6242163e2 - 4.7992684e1*nf + 8.7791495e-1*nf**2
    bfkl0 = -8.3086173e3 / 2.25
    bfkl1 = (-1.0691199e5 - nf*9.9638304e2) / 2.25
    x0L6 = 5.2235940e1 - 7.3744856*nf
    x0L5 = -2.9221399e2 + 1.8436214*nf
    x0L4 = 7.3106077e3 - 3.7887135e2*nf - 3.2438957e1*nf**2
    p01 = (bfkl0*ym*dl**3 + bfkl1*ym*dl**2 + x0L6*dl**6 + x0L5*dl**5 + x0L4*dl**4
           + x1L4*dl1**4 + x1L5*dl1**5 + y1L4*y1*dl1**4 + y1L5*y1*dl1**5)
    a1 = (p01 + 3.5*bfkl1*ym*dl - 8302.8*ym*y1 - 347706. + 1105306.*y*(2 - y) - 127650.*dl
          - 29728.*dl**2 + 137537.*dl**3 + 4658.1*dl1**3 + 59205.*dl1**2 + 345513.*dl1 - 995120.*dl*dl1)
    a2 = (p01 + 7.*bfkl1*ym*dl - 1129822.*ym*y1 + 108527. - 254166.*y*(2 - y) - 667254.*dl
          + 293099.*dl**2 - 77437.*dl**3 + 1471.3*dl1**3 - 1850.3*dl1**2 - 52451.*dl1 + 248634.*dl*dl1)
    return a1, a2


def significance():
    from lux_numeric import Evaluator
    ev = Evaluator(ROOT / 'build/lux-numeric-b-v1')
    mp.mp.dps = 20
    # transcription check: N=2 moments of both approximations vs the published nf=4 SU(3) value
    text = (EXT / 'arxiv-2404.09701v1/anc/FHMPVgq-anc.h').read_text()
    body = re.search(r'L\s+ggq3N2\s*=(.*?);', text, re.S)[1]
    su3 = {'cf': s.Rational(4, 3), 'ca': 3, 'nf': 4}
    # QCD values of the quartic invariants as stated in 2404.09701: d4RA/nc = 5/2, d4RR/nc = 5/36
    expr_text = body.replace('[d4RA/nc]', '(5/2)').replace('[d4RR/nc]', '(5/36)').replace('\n', ' ')
    g2 = float(s.sympify(expr_text, locals={**{k: v for k, v in su3.items()}, **{'z3': s.zeta(3), 'z4': s.zeta(4), 'z5': s.zeta(5)}}))
    moments = []
    for imod in (0, 1):
        val = mp.quad(lambda y: y * p3gq_approx_nf4(y)[imod] if 0 < y < 1 else mp.mpf(0), [0, mp.mpf('1e-4'), 0.5, 1])
        moments.append(float(-val))
    transcription_ok = all(abs(m - g2) / abs(g2) < 2e-3 for m in moments)
    rows = []
    for x in ['1e-4', '1e-3', '0.01', '0.1', '0.3', '0.5', '0.7', '0.9', '0.99']:
        y = mp.mpf(x)
        cf4 = mp.mpf(4)**4 / 3**4 * ev(x)
        a1, a2 = p3gq_approx_nf4(y)
        rows.append(dict(x=x, CF4_part_SU3=float(cf4), approx_A=float(a1), approx_B=float(a2),
                         CF4_over_average=float(cf4 / ((a1 + a2) / 2)),
                         CF4_over_half_band=float(abs(cf4) / (abs(a1 - a2) / 2))))
    return dict(statement='SU(3) value (4/3)^4 p(x) compared with the two nf=4 approximations of the full '
                          'P_gq^(3)(x) from 2512.10783v1 anc/xPgq3a.f (transcribed; not executed). Not used in the note: the '
                          'full kernel changes sign near x~0.2 and A/B are fitted to moments that already contain '
                          'CF^4, so CF4_over_half_band does not measure an improvement of the band.',
                transcription_check=dict(published_gamma_N2_nf4=g2, approx_A_gamma_N2=moments[0],
                                         approx_B_gamma_N2=moments[1], passed=transcription_ok),
                rows=rows)

# ---------------------------------------------------------------- check 7
def numerator_structure():
    """Terms of G(N) growing with N versus (8/3)(N+2) f(N), f from arXiv:2609.34837v1 eq. (fNfct)."""
    N = s.Symbol('N')
    f_terms = {('z5', '1'): 5, ('z3', '-2'): 4, ('1', '-5'): -2, ('1', '-2,-3'): -4, ('1', '-2,-2,1'): 8,
               ('1', '3,-2'): 4, ('1', '4,1'): -4, ('1', '5'): 2}
    txt = (ROOT / 'reports/lux-full-v1/ggq3-CF4.h').read_text()
    growing = {}
    for m in re.finditer(r'^\s*\+ (1|z3|z4|z5)\*\((.*)\)\*(1|S\(R\(([-0-9,]+)\),N\))$', txt, re.M):
        num, den = s.fraction(s.together(s.sympify(m[2], locals={'N': N})))
        q, _ = s.div(s.Poly(num, N), s.Poly(den, N))
        if not q.is_zero:
            growing[(m[1], m[4] or '1')] = s.factor(q.as_expr())
    expected = {k: s.factor(s.Rational(8, 3) * (N + 2) * v) for k, v in f_terms.items()}
    assert growing == expected, (growing, expected)
    return dict(statement='The only terms of G(N) whose coefficients grow with N are (8/3)(N+2) f(N), with f(N) the '
                          'combination of eq. (fNfct) of arXiv:2609.34837v1, including its non-zeta sums.',
                growing_terms={'%s*S(%s)' % k: str(v) for k, v in growing.items()}, passed=True)


# ---------------------------------------------------------------- check 8
def moment_fraction():
    """(4/3)^4 G(N) relative to the full SU(3) gamma_gq^(3)(N), N=2..22, nf=3,4,5."""
    zl = {'z3': s.zeta(3), 'z4': s.zeta(4), 'z5': s.zeta(5)}
    rows = []
    for n in range(2, 23, 2):
        src = EXT / ('arxiv-2404.09701v1/anc/FHMPVgq-anc.h' if n <= 20 else 'arxiv-2512.10783v1/anc/gij3N22.h')
        body = re.search(r'L\s+ggq3N%d\s*=(.*?);' % n, src.read_text(), re.S)[1]
        body = body.replace('[d4RA/nc]', '(5/2)').replace('[d4RR/nc]', '(5/36)').replace('\n', ' ')
        cf4 = float(s.Rational(4, 3)**4 * published_cf4(n).subs(zl))
        row = dict(N=n, CF4_part_SU3=cf4)
        for nf in (3, 4, 5):
            full = float(s.sympify(body, locals={'cf': s.Rational(4, 3), 'ca': 3, 'nf': nf, **zl}))
            row['full_nf%d' % nf] = full
            row['ratio_nf%d' % nf] = cf4 / full
        rows.append(row)
    return dict(statement='SU(3) value (4/3)^4 G(N) of the CF^4 part compared with the complete published '
                          'gamma_gq^(3)(N) (2404.09701v1 anc, N<=20; 2512.10783v1 anc, N=22), with '
                          'd4RA/nc=5/2 and d4RR/nc=5/36.', rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--out', type=Path, default=ROOT / 'reports/lux-note-v2/additional-checks.json')
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    if args.out.exists() and not args.force:
        raise SystemExit('Refusing to overwrite ' + str(args.out))
    result = dict(date='2026-12-13', paper='The C_F^4 contribution to the four-loop quark-to-gluon splitting function from the photon-PDF identity', checks={})
    for name, fn in [('form_vs_paper_N2', form_vs_paper_N2), ('endpoint_literature', endpoint_literature),
                     ('lower_order_control', lower_order_control), ('quadrature_moments', quadrature_moments),
                     ('significance_nf4', significance), ('distributed_file_moments', distributed_file_moments),
                     ('numerator_structure', numerator_structure),
                     ('moment_fraction', moment_fraction)]:
        t0 = time.monotonic()
        result['checks'][name] = fn()
        result['checks'][name]['seconds'] = round(time.monotonic() - t0, 1)
        print(f'{name}: done in {time.monotonic() - t0:.1f}s', flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print('Wrote', args.out)


if __name__ == '__main__':
    main()
