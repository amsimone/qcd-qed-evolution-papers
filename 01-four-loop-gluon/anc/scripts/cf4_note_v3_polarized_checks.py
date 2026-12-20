#!/usr/bin/env python3
"""Checks of the polarized C_F^4 four-loop quark-to-gluon result (note v3, Sec. on the polarized case).

Everything is recomputed in memory or in a temporary folder; nothing under reports/lux-polarized-v1
is modified. Output: reports/lux-note-v3/polarized-checks.json (refuses to overwrite without --force).
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import json
import re
import sys
import tempfile
import time
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import lux_polarized as LP                      # noqa: E402
import lux_polarized_audit as LA                # noqa: E402
from lux_polarized_inputs import published      # noqa: E402
from lux_full_result import row_value           # noqa: E402
from dis_epsilon_inputs import Arithmetic       # noqa: E402
from qed_symmetry import N                      # noqa: E402

POL = ROOT/'reports/lux-polarized-v1'
UNPOL = ROOT/'reports/lux-full-v1'
DEFAULT_OUT = ROOT/'reports/lux-note-v3/polarized-checks.json'
Z3, Z4, Z5 = s.symbols('z3 z4 z5')


def lower_orders():
    """LO, NLO, NNLO maximal-Abelian Delta gamma_gq from the same machinery, exact for general odd N."""
    rows = []
    for n in range(3):
        residual = LP.standard(n)+published('gq', n)
        rows.append(dict(loops=n+1, all_N_residual_zero=LP.exact_linear_zero(residual)))
    assert all(r['all_N_residual_zero'] for r in rows), rows
    return dict(rows=rows, source='1409.5131v1 ancillary dPij012MN.h (M scheme), CF-only parts')


def scheme_audit():
    """Re-run the finite-conversion audit into a temporary folder and compare with the stored record."""
    with tempfile.TemporaryDirectory() as tmp:
        saved = LA.OUT
        LA.OUT = Path(tmp)
        try:
            LA.audit()
        finally:
            LA.OUT = saved
        fresh = (Path(tmp)/'scheme-audit.json').read_text()
    return dict(identical_to_stored=fresh == (POL/'scheme-audit.json').read_text(),
                content=json.loads(fresh))


def first_moment_target():
    """[CF^4] Delta P_gq^(3) first moment from the five-loop singlet axial anomalous dimension."""
    source = ROOT/'external/arxiv-2201.01797v2/anc/Zms5L_Results.m'
    body = re.search(r'\bgammaSbar\s*=\s*(.*?);', source.read_text(), re.S)[1]
    a, f, n, pi = s.symbols('a f n pi')
    body = body.replace('Zeta[3]', 'Z3').replace('Zeta[5]', 'Z5')
    body = re.sub(r'\bas\b', 'asx', body)
    env = dict(asx=a, CF=f, nf=n, TF=s.Rational(1, 2), CA=s.Integer(0), Pi=pi,
               Z3=s.Symbol('Z3'), Z5=s.Symbol('Z5'))
    expr = s.expand(Arithmetic(body, env).parse())
    values = [-expr.coeff(a, k+2).coeff(f, k+1).coeff(n, 1)/2 for k in range(4)]
    assert values == [3, -9, s.Rational(63, 2), -s.Rational(9, 2)], values
    numeric = {}
    for run in ['b', 'a']:
        record = json.loads((ROOT/f'build/lux-polarized-numeric-{run}-v1/evaluation.json').read_text())
        numeric[run] = dict(dps=record['dps'], order=record['order'],
                            abs_differences={k: '%.2e' % abs(float(v['difference'])) for k, v in record['moments'].items()})
    return dict(colour_stripped_P_moments=[str(v) for v in values],
                relation='Delta P_ps^(n)(1) = -2 nf Delta P_gq^(n-1)(1), 1409.5131 eq. (4.16)',
                source='2201.01797v2 eq. (10), ancillary gammaSbar',
                xspace_quadrature=numeric)


def sensitivity():
    """Which inputs the first-moment check can see.

    The four-loop single pole is a polynomial in the inputs. The inputs that first appear at four loops
    enter multiplied by powers of q0 = -gamma_qq^(0)(N) (up to sign), which vanishes at N=1. Every input
    is the Mellin transform of a function without a 1/x term, hence analytic at N=1; apparent poles at
    N=1 in the harmonic-sum representation are removable. So these inputs do not affect the first moment.
    """
    env, poles = LP.formal()
    by_loop = {}
    for n in range(1, 4):
        by_loop[str(n+1)] = sorted(map(str, s.expand(-2*(n+1)*poles[n][1]).free_symbols - {LP.ZS[2], LP.ZS[3]}))
    expr = s.expand(-8*poles[3][1])
    four_only = sorted(set(by_loop['4'])-set(by_loop['3']))
    coefficients = {k: str(s.factor(expr.coeff(env[k]))) for k in four_only}
    q0 = LP.inputs()['q0']
    q0_at_1 = q0.subs(N, 1).subs({h: 1 for h in q0.free_symbols if h != N})
    seen_at_N1 = sorted(map(str, s.expand(expr.subs(env['q0'], 0)).free_symbols - {LP.ZS[2], LP.ZS[3]}))
    return dict(inputs_by_loop_order=by_loop, four_loop_only_inputs=four_only,
                coefficients_in_four_loop_result=coefficients, q0_at_N1=str(q0_at_1),
                inputs_entering_at_N1=seen_at_N1,
                not_tested_by_first_moment=sorted(set(four_only)-set(seen_at_N1)),
                meaning=dict(p3='kernel, order e^3 (2-z part)', r2='kernel, order e^3 (e/(1-e) part)',
                             b1='one-loop bare g1 quark coefficient, order e^2',
                             t21='two-loop bare g1 non-singlet coefficient, order e^1',
                             c3='three-loop finite g1 coefficient (Larin)',
                             q2='three-loop Delta gamma_qq'),
                scheme_note='A finite gq term z_gq^(3) between the photon operator and the M-scheme gluon operator '
                            'would shift the four-loop result by z_gq^(3)(N) gamma_qq^(0)(N), which also vanishes '
                            'at N=1. Lower orders exclude z_gq^(1) and z_gq^(2) in this colour sector.')


def regenerate():
    """Rebuild the general-N result in a temporary folder and compare with the stored files."""
    with tempfile.TemporaryDirectory() as tmp:
        saved = LP.OUT
        LP.OUT = Path(tmp)
        try:
            LP.build()
        finally:
            LP.OUT = saved
        same = {name: (Path(tmp)/name).read_text() == (POL/name).read_text()
                for name in ['Dggq3-CF4.h', 'lower-loop-controls.json']}
        same['full-result.json (content; stored key order differs)'] = (
            json.loads((Path(tmp)/'full-result.json').read_text()) == json.loads((POL/'full-result.json').read_text()))
    assert all(same.values()), same
    return dict(identical=same)


@lru_cache(None)
def nested(idx, n):
    """S_{a1,...,ak}(n) by direct nested summation (independent of the repository's harmonic code)."""
    if not idx:
        return Fraction(1)
    a = idx[0]
    sign = -1 if a < 0 else 1
    return sum(Fraction(sign**i, i**abs(a))*nested(idx[1:], i) for i in range(1, n+1))


def parse_form(path, name):
    body = path.read_text().split('L '+name+' =', 1)[1].rsplit(';', 1)[0]
    terms = []
    for line in body.strip().splitlines():
        m = re.fullmatch(r'\s*\+ \((.*)\)\*(1|z3|z4|z5)\*(1|S\(R\(([-\d,]+)\),N\))\s*', line)
        assert m, line
        idx = tuple(map(int, m[4].split(','))) if m[4] else ()
        terms.append((s.sympify(m[1].replace('^', '**'), locals={'N': N}), m[2], idx))
    return terms


def evaluate_form(terms, n):
    zeta = {'1': 1, 'z3': Z3, 'z4': Z4, 'z5': Z5}
    total = 0
    for prefactor, z, idx in terms:
        total += prefactor.subs(N, n)*s.Rational(nested(idx, n).numerator, nested(idx, n).denominator)*zeta[z]
    return s.expand(total)


def form_file_values():
    """Evaluate the distributed Dggq3-CF4.h at odd N and compare with full-result.json."""
    terms = parse_form(POL/'Dggq3-CF4.h', 'Dggq3CF4')
    result = json.loads((POL/'full-result.json').read_text())
    key = {'rational': 1, 'Z3': Z3, 'Z4': Z4, 'Z5': Z5}
    rows = {}
    for n in range(3, 22, 2):
        from_form = evaluate_form(terms, n)
        from_json = s.expand(sum(row_value(v, n)*key[k] for k, v in result['sectors'].items()))
        ok = s.expand(from_form-from_json) == 0
        if str(n) in result['predictions']:
            printed = s.expand(sum(s.sympify(v)*key[k] for k, v in result['predictions'][str(n)].items()))
            ok = ok and s.expand(from_form-printed) == 0
        rows[str(n)] = dict(agree=ok, value=str(from_form),
                            numeric=float(from_form.subs({Z3: s.zeta(3), Z4: s.zeta(4), Z5: s.zeta(5)})))
    assert all(r['agree'] for r in rows.values())
    return dict(term_count=len(terms), values=rows)


def endpoints():
    t, ell = s.symbols('t ell')
    pol = json.loads((POL/'xspace-and-endpoints.json').read_text())
    unp = json.loads((ROOT/'reports/lux-refined-v1/endpoints-order1.json').read_text())
    out = {}
    for side in ['small_x', 'large_x']:
        p = s.expand(s.sympify(pol[side]['expression']))
        u = s.expand(s.sympify(unp[side]['expression']))
        out[side] = {f'ell^{k}': dict(polarized=str(s.nsimplify(p.coeff(t, 0).coeff(ell, k))),
                                       polarized_minus_unpolarized=str(s.simplify(p.coeff(t, 0).coeff(ell, k)
                                                                                - u.coeff(t, 0).coeff(ell, k))))
                     for k in range(6, -1, -1)}
    out['variables'] = 'small_x: ell=ln x, t=x (coefficients at x^0); large_x: ell=ln(1-x), t=1-x (at (1-x)^0)'
    out['no_inverse_powers'] = dict(small_x=pol['no_small_x_inverse_power'], large_x=pol['no_threshold_inverse_power'])
    return out


def small_x_infrared_evolution():
    """Leading small-x logarithms from the infrared evolution equations, colour projection CA=nf=0.

    Bartels-Ermolaev-Ryskin equations for the polarized singlet (as used in hep-ph/9606254), with
    M0=[[CF,0],[2CF,0]], M8=[[CF,0],[0,0]], G0=diag(CF,0); Gamma=F0/(8 pi^2) is the Mellin transform of P.
    They reproduce the non-singlet three-loop CF^3 coefficient of 1409.5131 (-10/3). For gq they give the
    physical-kernel coefficient, which differs from the MSbar one already at three loops (-4/3 vs -8/3),
    as stated in 1409.5131 Sec. 4. So the four-loop ln^6 x term is not compared.
    """
    a, w, cf = s.symbols('a w CF', positive=True)
    g2 = 16*s.pi**2*a
    f8 = f = h = 0
    for _ in range(5):
        f8 = s.series(g2*cf/w+f8**2/(8*s.pi**2*w), a, 0, 5).removeO()
    for _ in range(5):
        f = s.series(g2*cf/w-g2/(2*s.pi**2*w**2)*f8*cf+f**2/(8*s.pi**2*w), a, 0, 5).removeO()
    for _ in range(5):
        h = s.series(2*g2*cf/w+h*f/(8*s.pi**2*w), a, 0, 5).removeO()
    ll = lambda expr, n: s.simplify(s.expand(expr/(8*s.pi**2)).coeff(a, n)*w**(2*n-1)/s.factorial(2*n-2)/cf**n)
    ns = [ll(f, n) for n in range(1, 5)]
    gq = [ll(h, n) for n in range(1, 5)]
    assert ns[2] == -s.Rational(10, 3) and gq[2] == -s.Rational(4, 3)
    return dict(ns_LL_by_loop=[str(v) for v in ns], gq_LL_by_loop_IREE=[str(v) for v in gq],
                gq_three_loop_MSbar_1409_5131='-8/3', ns_three_loop_MSbar_1409_5131='-10/3',
                four_loop_MSbar_result=str(s.sympify(json.loads((POL/'xspace-and-endpoints.json').read_text())
                                                     ['small_x']['expression']).coeff(s.Symbol('t'), 0)
                                                     .coeff(s.Symbol('ell'), 6)),
                conclusion='IREE predicts physical kernels; MSbar gq differs from three loops on, so no comparison.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', default=str(DEFAULT_OUT))
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    out = Path(args.out)
    if out.exists() and not args.force:
        raise SystemExit(f'{out} exists; pass --force to overwrite')
    record = dict(convention='[CF^4] Delta gamma_gq^(3)(N); a_s=alpha_s/(4 pi); gamma=-Mellin(P); '
                             'standard M scheme; odd-N branch')
    for name, fn in [('lower_orders', lower_orders), ('scheme_audit', scheme_audit),
                     ('first_moment', first_moment_target), ('sensitivity', sensitivity),
                     ('form_file_values', form_file_values), ('endpoints', endpoints),
                     ('small_x_infrared_evolution', small_x_infrared_evolution), ('regenerate', regenerate)]:
        start = time.monotonic()
        print('check', name, flush=True)
        record[name] = fn()
        print('  %.1f s' % (time.monotonic()-start), flush=True)   # timings are not recorded, so reruns are byte-identical
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=2)+'\n')
    print('wrote', out)


if __name__ == '__main__':
    main()
