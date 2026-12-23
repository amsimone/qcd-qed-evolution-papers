#!/usr/bin/env python3
"""All-x highest-CF controls for the O(alpha alpha_s^2) photon row, and the LUX epsilon-convention check.

Controls (from the mixed QCD-QED handoff; QCD sources in a_s = alpha_s/(4 pi), MVV nf with T_F = 1/2):
  (1) [CF^2 e_q^2] P_gamma q^(2,1)        = [cf^3]    P_gq^(2) / 8
  (2) [CF TF sum e^2] P_gamma g^(2,1)     = ([cf^2 nf] P_gg^(2) - delta_coefficient) / 4,
      delta_coefficient = +1, the delta(1-x) coefficient of nf cf^2 in x-space P_gg^(2) (hepres2.h Pgg2).
Both are tested in N-space at even N; N = 2 from the explicit delta(N-2) values of the FORM files.
"""
import argparse
import json
from pathlib import Path
import sympy as s
from photon_row import row_at, sector, two_pi, lux_eps_check, beta_series, rmul, radd, rscale, d, PI
from photon_row_inputs import inputs
from photon_row_inputs import form, form_value, reduce_zetas, CF, CA, TF, NF
from direct_abelian import ROOT


def mvv_coeff(name, n, mono):
    """Coefficient of a colour monomial in P = -gamma (FORM nf mapped to 2 TF NF)."""
    return sector(-form_value(name, n), mono)


def mz(n, j, k):
    """int z^(n-1) z^j ln^k(1-z) dz."""
    return s.factorial(k)*beta_series(n+j, k).coeff(d, k)


def fcon11_check(n):
    """Our D-dim B1 (a = alpha_s/4pi) against LUX eq. fcon11 (alpha_s/2pi), written with 2208 inputs:
    f11 = 1/4 [2 z L - p (L^2 + z2)] Pfun + 1/2 [p L - z] C2 - 1/2 z [L - 1] CL - 1/2 p a2 + 1/2 z aL,
    L = ln(1-z), p = p_gamma q; Pfun = c0 P0 / 2, C_I = c10_I / 2, a_I = c11_I.  B1 = 2 f11."""
    D = inputs(n); c = D['c']; P0 = D['P0']; z2 = s.Symbol('Z2')
    Mp = lambda k: sum(cc*mz(n, j, k) for j, cc in PI['F2'])
    Pf = rscale(s.Rational(1, 2), rmul((s.Integer(1), 0, 0), P0))
    C2 = rscale(s.Rational(1, 2), c[('F2', 1, 0)]); CL = rscale(s.Rational(1, 2), c[('FL', 1, 0)])
    f11 = radd(rscale(s.Rational(1, 4)*(2*mz(n, 1, 1)-Mp(2)-z2*Mp(0)), Pf),
               rscale(s.Rational(1, 2)*(Mp(1)-mz(n, 1, 0)), C2),
               rscale(-s.Rational(1, 2)*(mz(n, 1, 1)-mz(n, 1, 0)), CL),
               rscale(-s.Rational(1, 2)*Mp(0), c[('F2', 1, 1)]), rscale(s.Rational(1, 2)*mz(n, 1, 0), c[('FL', 1, 1)]))
    B1 = row_at(n)['B'][1]
    return all(reduce_zetas(2*x-y) == 0 for x, y in zip(f11, B1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--ns', default='2,4,6,8,10')
    ap.add_argument('--out', type=Path, default=ROOT/'reports/lux-photon-row-v1/controls.json')
    args = ap.parse_args()
    out = dict(control_1={}, control_2={}, lux_eps={})
    for n in [int(v) for v in args.ns.split(',')]:
        p = two_pi(row_at(n)['P'][2], 2)
        ours1 = sector(p[0], (2, 0, 0, 0))
        ref1 = reduce_zetas(mvv_coeff('ggq2', n, (3, 0, 0, 0))/8)
        ours2 = sector(p[2], (1, 0, 1, 0))
        cf2nf = reduce_zetas(mvv_coeff('ggg2', n, (2, 0, 1, 1))/2)    # MVV cf^2 nf coefficient (nf = 2 TF NF)
        ref2 = reduce_zetas((cf2nf-1)/4)
        out['control_1'][str(n)] = dict(ours=str(ours1), reference=str(ref1), agree=reduce_zetas(ours1-ref1) == 0)
        out['control_2'][str(n)] = dict(ours=str(ours2), reference=str(ref2), agree=reduce_zetas(ours2-ref2) == 0)
        print(n, out['control_1'][str(n)]['agree'], out['control_2'][str(n)]['agree'], flush=True)
    out['fcon11_vs_B1'] = {str(n): fcon11_check(n) for n in (2, 4, 6)}
    print('fcon11:', out['fcon11_vs_B1'])
    out['lux_eps'] = lux_eps_check()
    out['lux_eps_max_abs_diff'] = max(v['diff'] for r in out['lux_eps'].values() for v in r.values())
    out['all_agree'] = all(v['agree'] for c in ('control_1', 'control_2') for v in out[c].values()) and all(out['fcon11_vs_B1'].values())
    args.out.write_text(json.dumps(out, indent=1, sort_keys=True))
    print('controls agree:', out['all_agree'], '| LUX eps max diff:', out['lux_eps_max_abs_diff'])


if __name__ == '__main__':
    main()
