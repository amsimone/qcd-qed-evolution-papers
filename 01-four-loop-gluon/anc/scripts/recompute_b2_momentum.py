"""Evaluate the first three finite LUX terms at the photon momentum moment."""
import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as s

ANC = Path(__file__).resolve().parents[1]


def main():
    mp.mp.dps = 32
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='compare with the saved benchmark')
    args = parser.parse_args()
    lower = json.loads((ANC/'B0-B1-spin-two.json').read_text())
    second_order = json.loads((ANC/'B2-alln-result.json').read_text())
    assert all(lower['checks'].values()) and second_order['all_checks_pass']
    symbols = dict(CF=s.Rational(4,3), CA=3, TF=s.Rational(1,2), NF=4,
                   Z3=s.zeta(3), Z4=s.zeta(4))
    rows = [tuple(s.sympify(c,locals=symbols) for c in lower[name])
            for name in ('B0','B1_4pi')]
    dressed = dict.fromkeys('ABG',s.S.Zero)
    for key, expression in second_order['spin_two'].items():
        channel, colour = key.split(':')
        dressed[channel] += s.sympify(colour.replace('^','**'),locals=symbols)*s.sympify(expression,locals=symbols)
    rows.append(tuple(dressed[k] for k in 'ABG'))

    # arXiv:2410.08089, Eq. (18): singlet and gluon momentum fractions.
    singlet = mp.mpf('.6')*(mp.beta(mp.mpf('.7'),mp.mpf('4.5'))
                           + 5*mp.beta(mp.mpf('1.5'),mp.mpf('4.5')))
    gluon = mp.mpf('1.6')*(mp.beta(mp.mpf('.7'),mp.mpf('5.5'))
                           - mp.mpf('.6')*mp.beta(1,mp.mpf('5.5')))
    # Equal total momentum in the up- and down-type combinations.
    charge_weighted_singlet = mp.mpf(5)*singlet/18
    charge_sum = mp.mpf(10)/9
    alpha = mp.mpf(1)/128
    alpha_s = mp.mpf('.2')
    values = {}
    for order,(a,b,g) in enumerate(rows):
        a,b,g = (mp.mpf(str(c.evalf(35))) for c in (a,b,g))
        factor = alpha/(2*mp.pi)*(alpha_s/(4*mp.pi))**order
        quark = factor*(a*charge_weighted_singlet+b*charge_sum*singlet)
        gluon_term = factor*g*charge_sum*gluon
        values[str(order)] = dict(quark=float(quark),gluon=float(gluon_term),total=float(quark+gluon_term))
    output = dict(
        observable='additive finite conversion contribution to the photon momentum fraction at fixed scale',
        quantity='B_i(N=2)*(alpha/2pi)*(alpha_s/4pi)^i',
        boundary='mu^2/(1-z)', input='arXiv:2410.08089v1, Eq. (18)',
        nf=4, alpha=float(alpha), alpha_s=float(alpha_s), up_type_singlet_fraction=.5,
        input_moments=dict(singlet=float(singlet),gluon=float(gluon),
                           charge_weighted_singlet=float(charge_weighted_singlet)),
        values=values,
    )
    if args.check:
        saved = json.loads((ANC/'B2-momentum-benchmark.json').read_text())
        for order, row in output['values'].items():
            for channel, value in row.items():
                assert abs(value-saved['values'][order][channel]) < 1e-16, (order, channel)
        print('Verified the three LUX matching contributions to photon momentum.')
    else:
        print(json.dumps(output,indent=2))


if __name__ == '__main__':
    main()
