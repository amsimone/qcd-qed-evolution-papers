#!/usr/bin/env python3
"""Exact checks of published inputs and of sign and normalization choices.

Run from the package root after scripts/fetch_inputs.py:

    python3 -B scripts/input_checks.py

Each block supports one statement of the three companion papers.

conversion      Paper 2, photon source. The finite conversion of Eq. (7.14) of
                arXiv:1708.01256v2 follows from its Eqs. (7.1), (7.8) and
                (7.10), and the D-dimensional B_1 of the photon row equals
                twice that expression at N = 2, 4, 6 with the same DIS inputs.
normalization   Paper 2, photon source. The gluon-to-photon kernel at order
                alpha alpha_s equals Eq. (30) of arXiv:1512.00612 at
                N = 2, 4, 6. The quark-plus-antiquark normalization of the
                one-loop gluon coefficient functions is needed for this.
polarized       Paper 3, mixed gluon kernel. The polarized gluon-to-photon kernel at
                order alpha alpha_s is compared with the C_F T_F n_f part of
                the published two-loop polarized gluon kernel of
                arXiv:1409.5131 for all odd N. This fixes its sign.
reciprocity     Paper 1, reciprocity test. The sign in the trace form of the
                reciprocity relation, and the archived two- and three-loop
                calibration in validation/pgg-cf3nf-reciprocity-v1.
cFLg21          Paper 1, DIS inputs. In Eq. (148) of arXiv:2208.14325v1 an
                operator is missing before the P_53 S_1 term of the two-loop
                longitudinal gluon coefficient. Only a plus sign leaves no
                pole at N = 2.

The script prints one line per check and stops at the first failure. It
needs SymPy, mpmath and the published inputs. It writes no file.
"""
from functools import lru_cache
import json
import re

import sympy as s

from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic
from lux_polarized_inputs import POLARIZED, shifted_odd
from photon_row_controls import fcon11_check
from photon_row_inputs import inputs, CA, CF, NF, TF, ZS
from photon_row31_gate import check_cflg21
from qed_symmetry import N


def conversion():
    # LUX v2 (7.1), (7.8), (7.10), after the s integral.
    # ln[e^(gamma_E eps)/Gamma(1-eps)] starts at -pi^2 eps^2/12.
    e, p, r, b, c, a, L = s.symbols("eps p r B C a L")
    bare = (1 + L*e + L**2*e**2/2)*(-b/e + c - e*a)/(2*e)
    ct = b/e**2
    full = (1 - s.pi**2*e**2/12)*(p + e*r)*(bare + ct)
    finite = full.expand().coeff(e, 0)
    target = -(r*L/2 + p*(L**2/4 + s.pi**2/24))*b + (p*L + r)*c/2 - p*a/2
    assert s.expand(finite - target) == 0
    print("LUX finite integrand per structure function:", target)
    z, pg = s.symbols("z p_gammaq")
    # Explicit F2 and FL components of (7.14). B_L = 0.
    assert s.expand(finite.subs({p: pg, r: -z}) -
                    ((2*z*L - pg*(L**2+s.pi**2/6))*b/4 + (pg*L-z)*c/2 - pg*a/2)) == 0
    assert s.expand(finite.subs({p: -z, r: z, b: 0}) - (-z*(L-1)*c/2 + z*a/2)) == 0
    for n in (2, 4, 6):
        assert fcon11_check(n)
    print("B1 with matching DIS inputs, Eq. (7.14), N=2,4,6: exact")


def normalization():
    # Moments per T_F sum_flavours e_i^2, couplings in units of 2 pi.
    # Each polynomial term here is (coefficient, power of x).
    for n in (2, 4, 6):
        def m(*terms, weight="one"):
            def moment(k):
                return {"one": 1/k, "ln": -1/k**2, "ln2": 2/k**3,
                        "ln1mx": -s.harmonic(k)/k}[weight]
            return sum(a*moment(s.Integer(n+j)) for a, j in terms)
        qg = [(1, 0), (-2, 1), (2, 2)]
        p = [(2, -1), (-2, 0), (1, 1)]
        # (G.5), T_R = T_F, 1/2 sum_{q,qbar} = sum_flavours
        c2 = m(*qg, weight="ln1mx") - m(*qg, weight="ln") + m((8, 1), (-8, 2), (-1, 0))
        cl = m((4, 1), (-4, 2))
        dis = inputs(n)["c"]
        assert all(s.expand(dis[i, 1, 0][2]/(2*TF)-2*c) == 0 for i, c in [("F2", c2), ("FL", cl)])

        def lux(factor):
            return (factor*(m(*p)*c2 - m((1, 1))*cl)
                    - (m((1, 1)) + m(*p, weight="ln1mx"))*2*m(*qg))
        # de Florian, Sborlini and Rodrigo, arXiv:1512.00612, Eq. (30).
        ref = (m((-16, 0), (8, 1), (s.Rational(20, 3), 2), (s.Rational(4, 3), -1))
               - m((6, 0), (10, 1), weight="ln") - m((2, 0), (2, 1), weight="ln2"))
        assert lux(2) == ref and lux(1) != ref
        print(f"Unpolarized N={n}: (4.23) with literal (G.5) {lux(1)}, with DIS {lux(2)}, Eq. (30) {ref}")


@lru_cache(None)
def published_kernel(name):
    """General odd-N branch of a kernel in dPij012MN.h (arXiv:1409.5131), with T_F explicit."""
    body = re.search(r'\bL\s+'+name+r'\s*=\s*(.*?);', POLARIZED.read_text(), re.S)[1]
    body = re.sub(r'theta\(\s*-\s*[13]\s*\+\s*N\)', '1', body)
    body = re.sub(r'delta\(\s*-\s*1\s*\+\s*N\)', '0', body)
    env = dict(N=N, cf=CF, ca=CA, nf=2*NF*TF, **{f'z{k}': v for k, v in ZS.items()})

    def harmonic(match):
        indices = tuple(map(int, match[1].split(',')))
        shift = int(s.expand(s.sympify(match[2], locals={'N': N})-N))
        key = f'sum{len(env)}'
        env[key] = shifted_odd(indices, shift)
        return key

    body = re.sub(r'S\s*\(\s*R\s*\(([-\d,\s]+)\)\s*,([^()]*)\)', harmonic, body)
    body = re.sub(r'den\(([^()]*)\)', r'(1/(\1))', body)
    return s.expand(Arithmetic(body, env).parse())


def published_gluon(channel, order):
    name = f'dP{channel}{order}'+('M' if order else '')
    return published_kernel(name).coeff(CA, 0).coeff(NF, 1).coeff(TF, 1).coeff(CF, order)


def polarized():
    # Analytic Mellin transform of the regular part, per T_F E2.
    n = N
    source = -(10/n - 10/(n+1) - 10/n**2 + 2/(n+1)**2 + 4/n**3 + 4/(n+1)**3)
    assert source.subs(n, 1) == 0
    # Read dPgg1M from the published file of Moch, Vermaseren and Vogt.
    gg = published_gluon("gg", 1)
    assert s.cancel(4*source - 4 - gg) == 0
    assert source.subs(n, 3) == -s.Rational(25, 432)
    print("Polarized gluon: exact general odd-N equality after virtual term and coupling conversion")
    print("N=3, source / (T_F E2):", source.subs(n, 3), "QCD / (C_F T_F n_f):", gg.subs(n, 3))


def reciprocity():
    # Expand the derivative in Eq. (12) of arXiv:2605.10284v2 with Eq. (11).
    n, a, b0 = s.symbols('N a b0')
    g = s.Function('gamma0')(n)
    corr = s.expand(s.diff((a*g - a*b0)**2, n)/2)
    assert s.expand(corr.coeff(a, 2) - (g-b0)*g.diff(n)) == 0
    assert s.expand(corr.coeff(a, 2) - (g+b0)*g.diff(n)) == -2*b0*g.diff(n)
    # Validate the archived comparison of all four sign choices.
    record = ROOT/'validation'/'pgg-cf3nf-reciprocity-v1'/'result.json'
    data = json.loads(record.read_text())
    assert [k for k, v in data['signs'].items() if v['pass']] == ['s=-1,t=+1']
    assert data['frozen_signs'] == {'s': -1, 't': 1}
    for loops in [2, 3]:
        assert data['calib'][f'singlet_{loops}loop_matrix']['pass']
        assert not data['calib'][f'singlet_{loops}loop_naive']['pass']
    print('Reciprocity: sign mismatch in (12) vs (14), archived signs (-,+) and matrix checks verified.')


if __name__ == "__main__":
    conversion()
    normalization()
    polarized()
    reciprocity()
    cfl = check_cflg21()
    assert cfl["missing +"].startswith("removable")
    assert all(v.startswith("NOT removable") for k, v in cfl.items() if k != "missing +")
    print("All input checks passed.")
