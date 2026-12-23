#!/usr/bin/env python3
"""Full-colour outgoing-photon row from the LUX identity (1708.01256): P_gamma q, P_gamma g.

Normalisation: d f / d ln mu^2 = P (x) f;  a = alpha_s/(4 pi);  the photon row is the coefficient of
alpha/(2 pi).  P^[n] is the a^n coefficient; the (alpha_s/2pi)^n (alpha/2pi) coefficient is P^[n]/2^n.
Rows (A, B, G): quark k coefficient e_k^2 A + (sum e^2) B, gluon coefficient (sum e^2) G (see
photon_row_inputs).  Even-N continuation.

Route 1 (4D, primary): differentiate f_gamma = f^PF + f^con,MSbar.
  * f^PF: the derivative is the integrand at Q^2 = mu^2/(1-z): sum_I p_I(z) F_I(x/z, mu^2/(1-z)), with
    F_I expanded in a(mu), f(mu) and l = ln(Q^2/mu^2) = -ln(1-z) (RGE logs generated here, so the
    struck/internal NF tags survive);
  * f^con,MSbar = sum_n a^n B_n f(mu): d/dln mu^2 gives beta(a) dB/da + B P_QCD.
  P^[0] = M0[p2] c0
  P^[1] = sum_I M0[p_I] c1_I + M1[p2] c0 P0 + B0 P0
  P^[2] = sum_I (M0[p_I] c2_I + M1[p_I](c1_I P0 - b0 c1_I)) + M1[p2] c0 P1 + M2[p2]/2 (c0 P0 P0 - b0 c0 P0)
          - b0 B1 + B0 P1 + B1 P0
  with M_m[p](N) = int z^(N-1) p(z) l^m and c2 = renormalised two-loop coefficient functions.
Route 2 (D dims): f^con = Phi(e) sum_{I,L} K_{I,L}/((L+1) e) a_hat^L T_{I,L} Z^-1, Phi = e^(gE e)/Gamma(1-e),
  K_{I,L} = int z^(N-1) (p_I + e r_I)(1-z)^(L e);  P^[n] = (n+1) Res_{1/e} f^con_n;  B_n = [f^con_n]_{e^0}.
  T_1 = C1(e) + c0 Z1, T_2 = C2 + C1 Z1 + c0 Z2 + (b0/e)(C1 + c0 Z1), C1(e) = c10 - 2e c11 + 4e^2 c12
  (2208 uses eps = D-4 = -2e).  Z1 = -P0/e, Z2 = -P1/(2e) + (P0^2 + b0 P0)/(2e^2).
"""
import argparse
import hashlib
import json
from functools import lru_cache
from pathlib import Path
import sympy as s
import mpmath as mp
from moment_algebra import harmonic
from photon_row_inputs import (inputs, value, tex, nspace, form, form_value, strip_nf, reduce_zetas, rat,
                               CF, CA, TF, NF, ZS, LQ, TH, DL)
from direct_abelian import ROOT

e, d = s.symbols('e d')
ZERO = (s.Integer(0),)*3
# z-monomials: p_2 = 2/z - 2 + z, r_2 = -z, p_L = -z, r_L = z   (power j of z, coefficient)
PI = {'F2': [(-1, 2), (0, -2), (1, 1)], 'FL': [(1, -1)]}
RI = {'F2': [(1, -1)], 'FL': [(1, 1)]}


# ----------------------------------------------------------------------------- algebra

def radd(*rows):
    return tuple(s.expand(sum(r[k] for r in rows)) for k in range(3))


def rscale(c, row):
    return tuple(s.expand(c*x) for x in row)


def rmul(row, P):
    """row x matrix (P acts on the PDFs to the right)."""
    A, B, G = row
    return (s.expand(A*P['ns']),
            s.expand(A*P['ps_hat']+B*(P['ns']+P['ps'])+G*P['gq']),
            s.expand(A*P['qg_hat']+B*P['qg']+G*P['gg']))


def coeff(expr, k):
    return s.expand(expr).coeff(e, k)


def rcoeff(row, k):
    return tuple(reduce_zetas(coeff(x, k)) for x in row)


def trunc(expr, kmax):
    expr = s.expand(expr)
    return sum((expr.coeff(e, k)*e**k for k in range(-4, kmax+1)), s.Integer(0))


def rtrunc(row, kmax):
    return tuple(trunc(x, kmax) for x in row)


@lru_cache(None)
def beta_series(m, order):
    """B(m, 1+d) = int_0^1 z^(m-1) (1-z)^d dz as a polynomial in d."""
    log = -sum((-1)**(k+1)*d**k*rat(harmonic((k,), m))/k for k in range(1, order+1))
    return s.expand(s.series(s.exp(log), d, 0, order+1).removeO()/m)


def mellin_l(I, n, m):
    """M_m[p_I](n) = int z^(n-1) p_I(z) (-ln(1-z))^m dz."""
    poly = sum(c*beta_series(n+j, m) for j, c in PI[I])
    return (-1)**m*s.factorial(m)*s.expand(poly).coeff(d, m)


def K(I, L, n, order=4):
    """K_{I,L}(n, e) to e^order."""
    poly = sum(c*beta_series(n+j, order) for j, c in PI[I])+e*sum(c*beta_series(n+j, order) for j, c in RI[I])
    return trunc(s.expand(poly.subs(d, L*e)), order)


PHI = 1-ZS[2]*e**2/2-ZS[3]*e**3/3   # exp(-sum_{k>=2} zeta_k e^k / k) to e^3


# ----------------------------------------------------------------------------- the row at one N

@lru_cache(None)
def row_at(n):
    D = inputs(n); P0, P1, b0 = D['P0'], D['P1'], D['beta0']
    c0 = {'F2': (s.Integer(1), 0, 0), 'FL': ZERO}
    c10 = {I: D['c'][(I, 1, 0)] for I in PI}; c11 = {I: D['c'][(I, 1, 1)] for I in PI}
    c12 = {I: D['c'][(I, 1, 2)] for I in PI}
    c20bare = {I: D['c'][(I, 2, 0)] for I in PI}
    ren = {}
    for I in PI:
        q = lambda nm: value(nspace(nm, 2).subs(LQ, 0), n)
        ren[I] = (q('Cq'+I+'NS'), strip_nf(q('Cq'+I+'PS'), 'C_ps'), strip_nf(q('Cg'+I+'A'), 'C_g'))
    out = dict(n=n)

    # ---- D-dim route
    C1 = {I: radd(c10[I], rscale(-2*e, c11[I]), rscale(4*e**2, c12[I])) for I in PI}
    c0P0 = {I: rmul(c0[I], P0) for I in PI}
    Z1 = {I: rscale(-1/e, c0P0[I]) for I in PI}                     # c0 Z1
    c0Z2 = {I: radd(rscale(-1/(2*e), rmul(c0[I], P1)),
                    rscale(1/(2*e**2), radd(rmul(c0P0[I], P0), rscale(b0, c0P0[I])))) for I in PI}
    T1 = {I: radd(C1[I], Z1[I]) for I in PI}
    T2 = {I: radd(ren[I], rscale(-1/e, rmul(C1[I], P0)), c0Z2[I], rscale(b0/e, radd(C1[I], Z1[I]))) for I in PI}
    T2 = {I: rtrunc(T2[I], 0) for I in PI}
    Zi1 = lambda row: rscale(1/e, rmul(row, P0))
    Zi2 = lambda row: radd(rscale(1/(2*e), rmul(row, P1)), rscale(1/(2*e**2), radd(rmul(rmul(row, P0), P0), rscale(-b0, rmul(row, P0)))))
    f = []
    f.append(radd(*[rscale(PHI*K(I, 0, n)/e, c0[I]) for I in PI]))
    f.append(radd(*[radd(rscale(PHI*K(I, 0, n)/e, Zi1(c0[I])), rscale(PHI*K(I, 1, n)/(2*e), T1[I])) for I in PI]))
    f.append(radd(*[radd(rscale(PHI*K(I, 0, n)/e, Zi2(c0[I])),
                         rscale(PHI*K(I, 1, n)/(2*e), radd(Zi1(T1[I]), rscale(-b0/e, T1[I]))),
                         rscale(PHI*K(I, 2, n)/(3*e), T2[I])) for I in PI]))
    f = [rtrunc(x, 0) for x in f]
    Pd = [rscale(k+1, rcoeff(f[k], -1)) for k in range(3)]
    B = [rcoeff(f[0], 0), rcoeff(f[1], 0)]             # B2 needs C2 to O(e): not computed here

    # ---- printed bare finite part vs renormalised (consistency of the 2208 conventions)
    bare_check = {I: [reduce_zetas(x-y) for x, y in zip(rcoeff(T2[I], 0), c20bare[I])] for I in PI}

    # ---- RG prediction of all poles of f^con from P_gamma, P_QCD, beta0
    Zg0 = rscale(-1/e, Pd[0])
    Zg1 = radd(rscale(-1/(2*e), Pd[1]), rscale(1/(2*e**2), rmul(Pd[0], P0)))
    Zq1 = lambda row: rscale(-1/e, rmul(row, P0))
    Zq2 = lambda row: radd(rscale(-1/(2*e), rmul(row, P1)), rscale(1/(2*e**2), radd(rmul(rmul(row, P0), P0), rscale(b0, rmul(row, P0)))))
    Zg2 = rscale(-1/(3*e), radd(Pd[2], Zq1(Pd[1]), Zq2(Pd[0]), rscale(b0, Zg1)))
    pred = [rscale(-1, Zg0),
            rscale(-1, radd(Zg1, Zi1(Zg0))),
            rscale(-1, radd(Zg2, Zi1(Zg1), Zi2(Zg0)))]
    pole_check = [[[reduce_zetas(coeff(x, -k)-coeff(y, -k)) for x, y in zip(f[o], pred[o])] for k in range(1, o+2)]
                  for o in range(3)]

    # ---- 4D route
    M = {(I, m): mellin_l(I, n, m) for I in PI for m in range(3)}
    P4 = [rscale(M[('F2', 0)], c0['F2'])]
    P4.append(radd(*[rscale(M[(I, 0)], c10[I]) for I in PI], rscale(M[('F2', 1)], c0P0['F2']), rmul(B[0], P0)))
    P4.append(radd(*[radd(rscale(M[(I, 0)], ren[I]), rscale(M[(I, 1)], radd(rmul(c10[I], P0), rscale(-b0, c10[I]))))
                     for I in PI],
                   rscale(M[('F2', 1)], rmul(c0['F2'], P1)),
                   rscale(M[('F2', 2)]/2, radd(rmul(c0P0['F2'], P0), rscale(-b0, c0P0['F2']))),
                   rscale(-b0, B[1]), rmul(B[0], P1), rmul(B[1], P0)))
    P4 = [tuple(reduce_zetas(x) for x in r) for r in P4]
    route_check = [[reduce_zetas(x-y) for x, y in zip(P4[k], Pd[k])] for k in range(3)]

    # ---- RGE logs of 2208 anc/Nspace.m against the logs generated here
    logs = {}
    for I in PI:
        nsp = lambda nm, o, k: value(nspace(nm, o).coeff(LQ, k), n)
        def nrow(o, k):
            return (nsp('Cq'+I+'NS', o, k), strip_nf(nsp('Cq'+I+'PS', o, k), 'ps') if o == 2 else s.Integer(0),
                    strip_nf(nsp('Cg'+I+'A', o, k), 'g'))
        mine = {(1, 1): c0P0[I], (2, 1): radd(rmul(c10[I], P0), rscale(-b0, c10[I]), rmul(c0[I], P1)),
                (2, 2): rscale(s.Rational(1, 2), radd(rmul(c0P0[I], P0), rscale(-b0, c0P0[I])))}
        logs[I] = {str(k): [reduce_zetas(x-y) for x, y in zip(nrow(*k), v)] for k, v in mine.items()}

    out.update(P=P4, P_D=Pd, B=B, route_check=route_check, pole_check=pole_check, bare_check=bare_check,
               log_check=logs)
    return out


# ----------------------------------------------------------------------------- external comparisons

def xmellin(terms, n):
    """int x^(n-1) sum c x^j ln^k0(x) ln^k1(1-x), exact; terms (c, j, k0, k1), no mixed logs."""
    tot = s.Integer(0)
    for c, j, k0, k1 in terms:
        m = n+j   # int x^(m-1) ...
        if k0 and k1: raise ValueError('mixed logs')
        if k1:
            tot += c*s.factorial(k1)*beta_series(m, k1).coeff(d, k1)
        else:
            tot += c*(-1)**k0*s.factorial(k0)/s.Integer(m)**(k0+1)
    return s.expand(tot)


# de Florian-Sborlini-Rodrigo 1512.00612 (alpha_s/2pi, alpha/2pi):
#   P_gq^(1,1) = P_gamma q^(1,1) = CF e_q^2 [ -(3 L1 + L1^2) p_gq + (2 + 7x/2) L0 - (1 - x/2) L0^2 - 2x L1 - 7x/2 - 5/2 ]
#   P_gamma g^(1,1) = TR sum e^2 { -16 + 8x + 20/3 x^2 + 4/(3x) - (6+10x) L0 - 2(1+x) L0^2 }
PGQ = [(c*k, j, 0, kk) for (k, kk) in [(-3, 1), (-1, 2)] for j, c in [(-1, 2), (0, -2), (1, 1)]]
DFSR_GQ = PGQ+[(2, 0, 1, 0), (s.Rational(7, 2), 1, 1, 0), (-1, 0, 2, 0), (s.Rational(1, 2), 1, 2, 0),
               (-2, 1, 0, 1), (-s.Rational(7, 2), 1, 0, 0), (-s.Rational(5, 2), 0, 0, 0)]
DFSR_GG = [(-16, 0, 0, 0), (8, 1, 0, 0), (s.Rational(20, 3), 2, 0, 0), (s.Rational(4, 3), -1, 0, 0),
           (-6, 0, 1, 0), (-10, 1, 1, 0), (-2, 0, 2, 0), (-2, 1, 2, 0)]


def lux_eps_check(ns=(2, 4, 6)):
    """2208 c^{(1,1)} against LUX App. (eq. 12) a^{(1,0)} (numerical Mellin moments, 30 digits).
    Gluon: LUX's prefactor T_R (1/2 sum e^2) is replaced by the standard 2 T_F sum e^2 that 2208's
    c^{(1,0)}_{2,g} implies (checked: c^{(1,0)}_{2,g}(N=2) = -T_F N_F); only relative structure is tested."""
    mp.mp.dps = 30
    z2 = mp.zeta(2)
    L = lambda z: mp.log((1-z)/z)
    a2q_reg = lambda z: (-(1+z)/2*mp.log(1-z)**2-(1+z**2)/(1-z)*mp.log(z)*mp.log(1-z)+(1+z**2)/(1-z)*mp.log(z)**2/2
                         +mp.mpf(3)/2*mp.log(z)/(1-z)+(3+2*z)*(L(z)-2)+mp.mpf(3)/2*(1+z)*z2)
    a2q_plus = lambda z: mp.log(1-z)**2/(1-z)-mp.mpf(3)/2*mp.log(1-z)/(1-z)+(mp.mpf(7)/2-3*z2)/(1-z)
    a2q_delta = 9+mp.mpf(3)/4*z2
    a2g = lambda z: (1-2*z+2*z**2)*L(z)**2-2*(1-8*z+8*z**2)*L(z)-3*(1-2*z+2*z**2)*z2+6-44*z+44*z**2
    aLg = lambda z: 8*z*(1-z)*(L(z)-3)
    aLq = lambda z: 2*z*L(z)-2*z
    rows = {}
    num = lambda expr: complex(s.N(expr.subs({ZS[2]: s.zeta(2), ZS[3]: s.zeta(3), CF: 1, TF: 1, NF: 1}), 30)).real
    for n in ns:
        q = lambda f: mp.quad(lambda z: z**(n-1)*f(z), [0, mp.mpf(1)/2, 1])
        lux = dict(F2q=q(a2q_reg)+mp.quad(lambda z: (z**(n-1)-1)*a2q_plus(z), [0, mp.mpf(1)/2, 1])+a2q_delta,
                   FLq=q(aLq), F2g=q(a2g), FLg=q(aLg))
        mine = dict(F2q=num(value(tex('cF2q11'), n)), FLq=num(value(tex('cFLq11'), n)),
                    F2g=num(value(tex('cF2g11'), n)), FLg=num(value(tex('cFLg11'), n)))
        rows[str(n)] = {k: dict(lux=float(lux[k]), c11=mine[k], diff=float(abs(lux[k]-mine[k]))) for k in lux}
    return rows


def sector(expr, mono):
    """Coefficient of a colour monomial (others set to zero), zeta structure kept."""
    p = s.Poly(s.expand(expr), CF, CA, TF, NF)
    return reduce_zetas(sum((c for m, c in p.terms() if m == mono), s.Integer(0)))


SECTORS = {'A': {'CF^2': (2, 0, 0, 0), 'CF CA': (1, 1, 0, 0), 'CF TF NF': (1, 0, 1, 1)},
           'B': {'CF TF': (1, 0, 1, 0)},
           'G': {'CF TF': (1, 0, 1, 0), 'CA TF': (0, 1, 1, 0), 'TF^2 NF': (0, 0, 2, 1)}}


def two_pi(row, order):
    return tuple(reduce_zetas(x/2**order) for x in row)


def describe(row, order):
    r = two_pi(row, order)
    out = {}
    for k, (name, secs) in enumerate(SECTORS.items()):
        p = s.Poly(s.expand(r[k]), CF, CA, TF, NF)
        listed = {lab: str(sector(r[k], mono)) for lab, mono in secs.items()}
        extra = {str(m): str(c) for m, c in p.terms() if m not in secs.values()}
        out[name] = dict(sectors=listed, other_monomials=extra)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--ns', default='2,4,6,8')
    ap.add_argument('--out', type=Path, default=ROOT/'reports/lux-photon-row-v1/photon-row-results.json')
    args = ap.parse_args()
    ns = [int(v) for v in args.ns.split(',')]
    res = dict(conventions='P^(n,1) = coefficient of (alpha_s/2pi)^n (alpha/2pi); rows A: e_k^2, B: sum e^2 (quark '
               'column q_k = qbar_k), G: sum e^2 (gluon column); even-N Mellin moments int x^(N-1) P(x) dx; T_F explicit, '
               'NF = internal flavour loops', moments={}, checks={})
    ok = True
    for n in ns:
        r = row_at(n)
        chk = dict(route_4D_vs_poles=all(v == 0 for row in r['route_check'] for v in row),
                   higher_poles_RG=all(v == 0 for o in r['pole_check'] for k in o for v in k),
                   bare_c20_relation=all(v == 0 for I in r['bare_check'] for v in r['bare_check'][I]),
                   nspace_logs=all(v == 0 for I in r['log_check'] for k in r['log_check'][I] for v in r['log_check'][I][k]))
        # O(alpha alpha_s) against de Florian-Sborlini-Rodrigo
        p11 = two_pi(r['P'][1], 1)
        chk['dFSR_Pgammaq_11'] = reduce_zetas(p11[0]-CF*xmellin(DFSR_GQ, n)) == 0 and p11[1] == 0
        chk['dFSR_Pgammag_11'] = reduce_zetas(p11[2]-TF*xmellin(DFSR_GG, n)) == 0
        chk['LO'] = reduce_zetas(r['P'][0][0]-s.Rational(n*n+n+2, n*(n*n-1))) == 0
        ok = ok and all(chk.values())
        res['checks'][str(n)] = chk
        res['moments'][str(n)] = {'(0,1)': describe(r['P'][0], 0), '(1,1)': describe(r['P'][1], 1),
                                  '(2,1)': describe(r['P'][2], 2),
                                  'B0': [str(x) for x in r['B'][0]], 'B1_4pi': [str(x) for x in r['B'][1]]}
        print(n, chk, flush=True)
    res['all_checks_pass'] = ok
    args.out.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(res, indent=1, sort_keys=True)
    args.out.write_text(text)
    print('wrote', args.out, 'sha256', hashlib.sha256(text.encode()).hexdigest())


if __name__ == '__main__':
    main()
