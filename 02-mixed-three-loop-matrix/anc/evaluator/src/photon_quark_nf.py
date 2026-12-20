"""Exact structural incoming-photon quark nf coefficient.

The observed distribution is q_i+qbar_i. CF nf Nc Qi^2 is stripped,
with source TF=1/2 absorbed in nf and project 2*pi couplings.
"""

from functools import lru_cache
import sympy as sp
from gauge_block_complement import gg_source_polynomial
from mvv_input import CF, NF, X, H, DM, DP, DELTA_X, integer_moment
from hpl_numeric import HPLSystem, expand_word
from numeric_kernels import NumericDistribution
from photon_moments import photon_coefficients


def photon_ps_bracket_4pi():
    """Established MVV2005 Eq.8 after stripping CF nf."""
    lx = sp.log(X)
    return (sp.Rational(2464, 81)/X-432-72*X+sp.Rational(38360, 81)*X*X
            -lx*(344+368*X+sp.Rational(3584, 27)*X*X)
            -lx*lx*(144+104*X+sp.Rational(224, 9)*X*X)
            -lx**3*(16-16*X-sp.Rational(128, 9)*X*X)
            -lx**4*sp.Rational(8, 3)*(1-2*X))


@lru_cache(None)
def incoming_quark_nf_expression():
    source = gg_source_polynomial('Pqg2').coeff_monomial(CF*NF**2)
    expression = sp.expand(source/4-photon_ps_bracket_4pi()/8)
    assert not expression.has(DM, DP, DELTA_X)
    return expression


def incoming_quark_nf_moment(n):
    source = gg_source_polynomial('gqg2').coeff_monomial(CF*NF**2)
    ps_gamma = photon_coefficients(n)['q2_PS_CF_nf']
    return sp.simplify(-integer_moment(source, n)/4+ps_gamma/8)


class IncomingPhotonQuarkNfEvaluator:
    def __init__(self, rtol=3e-13, atol=2e-14):
        expression = incoming_quark_nf_expression()
        self.hpls = sorted(expression.atoms(H), key=str)
        self.hpl = HPLSystem([tuple(h.args[0]) for h in self.hpls], rtol=rtol, atol=atol)
        variables = sp.symbols(f'h0:{len(self.hpls)}')
        expression = expression.xreplace({z: sp.Float(z.evalf(18), 18) for z in expression.atoms(sp.zeta)})
        self.function = sp.lambdify((X, *variables), expression.xreplace(dict(zip(self.hpls, variables))), 'numpy', cse=True)

    def distribution(self):
        def regular(x):
            hs = self.hpl.values(x)
            return float(self.function(x, *[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]))
        return NumericDistribution(regular, 0.0, 0.0)


def incoming_nf_ms_identity():
    """Matrix MS consistency in the CF TF^2 nf^2 QCD colour sector."""
    s, e, c, t, n, nc, ep = sp.symbols('s e CF TF nf Nc epsilon')
    q0, r0, u0, df, qff, qfn, rff, rfn, uf, dff, mgg, v1 = sp.symbols(
        'q0 r0 u0 df qFF qFn rFF rFn uF dFF mixed_gg photon_g')
    bf, b1f, source, gluon, photon = sp.symbols('bf b1f source_nf new_qg_nf new_photon_NS_plus_PS_nf')

    def solve(mixed):
        g = [sp.zeros(3) for _ in range(4)]
        g[1][0, 0] = s*c*q0+(e*q0 if mixed else 0)
        g[1][1, 0] = s*c*r0; g[1][0, 1] = s*t*n*u0; g[1][1, 1] = s*t*n*df
        g[2][0, 0] = s*s*(c*c*qff+c*t*n*qfn)
        g[2][1, 0] = s*s*(c*c*rff+c*t*n*rfn)
        g[2][0, 1] = s*s*c*t*n*uf; g[2][1, 1] = s*s*c*t*n*dff
        g[3][0, 1] = s**3*c*t*t*n*n*source
        if mixed:
            g[1][2, 0] = e*r0; g[1][0, 2] = e*nc*n*u0; g[1][2, 2] = e*nc*n*df
            g[2][0, 0] += 2*s*e*c*qff; g[2][1, 0] += s*e*c*rff
            g[2][0, 1] += s*e*t*n*uf; g[2][1, 1] += s*e*t*n*mgg
            g[2][2, 0] = s*e*c*rff; g[2][2, 1] = s*e*t*n*v1
            g[2][1, 2] = s*e*nc*n*c*v1; g[2][0, 2] = s*e*nc*n*c*uf
            g[2][2, 2] = s*e*nc*n*c*mgg
            g[3][0, 1] += s*s*e*t*t*n*n*gluon
            g[3][0, 2] = s*s*e*nc*n*c*t*n*photon
        z = [sp.eye(3)]
        for k in (1, 2, 3):
            val = sum((g[j]*z[k-j] for j in range(1, k+1)), sp.zeros(3))
            val -= bf*t*n*s*s*z[k-1].diff(s)
            if k >= 2:
                val -= b1f*c*t*n*s**3*z[k-2].diff(s)
                if mixed:
                    val -= b1f*t*n*s*s*e*z[k-2].diff(s)
            z.append(val.applyfunc(lambda x: sp.expand(x/(k*ep))))
        return z

    pure, mixed = solve(False), solve(True)
    src = sp.Poly(sp.expand(pure[3][0, 1]).coeff(s, 3), c, t, n).coeff_monomial(c*t*t*n*n)
    combo = sp.expand(mixed[3][0, 1]+t/(nc*c)*mixed[3][0, 2])
    dst = sp.Poly(combo.coeff(s, 2).coeff(e, 1), c, t, n).coeff_monomial(t*t*n*n)
    raw = sp.expand(src-dst); residual = sp.expand(raw.subs(dff, mgg+v1))
    expected = (source-gluon-photon)/(3*ep)
    assert sp.expand(residual-expected) == 0
    assert residual.coeff(ep, -2) == residual.coeff(ep, -3) == 0
    return {'double_before_lower_identity': str(sp.factor(raw.coeff(ep, -2))),
            'higher_pole_residuals': ['0', '0'], 'unknown_simple_pole_difference': str(expected),
            'scope': 'Selected QCD CF TF^2 nf^2 coefficient and its mixed TF^2 nf^2 complement. CA terms cannot enter this colour projection and are omitted. Equal charges select incoming NS+PS; the known exact PS function then resolves the separation.',
            'new_simple_poles_fixed_by_RG': False}
