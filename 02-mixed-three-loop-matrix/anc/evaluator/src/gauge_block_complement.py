"""Gluon-diagonal completion retaining both gauge marks and virtual terms.

Project convention: (alpha_s/(2*pi))^2 alpha/(2*pi), TF explicit.
The CA distribution supplied without a photon input is Pgg_CA+Pgamma,g_CA.
It is a known combination, not a replacement for either missing function.
"""

from functools import lru_cache
from pathlib import Path
import re
import sympy as sp

from mvv_input import CF, CA, NF, N, X, H, DM, DP, DELTA_X, _parse, integer_moment
from hpl_numeric import HPLSystem, expand_word
from numeric_kernels import NumericDistribution
from photon_moments import photon_coefficients
from photon_initiated import photon_shapes_4pi
from photon_gluon_cf_kernel import PhotonFromGluonCFEvaluator

SOURCE = Path(__file__).resolve().parents[1]/'external/mvv2004/hepres2.h'


@lru_cache(None)
def gg_source_polynomial(name):
    text = '\n'.join(line for line in SOURCE.read_text().splitlines() if not line.startswith('*'))
    match = re.search(r'\bL\s+'+re.escape(name)+r'\s*=\s*(.*?);', text, re.S)
    if match is None:
        raise ValueError('Missing QCD input '+name)
    return sp.Poly(_parse(match.group(1)), CF, CA, NF, domain=sp.EX)


def gg_source_coefficient(name, sector):
    powers = {'CF': CF**2*NF, 'CA': CF*CA*NF, 'nf': CF*NF**2}
    return gg_source_polynomial(name).coeff_monomial(powers[sector])


@lru_cache(None)
def marked_gauge_inputs(space='x', n=None):
    """Full photon-mark sums; N space returns Mellin[P], not gamma."""
    if space not in ('x', 'N'):
        raise ValueError('space must be x or N')
    if n is not None and (space != 'N' or not isinstance(n, int) or n < 2 or n % 2):
        raise ValueError('Use an even integer n>=2 in N space')
    name = 'Pgg2' if space == 'x' else 'ggg2'
    sign = 1 if space == 'x' else -1
    # Restore TF from source nf (factor two), TF^2 from nf^2 (four),
    # then divide total degree three by eight. Total-mark weights 3,1,1.
    weights = {'CF': sp.Rational(3, 4), 'CA': sp.Rational(1, 4), 'nf': sp.Rational(1, 2)}
    result = {key: sign*weight*gg_source_coefficient(name, key) for key, weight in weights.items()}
    return result if n is None else {key: integer_moment(value, n) for key, value in result.items()}


def rescaled_photon_endpoints():
    """Pgamma,gamma/(Nc^2-1), stripped as TF S[CF,CA,TF nf].

    Follows from BTT2020 Eq.A.12 and CF*Nc/(Nc^2-1)=TF.
    The full incoming photon gluon coefficient uses the same stripping
    after division by the external adjoint-state count.
    """
    return {'CF': sp.Rational(1, 4), 'CA': -sp.Rational(133, 72), 'nf': sp.Rational(11, 18)}


def incoming_gauge_moments(n):
    """Known P_g,gamma coefficients after the external-state rescaling.

    The tabulated CF nf photon coefficient absorbs TF. The nf result
    below restores TF and therefore is twice that tabulated coefficient.
    """
    d = photon_coefficients(n)
    return {'CF': -d['g2_CF2']/8, 'CA': -d['g2_CFCA']/8, 'nf': -d['g2_CF_nf']/4}


def complete_gluon_diagonal(outgoing, incoming, space='x', n=None):
    """Return CF/CA/nf Pgg coefficients conditional on photon inputs.

    Pgg and outgoing Pgamma,g are stripped as TF S[CF,CA,TF nf].
    P_g,gamma is stripped as Nc S CF[CF,CA,TF nf], which equals the
    same normalization after dividing by Nc^2-1. Photon inputs must be
    P coefficients in the requested representation and convention.
    """
    marked = marked_gauge_inputs(space, n)
    endpoint = DELTA_X(1-X) if space == 'x' else sp.S.One
    return {key: marked[key]-outgoing[key]-incoming[key]-delta*endpoint
            for key, delta in rescaled_photon_endpoints().items()}


def known_gauge_sum_moment(n):
    """Exact moments of Pgg+Pgamma,g, using published photon moments."""
    return complete_gluon_diagonal(dict.fromkeys(('CF', 'CA', 'nf'), sp.S.Zero),
                                    incoming_gauge_moments(n), 'N', n)


class GaugeBlockKnownEvaluator:
    """Nc=3 CA gauge sum and conditional gluon diagonal.

    The incoming CA photon input is extracted from the published gluon
    parametrization after subtracting the exact CF component. Its absolute
    error propagates linearly; cancellation can amplify relative error.
    """
    def __init__(self, rtol=3e-13, atol=2e-14):
        expression = sp.expand(gg_source_coefficient('Pgg2', 'CA')/4)
        endpoint = DELTA_X(1-X)
        delta = expression.coeff(endpoint)
        plus = expression.coeff(DM)
        assert delta == -sp.Rational(241, 72)
        assert plus == -sp.Rational(55, 6)+8*sp.zeta(3)
        regular = sp.expand(expression-delta*endpoint-plus*DM).subs({DM: 1/(1-X), DP: 1/(1+X)})
        self.hpls = sorted(regular.atoms(H), key=str)
        self.hpl = HPLSystem([tuple(h.args[0]) for h in self.hpls], rtol=rtol, atol=atol)
        variables = sp.symbols(f'h0:{len(self.hpls)}')
        regular = regular.xreplace({z: sp.Float(z.evalf(18), 18) for z in regular.atoms(sp.zeta)})
        self.function = sp.lambdify((X, *variables), regular.xreplace(dict(zip(self.hpls, variables))), 'numpy', cse=True)
        self.cf_photon = PhotonFromGluonCFEvaluator(rtol, atol).distribution()
        self.delta = float(delta+sp.Rational(133, 72))
        self.plus = float(plus)

    def incoming_ca(self, x):
        cf, ca = 4/3, 3
        physical = float(photon_shapes_4pi(x, 0)['g'])/8
        return (physical-cf*cf*self.cf_photon.regular(x))/(cf*ca)

    def ca_combined_distribution(self):
        def regular(x):
            hs = self.hpl.values(x)
            source = float(self.function(x, *[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]))
            return source-self.incoming_ca(x)
        return NumericDistribution(regular, self.delta, self.plus)

    def ca_diagonal_distribution(self, outgoing_ca):
        """Subtract a supplied outgoing-photon CA distribution from the sum."""
        if outgoing_ca.delta != 0 or outgoing_ca.plus != 0:
            raise ValueError('An off-diagonal photon kernel must have zero delta/plus terms')
        combined = self.ca_combined_distribution()
        return NumericDistribution(lambda x: combined.regular(x)-outgoing_ca.regular(x),
                                   combined.delta, combined.plus)


def gauge_block_ms_identity():
    """Keep all four new gauge-block residues unknown in matrix MS."""
    s, e, cf, ca, tf, nf, nc, ep = sp.symbols('s e CF CA TF nf Nc epsilon')
    q0, r0, u0, d0, df = sp.symbols('q0 r0 u0 d0 df')
    qff, qfa, qfn, rff, rfa, rfn = sp.symbols('qFF qFA qFn rFF rFA rFn')
    daa, daf, dff, uf, ua, v1, mgg = sp.symbols('dAA dAF dFF uF uA photon_g mixed_gg')
    rff3, rfa3, rfn3, raa3, ran3, raaa3 = sp.symbols('RFF RFA RFn RAA RAn RAAA')
    new = {tag: sp.symbols(tag+'_CF '+tag+'_CA '+tag+'_nf') for tag in ('gg', 'photon_g', 'g_photon', 'photon_photon')}
    b0, bf, b1, b1a, b1f = sp.symbols('b0 bf b1 b1a b1f')

    def solve(mixed):
        g = [sp.zeros(3) for _ in range(4)]
        g[1][0, 0] = s*cf*q0+(e*q0 if mixed else 0)
        g[1][1, 0] = s*cf*r0
        g[1][0, 1] = s*tf*nf*u0
        g[1][1, 1] = s*(ca*d0+tf*nf*df)
        g[2][0, 0] = s*s*(cf*cf*qff+cf*ca*qfa+cf*tf*nf*qfn)
        g[2][1, 0] = s*s*(cf*cf*rff+cf*ca*rfa+cf*tf*nf*rfn)
        g[2][1, 1] = s*s*(ca*ca*daa+ca*tf*nf*daf+cf*tf*nf*dff)
        g[2][0, 1] = s*s*tf*nf*(cf*uf+ca*ua)
        g[3][1, 1] = s**3*(cf*cf*tf*nf*rff3+cf*ca*tf*nf*rfa3+cf*tf*tf*nf*nf*rfn3
                            +ca*ca*tf*nf*raa3+ca*tf*tf*nf*nf*ran3+ca**3*raaa3)
        if mixed:
            g[1][2, 0] = e*r0
            g[1][0, 2] = e*nc*nf*u0
            g[1][2, 2] = e*nc*nf*df
            g[2][0, 0] += 2*s*e*cf*qff
            g[2][1, 0] += s*e*cf*rff
            g[2][1, 1] += s*e*tf*nf*mgg
            g[2][0, 1] += s*e*tf*nf*uf
            g[2][2, 0] = s*e*cf*rff
            g[2][2, 1] = s*e*tf*nf*v1
            g[2][1, 2] = s*e*nc*nf*cf*v1
            g[2][0, 2] = s*e*nc*nf*cf*uf
            g[2][2, 2] = s*e*nc*nf*cf*mgg
            for (i, j), tag, scale in (((1, 1), 'gg', tf*nf), ((2, 1), 'photon_g', tf*nf),
                                       ((1, 2), 'g_photon', nc*nf*cf),
                                       ((2, 2), 'photon_photon', nc*nf*cf)):
                terms = new[tag]
                g[3][i, j] += s*s*e*scale*(cf*terms[0]+ca*terms[1]+tf*nf*terms[2])
        z = [sp.eye(3)]
        for degree in (1, 2, 3):
            numerator = sum((g[j]*z[degree-j] for j in range(1, degree+1)), sp.zeros(3))
            numerator -= (b0*ca+bf*tf*nf)*s*s*z[degree-1].diff(s)
            if degree >= 2:
                numerator -= (b1*ca*ca+b1a*ca*tf*nf+b1f*cf*tf*nf)*s**3*z[degree-2].diff(s)
                if mixed:
                    numerator -= b1f*tf*nf*s*s*e*z[degree-2].diff(s)
            z.append(numerator.applyfunc(lambda x: sp.expand(x/(degree*ep))))
        return z

    pure, mixed = solve(False), solve(True)
    # 1/(Nc^2-1)=TF/(Nc CF); both photon-column entries require it.
    combo = sp.expand(mixed[3][1, 1]+mixed[3][2, 1]
                      +tf/(nc*cf)*(mixed[3][1, 2]+mixed[3][2, 2]))
    pure_poly = sp.Poly(sp.expand(pure[3][1, 1]).coeff(s, 3), cf, ca, tf, nf)
    mixed_poly = sp.Poly(combo.coeff(s, 2).coeff(e, 1), cf, ca, tf, nf)
    rows = []
    for k, (source, target, weight, residue) in enumerate((
            (cf**2*tf*nf, cf*tf*nf, 3, rff3),
            (cf*ca*tf*nf, ca*tf*nf, 1, rfa3),
            (cf*tf**2*nf**2, tf**2*nf**2, 1, rfn3))):
        raw = sp.expand(weight*pure_poly.coeff_monomial(source)-mixed_poly.coeff_monomial(target))
        residual = sp.expand(raw.subs(dff, mgg+v1))
        expected = (weight*residue-sum(value[k] for value in new.values()))/(3*ep)
        assert sp.expand(residual-expected) == 0
        assert residual.coeff(ep, -2) == residual.coeff(ep, -3) == 0
        rows.append({'QCD_colour': str(source), 'mixed_colour': str(target), 'mark_weight': weight,
                     'double_before_lower_identity': str(sp.factor(raw.coeff(ep, -2))),
                     'higher_pole_residuals': ['0', '0'], 'unknown_simple_pole_difference': str(expected)})
    return {'rows': rows, 'photon_column_rescaling': '1/(Nc^2-1)=TF/(Nc CF)',
            'combination': 'Zgg21+Zgamma,g21+(Zg,gamma21+Zgamma,gamma21)/(Nc^2-1)',
            'known_lower_identity': 'dFF=mixed_gg+photon_g', 'new_simple_poles_fixed_by_RG': False}


def extra_trace_ms_zero():
    """All-N absence of a new outgoing-photon extra-trace simple pole."""
    ep = sp.Symbol('epsilon')
    z11, z12, zq1, omega2, aqg1 = sp.symbols('Zgamma_g11_simple Zgamma_g11_double Zgamma_q1 Omega2 Aqg1')
    coupling = sp.Rational(4, 3)/ep
    field = -sp.Rational(4, 3)/ep
    assert coupling+field == 0
    # Proper new OME, proper matter Aqg2 and proper matter Agg1 vanish
    # by the independently enumerated proper colour/Furry networks.
    forest = -(coupling+field)*omega2-zq1*(coupling+field)*aqg1-(z11/ep+z12/ep**2)*field
    forest = sp.expand(forest)
    assert forest.coeff(ep, -1) == 0
    return {'coupling_plus_field': str(coupling+field), 'remaining_forest': str(forest),
            'new_simple_pole': '0', 'argument': 'Proper extra-trace colour/Furry zeros and the Abelian external field/coupling Ward identity; the remaining lower MS forest is pure double/triple pole for arbitrary N.'}
