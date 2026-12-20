"""Conditional full x-space mixed matrix, retaining the four missing inputs.

Known incoming nf=0 photon parametrizations remain approximate. No
numerical matrix is constructed until all four outgoing kernels pass
their convention, endpoint and available-moment controls.
"""

from dataclasses import dataclass
from functools import lru_cache
import sympy as sp

from mvv_input import CF, CA, NF, X, H, DM, DP, DELTA_X, integer_moment
from numeric_kernels import NumericDistribution
from hpl_numeric import HPLSystem, expand_word
from quark_mixing_numeric import QuarkMixingEvaluator, quark_matrix_moment
from gauge_complement import QuarkFromGluonSingleTraceEvaluator
from photon_column_improved import ImprovedPhotonColumnEvaluator
from photon_gluon_cf_kernel import PhotonFromGluonCFEvaluator, cf_moment
from gluon_diagonal_cf import gluon_diagonal_cf_distribution, gluon_diagonal_cf_moment
from gluon_internal_charge import internal_charge_distribution, mellin_derivation
from pure_singlet_insertion import N as INSERTION_N
from gauge_block_complement import GaugeBlockKnownEvaluator, gg_source_polynomial, known_gauge_sum_moment
from mixed_matrix_moments import colour_parameters, mixed_colour_moments
from photon_moments import photon_column_moment
from photon_diagonal import photon_delta_coefficients
from lux_moment_input import checked_lux_moments

CONVENTION = 'P21:alpha_s/(2*pi):alpha/(2*pi):TF-explicit'
REQUIRED_PHOTON = ('gammaq_CFCA', 'gammaq_external_nf', 'gammaq_internal_trace', 'gammag_CA')


def symbol(name):
    return sp.Symbol(name)


def even_expression_matrix(charges, nc=3):
    """Linear distribution expressions; unknowns retain their own names."""
    q, cf, ca, tf = colour_parameters(charges, nc)
    nf = len(q); trace = sum(x*x for x in q); matrix = sp.zeros(nf+2)
    for i in range(nf):
        for j in range(nf):
            matrix[i, j] = symbol(f'qqp_{i}_{j}')
        matrix[i, nf] = symbol(f'qg_{i}')
        matrix[i, nf+1] = symbol(f'qgamma_{i}')
        qi2 = q[i]*q[i]
        matrix[nf, i] = (cf*cf*qi2*symbol('gq_CF2')
                         +cf*ca*qi2*(symbol('gq_CFCA_total')-symbol('gammaq_CFCA'))
                         +cf*tf*nf*qi2*(symbol('gq_matter_total')-symbol('gq_internal')
                                       -symbol('gammaq_external_nf')-symbol('gammaq_internal_trace'))
                         +cf*tf*trace*symbol('gq_internal'))
        matrix[nf+1, i] = (cf*cf*qi2*symbol('gammaq_CF2')+cf*ca*qi2*symbol('gammaq_CFCA')
                           +cf*tf*nf*qi2*symbol('gammaq_external_nf')
                           +cf*tf*trace*symbol('gammaq_internal_trace'))
    matrix[nf, nf] = tf*trace*(cf*symbol('gg_CF')+ca*(symbol('gg_CA_total')-symbol('gammag_CA')))
    matrix[nf+1, nf] = tf*trace*(cf*symbol('gammag_CF')+ca*symbol('gammag_CA'))
    matrix[nf, nf+1] = symbol('ggamma')
    matrix[nf+1, nf+1] = symbol('gammagamma')
    return matrix.applyfunc(sp.expand)


def full_expression_matrix(charges, nc=3):
    """Basis q_i, qbar_i, g, gamma; both quark parity kernels are needed."""
    nf = len(charges); even = even_expression_matrix(charges, nc)
    full = sp.zeros(2*nf+2)
    for i in range(nf):
        for j in range(nf):
            odd = symbol(f'qqm_{i}_{j}')
            same = (even[i, j]+odd)/2; crossed = (even[i, j]-odd)/2
            full[i, j] = full[nf+i, nf+j] = same
            full[i, nf+j] = full[nf+i, j] = crossed
        for gauge in (0, 1):
            full[i, 2*nf+gauge] = full[nf+i, 2*nf+gauge] = even[i, nf+gauge]/2
            full[2*nf+gauge, i] = full[2*nf+gauge, nf+i] = even[nf+gauge, i]
    full[2*nf:, 2*nf:] = even[nf:, nf:]
    return full.applyfunc(sp.expand)


class GluonRadiationKnownEvaluator:
    """Three exact regular QCD combinations for the quark radiation row."""
    def __init__(self, rtol=3e-13, atol=2e-14):
        polynomial = gg_source_polynomial('Pgq2')
        expressions = {'gammaq_CF2': polynomial.coeff_monomial(CF**3)/8,
                       'gq_CF2': polynomial.coeff_monomial(CF**3)/4,
                       'gq_CFCA_total': polynomial.coeff_monomial(CF**2*CA)/8,
                       'gq_matter_total': polynomial.coeff_monomial(CF**2*NF)/4}
        assert not any(e.has(DELTA_X, DM) for e in expressions.values())
        self.hpls = sorted(set().union(*(e.atoms(H) for e in expressions.values())), key=str)
        self.hpl = HPLSystem([tuple(h.args[0]) for h in self.hpls], rtol=rtol, atol=atol)
        variables = sp.symbols(f'h0:{len(self.hpls)}'); self.functions = {}
        for name, expression in expressions.items():
            expression = expression.subs(DP, 1/(1+X))
            expression = expression.xreplace({z: sp.Float(z.evalf(18), 18) for z in expression.atoms(sp.zeta)})
            self.functions[name] = sp.lambdify((X, *variables), expression.xreplace(dict(zip(self.hpls, variables))), 'numpy', cse=True)
        self.last_x = None

    def values(self, x):
        if x != self.last_x:
            hs = self.hpl.values(x); args = [hs[expand_word(tuple(h.args[0]))] for h in self.hpls]
            self.last_values = {key: float(fn(x, *args)) for key, fn in self.functions.items()}
            self.last_x = x
        return self.last_values

    def distribution(self, name):
        if name not in self.functions:
            raise ValueError('Unknown radiation component')
        return NumericDistribution(lambda x: self.values(x)[name], 0.0, 0.0)


@dataclass(frozen=True)
class PhotonRowKernels:
    sectors: dict
    convention: str
    source: str

    def validate(self):
        if self.convention != CONVENTION:
            raise ValueError('Outgoing photon kernels require '+CONVENTION)
        if not self.source or set(self.sectors) != set(REQUIRED_PHOTON):
            raise ValueError('Provide a source and all four outgoing photon components')
        for key, value in self.sectors.items():
            if not isinstance(value, NumericDistribution) or not callable(value.regular):
                raise ValueError('A numerical distribution is required for '+key)
            if value.delta != 0 or value.plus != 0:
                raise ValueError('An off-diagonal photon component cannot contain delta/plus terms')
        rows = []
        for n, targets in checked_lux_moments().items():
            for key, distribution in self.sectors.items():
                value, error = distribution.moment(n, epsabs=1e-8)
                residual = value-float(targets[key])
                if abs(residual) > 5e-7*max(1.0, abs(float(targets[key]))):
                    raise ValueError(f'Photon {key} fails its N={n} control: residual {residual}')
                rows.append({'N': n, 'sector': key, 'residual': residual, 'quadrature_estimate': error})
        return rows


def linear_distribution(expression, registry):
    """Evaluate the formal linear wiring without changing endpoint terms."""
    if expression == 0:
        return NumericDistribution(lambda x: 0.0, 0.0, 0.0)
    terms = []
    for atom, coefficient in sp.expand(expression).as_coefficients_dict().items():
        if atom not in registry:
            raise ValueError('Missing kernel component: '+str(atom))
        terms.append((float(coefficient), registry[atom]))
    return NumericDistribution(lambda x: sum(weight*d.regular(x) for weight, d in terms),
                               sum(weight*d.delta for weight, d in terms),
                               sum(weight*d.plus for weight, d in terms))


class MixedPartonKernelEvaluator:
    """Full q/qbar/g/photon P21, conditional on validated photon functions."""
    def __init__(self, charges, photon, nc=3, rtol=3e-13, atol=2e-14):
        if nc != 3:
            raise ValueError('The retained incoming photon parametrizations require Nc=3')
        if not isinstance(photon, PhotonRowKernels):
            raise ValueError('The four outgoing all-x photon functions must be supplied')
        self.photon_moment_controls = photon.validate()
        self.charges = tuple(map(sp.Rational, charges)); colour_parameters(self.charges, nc)
        self.nf = len(self.charges)
        self.quarks = QuarkMixingEvaluator(rtol, atol)
        self.qg = QuarkFromGluonSingleTraceEvaluator(rtol, atol)
        self.incoming = ImprovedPhotonColumnEvaluator(self.charges, nc, rtol, atol)
        self.radiation = GluonRadiationKnownEvaluator(rtol, atol)
        self.gauge = GaugeBlockKnownEvaluator(rtol, atol)
        registry = {symbol(key): distribution for key, distribution in photon.sectors.items()}
        for key in self.radiation.functions:
            registry[symbol(key)] = self.radiation.distribution(key)
        registry[symbol('gq_internal')] = internal_charge_distribution()
        registry[symbol('gammag_CF')] = PhotonFromGluonCFEvaluator(rtol, atol).distribution()
        registry[symbol('gg_CF')] = gluon_diagonal_cf_distribution()
        registry[symbol('gg_CA_total')] = self.gauge.ca_combined_distribution()
        registry[symbol('ggamma')] = self.incoming.gluon()
        registry[symbol('gammagamma')] = self.incoming.diagonal()
        for i in range(self.nf):
            for j in range(self.nf):
                for branch in ('p', 'm'):
                    registry[symbol(f'qq{branch}_{i}_{j}')] = self.quarks.entry(branch, i, j, self.charges)
            registry[symbol(f'qg_{i}')] = self.qg.distribution(float(self.charges[i]))
            registry[symbol(f'qgamma_{i}')] = self.incoming.quark_plus(i)
        self.registry = registry
        self.even_expressions = even_expression_matrix(self.charges, nc)
        self.full_expressions = full_expression_matrix(self.charges, nc)

    def entry(self, i, j, basis='full'):
        expressions = self.full_expressions if basis == 'full' else self.even_expressions if basis == 'even' else None
        if expressions is None:
            raise ValueError('basis must be full or even')
        return linear_distribution(expressions[i, j], self.registry)

    def convolve(self, pdfs, x, basis='full', **kwargs):
        expressions = self.full_expressions if basis == 'full' else self.even_expressions if basis == 'even' else None
        if expressions is None or len(pdfs) != expressions.cols:
            raise ValueError('Supply one input PDF for every member of the selected basis')
        values, errors = [], []
        for i in range(expressions.rows):
            value, error = 0.0, 0.0
            for j in range(expressions.cols):
                if expressions[i, j] == 0:
                    continue
                contribution, estimate = self.entry(i, j, basis).convolve(pdfs[j], x, **kwargs)
                value += contribution; error += estimate
            values.append(value); errors.append(error)
        return values, errors


def exact_even_registry(n, charges, nc=3):
    """Exact sampled moments for independently testing the same x wiring."""
    q, cf, ca, tf = colour_parameters(charges, nc); nf = len(q)
    values = mixed_colour_moments(n); incoming = photon_column_moment(n, q, nc)
    registry = {symbol(key): values['photon'][key] for key in REQUIRED_PHOTON}
    qcd = gg_source_polynomial('ggq2')
    high = -integer_moment(qcd.coeff_monomial(CF**3), n)/8
    registry[symbol('gammaq_CF2')] = high; registry[symbol('gq_CF2')] = 2*high
    registry[symbol('gq_CFCA_total')] = -integer_moment(qcd.coeff_monomial(CF**2*CA), n)/8
    registry[symbol('gq_matter_total')] = -integer_moment(qcd.coeff_monomial(CF**2*NF), n)/4
    registry[symbol('gq_internal')] = sp.simplify(mellin_derivation()['P_moment_2pi'].subs(INSERTION_N, n))
    registry[symbol('gammag_CF')] = cf_moment(n)
    registry[symbol('gg_CF')] = gluon_diagonal_cf_moment(n)
    registry[symbol('gg_CA_total')] = known_gauge_sum_moment(n)['CA']
    registry[symbol('ggamma')] = incoming['gluon']
    registry[symbol('gammagamma')] = photon_delta_coefficients(q, nc)['P21']
    quark = quark_matrix_moment('p', n, q, nc)
    for i, charge in enumerate(q):
        for j in range(nf):
            registry[symbol(f'qqp_{i}_{j}')] = quark[i, j]
        registry[symbol(f'qg_{i}')] = tf*charge*charge*(cf*values['qg']['CF_TF_Qi2']+ca*values['qg']['CA_TF_Qi2'])
        registry[symbol(f'qgamma_{i}')] = incoming['quark_plus'][i]
    return registry
