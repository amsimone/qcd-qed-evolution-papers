"""Numerical API for the complete exact incoming-gluon export, once available.

The loader refuses missing, partial or unverified exports. The other gluon
colour sectors retain their documented exact structural QCD source relations.
No new native integration of those established source relations is claimed.
"""

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sympy as sp

from hpl_numeric import HPLSystem
from incoming_photon_exact_colour import IncomingPhotonHighestCFEvaluator
from gluon_diagonal_cf import IncomingPhotonGluonNfEvaluator
from incoming_photon_quark_exact_v1 import ExactIncomingPhotonQuarkEvaluator
from mixed_matrix_moments import colour_parameters
from mvv_input import harmonic
from numeric_kernels import NumericDistribution
from photon_diagonal import photon_delta_coefficients

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT/'results/incoming_photon_gluon_CFCA_exact_v1.json'
X, N, Z2, Z3, LN2, LI4 = sp.symbols('x N Z2 Z3 ln2 li4half')
ENV = {'x': X, 'N': N, 'Z2': Z2, 'Z3': Z3, 'ln2': LN2, 'li4half': LI4}
CONVENTION = 'P21:alpha_s/(2*pi):alpha/(2*pi):TF-explicit'
CONSTANT_VALUES = {Z2: sp.zeta(2), Z3: sp.zeta(3), LN2: sp.log(2),
                   LI4: sp.polylog(4, sp.Rational(1, 2))}


@lru_cache(None)
def exact_data():
    data = json.loads(RESULT.read_text())
    required = ('bare_amplitude_complete', 'xspace_derived', 'exact_even_N_harmonic_form_derived',
                'all_N_RG_higher_pole_functional_identity_proved', 'incoming_gluon_CFCA_exact_derived')
    if not all(data.get(k) is True for k in required):
        raise ValueError('The exact incoming-gluon export is incomplete')
    if data.get('published_target_moments_used_to_fit_coefficients') is not False:
        raise ValueError('The incoming-gluon export lacks its independent-moment gate')
    if data['exact_Mellin_inverse_residual'] or any(data['all_N_RG_higher_pole_residuals'].values()):
        raise ValueError('The incoming-gluon functional identities failed')
    for name, expected in data['input_sha256'].items():
        path = Path(name)
        if not path.is_absolute():
            path = ROOT/path
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError('Exact incoming-gluon input hash mismatch: '+name)
    return data


@lru_cache(None)
def cfca_moment(n):
    """Mellin[P21], with Nc*CF*CA*sum(Qi**2) stripped; even N>=2."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 2 or n % 2:
        raise ValueError('Use an even integer N>=2')
    value = sum(sp.sympify(r['coefficient'], locals=ENV).subs(N, n)
                *harmonic(tuple(r['harmonic_indices']), n)
                for r in exact_data()['P21_even_N_harmonic_sums'])
    return sp.simplify(value.subs(CONSTANT_VALUES))


class IncomingPhotonGluonCFCAEvaluator:
    """The reconstructed CFCA regular function on 0<x<1, with no plus/delta."""
    def __init__(self, rtol=3e-13, atol=2e-14):
        self.data = exact_data()
        self.words = [tuple(r['word']) for r in self.data['P21_xspace_HPL']]
        self.hpl = HPLSystem(self.words, rtol=rtol, atol=atol)
        variables = sp.symbols('h:'+str(len(self.words)))
        expression = sum(sp.sympify(r['coefficient'], locals=ENV)*h
                         for r, h in zip(self.data['P21_xspace_HPL'], variables))
        if expression.free_symbols-set(variables)-{X}-set(CONSTANT_VALUES):
            raise ValueError('An explicit numerical constant still needs implementation')
        expression = expression.subs({k: sp.N(v, 18) for k, v in CONSTANT_VALUES.items()})
        self.function = sp.lambdify((X, *variables), expression, 'numpy', cse=True)

    def __call__(self, x):
        values = self.hpl.values(x)
        return float(self.function(x, *[values[w] for w in self.words]))

    def distribution(self):
        return NumericDistribution(self, 0.0, 0.0)


class ExactIncomingPhotonGluonEvaluator:
    """All gluon colour sectors, using the stated established structural inputs."""
    convention = CONVENTION

    def __init__(self, charges, nc=3, rtol=3e-13, atol=2e-14):
        self.charges, self.cf, self.ca, self.tf = colour_parameters(charges, nc)
        self.nc, self.nf = nc, len(self.charges)
        self.trace = sum(q*q for q in self.charges)
        self.cf2 = IncomingPhotonHighestCFEvaluator(rtol, atol).distribution('gluon_CF2')
        self.cfca_evaluator = IncomingPhotonGluonCFCAEvaluator(rtol, atol)
        self.cfca = self.cfca_evaluator.distribution()
        self.gnf = IncomingPhotonGluonNfEvaluator(rtol, atol).distribution()
        self.qualification = 'CF2 and CF*nf use the established structural QCD source relations.'

    def gluon(self):
        weights = tuple(map(float, (self.nc*self.trace*self.cf**2,
                                     self.nc*self.trace*self.cf*self.ca,
                                     self.nc*self.trace*self.cf*self.nf)))
        def regular(x):
            return (weights[0]*self.cf2.regular(x)+weights[1]*self.cfca.regular(x)
                    +weights[2]*self.gnf.regular(x))
        return NumericDistribution(regular, 0.0, 0.0)


class ExactIncomingPhotonColumnEvaluator:
    """Complete photon column, with quark and structural-input qualifications."""
    convention = CONVENTION
    incoming_photon_parametrizations_retained = False

    def __init__(self, charges, nc=3, rtol=3e-13, atol=2e-14):
        self.quarks = ExactIncomingPhotonQuarkEvaluator(charges, nc, rtol, atol)
        self.gluons = ExactIncomingPhotonGluonEvaluator(charges, nc, rtol, atol)
        self.charges, self.nc = self.quarks.charges, nc
        self.qualification = {'quark': self.quarks.qualification, 'gluon': self.gluons.qualification}

    def quark_plus(self, i):
        return self.quarks.quark_plus(i)

    def quark(self, i):
        return self.quarks.quark(i)

    antiquark = quark

    def gluon(self):
        return self.gluons.gluon()

    def diagonal(self):
        delta = float(photon_delta_coefficients(self.charges, self.nc)['P21'])
        return NumericDistribution(lambda x: 0.0, delta, 0.0)
