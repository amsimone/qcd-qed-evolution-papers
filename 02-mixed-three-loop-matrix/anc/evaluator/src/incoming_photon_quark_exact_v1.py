"""Exact incoming quark P21, retaining the shared-nf adjoint qualification.

The observed flavour is q_i+qbar_i; a single q_i or qbar_i gets half.
Couplings are (alpha_s/(2*pi))**2 * alpha/(2*pi), with TF=1/2.
The CFCA component uses the independently computed Feynman-gauge bubble
ratio on the established structural external-nf input. This is not an
independent native integration of the three-loop fermion-bubble block.
"""

from functools import lru_cache
import hashlib
import json
from pathlib import Path

import sympy as sp

from hpl_numeric import HPLSystem
from incoming_photon_exact_colour import IncomingPhotonHighestCFEvaluator
from mixed_matrix_moments import colour_parameters
from mvv_input import harmonic
from numeric_kernels import NumericDistribution
from photon_quark_nf import IncomingPhotonQuarkNfEvaluator, photon_ps_bracket_4pi
from mvv_input import X as SOURCE_X

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT/'results/incoming_photon_quark_CFCA_exact_v1.json'
RESULT_SHA256 = '623272f97dbc99263320eefd08df77cbf444ec2e0168e7b3906f18f277e036bc'
X, N, Z2, Z3 = sp.symbols('x N Z2 Z3')
ENV = {'x': X, 'N': N, 'Z2': Z2, 'Z3': Z3}
CONVENTION = 'P21:alpha_s/(2*pi):alpha/(2*pi):TF-explicit'


@lru_cache(None)
def exact_data():
    raw = RESULT.read_bytes()
    if hashlib.sha256(raw).hexdigest() != RESULT_SHA256:
        raise ValueError('Exact incoming-quark export hash mismatch')
    data = json.loads(raw)
    if not data['xspace_derived'] or not data['exact_even_N_harmonic_form_derived']:
        raise ValueError('Exact incoming-quark derivation is incomplete')
    return data


@lru_cache(None)
def cfca_moment(n):
    """Even-N Mellin[P21], with Nc*CF*CA*Qi**2 stripped (q-plus)."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 2 or n % 2:
        raise ValueError('Use an even integer N>=2')
    value = sum(sp.sympify(row['coefficient'], locals=ENV).subs(N, n)
                * harmonic(tuple(row['harmonic_indices']), n)
                for row in exact_data()['P21_even_N_harmonic_sums'])
    return sp.simplify(value.subs({Z2: sp.zeta(2), Z3: sp.zeta(3)}))


class IncomingPhotonQuarkCFCAEvaluator:
    """Real 36-term HPL export on 0<x<1; no delta or plus terms."""
    def __init__(self, rtol=3e-13, atol=2e-14):
        self.data = exact_data()
        self.qualification = self.data['adjoint_qualification']
        self.words = [tuple(row['word']) for row in self.data['P21_xspace_HPL']]
        self.hpl = HPLSystem(self.words, rtol=rtol, atol=atol)
        variables = sp.symbols('h:'+str(len(self.words)))
        expression = sum(sp.sympify(row['coefficient'], locals=ENV)*h
                         for row, h in zip(self.data['P21_xspace_HPL'], variables))
        expression = expression.subs({Z2: sp.N(sp.zeta(2), 18), Z3: sp.N(sp.zeta(3), 18)})
        self.function = sp.lambdify((X, *variables), expression, 'numpy', cse=True)

    def __call__(self, x):
        values = self.hpl.values(x)
        return float(self.function(x, *[values[w] for w in self.words]))

    def distribution(self):
        return NumericDistribution(self, 0.0, 0.0)


class ExactIncomingPhotonQuarkEvaluator:
    """All colour/charge sectors for q_i+qbar_i from a photon.

    The CFCA qualification above applies to the combined result.
    This class supplies no incoming-gluon function or full-matrix claim.
    """
    convention = CONVENTION

    def __init__(self, charges, nc=3, rtol=3e-13, atol=2e-14):
        self.charges, self.cf, self.ca, self.tf = colour_parameters(charges, nc)
        self.nc, self.nf = nc, len(self.charges)
        self.trace = sum(q*q for q in self.charges)
        self.cf2 = IncomingPhotonHighestCFEvaluator(rtol, atol).distribution('quark_CF2')
        self.cfca_evaluator = IncomingPhotonQuarkCFCAEvaluator(rtol, atol)
        self.cfca = self.cfca_evaluator.distribution()
        self.qualification = self.cfca_evaluator.qualification
        self.qnf = IncomingPhotonQuarkNfEvaluator(rtol, atol).distribution()
        self.ps = sp.lambdify(SOURCE_X, photon_ps_bracket_4pi()/8, 'numpy')

    def quark_plus(self, i):
        if not isinstance(i, int) or isinstance(i, bool) or not 0 <= i < self.nf:
            raise ValueError('Flavour index out of range')
        qi2 = self.charges[i]**2
        weights = tuple(map(float, (self.nc*qi2*self.cf**2,
                                     self.nc*qi2*self.cf*self.ca,
                                     self.nc*qi2*self.cf*self.nf,
                                     self.nc*self.trace*self.cf)))
        def regular(x):
            return (weights[0]*self.cf2.regular(x)+weights[1]*self.cfca.regular(x)
                    +weights[2]*self.qnf.regular(x)+weights[3]*float(self.ps(x)))
        return NumericDistribution(regular, 0.0, 0.0)

    def quark(self, i):
        plus = self.quark_plus(i)
        return NumericDistribution(lambda x: plus.regular(x)/2, 0.0, 0.0)

    antiquark = quark
