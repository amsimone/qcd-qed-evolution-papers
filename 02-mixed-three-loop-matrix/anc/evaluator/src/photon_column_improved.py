"""Incoming-photon column using exact structural nf components.

Nc=3. The nf=0 NS and non-Abelian gluon shapes retain the published
parametrization accuracy; the photon PS and diagonal are known exact.
"""

import sympy as sp
from mvv_input import X
from photon_quark_nf import IncomingPhotonQuarkNfEvaluator, photon_ps_bracket_4pi
from gluon_diagonal_cf import IncomingPhotonGluonNfEvaluator
from photon_initiated import photon_shapes_4pi
from photon_diagonal import photon_delta_coefficients
from numeric_kernels import NumericDistribution


class ImprovedPhotonColumnEvaluator:
    def __init__(self, charges, nc=3, rtol=3e-13, atol=2e-14):
        if nc != 3:
            raise ValueError('The remaining published photon parametrizations require Nc=3')
        self.charges = tuple(map(sp.Rational, charges))
        if not self.charges:
            raise ValueError('At least one active quark flavour is required')
        self.nf = len(self.charges)
        self.trace = float(sum(q*q for q in self.charges))
        self.qnf = IncomingPhotonQuarkNfEvaluator(rtol, atol).distribution()
        self.gnf = IncomingPhotonGluonNfEvaluator(rtol, atol).distribution()
        self.ps = sp.lambdify(X, photon_ps_bracket_4pi()/8, 'numpy')

    def quark_plus(self, i):
        qi2 = float(self.charges[i]**2)
        def regular(x):
            ns0 = float(photon_shapes_4pi(x, 0)['NS'])/8
            return 3*(qi2*(ns0+(4/3)*self.nf*self.qnf.regular(x))
                      +self.trace*(4/3)*float(self.ps(x)))
        return NumericDistribution(regular, 0.0, 0.0)

    def gluon(self):
        def regular(x):
            g0 = float(photon_shapes_4pi(x, 0)['g'])/8
            return 3*self.trace*(g0+(4/3)*self.nf*self.gnf.regular(x))
        return NumericDistribution(regular, 0.0, 0.0)

    def diagonal(self):
        delta = float(photon_delta_coefficients(self.charges)['P21'])
        return NumericDistribution(lambda x: 0.0, delta, 0.0)
