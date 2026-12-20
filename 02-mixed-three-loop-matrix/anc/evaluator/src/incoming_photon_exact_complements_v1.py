"""Use exact incoming-photon components in the established marked complements.

The graphwise colour identities and QCD source terms are unchanged.
Only their photon inputs are replaced; no momentum constraint fills an entry.
The quark bubble and established structural source qualifications persist.
"""

import sympy as sp
from gauge_complement import QuarkFromGluonSingleTraceEvaluator
from gauge_block_complement import GaugeBlockKnownEvaluator
from hpl_numeric import expand_word
from incoming_photon_quark_exact_v1 import ExactIncomingPhotonQuarkEvaluator
from numeric_kernels import NumericDistribution


class ExactQuarkFromGluonSingleTraceEvaluator(QuarkFromGluonSingleTraceEvaluator):
    """Nc=3 q-plus from gluon, using the exact qualified photon NS0 block."""
    incoming_photon_parametrization_retained = False

    def __init__(self, rtol=3e-13, atol=2e-14, quark=None):
        super().__init__(rtol, atol)
        if quark is None:
            quark = ExactIncomingPhotonQuarkEvaluator((sp.S.One,), 3, rtol, atol)
        if quark.nc != 3:
            raise ValueError('The established numerical marked complement uses Nc=3')
        self.photon_cf2, self.photon_cfca = quark.cf2, quark.cfca
        self.qualification = quark.qualification

    def distribution(self, charge=1):
        charge = float(charge)
        cf, ca, nc, adjoint_states = 4/3, 3, 3, 8
        def regular(x):
            hs = self.hpl.values(x)
            source = float(self.qcd(x, *[hs[expand_word(tuple(h.args[0]))] for h in self.hpls]))
            # Only the single-trace CF^2/CFCA block belongs here. The physical
            # nf and pure-singlet photon contributions are excluded explicitly.
            photon_ns0 = nc*(cf**2*self.photon_cf2.regular(x)+cf*ca*self.photon_cfca.regular(x))
            return charge**2*(source-photon_ns0/adjoint_states)
        return NumericDistribution(regular, 0.0, 0.0)


class ExactIncomingGaugeBlockEvaluator(GaugeBlockKnownEvaluator):
    """Known CA gauge sum with the supplied exact incoming CFCA component."""
    incoming_photon_parametrization_retained = False

    def __init__(self, incoming_cfca, rtol=3e-13, atol=2e-14):
        if not callable(incoming_cfca):
            raise ValueError('Supply the validated stripped incoming-gluon CFCA evaluator')
        super().__init__(rtol, atol)
        self.exact_incoming_cfca = incoming_cfca

    def incoming_ca(self, x):
        return float(self.exact_incoming_cfca(x))
