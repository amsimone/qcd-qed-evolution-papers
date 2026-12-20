"""Versioned matrix wiring for the completed incoming photon column.

Loading requires the complete exact gluon export. Joint full-matrix numerical
validation remains a separate gate; structural source qualifications persist.
The established numerical matrix supports Nc=3.
"""

from incoming_photon_gluon_exact_v1 import ExactIncomingPhotonColumnEvaluator
from incoming_photon_exact_complements_v1 import (ExactQuarkFromGluonSingleTraceEvaluator,
                                                ExactIncomingGaugeBlockEvaluator)
from mixed_matrix_kernels import MixedPartonKernelEvaluator, symbol


class PhotonExactMixedPartonKernelEvaluator(MixedPartonKernelEvaluator):
    incoming_photon_parametrizations_retained = False
    uses_exact_incoming_photon_functions = True
    structural_qualifications_apply = True

    def __init__(self, charges, photon, nc=3, rtol=3e-13, atol=2e-14):
        super().__init__(charges, photon, nc, rtol, atol)
        self.incoming = ExactIncomingPhotonColumnEvaluator(charges, nc, rtol, atol)
        self.incoming_quark_exact = self.incoming.quarks
        self.incoming_quark_qualification = self.incoming_quark_exact.qualification
        self.incoming_gluon_exact = self.incoming.gluons
        self.incoming_gluon_qualification = self.incoming_gluon_exact.qualification
        self.qg = ExactQuarkFromGluonSingleTraceEvaluator(rtol, atol, self.incoming_quark_exact)
        self.gauge = ExactIncomingGaugeBlockEvaluator(self.incoming_gluon_exact.cfca_evaluator, rtol, atol)
        for i in range(self.nf):
            self.registry[symbol('qgamma_'+str(i))] = self.incoming.quark_plus(i)
            self.registry[symbol('qg_'+str(i))] = self.qg.distribution(self.charges[i])
        self.registry[symbol('ggamma')] = self.incoming.gluon()
        self.registry[symbol('gammagamma')] = self.incoming.diagonal()
        self.registry[symbol('gg_CA_total')] = self.gauge.ca_combined_distribution()
