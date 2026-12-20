"""Complete charge-even Mellin matrices at the supplied LUX moments.

No gluon entry is filled by a momentum constraint. The formulas use the
checked radiation/gauge complements. This does not supply all-x kernels.
The charge-odd block remains a separate parity continuation.
"""

from functools import lru_cache
import sympy as sp
from lux_moment_input import photon_row_moment, checked_lux_moments
from quark_mixing_numeric import quark_matrix_moment
from gauge_complement import single_trace_qg_moment
from gluon_radiation_complement import complete_gluon_from_quark
from gauge_block_complement import complete_gluon_diagonal, incoming_gauge_moments, gg_source_polynomial
from photon_moments import photon_column_moment
from photon_diagonal import photon_delta_coefficients
from mvv_input import CF, CA, NF, colour_coeff, integer_moment


def colour_parameters(charges, nc):
    if not isinstance(nc, int) or isinstance(nc, bool) or nc < 2:
        raise ValueError('Nc must be an integer >=2')
    q = tuple(map(sp.Rational, charges))
    if not q:
        raise ValueError('At least one active quark flavour is required')
    return q, sp.Rational(nc*nc-1, 2*nc), sp.Integer(nc), sp.Rational(1, 2)


@lru_cache(None)
def mixed_colour_moments(n):
    photon = photon_row_moment(n)
    outgoing = {'CF': photon['gammag_CF'], 'CA': photon['gammag_CA'],
                'nf': photon['gammag_extra_trace']}
    return {'photon': photon, 'gq': complete_gluon_from_quark(photon, 'N', n),
            'qg': single_trace_qg_moment(n),
            'gg': complete_gluon_diagonal(outgoing, incoming_gauge_moments(n), 'N', n)}


def mixed_even_moment_matrix(n, charges, nc=3):
    """Mellin[P21] in (q_1+qbar_1,...,q_nf+qbar_nf,g,gamma).

    Available even N are read from the checked intake, currently 2,4,6,8.
    Charges and Nc may vary; the known photon moments retain full colour.
    """
    q, cf, ca, tf = colour_parameters(charges, nc)
    nf = len(q); trace = sum(x*x for x in q)
    values = mixed_colour_moments(n); photon = values['photon']
    gq, qg, gg = (values[key] for key in ('gq', 'qg', 'gg'))
    matrix = sp.zeros(nf+2)
    matrix[:nf, :nf] = quark_matrix_moment('p', n, q, nc=nc)
    incoming = photon_column_moment(n, q, nc=nc)
    for j, charge in enumerate(q):
        matrix[nf, j] = (cf*cf*charge*charge*gq['gq_CF2_Qj2']
                         +cf*ca*charge*charge*gq['gq_CF_CA_Qj2']
                         +cf*tf*nf*charge*charge*gq['gq_CF_TF_nf_Qj2']
                         +cf*tf*trace*gq['gq_CF_TF_sumQi2'])
        matrix[nf+1, j] = (cf*cf*charge*charge*photon['gammaq_CF2']
                           +cf*ca*charge*charge*photon['gammaq_CFCA']
                           +cf*tf*nf*charge*charge*photon['gammaq_external_nf']
                           +cf*tf*trace*photon['gammaq_internal_trace'])
        matrix[j, nf] = tf*charge*charge*(cf*qg['CF_TF_Qi2']+ca*qg['CA_TF_Qi2'])
        matrix[j, nf+1] = incoming['quark_plus'][j]
    matrix[nf, nf] = tf*trace*(cf*gg['CF']+ca*gg['CA']+tf*nf*gg['nf'])
    matrix[nf+1, nf] = tf*trace*(cf*photon['gammag_CF']+ca*photon['gammag_CA']
                               +tf*nf*photon['gammag_extra_trace'])
    matrix[nf, nf+1] = incoming['gluon']
    matrix[nf+1, nf+1] = photon_delta_coefficients(q, nc=nc)['P21']
    return matrix.applyfunc(sp.simplify)


def lo_even_moment_matrices(n, charges, nc=3):
    """Known leading QCD and QED matrices with project 2*pi couplings."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 2:
        raise ValueError('Use an integer moment N>=2')
    q, cf, ca, tf = colour_parameters(charges, nc)
    nf = len(q); qcd = sp.zeros(nf+2); qed = sp.zeros(nf+2)
    qq = -integer_moment(colour_coeff('gqq0', 1), n)/2
    gq = -integer_moment(gg_source_polynomial('ggq0').coeff_monomial(CF), n)/2
    qg_source = integer_moment(gg_source_polynomial('gqg0').coeff_monomial(NF), n)
    gg_ca = integer_moment(gg_source_polynomial('ggg0').coeff_monomial(CA), n)
    gg_nf = integer_moment(gg_source_polynomial('ggg0').coeff_monomial(NF), n)
    for i, charge in enumerate(q):
        qcd[i, i] = cf*qq; qcd[nf, i] = cf*gq
        qcd[i, nf] = -tf*qg_source
        qed[i, i] = charge*charge*qq; qed[nf+1, i] = charge*charge*gq
        qed[i, nf+1] = -nc*charge*charge*qg_source
    qcd[nf, nf] = -(ca*gg_ca+nf*gg_nf)/2
    qed[nf+1, nf+1] = photon_delta_coefficients(q, nc=nc)['P01']
    return {'QCD': qcd, 'QED': qed}
