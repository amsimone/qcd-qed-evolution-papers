#!/usr/bin/env python3
"""Replay the published mixed-matrix numerical controls from this bundle."""
from pathlib import Path
import json
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'src'))

from lux_xspace_input import LuxPhotonXEvaluator
from matrix_numeric_tools import LinearMatrixDistribution
from mixed_matrix_kernels import symbol
from mixed_matrix_photon_exact_v1 import PhotonExactMixedPartonKernelEvaluator
from vacuum_polarization import pole_reduction_audit


def polarization_insertion():
    """Exact reduction of the internal-charge term and its Yukawa cross-check.

    The published coefficient is that of C_F T_F sum_q e_q^2 in gamma_b^(2,1),
    Eq. (D.1) of arXiv:1912.13386v4. The arXiv HTML tags the same equation (53),
    which is the label used inside vacuum_polarization.py.
    """
    audit = pole_reduction_audit()
    assert audit['generic_residual'] == '0'
    assert audit['coefficient_of_lower_order_nf_kernel'] == '3'
    assert audit['coefficient_of_LO_kernel'] == str(-sp.Rational(35, 3)+16*sp.zeta(3))
    yukawa = audit['Yukawa_cross_check']
    assert yukawa['prediction_CF_TF_sum_Qj2'] == str(-45+48*sp.zeta(3))
    assert yukawa['published_mixed_residual'] == '0'
    print('Internal-charge reduction and Yukawa cross-check: exact')


def main():
    polarization_insertion()
    reference = json.loads((ROOT/'results/mixed_matrix_photon_exact_validation_v1.json').read_text())
    charges = reference['charges']
    matrix = PhotonExactMixedPartonKernelEvaluator(charges, LuxPhotonXEvaluator().photon_row())
    assert matrix.uses_exact_incoming_photon_functions
    assert not matrix.incoming_photon_parametrizations_retained
    nf = len(charges)
    even = LinearMatrixDistribution(matrix.even_expressions, matrix.registry)
    full = LinearMatrixDistribution(matrix.full_expressions, matrix.registry)
    odd = LinearMatrixDistribution(
        sp.Matrix(nf, nf, lambda i,j: symbol(f'qqm_{i}_{j}')), matrix.registry)
    worst = 0.0
    for benchmark in reference['physical_even_moment_checks']:
        n = benchmark['N']
        result, _ = even.moment(n)
        worst = max(worst, np.max(abs(result-np.array(benchmark['numeric_matrix']))))
        if n == 2:
            momentum = np.max(abs(result.sum(axis=0)))
            assert momentum < 4e-6, momentum
    assert worst < 3e-6, worst
    valence = np.max(abs(odd.moment(1)[0]))
    assert valence < 2e-6, valence
    shapes = [(lambda x, i=i: (1+.1*i)*x**.25*(1-x)**(3+i%3)) for i in range(2*nf+2)]
    convolve_error = 0.0
    for benchmark in reference['full_species_convolution_controls']:
        value, _ = full.convolve(shapes, benchmark['x'], epsabs=8e-8)
        expected = np.array(benchmark['full_species_outputs'])
        difference = max(abs(value-expected))
        convolve_error = max(convolve_error, difference)
        assert difference < 3e-6*(1+max(abs(expected))), difference
    print(f'Checked {len(reference["physical_even_moment_checks"])} even moments and '
          f'{len(reference["full_species_convolution_controls"])} convolutions')
    print(f'Largest moment difference {worst:.3g}')
    print(f'Largest momentum-column residual {momentum:.3g}')
    print(f'Largest valence residual {valence:.3g}')
    print(f'Largest convolution difference {convolve_error:.3g}')


if __name__ == '__main__':
    main()
