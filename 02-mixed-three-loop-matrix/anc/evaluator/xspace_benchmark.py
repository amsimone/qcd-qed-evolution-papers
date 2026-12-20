"""Coupled evolution of the spin-two model on two logarithmic grids."""
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'src'))
from coupled_xspace_cubic import lo_bands, product_bands
from coupled_xspace_evolution import evolve, moments, parity_expression_matrix, toy_input
from lux_xspace_input import LuxPhotonXEvaluator
from matrix_numeric_tools import LinearMatrixDistribution
from mixed_matrix_photon_exact_v1 import PhotonExactMixedPartonKernelEvaluator


def run():
    charges = ('2/3', '-1/3', '-1/3', '2/3', '-1/3')
    kernels = PhotonExactMixedPartonKernelEvaluator(charges, LuxPhotonXEvaluator().photon_row())
    assert kernels.uses_exact_incoming_photon_functions
    matrix = LinearMatrixDistribution(parity_expression_matrix(kernels), kernels.registry)
    results = {}
    ymax = 10 * np.log(10.)
    for n in (400, 800):
        y = np.linspace(0, ymax, n + 1)
        mixed = product_bands(matrix, n, ymax, order=8, first_order=24)
        qcd, qed = lo_bands(charges, n, ymax)
        state, _ = evolve(qcd, qed, mixed, toy_input(y), rtol=2e-10, atol=2e-13)
        base, shift, _ = state
        total = base + shift
        result = dict(momentum=float(sum(moments(total[:7], y, 2))),
                      valence=moments(total[7:], y, 1).tolist(),
                      momentum_shift=moments(shift[:7], y, 2).tolist(),
                      valence_shift=moments(shift[7:], y, 1).tolist(),
                      x=np.exp(-y[1:n//2+1]).tolist(),
                      delta_xf=shift[:7,1:n//2+1].tolist())
        results[str(n)] = result
        print(n, result['momentum'], result['valence'], result['momentum_shift'],flush=True)
    assert abs(result['momentum'] - 1) < 1.e-5
    assert np.max(abs(np.array(result['valence']) - [2,1,0,0,0])) < 2.e-5
    assert abs(result['momentum_shift'][-1] + 10.683520e-6) < 1.e-9
    (ROOT / 'results/xspace_benchmark.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    run()
