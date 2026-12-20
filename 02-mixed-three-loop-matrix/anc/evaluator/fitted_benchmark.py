"""Fixed-scale response to the mixed matrix on the public MSHT20 QED central member."""

import argparse
import ast
import csv
import hashlib
from functools import lru_cache
from io import StringIO
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import expit, logit, roots_legendre
from scipy.interpolate import CubicSpline, PchipInterpolator

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'src'))
from coupled_xspace_evolution import parity_expression_matrix
from lux_xspace_input import LuxPhotonXEvaluator
from matrix_numeric_tools import LinearMatrixDistribution
from mixed_matrix_photon_exact_v1 import PhotonExactMixedPartonKernelEvaluator

SET = 'MSHT20qed_nnlo'
Q = 10.0
ALPHA = 1 / 128
PARTONS = ('u', 'd', 's', 'c', 'b', 'g', 'photon')
PDG = (2, 1, 3, 4, 5, 21, 22)
CHARGES = ('2/3', '-1/3', '-1/3', '2/3', '-1/3')


def fixed_scale_grid(folder):
    """Read the Q=10 GeV knot, with the PDF values stored as xf."""
    member = folder / f'{SET}_0000.dat'
    metadata = folder / f'{SET}.info'
    info = dict(line.split(':', 1) for line in metadata.read_text().splitlines()
                if ':' in line and not line.startswith('#'))
    assert int(info['DataVersion']) == 2 and float(info['MBottom']) < Q
    alphas = dict(zip(ast.literal_eval(info['AlphaS_Qs'].strip()), ast.literal_eval(info['AlphaS_Vals'].strip())))
    header, *blocks = member.read_text().strip().split('---')
    assert 'PdfType: central' in header and 'Format: lhagrid1' in header
    slices = []
    for block in blocks:
        if not block.strip():
            continue
        x_row, q_row, flavour_row, data = block.strip().split('\n', 3)
        q_grid = np.fromstring(q_row, sep=' ')
        indices = np.flatnonzero(q_grid == Q)
        if len(indices):
            x_grid = np.fromstring(x_row, sep=' ')
            flavours = [int(pid) for pid in flavour_row.split()]
            grid = np.loadtxt(StringIO(data)).reshape(len(x_grid), len(q_grid), len(flavours))
            at_q = grid[:, indices.item(), :]
            slices.append((x_grid, at_q, flavours))
    [(x_grid, at_q, flavours)] = slices
    assert x_grid[-1] == 1 and np.all(np.diff(x_grid) > 0)
    xf = np.array([at_q[:, flavours.index(pid)] +
                   (at_q[:, flavours.index(-pid)] if pid <= 5 else 0.)
                   for pid in PDG])
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
              for path in (member, metadata)}
    return x_grid, xf, alphas[Q], hashes


def benchmark(folder):
    x_grid, xf, alphas, hashes = fixed_scale_grid(folder)
    prefactor = (alphas / (2 * np.pi))**2 * ALPHA / (2 * np.pi)
    kernels = PhotonExactMixedPartonKernelEvaluator(CHARGES, LuxPhotonXEvaluator().photon_row())
    assert kernels.uses_exact_incoming_photon_functions
    matrix = LinearMatrixDistribution(parity_expression_matrix(kernels), kernels.registry)
    # Charge-odd inputs do not feed charge-even outputs.
    assert not np.any(matrix.coefficients[:7, 7:, :])
    cubic = CubicSpline(np.log(x_grid), xf, axis=1, extrapolate=False)
    pchip = PchipInterpolator(np.log(x_grid), xf, axis=1, extrapolate=False)

    @lru_cache(None)
    def panel(left, right, order):
        nodes, weights = roots_legendre(order)
        z = expit(left + (nodes + 1) * (right - left) / 2)
        weights = weights * (right - left) / 2 * z
        regular = np.array([matrix.regular(value)[:7, :7] for value in z])
        regular *= (weights * (1 - z))[:, None, None]
        return z, weights, regular

    def slopes(x, interpolation, width, order, cutoff):
        lo = logit(x)
        hi = logit(1 - cutoff)
        boundaries = np.r_[lo, np.arange(np.ceil(lo / width) * width, hi, width), hi]
        boundaries = np.unique(boundaries)
        at_x = interpolation(np.log(x))
        value = (matrix.delta[:7, :7] + np.log1p(-x) * matrix.plus[:7, :7]) @ at_x
        for left, right in zip(boundaries[:-1], boundaries[1:]):
            z, weights, regular = panel(left, right, order)
            pdf = interpolation(np.log(x / z)).T
            value += np.einsum('zij,zj->i', regular, pdf)
            value += matrix.plus[:7, :7] @ (weights @ (pdf - at_x))
        return prefactor * value

    x_values = np.unique(np.r_[np.geomspace(1e-4, 0.7, 32), .001, .01, .1, .3])
    samples = []
    for x in x_values:
        ordinary = slopes(x, cubic, 1.0, 12, 1e-12)
        refined = slopes(x, cubic, 0.5, 20, 1e-14)
        alternative = slopes(x, pchip, 0.5, 20, 1e-14)
        samples.append((x, refined, refined - ordinary, alternative - refined))
        print(f'x={x:.6g}, photon slope={refined[-1]:+.5e}', flush=True)
    # Use the evaluator's independent adaptive integration at a central x point.
    x_check = .01
    pdfs = [lambda y, row=row: cubic(np.log(y))[row] / y for row in range(7)]
    adaptive, _ = matrix.convolve(pdfs + [lambda y: 0.] * 5, x_check, epsabs=2e-5)
    gauss = next(row[1] for row in samples if row[0] == x_check)
    adaptive_difference = gauss - x_check * prefactor * adaptive[:7]
    assert np.max(np.abs(adaptive_difference)) < 1e-7, adaptive_difference
    assert all(np.all(np.isfinite(row[1])) for row in samples)
    return samples, dict(set=SET, data_version=2, member=0, Q_GeV=Q, alpha_s=alphas,
                         alpha=ALPHA, n_f=5, xf_interpolation='cubic spline in ln(x)',
                         comparison_interpolation='PCHIP in ln(x)', regular_cutoffs=[1e-12, 1e-14],
                         normalization='x*(alpha_s/(2*pi))^2*(alpha/(2*pi))*(P^(2,1) tensor f)',
                         input_sha256=hashes,
                         max_abs_quadrature_change=np.max(np.abs([row[2] for row in samples]), axis=0).tolist(),
                         max_abs_interpolation_change=np.max(np.abs([row[3] for row in samples]), axis=0).tolist(),
                         gauss_orders=[12, 20], logit_panel_widths=[1.0, 0.5],
                         adaptive_check_x=x_check, adaptive_difference=adaptive_difference.tolist(),
                         partons=PARTONS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('grid_folder', type=Path, help=f'directory containing {SET} member 0 and metadata')
    args = parser.parse_args()
    samples, metadata = benchmark(args.grid_folder)
    with (ROOT / 'results/fitted_benchmark.csv').open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['x', *PARTONS, *('refine_' + p for p in PARTONS),
                         *('pchip_' + p for p in PARTONS)])
        for x, values, refinement, interpolation in samples:
            writer.writerow([x, *values, *refinement, *interpolation])
    (ROOT / 'results/fitted_benchmark.json').write_text(json.dumps(metadata, indent=2) + '\n')


if __name__ == '__main__':
    main()
