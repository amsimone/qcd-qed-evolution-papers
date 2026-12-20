#!/usr/bin/env python3
"""Reproduce the fixed-flavour spin-two benchmark using the released matrix."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def main():
    source = Path(__file__).parent / 'results/mixed_matrix_photon_exact_validation_v1.json'
    reference = json.loads(source.read_text())
    charges = np.array([float(Fraction(charge)) for charge in reference['charges']])
    assert tuple(reference['charges']) == ('2/3', '-1/3', '-1/3', '2/3', '-1/3')
    spin_two = next(entry for entry in reference['physical_even_moment_checks'] if entry['N'] == 2)
    mixed = np.array(spin_two['numeric_matrix'])
    nc = reference['Nc']
    nf = len(charges)
    cf = (nc**2 - 1) / (2 * nc)

    qcd = np.zeros_like(mixed)
    qed = np.zeros_like(mixed)
    flavour = np.arange(nf)
    qcd[flavour, flavour] = -4 * cf / 3
    qcd[nf, :nf] = 4 * cf / 3
    qcd[:nf, nf] = 1 / 3
    qcd[nf, nf] = -nf / 3
    qed[flavour, flavour] = -4 * charges**2 / 3
    qed[nf + 1, :nf] = 4 * charges**2 / 3
    qed[:nf, nf + 1] = 2 * nc * charges**2 / 3
    qed[nf + 1, nf + 1] = -sum(qed[:nf, nf + 1])
    assert np.max(abs(mixed.sum(axis=0))) < 3e-8

    initial = np.array([.32, .16, .04, .02, .01, .448, .002])
    alpha_s0 = .18
    ae = 1 / (128 * 2 * np.pi)
    beta0 = 11 - 2 * nf / 3
    times = np.linspace(0, 2 * np.log(100 / 10), 81)

    def rhs(time, state):
        base, full, linear = np.split(state, 3)
        a_s = alpha_s0 / (2 * np.pi * (1 + beta0 * alpha_s0 * time / (4 * np.pi)))
        baseline = a_s * qcd + ae * qed
        correction = a_s**2 * ae * mixed
        return np.concatenate((baseline @ base, (baseline + correction) @ full,
                               baseline @ linear + correction @ base))

    def solve(rtol, atol):
        state = np.concatenate((initial, initial, np.zeros_like(initial)))
        result = solve_ivp(rhs, (0, times[-1]), state, method='DOP853', t_eval=times,
                           rtol=rtol, atol=atol)
        if not result.success:
            raise RuntimeError(result.message)
        return result.y

    fine = solve(2e-12, 1e-14)
    coarse = solve(2e-10, 1e-12)
    base, full, linear = np.split(fine, 3, axis=0)
    shift = full - base
    drift = max(np.max(abs(base.sum(axis=0) - 1)), np.max(abs(full.sum(axis=0) - 1)))
    refinement = np.max(abs(fine - coarse))
    linear_residual = np.max(abs(shift - linear))
    assert drift < 2e-12 and refinement < 1e-10 and linear_residual < 1e-8

    print('parton,initial,baseline_final,absolute_shift_ppm')
    for name, start, end, delta in zip(('u+', 'd+', 's+', 'c+', 'b+', 'g', 'photon'),
                                       initial, base[:, -1], shift[:, -1]):
        print(f'{name},{start:.6f},{end:.9f},{1e6 * delta:+.6f}')
    print(f'Momentum drift {drift:.3g}, refinement {refinement:.3g}, '
          f'linear-response residual {linear_residual:.3g}')


if __name__ == '__main__':
    main()
