"""FFT convolution and paired evolution for x-weighted model PDFs."""
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.integrate import solve_ivp, simpson
from scipy.special import beta
import sympy as sp

from matrix_numeric_tools import LinearMatrixDistribution
from mixed_matrix_kernels import symbol


def parity_expression_matrix(kernels):
    nf = kernels.nf; size = 2*nf+2
    expressions = sp.zeros(size)
    expressions[:nf+2, :nf+2] = kernels.even_expressions
    for i in range(nf):
        for j in range(nf):
            expressions[nf+2+i, nf+2+j] = symbol(f'qqm_{i}_{j}')
    return expressions


class ToeplitzConvolution:
    def __init__(self, bands):
        self.points = bands.shape[-1]
        self.length = next_fast_len(2*self.points)
        self.frequency = rfft(bands, n=self.length, axis=-1)

    def __call__(self, values):
        frequency = rfft(values, n=self.length, axis=-1)
        result = irfft(np.einsum('ijw,...jw->...iw', self.frequency, frequency),
                        n=self.length, axis=-1)[..., :self.points]
        result[..., 0] = 0.0
        return result


MOMENTA = np.array([.32, .16, .04, .02, .01, .448, .002])
POWERS = np.array([3, 4, 6, 6, 7, 5, 4])


def toy_input(y):
    x = np.exp(-y); a = -.25
    norm = MOMENTA/beta(a+2, POWERS+1)
    even = norm[:, None]*x[None, :]**(a+1)*(1-x[None, :])**POWERS[:, None]
    odd = np.zeros((5, len(y)))
    # u_v and d_v have exact initial number moments 2 and 1, with
    # nonnegative individual q and qbar at every x.
    number = norm[:2]*beta(a+1, POWERS[:2]+1)
    odd[:2] = np.array([2, 1])[:, None]/number[:, None]*even[:2]
    return np.concatenate([even, odd])


def evolve(qcd_bands, qed_bands, mixed_bands, initial, rtol=1e-9, atol=1e-12):
    qcd, qed, mixed = map(ToeplitzConvolution, (qcd_bands, qed_bands, mixed_bands))
    shape = (3, *initial.shape); start = np.zeros(shape); start[0] = initial
    # Evolve a correction directly so a tiny mixed effect does not result
    # from subtracting two independently integrated large baseline PDFs.
    beta0 = 23/3; alpha_s0 = .18; ae = (1/128)/(2*np.pi)
    def derivative(t, flat):
        state = flat.reshape(shape)
        ass = alpha_s0/(1+beta0*alpha_s0*t/(4*np.pi))/(2*np.pi)
        result = ass*qcd(state)+ae*qed(state)
        sources = mixed(np.stack([state[0]+state[1], state[0]]))
        result[1] += ass*ass*ae*sources[0]
        result[2] += ass*ass*ae*sources[1]
        return result.ravel()
    solution = solve_ivp(derivative, (0, np.log(100.0)), start.ravel(),
                          method='DOP853', rtol=rtol, atol=atol, t_eval=[np.log(100.0)])
    if not solution.success:
        raise RuntimeError(solution.message)
    state = solution.y[:, -1].reshape(shape)
    return state, {'rhs_evaluations': solution.nfev, 'rtol': rtol, 'atol': atol}


def moments(state, y, n):
    return simpson(state*np.exp(-(n-1)*y), x=y, axis=-1)
