"""Causal cubic product integration, with an explicit zero x>1 extension.

Each interpolation stencil uses four successive larger-x knots. The
extension is zero beyond x=1; no momentum constraint changes the weights.
All existing linear-grid evidence is retained unchanged.
"""

import numpy as np
import sympy as sp


def quadrature(intervals, ymax, order=16, first_order=32):
    h = ymax/intervals
    for j in range(intervals):
        nodes, weights = np.polynomial.legendre.leggauss(first_order if j == 0 else order)
        t = (nodes+1)/2; w = weights/2
        if j == 0:
            theta = t**4; v = h*theta; w = w*4*t**3*h
        else:
            theta = t; v = h*(j+t); w = w*h
        # Expanded polynomials keep the tiny w0-1 difference accurate.
        diff0 = -11*theta/6+theta**2-theta**3/6
        basis = np.array([1+diff0, 3*theta-5*theta**2/2+theta**3/2,
                          -3*theta/2+2*theta**2-theta**3/2,
                          theta/3-theta**2/2+theta**3/6])
        yield j, v, w, basis, diff0


def plus_bands(intervals, ymax, order=16, first_order=32):
    out = np.zeros(intervals+1)
    for j, v, weights, basis, diff0 in quadrature(intervals, ymax, order, first_order):
        k = 1/np.expm1(v)
        for shift in range(4):
            if j+shift > intervals:
                continue
            factor = diff0 if j == 0 and shift == 0 else basis[shift]
            out[j+shift] += np.dot(weights, k*factor)
    out[0] += np.log(-np.expm1(-ymax/intervals))
    return out


def regular_bands(functions, intervals, ymax, order=16, first_order=32, progress=None):
    out = np.zeros((len(functions), intervals+1))
    for j, v, weights, basis, _ in quadrature(intervals, ymax, order, first_order):
        # Every matrix atom is sampled at the same x, reusing shared HPLs.
        values = np.array([[f(float(np.exp(-vv))) for f in functions] for vv in v]).T
        if not np.isfinite(values).all():
            raise FloatingPointError('Nonfinite threshold or small-x kernel value')
        values *= weights*np.exp(-v)
        for shift in range(4):
            if j+shift <= intervals:
                out[:, j+shift] += values@basis[shift]
        if progress and (j+1) % 128 == 0:
            progress(j+1, intervals)
    return out


def product_bands(distribution, intervals, ymax, order=16, first_order=32, progress=None):
    atoms = regular_bands([d.regular for d in distribution.distributions], intervals,
                          ymax, order, first_order, progress)
    result = np.einsum('ijk,kd->ijd', distribution.coefficients, atoms)
    result += distribution.plus[:, :, None]*plus_bands(intervals, ymax, order, first_order)
    result[:, :, 0] += distribution.delta
    return result


def lo_bands(charges, intervals, ymax, order=16, first_order=32):
    q = np.array([float(sp.Rational(c)) for c in charges]); nf = len(q); size = 2*nf+2
    cf, ca, tf, nc = 4/3, 3., .5, 3.
    functions = [lambda z: -(1+z), lambda z: z*z+(1-z)**2,
                 lambda z: (1+(1-z)**2)/z,
                 lambda z: (1-z)/z+z*(1-z)-1]
    reg = regular_bands(functions, intervals, ymax, order, first_order)
    soft = plus_bands(intervals, ymax, order, first_order)
    qq = reg[0]+2*soft; qq[0] += 1.5
    gg = 2*ca*(reg[3]+soft); gg[0] += (11*ca/3-4*tf*nf/3)/2
    qcd = np.zeros((size, size, intervals+1)); qed = np.zeros_like(qcd)
    for i in range(nf):
        for k in (i, nf+2+i):
            qcd[k, k] = cf*qq; qed[k, k] = q[i]**2*qq
        qcd[i, nf] = 2*tf*reg[1]; qcd[nf, i] = cf*reg[2]
        qed[i, nf+1] = 2*nc*q[i]**2*reg[1]; qed[nf+1, i] = q[i]**2*reg[2]
    qcd[nf, nf] = gg; qed[nf+1, nf+1, 0] = -2*nc*np.sum(q*q)/3
    return qcd, qed
