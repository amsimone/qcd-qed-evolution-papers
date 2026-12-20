"""Vector quadrature of a linear matrix of endpoint distributions."""

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit
import sympy as sp


class LinearMatrixDistribution:
    def __init__(self, expressions, registry):
        self.atoms = sorted(expressions.free_symbols, key=str)
        self.distributions = [registry[a] for a in self.atoms]
        self.coefficients = np.zeros((*expressions.shape, len(self.atoms)))
        index = {a: k for k, a in enumerate(self.atoms)}
        for i in range(expressions.rows):
            for j in range(expressions.cols):
                for atom, c in sp.expand(expressions[i, j]).as_coefficients_dict().items():
                    if c:
                        self.coefficients[i, j, index[atom]] = float(c)
        self.delta = np.einsum('ijk,k->ij', self.coefficients,
                               [d.delta for d in self.distributions])
        self.plus = np.einsum('ijk,k->ij', self.coefficients,
                              [d.plus for d in self.distributions])

    def regular(self, x):
        values = np.array([d.regular(float(x)) for d in self.distributions])
        return np.einsum('ijk,k->ij', self.coefficients, values)

    def moment(self, n, cutoff=1e-14, epsabs=2e-7):
        lo = np.log(cutoff)-np.log1p(-cutoff)
        def integrand(y):
            x = expit(y)
            return x**n*(1-x)*self.regular(x)
        value, error = quad_vec(integrand, lo, -lo, epsabs=epsabs,
                                epsrel=2e-10, norm='max', limit=400,
                                points=[-10, -5, 0, 5, 10])
        return value+self.delta-self.plus*sum(1/k for k in range(1, n)), float(error)

    def convolve(self, pdfs, x, cutoff=1e-14, epsabs=2e-7):
        fx = np.array([f(x) for f in pdfs])
        lo = np.log(x)-np.log1p(-x)
        hi = -np.log(cutoff)+np.log1p(-cutoff)
        def integrand(y):
            z = expit(y)
            return self.regular(z)@np.array([f(x/z) for f in pdfs])*(1-z)
        regular, error = quad_vec(integrand, lo, hi, epsabs=epsabs,
                                  epsrel=2e-9, norm='max', limit=300,
                                  points=[y for y in (-5, 0, 5, 10) if lo < y < hi])
        def plus_integrand(z):
            return self.plus@(np.array([f(x/z) for f in pdfs])/z-fx)/(1-z)
        plus, perr = quad_vec(plus_integrand, x, 1, epsabs=epsabs,
                              epsrel=2e-10, norm='max', limit=200)
        return regular+self.delta@fx+plus+self.plus@fx*np.log1p(-x), float(error+perr)
