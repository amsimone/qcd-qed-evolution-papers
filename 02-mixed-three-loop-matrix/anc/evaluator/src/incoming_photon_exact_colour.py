"""Exact highest-CF incoming-photon components from known QCD kernels.

These stripped P21 coefficients multiply Nc*Qi^2*CF^2 for q_i+qbar_i
and Nc*sum(Qi^2)*CF^2 for g. They do not supply either remaining CA
component and cannot remove an unseparated published parametrization.
"""

import sympy as sp
from functools import lru_cache
from gauge_block_complement import gg_source_polynomial
from mvv_input import CF, NF, X, H, DP, DM, DELTA_X
from hpl_numeric import HPLSystem, expand_word
from numeric_kernels import NumericDistribution


@lru_cache(None)
def expressions():
    quark = gg_source_polynomial('Pqg2').coeff_monomial(CF**2*NF)
    gluon = gg_source_polynomial('Pgg2').coeff_monomial(CF**2*NF)
    assert sp.expand(gluon).coeff(DELTA_X(1-X)) == 1
    result = {'quark_CF2': quark/4, 'gluon_CF2': (gluon-DELTA_X(1-X))/4}
    assert not any(e.has(DELTA_X, DM) for e in result.values())
    return result


class IncomingPhotonHighestCFEvaluator:
    def __init__(self, rtol=3e-13, atol=2e-14):
        data = expressions()
        self.hpls = sorted(set().union(*(e.atoms(H) for e in data.values())), key=str)
        self.hpl = HPLSystem([tuple(h.args[0]) for h in self.hpls], rtol=rtol, atol=atol)
        variables = sp.symbols(f'h0:{len(self.hpls)}'); self.functions = {}
        for name, e in data.items():
            e = e.subs(DP, 1/(1+X))
            e = e.xreplace({z: sp.Float(z.evalf(18), 18) for z in e.atoms(sp.zeta)})
            self.functions[name] = sp.lambdify((X, *variables), e.xreplace(dict(zip(self.hpls, variables))), 'numpy', cse=True)
        self.last_x = None

    def values(self, x):
        if x != self.last_x:
            hs = self.hpl.values(x)
            args = [hs[expand_word(tuple(h.args[0]))] for h in self.hpls]
            self.last_values = {name: float(f(x, *args)) for name, f in self.functions.items()}
            self.last_x = x
        return self.last_values

    def distribution(self, name):
        if name not in self.functions:
            raise ValueError('Unknown highest-CF incoming-photon component')
        return NumericDistribution(lambda x: self.values(x)[name], 0., 0.)
