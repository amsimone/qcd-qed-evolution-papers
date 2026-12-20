"""Candidate charge separation using a universal two-loop bubble insertion.

All functions here use alpha/(4*pi) normalization unless explicitly stated.
The unknown one-loop outer integral is eliminated symbolically; no fitting
to three-loop endpoints or moments is used to determine the coefficients.
"""

import sympy as sp

from low_order import Distribution, x

R = sp.Rational
SHIFT = -R(35, 3) + 16*sp.zeta(3)


def pole_reduction_audit():
    """Eliminate the unknown first derivatives of a one-loop outer integral.

    In Landau gauge use L(eta,eps)=F(eta,eps)/(eta+eps), including the
    external-field subtraction and the physical operator projection.
    Local bubble subtraction is included explicitly. Subdivergences in
    the Abelian two-loop polarization cancel by the vector Ward identity.
    """
    eps = sp.Symbol("epsilon")
    f0, fe, fa = sp.symbols("F0 F_epsilon F_eta")
    p10, p11, p20, p21 = sp.symbols("p10 p11 p20 p21")

    def outer(k):
        return f0/((k+1)*eps) + (fe+k*fa)/(k+1)

    two = sp.expand((p10/eps+p11)*outer(1) - p10/eps*outer(0))
    three = sp.expand((p20/eps+p21)*outer(2) - p20/eps*outer(0))
    g2 = sp.expand(2*two.coeff(eps, -1))
    g3 = sp.expand(3*three.coeff(eps, -1))
    generic = sp.simplify(g3 - 2*p20/p10*g2 - (p21-2*p20*p11/p10)*f0)
    assert generic == 0
    # Propagator INSERTION sign: minus the conventional polarization Pi.
    values = {p10: -R(4, 3), p11: -R(20, 9),
              p20: -2, p21: -R(55, 3)+16*sp.zeta(3)}
    # Exact one-loop Feynman-parameter bubble, with MSbar loop factors.
    eps_times_bubble = (-8*sp.exp(sp.EulerGamma*eps)*sp.gamma(1+eps)
                        *sp.gamma(2-eps)**2/sp.gamma(4-2*eps))
    assert sp.simplify(eps_times_bubble.subs(eps,0)-values[p10]) == 0
    assert sp.simplify(sp.diff(eps_times_bubble,eps).subs(eps,0)-values[p11]) == 0
    multiplier = sp.simplify((2*p20/p10).subs(values))
    shift = sp.simplify((p21-2*p20*p11/p10).subs(values))
    assert multiplier == 3 and sp.expand(shift-SHIFT) == 0
    # AMR2020 Eq. (53), a different local operator and a published mixed
    # three-loop coefficient. This is not a finite-N splitting moment.
    yukawa_prediction = sp.expand(3*(-R(10,3))+SHIFT*3)
    yukawa_reference = -45+48*sp.zeta(3)
    assert sp.expand(yukawa_prediction-yukawa_reference) == 0
    return {"generic_residual": str(generic),
            "two_loop_single_pole_times_degree": str(g2),
            "three_loop_single_pole_times_degree": str(g3),
            "bubble_insertion_coefficients": {str(k): str(v) for k, v in values.items()},
            "coefficient_of_lower_order_nf_kernel": str(multiplier),
            "coefficient_of_LO_kernel": str(shift),
            "one_loop_bubble_residue_and_finite_part_checked": True,
            "Yukawa_cross_check": {"source": "arXiv:1912.13386v4 Eq. (53)",
                                   "prediction_CF_TF_sum_Qj2": str(yukawa_prediction),
                                   "published_mixed_residual": str(sp.expand(yukawa_prediction-yukawa_reference)),
                                   "scope": "Different local operator; not a DGLAP finite-N test"},
            "relation": "B = 3 * [CF TF nf] P_QCD^(1) + (-35/3+16*zeta(3)) * [CF] P_QCD^(0)",
            "scope": "Analytic one-loop outer-kernel assumption; operator on external line; no independent mixed moment integration"}


def internal_charge_kernel_4pi():
    """Strip CF*TF*sum_j Qj^2 from the internal-photon contribution."""
    z2, z3 = sp.zeta(2), sp.zeta(3)
    regular = (R(62, 3)-32*z3 + (R(158, 3)-32*z3)*x
               -8*(1+x**2)/(1-x)*sp.log(x))
    return Distribution(regular, -37-16*z2+48*z3, -R(220, 3)+64*z3)


def internal_charge_moment_4pi(n):
    """Direct analytic Mellin integral of the elementary x-space kernel."""
    if not isinstance(n, int) or n < 1:
        raise ValueError("Positive integer N required")
    n = sp.Integer(n)
    z3 = sp.zeta(3)
    return sp.expand((R(220, 3)-64*z3)*sp.harmonic(n-1)
                     +(R(62, 3)-32*z3)/n+(R(158, 3)-32*z3)/(n+1)
                     -16*sp.harmonic(n-1, 2)-8/n**2-8/(n+1)**2-37+48*z3)
