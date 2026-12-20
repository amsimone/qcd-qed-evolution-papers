"""Published two-loop benchmark, not a new splitting-function result.

Project convention: d f/d ln(mu^2) = P convolution f;
P = sum (alpha_s/(2*pi))**i * (alpha/(2*pi))**j * P^(i,j).
Colour/charge factor CF * Q_i**2 is stripped from mixed kernels below.

Mixed expressions: de Florian, Sborlini, Rodrigo, arXiv:1512.00612v3,
Eqs. (33)--(37). Independent QCD input: Moch, Vermaseren, Vogt,
hep-ph/0403192, Eqs. (4.6)--(4.7), coefficient of CF**2.
The latter uses alpha_s/(4*pi); conversion is explicit.
"""

from dataclasses import dataclass

import sympy as sp

x = sp.Symbol("x", positive=True)
R = sp.Rational


@dataclass(frozen=True)
class Distribution:
    regular: sp.Expr
    delta: sp.Expr = sp.S.Zero
    plus: sp.Expr = sp.S.Zero  # coefficient of [1/(1-x)]_+

    def moment(self, n, dps=50):
        """Numerical Mellin moment including endpoint distributions.

        Implemented expressions are integrable regular functions; log(x)
        multiplying p_qq has a zero at x=1, so no hidden delta is induced.
        """
        import mpmath as mp

        if not isinstance(n, int) or n < 1:
            raise ValueError("This benchmark accepts positive integer moments")
        with mp.workdps(dps):
            f = sp.lambdify(x, self.regular, "mpmath", cse=True)
            # tanh-sinh quadrature handles the logarithmic endpoints.
            integral = mp.quad(lambda t: t ** (n - 1) * f(t),
                               [0, mp.mpf("0.1"), mp.mpf("0.5"),
                                mp.mpf("0.9"), 1])
            delta = sp.lambdify((), self.delta, "mpmath")()
            plus = sp.lambdify((), self.plus, "mpmath")()
            return +(integral + delta - plus * mp.harmonic(n - 1))


def mixed_kernels():
    """Return CF*Q_i^2-stripped P_qq^V, P_qbarq^V, P_gq and P_gammaq."""
    lx, l1 = sp.log(x), sp.log(1 - x)
    p = (1 + x**2) / (1 - x)
    pm = (1 + x**2) / (1 + x)
    s2 = -2 * sp.polylog(2, -x) + lx**2 / 2 - 2 * lx * sp.log(1 + x) - sp.zeta(2)
    qq = Distribution(
        -2 * ((2 * l1 + R(3, 2)) * lx * p
              + (3 + 7 * x) * lx / 2 + (1 + x) * lx**2 / 2 + 5 * (1 - x)),
        R(3, 4) - sp.pi**2 + 12 * sp.zeta(3),
    )
    qbar = Distribution(2 * (4 * (1 - x) + 2 * (1 + x) * lx + 2 * pm * s2))
    gq = Distribution(
        -(3 * l1 + l1**2) * (1 + (1 - x)**2) / x
        + (2 + R(7, 2) * x) * lx - (1 - x / 2) * lx**2
        - 2 * x * l1 - R(7, 2) * x - R(5, 2)
    )
    return {"qq_valence": qq, "qbarq_valence": qbar, "gq": gq, "gammaq": gq}


def mixed_non_singlet(sign):
    if sign not in (-1, 1):
        raise ValueError("sign must be -1 or +1")
    k = mixed_kernels()
    return Distribution(k["qq_valence"].regular + sign * k["qbarq_valence"].regular,
                        k["qq_valence"].delta)


def qcd_cf2_4pi(sign):
    """Independent MVV HPL formula; coefficient of CF**2, alpha_s/(4*pi)."""
    if sign not in (-1, 1):
        raise ValueError("sign must be -1 or +1")
    h0 = sp.log(x)
    h00 = h0**2 / 2
    h2 = sp.polylog(2, x)
    h10 = -h0 * sp.log(1 - x) - h2
    hm10 = h0 * sp.log(1 + x) + sp.polylog(2, -x)
    p = 2 / (1 - x) - 1 - x
    pm = 2 / (1 + x) - 1 + x
    bracket = sp.zeta(2) + 2 * hm10 - h00
    plus = 4 * (2 * p * (h10 - R(3, 4) * h0 + h2)
                - 2 * pm * bracket - (1 - x) * (1 - R(3, 2) * h0)
                - h0 - (1 + x) * h00)
    minus_difference = 16 * (pm * bracket - 2 * (1 - x) - (1 + x) * h0)
    delta = 4 * (R(3, 8) - 3 * sp.zeta(2) + 6 * sp.zeta(3))
    return Distribution(plus + (minus_difference if sign == -1 else 0), delta)


def abelianized_nlo(sign):
    """CF**2 -> 2*CF*Q_i**2, followed by 4pi -> 2pi conversion (divide by 4)."""
    qcd = qcd_cf2_4pi(sign)
    return Distribution(qcd.regular / 2, qcd.delta / 2, qcd.plus / 2)


def s2_integral(value, dps=50):
    """Independent defining integral, Eq. (37), for checking the polylog form."""
    import mpmath as mp
    with mp.workdps(dps):
        t = mp.mpf(value)
        return mp.quad(lambda z: mp.log((1 - z) / z) / z,
                       [t / (1 + t), 1 / (1 + t)])


def s2_polylog(value, dps=50):
    import mpmath as mp
    with mp.workdps(dps):
        t = mp.mpf(value)
        return (-2 * mp.polylog(2, -t) + mp.log(t)**2 / 2
                - 2 * mp.log(t) * mp.log1p(t) - mp.zeta(2))
