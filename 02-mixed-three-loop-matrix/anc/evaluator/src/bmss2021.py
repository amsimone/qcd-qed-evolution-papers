"""Independent three-loop QCD reference, transcribed from arXiv:2107.06267.

Eq. (40): CF^3 and CF^2 CA of gamma_NS^(2),+; polynomial definitions
Eqs. (46),(47),(52),(58)--(60),(62),(65),(67)--(69),(72),(76),(79).
This is a separate published calculation, not a transformation of MVV.
The raw paper convention is twice the MVV convention, independently anchored
by Eq. (107) delta coefficients; the comparison script checks that anchor.
No mixed QCD-QED calculation is contained in this module.
"""

from fractions import Fraction
from functools import lru_cache

import sympy as sp

R = sp.Rational


@lru_cache(None)
def sum_table(indices, max_n):
    """Independent bottom-up harmonic-sum evaluator using Fraction arithmetic."""
    if not indices:
        return tuple(Fraction(1) for _ in range(max_n+1))
    a, rest = indices[0], indices[1:]
    inner = sum_table(rest, max_n)
    output = [Fraction(0)]
    for k in range(1, max_n+1):
        sign = -1 if a < 0 and k % 2 else 1
        output.append(output[-1] + Fraction(sign, k**abs(a))*inner[k])
    return tuple(output)


def gamma_plus_raw(n, sector):
    if not isinstance(n, int) or n < 2 or n % 2:
        raise ValueError("Eq. (40) requires even N >= 2")
    return _gamma_plus_expression(n, sector)


def _gamma_plus_expression(n, sector):
    """Algebraic Eq. (40) bracket, for internal expression reuse only.

    Evaluation at odd N is not a physical plus-channel moment. The
    separately transcribed Eq. (41) corrections in bmss_channels.py use
    the common terms of the bracket to form the physical minus channel.
    """
    def s(*indices):
        v = sum_table(indices, n)[n]
        return R(v.numerator, v.denominator)
    n = sp.Integer(n)
    d = n*(1+n)
    z = sp.zeta(3)
    p3 = 5*n**4+10*n**3+n**2-4*n-4
    p4 = 13*n**4+26*n**3+13*n**2-16*n-20
    p9 = 134*n**4+268*n**3+89*n**2-81*n-72
    p15 = 268*n**4+536*n**3+301*n**2-3*n+90
    p16 = 268*n**4+536*n**3+487*n**2+183*n+126
    p17 = 385*n**4+770*n**3+427*n**2+6*n-126
    p19 = 453*n**4+906*n**3+1325*n**2+344*n-264
    p22 = 81*n**5+243*n**4-337*n**3-893*n**2-526*n-60
    p24 = 3*n**6+9*n**5+9*n**4+9*n**3+2*n**2+4*n+2
    p25 = 3*n**6+9*n**5+9*n**4+51*n**3+76*n**2+60*n+16
    p26 = 22*n**6+66*n**5+95*n**4+88*n**3+197*n**2+160*n+52
    p29 = 135*n**6-31*n**5-601*n**4-569*n**3+487*n**2+621*n+216
    p33 = (-1359*n**8-5436*n**7-8274*n**6-13452*n**5-15103*n**4
           -12528*n**3-4120*n**2+2560*n+1584)
    p36 = (-29*n**10-145*n**9-226*n**8-46*n**7-n**6-469*n**5
           -976*n**4-940*n**3-576*n**2-208*n-32)
    if sector == "CF3":
        value = (
            -48*p3*z/d**2 + 8*p4*s(3)/d**2 + p36/d**5
            + (8*p26/d**4 - 128*(1+2*n)*s(2)/d**2 + 128*s(2)**2
               -384*s(3)+128*s(4)+512*s(3,1)-3328*s(-2,2)
               -384*(-4+n+n**2)*s(-2,1)/d-3584*s(-3,1)+6144*s(-2,1,1))*s(1)
            + (-64*(1+3*n+3*n**2)/d**3-1536*s(-2,1))*s(1)**2
            + (4*p25/d**3+512*s(3)+4352*s(-2,1))*s(2)
            -32*(2+3*n+3*n**2)*s(2)**2/d-32*(2+15*n+15*n**2)*s(4)/d
            + (32*p24/d**3+(-128*(5+7*n+3*n**2)/d**2+512*s(2))*s(1)
               -64*(4+3*n+3*n**2)*s(2)/d+128*s(3)-4608*s(2,1)
               +256*s(-2,1)-384*z)*s(-2)
            + (128/d-256*s(1))*s(-2)**2
            + (32*(8+5*n+9*n**2)/d**2-64*(20+3*n+3*n**2)*s(1)/d
               +1280*s(1)**2-2176*s(2)-640*s(-2))*s(-3)
            + (-32*(26+3*n+3*n**2)/d+1664*s(1))*s(-4)
            -1792*s(-5)-384*s(2,3)-2304*s(2,-3)
            +128*(-2+3*n+3*n**2)*s(3,1)/d+384*s(4,1)
            -64*(4-n+3*n**2)*s(-2,1)/d**2
            -64*(-26+3*n+3*n**2)*s(-2,2)/d+2944*s(-2,3)
            +1792*s(-3,1)/d-1664*s(-4,1)+4608*s(2,1,-2)-768*s(3,1,1)
            +768*(-4+n+n**2)*s(-2,1,1)/d+1024*s(-2,1,-2)
            +4608*(s(-2,2,1)+s(-3,1,1))-9216*s(-2,1,1,1)
        )
    elif sector == "CF2CA":
        value = (
            72*p3*z/d**2+32*p15*s(-2,1)/(9*d**2)-16*p17*s(3)/(9*d**2)+p33/(18*d**4)
            + (-16*p29/(9*d**4)-R(4288,9)*s(2)+64*(-12+31*n+31*n**2)*s(3)/(3*d)
               +320*s(4)-1024*s(3,1)+64*(-84+31*n+31*n**2)*s(-2,1)/(3*d)
               +3712*s(-2,2)+3840*s(-3,1)-7168*s(-2,1,1))*s(1)
            +(256*s(3)+1792*s(-2,1))*s(1)**2
            +(4*p19/(9*d**2)-832*s(3)-5248*s(-2,1))*s(2)+R(352,3)*s(2)**2
            +16*(-30+151*n+151*n**2)*s(4)/(3*d)
            +(-16*p22/(9*n**2*(1+n)**3)+(-64*p9/(9*d**2)-256*s(2))*s(1)
              +32*(12+31*n+31*n**2)*s(2)/(3*d)+64*s(3)+5376*s(2,1)
              -384*s(-2,1)+576*z)*s(-2)
            +(-32*(8+3*n+3*n**2)/d+512*s(1))*s(-2)**2
            +(32*(108+31*n+31*n**2)*s(1)/(3*d)-16*p16/(9*d**2)
              -1152*s(1)**2+2624*s(2)+960*s(-2))*s(-3)
            +(16*(138+35*n+35*n**2)/(3*d)-1472*s(1))*s(-4)
            +2304*s(-5)+768*s(2,3)+2688*s(2,-3)
            -64*(-24+29*n+29*n**2)*s(3,1)/(3*d)-768*s(4,1)
            +32*(-174+31*n+31*n**2)*s(-2,2)/(3*d)-3648*s(-2,3)
            -1920*s(-3,1)/d+1728*s(-4,1)-5376*s(2,1,-2)+1536*s(3,1,1)
            -128*(-84+31*n+31*n**2)*s(-2,1,1)/(3*d)-1536*s(-2,1,-2)
            -5376*s(-2,2,1)-5376*s(-3,1,1)+10752*s(-2,1,1,1)
        )
    else:
        raise ValueError("Supported sectors: CF3, CF2CA")
    return sp.expand(value)


def delta_raw(sector):
    """Eq. (107), including its overall minus sign."""
    z2,z3,z5 = sp.zeta(2),sp.zeta(3),sp.zeta(5)
    if sector == "CF3":
        return -(-29+(-36+64*z3)*z2-R(576,5)*z2**2-136*z3+480*z5)
    if sector == "CF2CA":
        return -(-R(151,2)+(R(820,3)-32*z3)*z2+R(1976,15)*z2**2-R(1688,3)*z3-240*z5)
    raise ValueError(sector)
