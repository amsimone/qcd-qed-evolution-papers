"""Known photon-diagonal mixed kernel from the QED beta function.

At first power of alpha there is no real final-state photon contribution
to photon -> photon: the kernel is virtual and proportional to delta(1-x).
The Ward identity gives P_gamma_gamma=-beta(a_e)/a_e at this QED order.
The three-loop QCD correction to beta_e is established input, not a new
calculation. BTT2020 arXiv:1907.02971v2, Eq. (A.12).
"""

import sympy as sp


def photon_delta_coefficients(charges,nc=3):
    q=list(map(sp.Rational,charges))
    cf=sp.Rational(nc**2-1,2*nc);ca=sp.Integer(nc);tf=sp.Rational(1,2)
    nf=len(q);trace=nc*sum(x*x for x in q)
    beta00=sp.Rational(4,3)*trace
    beta01=4*cf*trace
    beta02=cf*trace*(sp.Rational(133,9)*ca-2*cf-sp.Rational(44,9)*tf*nf)
    return {'P01':-beta00/2,'P11':-beta01/4,'P21':-beta02/8,
            'beta_e_as2_ae2_4pi':beta02}
