"""Established exact photon-column moments, MVV hep-ph/0110331v2 App. A.

Coefficients are k/charge_delta in the authors' 4*pi convention, with
gamma=-Mellin[P]. These known six moments are independent of the later
finite-x parametrizations and are not a new calculation.
"""

import sympy as sp

R=sp.Rational
Z3=sp.zeta(3)

# Each row: LO, NLO/CF, NNLO/CFCA, NNLO/CF^2, NNLO/(CF nf),
# pure-singlet NNLO/(CF nf), gluon NLO/CF, gluon NNLO/CFCA,
# gluon NNLO/CF^2, gluon NNLO/(CF nf).
DATA={
 2:(-R(4,3),-R(148,27),-R(3022,243)-R(32,3)*Z3,
    -R(4310,243)+R(64,3)*Z3,R(268,243),-R(614,243),R(40,27),
    -R(569,243)+R(32,3)*Z3,R(4796,243)-R(64,3)*Z3,R(940,243)),
 4:(-R(11,15),-R(56317,9000),-R(101727401,9720000)-R(261,25)*Z3,
    -R(757117001,24300000)+R(522,25)*Z3,R(673127,607500),-R(3848699,12150000),
    R(2951,4500),R(97099523,24300000)+R(66,25)*Z3,
    R(5594651,1518750)-R(132,25)*Z3,R(252613,303750)),
 6:(-R(11,21),-R(296083,46305),-R(4774226099,466754400)-R(1240,147)*Z3,
    -R(2933980223981,81682020000)+R(2480,147)*Z3,R(1449736439,1166886000),
    -R(36356399,326728080),R(15418,46305),R(25354637939,8168202000)+R(176,147)*Z3,
    R(29816260849,20420505000)-R(352,147)*Z3,R(76134169,145860750)),
 8:(-R(37,90),-R(51090517,8164800),-R(16806083022067,1728324864000)-R(749,108)*Z3,
    -R(4374484944665803,113421319200000)+R(749,54)*Z3,R(1373611188913,1080203040000),
    -R(986499379,18895680000),R(32699,163296),R(29969084304431,12962436480000)+R(37,54)*Z3,
    R(8625845880277,11342131920000)-R(37,27)*Z3,R(315324047,843908625)),
 10:(-R(56,165),-R(379479917,62889750),-R(6245528269597,684642974400)-R(17712,3025)*Z3,
     -R(1091980048536213833,27182465592975000)+R(35424,3025)*Z3,R(29487804752071,23534602245000),
     -R(10520389912,366894309375),R(599864,4492125),
     R(32269440044009551,18121643728650000)+R(1344,3025)*Z3,
     R(873823240941547,1941604685212500)-R(2688,3025)*Z3,R(119478173264,420260754375)),
 12:(-R(79,273),-R(9256843807,1598647050),-R(816463582581304612861,95815031160008160000)-R(2563,507)*Z3,
     -R(2960118366121154186145047,71933134643376126120000)+R(5126,507)*Z3,R(11634907579340558837,9581503116000816000),
     -R(60434951117,3466052828784),R(1742495,18270252),
     R(117808573254816607171,83039693672007072000)+R(158,507)*Z3,
     R(781495667102322375851,2740309891176233376000)-R(316,507)*Z3,R(5137635507236447,22813102657144800))}


def photon_coefficients(n):
    if n not in DATA:raise ValueError('Exact photon moments available at N=2,4,6,8,10,12')
    keys=('q0','q1_CF','q2_CFCA','q2_CF2','q2_CF_nf','q2_PS_CF_nf',
          'g1_CF','g2_CFCA','g2_CF2','g2_CF_nf')
    return dict(zip(keys,DATA[n]))


def photon_column_moment(n,charges,nc=3):
    """Project convention; quarks below denote q_i+qbar_i."""
    d=photon_coefficients(n);q=list(map(sp.Rational,charges));nf=len(q)
    cf=sp.Rational(nc*nc-1,2*nc);trace=sum(x*x for x in q)
    ns=cf*nc*d['q2_CFCA']+cf**2*d['q2_CF2']+cf*nf*d['q2_CF_nf']
    # The tabulated PS term includes nf; a single observed flavour has
    # the loop-charge trace but no additional nf multiplicity.
    quarks=[sp.expand(-nc*(x*x*ns+trace*cf*d['q2_PS_CF_nf'])/8) for x in q]
    gluon=sp.expand(-nc*trace*(cf*nc*d['g2_CFCA']+cf**2*d['g2_CF2']
                              +cf*nf*d['g2_CF_nf'])/8)
    return {'quark_plus':quarks,'gluon':gluon}
