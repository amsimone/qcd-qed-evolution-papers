"""Established NNLO photon-initiated kernels, MVV hep-ph/0511112.

Own Python transcription of the mathematical parametrizations (6),(7)
and exact pure-singlet expression (8), also tabulated in author xpgamp.f.
Nc=3 is built into those published parametrizations. Functions below
restore charge prefactors and convert from 4*pi to project 2*pi couplings.
KNS and KG are approximations; KPS is exact. No newness is claimed.
"""

import mpmath as mp


def photon_shapes_4pi(x,nf):
    x=mp.mpf(x);l=mp.log(x);r=mp.log1p(-x)
    if not 0<x<1:raise ValueError('Require 0<x<1')
    ns0=(mp.mpf(128)/27*r**4+mp.mpf(112)/9*r**3+mp.mpf('175.3')*r*r
         +mp.mpf('142.3')*r+1353-1262*x+mp.mpf('449.2')*x*x-1445*x**3
         -l*r*(mp.mpf('162.7')*l+mp.mpf('195.4')*r)+1169*x*l
         +mp.mpf('50.08')*(1-x)*r**3+mp.mpf('744.6')*l+mp.mpf('201.6')*l*l
         +mp.mpf(80)/3*l**3+mp.mpf(64)/27*l**4)
    ns1=(-mp.mpf(32)/27*r**3-mp.mpf('11.858')*r*r-mp.mpf('18.77')*r
         -mp.mpf('40.035')+mp.mpf('114.4')*x-mp.mpf('24.86')*x*x-mp.mpf('53.39')*x**3
         +l*r*(mp.mpf('8.523')*l+mp.mpf('269.4')*r)-mp.mpf('26.63')*x*l
         +270*(1-x)*r*r-mp.mpf('21.55')*l-mp.mpf('10.992')*l*l-mp.mpf(32)/27*l**3)
    g0=(mp.mpf(32)/27*r**3-mp.mpf('79.13')*r*r+mp.mpf('87.22')*r+1738-1580*x
        -160*x*x-mp.mpf('566.7')*x**3-l*r*(mp.mpf('549.5')+1230*l+mp.mpf('433.2')*r)
        +2176*l+mp.mpf('1123.7')*l*l+(2400+448*l)/27*l**3
        -(mp.mpf('73.1409')-mp.mpf(128)/3*l)/x)
    g1=(-mp.mpf(32)/9*r*r+mp.mpf('16.38')*r+mp.mpf('68.10')-mp.mpf('36.42')*x
        +mp.mpf('56.95')*x*x-mp.mpf('44.10')*x**3
        -l*r*(mp.mpf('16.18')+mp.mpf('38.33')*l+mp.mpf('9.133')*r)
        -mp.mpf('10.76')*l+mp.mpf('26.41')*l*l-mp.mpf(64)/27*l**3-mp.mpf('40.5597')/x)
    ps=(mp.mpf(2464)/(81*x)-432-72*x+mp.mpf(38360)/81*x*x
        -l*(344+368*x+mp.mpf(3584)/27*x*x)
        -l*l*(144+104*x+mp.mpf(224)/9*x*x)
        -l**3*(16-16*x-mp.mpf(128)/9*x*x)-l**4*mp.mpf(8)/3*(1-2*x))*mp.mpf(4)/3*nf
    return {'NS':ns0+nf*ns1,'g':(1-x)*(g0+nf*g1),'PS':ps}


def photon_column_regular(x,charges):
    q=[mp.mpf(str(z)) if '/' not in str(z) else mp.mpf(str(z).split('/')[0])/mp.mpf(str(z).split('/')[1]) for z in charges]
    nf=len(q);trace=sum(z*z for z in q);shape=photon_shapes_4pi(x,nf)
    # P_qi,gamma is for a single quark; the antiquark entry is identical.
    quarks=[(3*z*z*shape['NS']/2+3*trace*shape['PS']/(2*nf))/8 for z in q]
    return {'quarks':quarks,'antiquarks':list(quarks),'gluon':3*trace*shape['g']/8}
