"""First extension toward the full matrix: charge-odd sea reconstruction.

The DABC part of the archived odd source is nf times the sea difference,
not part of the diagonal-valence minus coefficient. The mixed map is
derived before integration from orientation-paired three-connector words.
This remains a structurally reconstructed sector, not a fresh mixed loop
integration of a closed-operator OME.
"""

from functools import lru_cache
import sympy as sp

from bmss2021 import R,sum_table
from mvv_input import CA,CF,DABC,DELTA_X,DM,DP,H,N,NF,X,expressions,integer_moment


@lru_cache(None)
def qcd_sea_coefficient(space):
    name={'x':'Pqq2m','N':'gqq2m'}[space]
    return sp.Poly(expressions()[name],CF,CA,NF,DABC).coeff_monomial(NF*DABC)


def mixed_sea_coefficient(space):
    # dabc^2/Nc -> 48 CF TF Qi Qj, then total-degree-three /8.
    return sp.expand(6*qcd_sea_coefficient(space))


def sea_integer_gamma(n):
    if not isinstance(n,int) or n<1 or n%2!=1:
        raise ValueError('Odd positive integer N is required')
    # The source is theta(N-3) times a representation containing 1/(N-1).
    # Substitution into the latter first gives 0*infinity at N=1. The
    # separate conserved vector-current boundary is zero; numerical Mellin
    # integration of the x-space function tests it independently.
    return sp.S.Zero if n==1 else integer_moment(mixed_sea_coefficient('N'),n)


def independent_sea_gamma_raw(n):
    """BMSS2021 Eq. (103), coefficient of nf dabc^2/Nc, raw convention."""
    if not isinstance(n,int) or n<3 or n%2!=1:
        raise ValueError('This direct Eq. (103) transcription uses odd N>=3')
    def s(*indices):
        value=sum_table(indices,n)[n]
        return R(value.numerator,value.denominator)
    n=sp.Integer(n)
    p60=n**8+4*n**7+13*n**6+25*n**5+57*n**4+77*n**3+55*n**2+20*n+4
    p61=3*n**8+12*n**7+16*n**6+6*n**5+30*n**4+64*n**3+73*n**2+40*n+12
    p62=n**6+3*n**5-8*n**4-21*n**3-23*n**2-12*n-4
    pref=(n-1)*(n+2)
    return sp.expand(4*(2*p60/(pref*n**5*(n+1)**5)
        -p61*s(1)/(pref*n**4*(n+1)**4)
        +(-2*p62/(pref*n**3*(n+1)**3)
          -4*(2+n+n**2)**2*s(1)/(pref*n**2*(n+1)**2))*s(-2)
        -(2+n+n**2)*(s(3)-2*s(-3)+4*s(-2,1))/(n**2*(n+1)**2)))


def valence_matrix_moment(n,charges,nc=3):
    """Candidate full charge-odd quark/antiquark valence block, spin odd.

    The gluon and photon cannot mix with charge-odd valence distributions.
    Their charge-even matrix remains a separate calculation.
    """
    if not isinstance(n,int) or n<1 or n%2!=1:
        raise ValueError('Odd positive integer N is required')
    from numeric_kernels import exact_sector_moments
    q=list(map(sp.Rational,charges));nf=len(q)
    cf=sp.Rational(nc**2-1,2*nc);tf=sp.Rational(1,2)
    sectors=exact_sector_moments('m',n)
    sea=-sea_integer_gamma(n)
    matrix=sp.zeros(nf,nf)
    for i in range(nf):
        diagonal=(cf**2*q[i]**2*sectors['CF2_Qi2']
                  +cf*nc*q[i]**2*sectors['CF_CA_Qi2']
                  +cf*tf*nf*q[i]**2*sectors['CF_TF_nf_Qi2']
                  +cf*tf*sum(x*x for x in q)*sectors['CF_TF_sum_Qj2'])
        for j in range(nf):matrix[i,j]=cf*tf*q[i]*q[j]*sea
        matrix[i,i]+=diagonal
    return matrix
