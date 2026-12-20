"""Charge-even pure-singlet separation using a known two-loop subdiagram.

The CF TF part of the closed quark-operator/gluon OME has a unique
internal-photon assignment. Both transverse scalar tensors are required.
Finite coefficients are transcribed from arXiv:2202.03216, Eqs. 156,
157, 159, 161, 162, 164. This is shared published input, not a fresh
three-loop integration. The N=2 seed is separately checked natively.
"""

from functools import lru_cache
import sympy as sp

E=sp.Symbol('ep')
N=sp.Symbol('N',integer=True,positive=True)
GQG=sp.Symbol('gamma_qg_11_CF_TF')


def seed_finite(n):
    n=sp.sympify(n);h=(n*n+n+2)/(n*(n+1)*(n+2))
    h1,h2,h3=(sp.harmonic(n,k) for k in (1,2,3))
    h21=(sum(sp.harmonic(k)/sp.Integer(k)**2 for k in range(1,int(n)+1))
         if n.is_Integer else sp.Function('S21')(n))
    p194=-n**5-3*n**4-9*n**3-7*n**2+8*n+4
    p391=-n**7-12*n**5-50*n**4-35*n**3+30*n**2+28*n+8
    p250=8*n**5+31*n**4+58*n**3+43*n**2-12*n-4
    p252=9*n**5+27*n**4+59*n**3+33*n**2-64*n-28
    p536=(12*n**10+94*n**9+350*n**8+676*n**7+1073*n**6+1944*n**5
          +2467*n**4+1840*n**3+1128*n**2+512*n+112)
    p462=8*n**8+37*n**7+127*n**6+127*n**5-175*n**4-104*n**3+408*n**2+304*n+80
    p223=3*n**5-8*n**4-22*n**3-9*n**2-12*n-4
    a10=4*p194/(n**2*(n+1)**2*(n+2)**2)+4*h*h1
    a11=(-2*p194*h1/(n**2*(n+1)**2*(n+2)**2)
         -2*p391/(n**3*(n+1)**3*(n+2)**3)-h*h1**2-3*h*h2+h*sp.zeta(2))
    b10=16/((n+1)*(n+2))
    b11=8*(-4-n+n*n)/((n+1)**2*(n+2)**2)-8*h1/((n+1)*(n+2))
    a20=(4*p250*h2/(n**2*(n+1)**2*(n+2)**2)
         +4*p252*h1**2/(n**2*(n+1)**2*(n+2)**2)
         +2*p536/(n**4*(n+1)**4*(n+2)**3)
         +(-4*p462/(n**3*(n+1)**3*(n+2)**3)-28*h*h2)*h1
         -sp.Rational(28,3)*h*h1**3+sp.Rational(64,3)*h*h3-16*h*h21
         +(-2*h*(2+3*n+3*n*n)/(n*(n+1))+8*h*h1)*sp.zeta(2)-48*h*sp.zeta(3))
    b20=(-16*p223/(n**2*(n+1)**3*(n+2)**2)
         +32*(4-4*n+11*n*n+9*n**3)*h1/(n*(n+1)**2*(n+2)**2)
         -96*h1**2/((n+1)*(n+2))-32*h2/((n+1)*(n+2)))
    return {'h':h,'F0':4*h1-3-2/(n*(n+1)),
            'a10':a10,'a11':a11,'b10':b10,'b11':b11,'a20':a20,'b20':b20}


@lru_cache(None)
def outer_jets(n,loops):
    """Laurent coefficients of each tensor's remaining one-loop integral.

    Integral of (Delta.k)^m/[k^(2a)(p-k)^2] is evaluated by a Feynman
    parameter. A common gamma-function ratio leaves only short rising
    factorials; keep epsilon^-1, epsilon^0 and epsilon^1.
    """
    n=sp.sympify(n);l=sp.Integer(loops)
    a=1-(l+1)*E+n-2;b=2-(l+2)*E+n-2
    def r(s,m):
        shift=sp.simplify(m-s-(n-2))
        if shift not in (0,1,2):raise ValueError('Unexpected moment shift')
        return (sp.rf((l+1)*E,s)*sp.rf(a,int(shift))
                /(sp.rf(1+l*E,s)*sp.rf(b,int(shift))))
    d=4-2*E
    r1=((2-d)*r(1,n+1)-(2-d)*(r(1,n)+r(0,n))/2
        -2*(r(1,n-1)+r(0,n-1))+2*r(1,n)+2*r(0,n-2))
    r2=(r(2,n)/2+sp.Rational(5,2)*r(1,n)-r(2,n+1)
        -2*(r(1,n-1)+r(0,n-1))+2*r(0,n-2))
    u=sp.harmonic(n)-1/n+(l+1)/(n-1)
    v=((2*l+3)*sp.harmonic(n,2)-(2*l+3)/n**2
       +(l+1)**2/(n-1)**2-sp.zeta(2))
    rows=[]
    for ratio in (r1,r2):
        c=[sp.factor(sp.diff(ratio,E,k).subs(E,0)/sp.factorial(k)) for k in range(3)]
        den=(l+1)*(n-1)
        rows.append({-1:c[0]/den,0:(c[1]+u*c[0])/den,
                     1:(c[2]+u*c[1]+(u*u+v)*c[0]/2)/den})
    return tuple(rows)


def product_coefficient(a,b,k):
    return sum(value*b.get(k-power,0) for power,value in a.items())


@lru_cache(None)
def insertion_result(n,gqg):
    """Return the closed-line squared-charge gamma, before /8 conversion.

    For row i and incoming quark j this multiplies CF TF Qi^2 in the
    charge-even per-flavour block. The external-line component multiplies
    CF TF Qj^2 and follows only after subtracting from the QCD CF^2 sum.
    """
    f=seed_finite(n);h,q=f['h'],f['F0']
    a1={-1:4*h,0:f['a10'],1:-2*f['a11']}
    b1={0:f['b10'],1:-2*f['b11']}
    a2={-2:-2*h*q,-1:-q*f['a10']-gqg/2,0:f['a20']}
    b2={-1:-q*f['b10'],0:f['b20']}
    j1,k1=outer_jets(n,1);j2,k2=outer_jets(n,2)
    w2={k:2*(product_coefficient(a1,j1,k)+product_coefficient(b1,k1,k))
        for k in (-2,-1,0)}
    w3={k:2*(product_coefficient(a2,j2,k)+product_coefficient(b2,k2,k))
        for k in (-3,-2,-1)}
    omega={k:2*v for k,v in outer_jets(n,0)[0].items()}
    zqg1={-1:-4*h}
    zqg11={-2:-2*h*q,-1:gqg/2}
    zps2={k:sp.simplify(-w2[k]-product_coefficient(zqg1,omega,k)) for k in (-2,-1)}
    zps3={k:sp.simplify(-w3[k]-q*w2.get(k+1,0)-product_coefficient(zqg11,omega,k))
          for k in (-3,-2,-1)}
    u=-4*h;v=-omega[-1];gamma2=2*zps2[-1]
    higher=[sp.simplify(zps2[-2]-u*v/2),
            sp.simplify(zps3[-2]-q*gamma2/6-gqg*v/3),
            sp.simplify(zps3[-3]-q*u*v/6)]
    return {'gamma_closed':sp.simplify(3*zps3[-1]),'gamma_PS2':gamma2,
            'bare_PS2':w2,'bare_PS3_closed':w3,'Z_PS2':zps2,'Z_PS21_closed':zps3,
            'higher_pole_residuals':higher}
