"""Primary-source Abelian inputs for the coupled eigenvalue calculation.

All colour factors are stripped: q_r multiplies CF^(r+1), b_r multiplies
nf*CF^r, c_r multiplies CF^(r+1), and d_r multiplies nf*CF^r.
The formal CA=0, first-order-in-nf projection keeps quartic invariants
separate. It is not a numerical SU(3) specialization.
"""
from functools import lru_cache
from fractions import Fraction as Q
import sympy as s
from moment_algebra import harmonic

N=s.Symbol('N')
HARMONICS={}


def H(idx):
    idx=tuple(idx)
    if not idx:return s.Integer(1)
    symbol=s.Symbol('H_'+'_'.join(('m'+str(-i) if i<0 else str(i)) for i in idx))
    HARMONICS[symbol]=idx
    return symbol


@lru_cache(None)
def shifted(idx,k=0):
    idx=tuple(idx)
    if not idx:return s.Integer(1)
    if k==0:return H(idx)
    a=idx[0]
    if k>0:
        return shifted(idx,k-1)+(-1 if a<0 and k%2 else 1)*shifted(idx[1:],k)/(N+k)**abs(a)
    return shifted(idx,k+1)-(-1 if a<0 and (k+1)%2 else 1)*shifted(idx[1:],k+1)/(N+k+1)**abs(a)


def op(coeff,fn):
    return sum((s.Rational(c)*fn(k) for k,c in coeff.items()),s.Integer(0))


def positive_reduce(expr):
    h1,h2,h3=H((1,)),H((2,)),H((3,))
    return s.factor(s.expand(expr).subs({H((1,1)):(h1*h1+h2)/2,
        H((1,1,1)):(h1**3+3*h1*h2+2*h3)/6,
        H((1,2)):h1*h2+h3-H((2,1))}))


@lru_cache(None)
def expressions():
    z=s.Rational;h=lambda *idx:H(idx);d=lambda a,p=1:(N+a)**(-p)
    eta=d(0)-d(1);nu=d(-1)-d(2)
    q0=4*h(1)-3-2*eta
    b0=-2*d(0)+4*d(1)-4*d(2)
    c0=-4*d(-1)+4*d(0)-2*d(1)
    A={-1:1,1:4,2:-2,0:-3};B={-2:2,-1:-4,1:-1,0:3}
    diff={-1:1,1:-1};forward={0:1,1:-1};both={-1:1,1:1}
    hs=lambda k,*idx:shifted(tuple(idx),k)
    # 0403192, eq.3.5, CF^2 part; 0404111, eqs.3.7--3.9.
    q1=4*(4*h(-3)+2*h(1)+2*h(2)-z(3,8)+op({-1:1},lambda k:hs(k,2)+2*hs(k,3))
           -op(both,lambda k:hs(k,1)+4*hs(k,1,-2)+2*hs(k,1,2)+2*hs(k,2,1)+hs(k,3)))
    b1=4*(2*op({1:1,2:-1},lambda k:5*hs(k,1)+2*hs(k,1,1)-2*hs(k,2)+hs(k,3))
           -op(forward,lambda k:z(43,2)*hs(k,1)+4*hs(k,1,1)-z(7,2)*hs(k,2))
           +op(diff,lambda k:7*hs(k,1)-z(3,2)*hs(k,2))
           +2*op(A,lambda k:hs(k,1,1,1)-hs(k,1,2)-hs(k,2,1)+z(1,2)*hs(k,3)))
    c1=4*(op(B,lambda k:3*hs(k,1,1)-2*hs(k,1,1,1))
           -op(forward,lambda k:hs(k,1)-2*hs(k,1,1)+z(3,2)*hs(k,2)-3*hs(k,3))
           -op(diff,lambda k:z(5,2)*hs(k,1)+2*hs(k,2)+2*hs(k,3)))
    d1=4*(z(1,2)+z(2,3)*op({-2:1,-1:-13,1:-1,2:-5,0:18},lambda k:hs(k,1))
           +op({-1:3,1:-5,0:2},lambda k:hs(k,2))-2*op(diff,lambda k:hs(k,3)))
    q1,b1,c1,d1=[positive_reduce(x) for x in [q1,b1,c1,d1]]
    # Explicit zeta3 coefficients, 0403192 eq.3.7 and 0404111 eqs.3.11--3.13.
    q2z=16*(-z(15,2)-12*h(-2)+6*op({-1:1,1:1,0:-2},lambda k:hs(k,1))
             -6*op(diff,lambda k:hs(k,2)))
    b2z=16*(op(diff,lambda k:z(27,2)*hs(k,1)-3*hs(k,2))
             +op(forward,lambda k:-z(63,2)*hs(k,1)-3*hs(k,2)))
    c2z=16*(6*op(B,lambda k:hs(k,1,1))+12*op({-1:1,0:-1},lambda k:hs(k,2))
             -24*op(diff,lambda k:hs(k,1))+39*op(forward,lambda k:hs(k,1)))
    d2z=16*(-9*op({-1:1,1:1,0:-2},lambda k:hs(k,1))+6*op(diff,lambda k:hs(k,2)))
    q2z,b2z,c2z,d2z=[positive_reduce(x) for x in [q2z,b2z,c2z,d2z]]
    # 2605.10284v2 eq.43, epsilon=+1, CF^4. No pure-singlet term at nf^0.
    q3z=768*(-z(35,16)-z(13,36)*eta-z(5,8)*d(1,2)+z(31,24)*eta**2+z(61,12)*eta*h(1)
        +z(5,9)*h(-2)+z(5,8)*h(2)-z(1,2)*d(1,3)+z(10,3)*eta**3-d(1,2)*h(1)
        -z(89,6)*eta**2*h(1)+z(91,18)*eta*h(-2)-z(35,6)*eta*h(2)+z(32,3)*eta*h(1,1)
        +z(1,4)*h(-3)+z(1,4)*h(3)-z(7,2)*h(-2,1)-z(3,2)*d(1,4)+z(7,6)*eta**4
        -2*d(1,3)*h(1)-z(19,3)*eta**3*h(1)+d(1,2)*h(-2)+z(11,6)*eta**2*h(-2)
        -z(17,3)*eta**2*h(2)+z(31,3)*eta**2*h(1,1)-z(7,2)*eta*h(-3)+z(1,2)*eta*h(3)
        +5*eta*h(-2,1)-z(26,3)*h(-4)+z(10,3)*h(4)+19*h(-3,1)-z(20,3)*h(-2,-2)
        +11*h(-2,2)+9*h(1,-3)-2*h(1,3)+h(2,-2)+2*h(3,1)-20*h(-2,1,1)-14*h(1,-2,1))
    # 2604.25833v2 eq.12, CF^3 nf; exceptional N2 term is added only by evaluate().
    d3z=z(32,3)*(24*d(1)-24*d(2)+231*d(1,2)+294*d(1,3)+144*d(1,4)-z(897,4)*eta-16*nu
        -177*eta**2-138*eta**3-114*eta**4+6*(6*d(1)-6*d(2)-2*d(1,2)+8*d(1,3)
        -71*eta+20*nu-78*eta**2-56*eta**3)*h(1)-4*(15*eta-4*nu+18*eta**2)*h(2)
        +4*(33*eta-16*nu+90*eta**2)*h(-2)+12*(13*eta-4*nu+14*eta**2)*h(1,1))
    u0=b0*c0;u1=b0*c1+b1*c0
    # q0^3 times the known part of the four-loop photon-like eigenvalue's zeta3 coefficient.
    known=(q0**3*d3z-q0**2*(b1*c2z+b2z*c1)+q0*q1*(b0*c2z+b2z*c0)
           +q0*q2z*u1-2*q1*q2z*u0+q0*q3z*u0)
    return dict(q0=q0,b0=b0,c0=c0,d0=z(2,3),q1=q1,b1=b1,c1=c1,d1=d1,
                q2z=q2z,b2z=b2z,c2z=c2z,d2z=d2z,q3z=q3z,d3z=d3z,known=known)


def evaluate(expr,n):
    env={N:s.Integer(n)}
    env.update({symbol:s.Rational(*Q(harmonic(idx,n)).as_integer_ratio()) for symbol,idx in HARMONICS.items()})
    return Q(expr.subs(env))


def modular_evaluate(expr,n,hs,prime):
    cache={}
    def visit(x):
        if x in cache:return cache[x]
        if x==N:out=n%prime
        elif x in HARMONICS:out=hs[HARMONICS[x]][n]
        elif x.is_Rational:out=int(x.p)*pow(int(x.q),-1,prime)%prime
        elif x.is_Add:out=sum(visit(a) for a in x.args)%prime
        elif x.is_Mul:
            out=1
            for a in x.args:out=out*visit(a)%prime
        elif x.is_Pow and x.exp.is_Integer:out=pow(int(visit(x.base)),int(x.exp),prime)
        else:raise ValueError('unsupported expression '+str(x))
        cache[x]=int(out);return int(out)
    return visit(expr)
