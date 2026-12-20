"""Compare the UV residue with scale evolution of the finite photon PDF."""
import json
import sympy as s
from lux_polarized import formal, OUT
from lux_full_feasibility import ZS


def check():
    v,poles=formal()
    q0,q1,q2,c1,a1,b1,t20,t21,c3=[v[k] for k in ['q0','q1','q2','c1','a1','b1','t20','t21','c3']]
    p=[v['p'+str(k)] for k in range(4)];r=[v['r'+str(k)] for k in range(3)]
    e=s.Symbol('e');A=1-ZS[2]*e**2/2-ZS[3]*e**3/3
    T=[1,q0/e+c1+e*a1+e**2*b1,q0**2/(2*e**2)+(q1/2+c1*q0)/e+t20+e*t21]
    inv=[1,-q0/e,q0**2/(2*e**2)-q1/(2*e)]
    conversions=[]
    for n in range(3):
        expr=0
        for j in range(n+1):
            K=sum(p[k]*(j*e)**k/s.factorial(k) for k in range(4))
            K+=sum(e**k for k in range(1,4))*sum(r[k]*(j*e)**k/s.factorial(k) for k in range(3))
            expr+=A*K*T[j]*inv[n-j]/((j+1)*e)
        conversions.append(s.expand(expr).coeff(e,0))
    boundary=(p[0]*c3+p[1]*(q0*(t20-a1*q0)+q1*c1+q2)
              +p[2]*(q0**2*c1/2+q0*q1)+p[3]*q0**3/6)
    second=-2*boundary+2*(q0*conversions[2]+q1*conversions[1]+q2*conversions[0])
    assert s.expand(-8*poles[3][1]-second)==0
    record=dict(formal_all_input_residual='0',finite_photon_conversions=[str(c) for c in conversions],
                physical_boundary=str(boundary),independent_organization='Scale evolution of the finite physical photon PDF and its conversion, versus the renormalized UV residue.',
                description='Two organizations of the same exact photon identity (second route).')
    (OUT/'second-route-identity.json').write_text(json.dumps(record,indent=2)+'\n')
    print('Polarized finite-PDF / UV-residue identity passed for arbitrary inputs.')
    return record


if __name__=='__main__':check()
