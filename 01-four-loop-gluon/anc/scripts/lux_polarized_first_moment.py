"""Independent first-moment targets from the published axial anomaly."""
import json
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic


def targets():
    source=ROOT/'external/arxiv-2201.01797v2/anc/Zms5L_Results.m'
    body=re.search(r'\bgammaSbar\s*=\s*(.*?);',source.read_text(),re.S)[1]
    a,f,n,pi=s.symbols('a f n pi')
    z3,z5=s.symbols('Z3 Z5')
    body=body.replace('Zeta[3]','Z3').replace('Zeta[5]','Z5')
    env=dict(asx=a,CF=f,nf=n,TF=s.Rational(1,2),CA=s.Integer(0),Pi=pi,Z3=z3,Z5=z5)
    body=re.sub(r'\bas\b','asx',body)
    expr=s.expand(Arithmetic(body,env).parse())
    # The paper's bar-gamma_s is the splitting-function sign convention,
    # Delta P_ps^(n)(1)=-2 nf Delta P_gq^(n-1)(1).
    values=[-expr.coeff(a,k+2).coeff(f,k+1).coeff(n,1)/2 for k in range(4)]
    assert values==[s.Integer(3),s.Integer(-9),s.Rational(63,2),-s.Rational(9,2)]
    record=dict(source='2201.01797v2 eq.(10) and ancillary gammaSbar',
                anomaly_relation='1409.5131 eq.(4.16): Delta P_ps^(n)(1)=-2 nf Delta P_gq^(n-1)(1)',
                scheme='Physical axial-current finite renormalization; standard polarized M convention.',
                colour_stripped_P_moments={str(k+1):str(v) for k,v in enumerate(values)},
                four_loop_target_known_previously=True,independent_of_N_space_construction=True)
    out=ROOT/'reports/lux-polarized-v1/known-first-moment.json'
    out.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))
    return values


if __name__=='__main__':targets()
