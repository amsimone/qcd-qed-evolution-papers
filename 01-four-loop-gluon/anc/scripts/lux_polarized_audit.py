"""Independent primary-source checks for the polarized finite conversion."""
from functools import lru_cache
import json
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic, SOURCE, Z
from lux_polarized_inputs import finite_conversion, finite, bare, shifted_odd
from lux_polarized import exact_linear_zero, inputs, OUT
from qed_symmetry import N


@lru_cache(None)
def appendix_z3():
    text=next(SOURCE.glob('*.tex')).read_text().split(r'\section{\boldmath $Z_5',1)[1]
    qtext=text.split('Q_1&=&',1)[1].split(r'\end{eqnarray}',1)[0]
    qtext='Q_1&=&'+qtext
    pieces=list(re.finditer(r'Q_\{?(\d+)\}?\s*&=&',qtext));env=dict(N=N,**{'Z'+str(k):v for k,v in Z.items()})
    for i,match in enumerate(pieces):
        body=qtext[match.end():pieces[i+1].start() if i+1<len(pieces) else len(qtext)]
        env['P'+match[1]]=Arithmetic(body,{'N':N}).parse()
    body=text.split(r'\textcolor{blue}{C_F^3}',1)[1].split(r'\end{eqnarray}',1)[0]
    body=re.sub(r'\bQ_', 'P_',body)
    return Arithmetic(body,env).parse()


def audit():
    z=finite_conversion(3)
    assert s.cancel(z[1]+8/(N*(N+1)))==0
    # Mellin transform of the independent 2014 Appendix A x-space Zqq.
    J=lambda k:shifted_odd((1,),k)/(N+k)**2-(Z[2]-shifted_odd((2,),k))/(N+k)
    K=lambda k:(-Z[2]-shifted_odd((-2,),0))/N if k==0 else shifted_odd((-2,),1)/(N+1)
    published=8*(5*(1/N-1/(N+1))+2*(J(0)-J(1))-2*(2*(K(0)+K(1))-(1/N**3+1/(N+1)**3)+Z[2]*(1/N+1/(N+1)))-1/N**2-2/(N+1)**2)
    assert exact_linear_zero(z[2]-published)
    print('Independent two-loop finite conversion passed',flush=True)
    assert exact_linear_zero(z[3]-appendix_z3())
    print('Independent three-loop finite conversion passed',flush=True)
    value=inputs()
    assert exact_linear_zero(value['c1']-finite(1,'Larin'))
    assert exact_linear_zero(value['t20']-value['a1']*value['q0']-finite(2,'Larin'))
    record=dict(z1_all_N_residual='0',z2_from_2014_xspace_all_N_residual='0',
                z3_from_2022_appendix_all_N_residual='0',
                bare_to_finite_one_loop_residual='0',bare_to_finite_two_loop_residual='0',
                sources=['1409.5131v1 Appendix A','2208.14325v1 Appendix A and anc/Nspace.m'],
                beta_function='zero in the CA=nf=0 colour projection',
                finite_scheme_matrix='diag(Zqq,1); Zgq=Zqg=0; gamma_gq^M=gamma_gq^L/Zqq')
    (OUT/'scheme-audit.json').write_text(json.dumps(record,indent=2)+'\n')


if __name__=='__main__':audit()
