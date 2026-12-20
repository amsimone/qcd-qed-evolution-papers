"""Accept the inverse only after the exact roundtrip and endpoint checks."""
import json
import re
import sympy as s
from direct_abelian import ROOT
from lux_xspace import parse_form_body


def export():
    folder=ROOT/'build/lux-xspace-v1';out=ROOT/'reports/lux-xspace-v1';out.mkdir(exist_ok=True)
    assert json.loads((out/'roundtrip.json').read_text())['all_N_forward_inverse_residual']=='0'
    text=(folder/'reduce.log').read_text()
    bodies=dict(re.findall(r'^\s*\[([A-Za-z0-9]+)\]\s*=\s*(.*?);',text,re.M|re.S))
    assert set(bodies)=={'F0','F1','D0','D1','G','Small','Threshold','Boundary'},set(bodies)
    for name in ['D0','D1','Boundary']:
        assert s.expand(parse_form_body(bodies[name]))==0,(name,bodies[name])
    small=-s.expand(parse_form_body(bodies['Small']))
    threshold=-s.expand(parse_form_body(bodies['Threshold']))
    t=s.Symbol('t');ell=s.Symbol('ell');Z2=s.Symbol('Z2')
    assert all(term.as_powers_dict().get(t,0)>=-1 for term in s.Add.make_args(small))
    assert not threshold.has(t)
    # Independent primary large-x prediction, 0912.0369 eq. (5.16), CA=nf=0.
    assert threshold.coeff(ell,6)==0
    assert threshold.coeff(ell,5)==-s.Rational(28,9)
    assert s.expand(threshold.coeff(ell,4)+s.Rational(9,2)+s.Rational(88,9)*Z2)==0
    # Independent leading N=0 pole of the saved N-space rational coefficient.
    assert small.coeff(t,0).coeff(ell,6)==-s.Rational(2,9)
    g=bodies['G'].strip()
    assert not re.search(r'\b(?:Sinf|Mel|parity)\b',g)
    assert not re.search(r'H\(R(?:\([-\d,]*\))?,1\)',g)
    indices=[tuple(map(int,m.split(','))) for m in re.findall(r'H\(R\(([-\d,]+)\),x\)',g)]
    record=dict(conventions='CF^4 stripped from P_gq^(3); a_s=alpha_s/(4*pi); gamma=-Mellin(P).',
                small_x=dict(variable='t=x, ell=ln(x)',through_power=0,expression=str(small),
                             leading_1_over_x=str(s.expand(small*t).coeff(t,0)),
                             rational_leading_double_log=str(small.coeff(t,0).coeff(ell,6))),
                large_x=dict(variable='t=1-x, ell=ln(1-x)',through_power=0,expression=str(threshold)),
                maximum_HPL_weight=max(sum(abs(a) for a in idx) for idx in indices),
                distinct_HPL_words=len(set(indices)),
                forward_inverse_all_N_residual='0',delta_residuals=['0','0'],F1_boundary='0',
                unphysical_small_x_powers='none',threshold_inverse_power_terms='none',
                published_threshold_log6_log5_log4_residuals=['0','0','0'],
                leading_small_x_log6_residual='0')
    (out/'endpoints-and-checks.json').write_text(json.dumps(record,indent=2)+'\n')
    (out/'Pgq3-CF4.h').write_text('* CF^4 stripped; a_s=alpha_s/(4*pi). P_gq, not gamma_gq.\n'
          '* H(R(...),x) are standard real harmonic polylogarithms, 0<x<1.\n'
          '* [1-x] and [1+x] mean the ordinary denominators 1-x and 1+x.\n'
          '* No delta or plus distribution is present after combining the full expression.\n'
          '* Exact all-N forward Mellin roundtrip checked from the even branch.\n'
          'L Pgq3CF4 = -(\n'+g+'\n);\n')
    print(json.dumps(record,indent=2),flush=True)
    return record


if __name__=='__main__':export()
