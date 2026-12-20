"""Typeset the exact Laurent coefficients after checking both extractions."""
import json
import sympy as sp
from replay import ROOT, ep, expr, replay, z2, z3, z4, z5


def render(result):
    basis = (z2,z3,z4,z5)
    bare = expr(result['bare'])
    rows = [(r'$S_{-%d}$'%j,bare.coeff(ep,-j)) for j in range(4,0,-1)]
    rows += [(r'$\Delta G_{\rm L}(3)$',expr(result['Larin'])),
             (r'$\Delta G(3)$',expr(result['M']))]
    lines = []
    for label,value in rows:
        numbers = [value.subs(dict.fromkeys(basis,0))]+[value.coeff(t) for t in basis]
        assert all(x.is_Rational for x in numbers)
        assert sp.expand(sum(x*y for x,y in zip(numbers,(1,*basis)))-value)==0
        lines.append(label+' & '+' & '.join('$'+str(x)+'$' for x in numbers)+r'\\')
        if label == rows[3][0]:lines.append(r'\midrule')
    return '\n'.join(lines)+'\n'


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    result = replay(json.loads((ROOT/'bare-inputs.json').read_text()))
    assert result == json.loads((ROOT/'comparison.json').read_text())['direct']
    print(render(result),end='')
