"""Evaluate odd-spin QCD projections from the two companion papers."""
from pathlib import Path
import json
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parent
ANC = ROOT / '03-polarized-photon-evolution/anc'
sys.path.insert(0, str(ANC))
from evaluate_moments import harmonic


def moment(terms, n):
    result = {}
    for key, items in terms.items():
        result[key] = sum(sp.sympify(t['prefactor'], locals={'N':sp.Integer(n)})
                          * harmonic(tuple(t['indices']),n) for t in items)
    return result


def main():
    photon = json.loads((ANC/'31/M-result.json').read_text())['sectors']
    gq = json.loads((ROOT/'01-four-loop-gluon/anc/reports/lux-polarized-v1/full-result.json').read_text())
    gg = json.loads((ANC/'gluon-diagonal-projection/gluon-mellin.json').read_text())
    data = {}
    for n in (3,5,7,23,25,27):
        values = {}
        for channel, terms, key, factor, virtual in (
                ('gq',gq['sectors'],'A:CF^3',-16,0),
                ('gg',gg['sectors']['3'],'G:CF^2*TF',-8,-23)):
            coefficients = moment(terms,n)
            if channel == 'gg':
                coefficients = {k:-v/2 for k,v in coefficients.items()}
            check = {k:factor*v for k,v in moment(photon[key],n).items()}
            check['rational'] += virtual
            assert coefficients == check
            total = sum(v*(1 if k=='rational' else sp.zeta(int(k[1:]))) for k,v in coefficients.items())
            values[channel] = {k:str(v) for k,v in coefficients.items()}
            values[channel]['total'] = str(total.evalf(18))
            print(n,channel,values[channel]['total'])
        data[n] = values
    (ANC/'odd-predictions.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__ == '__main__':
    main()
