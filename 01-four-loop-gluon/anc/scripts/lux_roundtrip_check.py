"""Check the complete FORM forward Mellin transform in exact QQ(N) algebra."""
import json
from collections import defaultdict
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic
from lux_full_feasibility import ZS
from lux_full_result import linear,split_zetas
from qed_symmetry import N,shifted


def check():
    folder=ROOT/'build/lux-xspace-v1'
    text=(folder/'roundtrip.log').read_text()
    body=re.search(r'\[Roundtrip\]\s*=\s*(.*?);',text,re.S)[1]
    env=dict(N=N,**{'z'+str(k):v for k,v in ZS.items()},
             **{k:s.Symbol(k) for k in ['ln2','li4half','li5half','li6half','s6','Sinf']})
    constants=[v for k,v in env.items() if k != 'N']
    def harmonic(match):
        idx=tuple(map(int,match[1].split(','))) if match[1] else ()
        assert re.fullmatch(r'[N\d+\-\s]+',match[2])
        offset=s.expand(s.sympify(match[2],locals={'N':N})-N)
        assert offset.is_Integer
        key='h'+str(len(env));env[key]=shifted(idx,int(offset));return key
    terms=[]
    for term in re.split(r'(?m)(?=^\s*[+-])',body):
        if not term.strip():continue
        term=re.sub(r'S\(R(?:\(([-\d,]+)\))?,([^()]*)\)',harmonic,term)
        terms.append(Arithmetic(term,env).parse())
    print('Parsed complete forward Mellin residual',len(terms),'terms',flush=True)
    grouped=defaultdict(list)
    for term in terms:
        raw=term.as_powers_dict();powers=tuple(raw.get(v,0) for v in constants)
        grouped[powers].append(term/s.prod(v**k for v,k in zip(constants,powers)))
    controls={};failures={}
    for powers,terms in grouped.items():
        domain=s.QQ.frac_field(N);values=defaultdict(lambda:domain.zero)
        for expr in terms:
            _,part=linear(s.expand(expr))
            for idx,c in part.items():values[idx]+=c
        values={idx:c for idx,c in values.items() if c}
        controls[str(powers)]=len(values)
        print('Zeta powers',powers,'residual harmonic terms',len(values),flush=True)
        if values:failures[str(powers)]=[(idx,str(domain.to_sympy(c))) for idx,c in values.items()]
    (folder/'roundtrip-failures.json').write_text(json.dumps(failures,indent=2)+'\n')
    assert not failures, list(failures)
    record=dict(all_N_forward_inverse_residual='0',explicit_zeta_sector_residual_terms=controls,
                parity='Even input N; parity flips of every shifted alternating sum retained.',
                regular_inverse='F0(x)-x*dF1(x)/dx; delta0=delta1=0; F1(1)=0 is checked separately.')
    out=ROOT/'reports/lux-xspace-v1';out.mkdir(exist_ok=True)
    (out/'roundtrip.json').write_text(json.dumps(record,indent=2)+'\n')


if __name__=='__main__':check()
