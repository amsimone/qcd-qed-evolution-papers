"""Evaluate the Abelian gg coefficient using exact weak nested sums."""
import json
from pathlib import Path
from functools import lru_cache
from sympy import Integer,Rational,sympify,zeta
here=Path(__file__).resolve().parent
rows=json.loads((here/'gamma-gg3-cf3nf-N.json').read_text())['rows']

@lru_cache(None)
def S(word,n):
    if not word:
        return Integer(1)
    a=word[0]
    return sum(Rational((-1)**j if a<0 else 1,j**abs(a))*S(word[1:],j) for j in range(1,n+1))

def moment(n):
    assert n>=4 and n%2==0
    return {k:sum(sympify(r['prefactor'],locals={'N':Integer(n)})*S(tuple(r['indices']),n)
                  for r in terms) for k,terms in rows.items()}

if __name__=='__main__':
    tables={}
    for n in range(4,29,2):
        m=moment(n)
        val=m['rational']+sum(m['Z'+str(j)]*zeta(j) for j in (3,4,5))
        tables[n]={k:str(c) for k,c in m.items()}
        tables[n]['total']=str(val.evalf(20))
    (here/'gg_moments.json').write_text(json.dumps(tables,indent=2)+'\n')
