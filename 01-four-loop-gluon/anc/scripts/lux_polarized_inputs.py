"""Primary polarized DIS and splitting inputs with the odd-N branch explicit."""
from functools import lru_cache
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic, SOURCE, Z
from qed_symmetry import N, H

POLARIZED = ROOT/'external/arxiv-1409.5131v1/dPij012MN.h'


@lru_cache(None)
def shifted_odd(idx, k=0):
    idx=tuple(idx)
    if not idx:return s.Integer(1)
    if k==0:return H(idx)
    a=idx[0]
    if k>0:
        return shifted_odd(idx,k-1)+(-1 if a<0 and (1+k)%2 else 1)*shifted_odd(idx[1:],k)/(N+k)**abs(a)
    return shifted_odd(idx,k+1)-(-1 if a<0 and (k+2)%2 else 1)*shifted_odd(idx[1:],k+1)/(N+k+1)**abs(a)


def balanced(text, start):
    assert text[start]=='('
    level=0
    for end in range(start,len(text)):
        level += (text[end]=='(')-(text[end]==')')
        if not level:return text[start:end+1]
    raise ValueError('Unbalanced primary expression')


@lru_cache(None)
def published(channel, order):
    name={'gq':['dPgq0','dPgq1M','dPgq2M'], 'qq':['dPqq0','dPns1M','dPns2M']}[channel][order]
    body=re.search(r'^\s*L\s+'+name+r'\s*=\s*(.*?);',POLARIZED.read_text(),re.M|re.S)[1]
    marker=r'\bcf'+(r'\^'+str(order+1) if order else r'(?!\^)')+r'\s*\*\s*\('
    found=list(re.finditer(marker,body)); assert len(found)==(2 if channel=='gq' and order==2 else 1),(name,len(found))
    body='+'.join(re.sub(r'\s+','',balanced(body,m.end()-1)) for m in found)
    env={'N':N, **{'z'+str(k):v for k,v in Z.items()}}
    def harmonic(match):
        idx=tuple(map(int,match[1].split(',')))
        offset=s.expand(s.sympify(match[2],locals={'N':N})-N)
        assert offset.is_Integer
        key='h'+str(len(env));env[key]=shifted_odd(idx,int(offset));return key
    body=re.sub(r'S\(R\(([-\d,\s]+)\),([^()]*)\)',harmonic,body)
    body=re.sub(r'den\(([^()]*)\)',r'(1/(\1))',body)
    return s.expand(Arithmetic(body,env).parse())


@lru_cache(None)
def polynomials(loops):
    name='poly_l1.tex' if loops==1 else 'poly_l2-g1.tex'
    text=(SOURCE/'formulae'/name).read_text()
    pieces=list(re.finditer(r'P_\{?(\d+)\}?\s*&=&',text));out={}
    for i,match in enumerate(pieces):
        body=text[match.end():pieces[i+1].start() if i+1<len(pieces) else len(text)]
        body=re.sub(r'\\end\{eqnarray\}','',body)
        out['P'+match[1]]=Arithmetic(body,{'N':N}).parse()
    return out


@lru_cache(None)
def bare(label, loops):
    name='eqs_l1.tex' if loops==1 else 'eqs_l2-g1.tex'
    text=(SOURCE/'formulae'/name).read_text()
    body=text.split('%%%texparser:LHS:'+label+'%%%',1)[1].split('%%%texparser:LHS:',1)[0].split('&=&',1)[1]
    color=r'\textcolor{blue}{C_F}' if loops==1 else r'\textcolor{blue}{C_F^2}'
    body=body.split(color,1)[1].split('~',1)[0]
    env=dict(N=N,**{'Z'+str(k):v for k,v in Z.items()},**polynomials(loops))
    return s.expand(Arithmetic(body,env).parse())


@lru_cache(None)
def finite(order, scheme='Larin'):
    if order==0:return s.Integer(1)
    text=(SOURCE/'anc/Nspace.m').read_text().split('CqG1NS[N, '+scheme+'] ->',1)[1]
    text=text.split('\n CqG1',1)[0]
    marker='as[MS]'+('^'+str(order) if order>1 else '')+'*'
    start=text.index(marker)+len(marker)
    body=balanced(text,start).replace('Log[Q2/mu2]','0')
    env={'N':N,'CF':s.Integer(1),'CA':s.Integer(0),
         'NF':s.Integer(0),'TF':s.Rational(1,2),**{'z'+str(k):v for k,v in Z.items()}}
    def harmonic(match):
        key='h'+str(len(env));env[key]=H(tuple(map(int,match[1].replace(' ','').split(','))));return key
    body=re.sub(r'S\[([-\d,\s]+),\s*n\]',harmonic,body)
    body=re.sub(r'\bn\b','N',body)
    return s.expand(Arithmetic(body,env).parse())


@lru_cache(None)
def finite_conversion(max_order=3):
    """Zqq=CL/CMS, through CF3; CA=nf=0 and Zgg=1, Zgq=0."""
    z=[s.Integer(1)]
    for order in range(1,max_order+1):
        z.append(s.expand(finite(order,'Larin')-sum(finite(j,'MS')*z[order-j] for j in range(1,order+1))))
    return z
