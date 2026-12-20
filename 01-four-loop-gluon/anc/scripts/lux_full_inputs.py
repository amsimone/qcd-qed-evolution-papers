"""Full Abelian three-loop quark anomalous dimensions from primary FORM."""
from functools import lru_cache
from pathlib import Path
import re
import sympy as s
from direct_abelian import ROOT
from dis_epsilon_inputs import Arithmetic, Z
from qed_symmetry import N, shifted

SOURCE = ROOT/'external/arxiv-hep-ph-0403192v1/hepres.h'


@lru_cache(None)
def quark(order, special=False, source=SOURCE):
    name = ['gqq0', 'gqq1p', 'gqq2p'][order]
    power = order+1
    text = Path(source).read_text()
    body = re.search(r'^L\s+'+name+r'\s*=\s*(.*?);', text, re.S|re.M)[1]
    marker = r'\bcf'+(r'\^'+str(power) if power > 1 else r'(?!\^)')+r'\s*\*\s*\('
    found = list(re.finditer(marker, body))
    # In each supplied even-parity expression the pure-CF term appears once
    # in the generic theta part and once in the explicit N=2 part.
    if len(found) != 2: raise ValueError('Unexpected primary colour blocks '+name)
    start = found[1 if special else 0].end()-1; level = 0
    for end in range(start, len(body)):
        if body[end] == '(': level += 1
        if body[end] == ')': level -= 1
        if level == 0: break
    body = body[start:end+1]
    env = dict(N=N, **{'z'+str(k): v for k, v in Z.items()})
    def harmonic(match):
        idx = tuple(map(int, match[1].split(','))); argument = match[2]
        if not re.fullmatch(r'[N\d+\-\s]+', argument): raise ValueError('Unexpected harmonic argument')
        offset = s.expand(s.sympify(argument, locals={'N': N})-N)
        if not offset.is_Integer: raise ValueError('Unexpected harmonic shift')
        key = 'h'+str(len(env)); env[key] = shifted(idx, int(offset))
        return key
    body = re.sub(r'S\(R\(([-\d,]+)\),([^()]*)\)', harmonic, body)
    body = re.sub(r'den\(([^()]*)\)', r'(1/(\1))', body)
    return s.expand(Arithmetic(body, env).parse())
