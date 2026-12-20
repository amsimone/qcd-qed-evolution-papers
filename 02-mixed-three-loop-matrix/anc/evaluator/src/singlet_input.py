"""Read-only restricted parsing of the archived MVV singlet author source."""

from functools import lru_cache
from pathlib import Path
import re
import sympy as sp

from mvv_input import CA,CF,NF,_parse

SOURCE=Path(__file__).resolve().parents[1]/'external/mvv2004/hepres2.h'


@lru_cache(None)
def singlet_expressions():
    text='\n'.join(line for line in SOURCE.read_text().splitlines() if not line.startswith('*'))
    return {name:_parse(body) for name,body in re.findall(r'\bL\s+(\w+)\s*=\s*(.*?);',text,re.S)}


def singlet_coeff(name,cf=0,ca=0,nf=0):
    return sp.Poly(singlet_expressions()[name],CF,CA,NF).coeff_monomial(CF**cf*CA**ca*NF**nf)
