"""Bounded, convention-explicit intake of the other session's LUX moments."""

import ast
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
PACKET = ROOT/'external/lux-photon-row-v1'
RAW = PACKET/'reports/lux-photon-row-v1/photon-row-results.json'
CONTROLS = PACKET/'reports/lux-photon-row-v1/controls.json'
SECTORS = {
    'gammaq_CF2': ('A', 'CF^2'), 'gammaq_CFCA': ('A', 'CF CA'),
    'gammaq_external_nf': ('A', 'CF TF NF'), 'gammaq_internal_trace': ('B', 'CF TF'),
    'gammag_CF': ('G', 'CF TF'), 'gammag_CA': ('G', 'CA TF'),
    'gammag_extra_trace': ('G', 'TF^2 NF'),
}


def exact_constant(text):
    """Integers, rational arithmetic and named zetas; no eval/sympify."""
    if not isinstance(text, str) or len(text) > 10000:
        raise ValueError('Expected a bounded exact constant string')
    tree = ast.parse(text, mode='eval')
    def walk(node):
        if isinstance(node, ast.Expression):
            return walk(node.body)
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return sp.Integer(node.value)
        if isinstance(node, ast.Name) and node.id in ('Z2', 'Z3', 'Z4', 'Z5', 'Z6'):
            return sp.zeta(int(node.id[1:]))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = walk(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp):
            left, right = walk(node.left), walk(node.right)
            if isinstance(node.op, ast.Add): return left+right
            if isinstance(node.op, ast.Sub): return left-right
            if isinstance(node.op, ast.Mult): return left*right
            if isinstance(node.op, ast.Div) and right != 0: return left/right
            if isinstance(node.op, ast.Pow) and right.is_Integer and 0 <= right <= 8: return left**right
        raise ValueError('Unsupported exact-constant syntax')
    result = sp.expand(walk(tree))
    if result.free_symbols or result.has(sp.nan, sp.zoo, sp.oo, -sp.oo):
        raise ValueError('Not a finite exact constant')
    return result


def packet_moments():
    raw = json.loads(RAW.read_text()); result = {}
    if raw.get('all_checks_pass') is not True:
        raise ValueError('LUX moment gates have not passed')
    for ns, row in raw['moments'].items():
        n = int(ns)
        if n < 2 or n % 2 or str(n) != ns:
            raise ValueError('Expected positive even singlet moments')
        if not all(raw['checks'][ns].values()):
            raise ValueError('Failed LUX gate at N='+ns)
        row = row['(2,1)']
        for channel in ('A', 'B', 'G'):
            if any(exact_constant(value) != 0 for value in row[channel]['other_monomials'].values()):
                raise ValueError('Unrecognized nonzero colour sector')
        result[n] = {name: exact_constant(row[channel]['sectors'][sector])
                     for name, (channel, sector) in SECTORS.items()}
    return result


@lru_cache(None)
def checked_lux_moments():
    path = ROOT/'results/lux_photon_row_intake.json'
    report = json.loads(path.read_text())
    if report.get('status') != 'LUX_even_moment_packet_replayed_and_checked':
        raise ValueError('An independently checked LUX intake report is required')
    for filename, digest in report['input_sha256'].items():
        p = Path(filename); p = p if p.is_absolute() else ROOT/p
        if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError('Stale LUX intake input: '+filename)
    return packet_moments()


def photon_row_moment(n):
    values = checked_lux_moments()
    if n not in values:
        raise ValueError('No checked LUX photon row at N='+str(n))
    return dict(values[n])
