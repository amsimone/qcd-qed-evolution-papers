#!/usr/bin/env python3
"""Compare the direct fixed-spin operator calculations with the shipped kernels.

Run from this directory with Python 3.9 or later and the packages listed
in ../evaluator/requirements.txt:

    python3 -B audit.py

Each record in records/ is the result file of one direct operator
calculation. This script reads the moment that the calculation produced
and recomputes the value it is compared with from the functions of
../evaluator, which come from the constructions described in the paper.
It does not use the comparison results stored in the records, and it does
not repeat the integral reductions. Pole and Ward residuals stored in a
record, and the all-N identity of the internal-charge calculation, are
required to be zero but are not rederived.
"""
import ast
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'evaluator'/'src'))

from lux_moment_input import photon_row_moment           # noqa: E402
from numeric_kernels import exact_sector_moments        # noqa: E402
from quark_mixing_numeric import sea_moments            # noqa: E402


def constant(text):
    """Rational numbers, zeta(n) and powers of pi; no eval."""
    def walk(node):
        if isinstance(node, ast.Expression):
            return walk(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return sp.Integer(node.value)
        if isinstance(node, ast.Name) and node.id == 'pi':
            return sp.pi
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = walk(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp):
            left, right = walk(node.left), walk(node.right)
            if isinstance(node.op, ast.Add):
                return left+right
            if isinstance(node.op, ast.Sub):
                return left-right
            if isinstance(node.op, ast.Mult):
                return left*right
            if isinstance(node.op, ast.Div):
                return left/right
            if isinstance(node.op, ast.Pow) and right.is_Integer:
                return left**right
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'zeta'
                and len(node.args) == 1 and not node.keywords):
            argument = walk(node.args[0])
            if argument.is_Integer and argument > 1:
                return sp.zeta(argument)
        raise ValueError('Unsupported constant: '+text)
    return sp.expand(walk(ast.parse(text, mode='eval')))


def record(name):
    return json.loads((HERE/'records'/(name+'.json')).read_text())


def leaves(value):
    if isinstance(value, dict):
        for item in value.values():
            yield from leaves(item)
    elif isinstance(value, list):
        for item in value:
            yield from leaves(item)
    else:
        yield value


def gates(data, *keys):
    """Pole and Ward residuals that the calculation itself recorded as zero."""
    for key in keys:
        assert all(str(item) == '0' for item in leaves(data[key])), key


def same(a, b):
    return sp.simplify(sp.expand_func(a-b)) == 0


def photon(n, key):
    return photon_row_moment(n)[key]


def diagonal(n, key):
    return exact_sector_moments('p' if n % 2 == 0 else 'm', n)[key]


def moment(data, *path):
    for key in path:
        data = data[key]
    return constant(data)


# Label, spin, record, path of the direct moment, gates, value from the paper's construction.
POLES = ('higher_pole_residuals',)
CHECKS = [
    ('external charge, C_F T_F n_f e_i^2 of V', 2, 'external_photon_direct_check', ('P_external_2pi',),
     POLES+('control_residual',), lambda: diagonal(2, 'CF_TF_nf_Qi2')),
    ('odd sea, 6 F_s', 3, 'odd_sea_direct_check', ('P_moment_2pi',),
     POLES+('photon_Ward_residual',), lambda: sea_moments('m', 3)['odd']),
    ('closed-charge sea C', 2, 'even_sea_direct_check', ('P_moment_2pi',),
     POLES+('two_loop_Ward', 'three_loop_Ward'), lambda: sea_moments('p', 2)['closed']),
    ('closed-charge sea C', 4, 'spin4_even_sea_direct_check', ('P_moment_2pi',),
     POLES+('PS2_Ward', 'PS3_Ward'), lambda: sea_moments('p', 4)['closed']),
    ('photon from quark, h_F', 2, 'marked_photon_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(2, 'gammaq_CF2')),
    ('photon from quark, h_A', 2, 'nonabelian_photon_direct_check', ('P_moment_2pi',),
     POLES+('quark_field_control_residual', 'polarization_longitudinal_residual'),
     lambda: photon(2, 'gammaq_CFCA')),
    ('photon from quark, h_n', 2, 'photon_matter_direct_check', ('external_nf', 'P_moment_2pi'),
     (), lambda: photon(2, 'gammaq_external_nf')),
    ('photon from quark, h_b', 2, 'photon_matter_direct_check', ('internal_charge_trace', 'P_moment_2pi'),
     (), lambda: photon(2, 'gammaq_internal_trace')),
    ('photon from gluon, H_F', 2, 'photon_from_gluon_cf_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(2, 'gammag_CF')),
    ('photon from gluon, H_A', 2, 'nonabelian_photon_gluon_direct_check', ('P_moment_2pi',),
     POLES+('inner_photon_Ward_residual',), lambda: photon(2, 'gammag_CA')),
    ('photon from quark, h_F', 4, 'spin4_highest_cf_photon_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(4, 'gammaq_CF2')),
    ('photon from quark, h_A', 4, 'spin4_nonabelian_photon_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(4, 'gammaq_CFCA')),
    ('photon from quark, h_n', 4, 'spin4_external_photon_matter_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(4, 'gammaq_external_nf')),
    ('photon from quark, h_b', 4, 'spin4_photon_matter_direct_check', ('P_moment_2pi',),
     POLES, lambda: photon(4, 'gammaq_internal_trace')),
    ('photon from gluon, H_F', 4, 'spin4_photon_gluon_block_check', ('P_moments_2pi', 'CF'),
     POLES, lambda: photon(4, 'gammag_CF')),
    ('photon from gluon, H_A', 4, 'spin4_photon_gluon_block_check', ('P_moments_2pi', 'CA'),
     POLES, lambda: photon(4, 'gammag_CA')),
]

# Values printed in the paper, typed here independently of the records.
PRINTED = {
    ('external charge, C_F T_F n_f e_i^2 of V', 2): '-524/243',
    ('odd sea, 6 F_s', 3): '-205/48',
    ('photon from quark, h_A', 4): '233804477/77760000 - 2671*zeta(3)/600',
    ('photon from gluon, H_F', 2): '-1199/486 + 8*zeta(3)/3',
}


def main():
    compared = 0
    for label, n, name, path, residuals, expected in CHECKS:
        data = record(name)
        if 'N' in data:
            assert data['N'] == n, name
        gates(data, *residuals)
        if path[0] in ('external_nf', 'internal_charge_trace'):
            gates(data[path[0]], 'higher_pole_residuals')
        direct = moment(data, *path)
        assert same(direct, expected()), (label, n)
        printed = PRINTED.get((label, n))
        if printed is not None:
            assert same(direct, constant(printed)), (label, n, 'value printed in the paper')
        print(f'{label}, N={n}: {direct}' + ('  [printed in the paper]' if printed else ''))
        compared += 1

    data = record('alln_operator_check')
    gates(data, 'all_N_xspace_Mellin_residual', 'all_N_longitudinal_UV_residuals')
    spins = []
    for row in data['moments']:
        n = row['N']
        assert same(constant(row['P_internal_2pi']), diagonal(n, 'CF_TF_sum_Qj2')), ('internal charge', n)
        spins.append(n)
    print('internal charge b, N =', ', '.join(map(str, spins))+': equal to the general-N function')
    compared += len(spins)

    assert not PRINTED.keys()-{(label, n) for label, n, *_ in CHECKS}
    print(f'{compared} direct moments equal the values of the shipped construction.')


if __name__ == '__main__':
    main()
