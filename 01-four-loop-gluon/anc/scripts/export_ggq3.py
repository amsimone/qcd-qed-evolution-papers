#!/usr/bin/env python3
"""Write ggq3-CF4.h from full-result.json and the separately derived N=2 value.

Usage: python3 scripts/export_ggq3.py FOLDER   (FOLDER holds full-result.json)
"""
import json
import sys
from pathlib import Path
from lux_full_feasibility import benchmark

HEADER = ['* Complete CF^4 coefficient of gamma_gq^(3), a_s=alpha_s/(4*pi).',
          '* gamma=-Mellin(P). Even integer N>=2 only; continue sums from the even branch.',
          '* CF^4 is stripped. theta and delta are integer-domain selectors.',
          '* N=2 is the full DIS removable-pole limit, not generic finite sums at N=2.',
          '* Derived from published lower-order DIS coefficient functions; see the accompanying paper.']


def export(folder):
    result = json.loads((folder/'full-result.json').read_text())
    n2 = benchmark()
    assert n2['full_residual'] == '0', n2
    lines = HEADER + ['L ggq3CF4 = theta(N-4) * (']
    for label, values in result['sectors'].items():
        z = {'rational': '1', 'Z3': 'z3', 'Z4': 'z4', 'Z5': 'z5'}[label]
        for row in values:
            h = 'S(R('+','.join(map(str, row['indices']))+'),N)' if row['indices'] else '1'
            lines.append('  + '+z+'*('+row['prefactor'].replace('**', '^')+')*'+h)
    lines += [') + delta(N-2) * ('+n2['derived'].replace('Z3', 'z3').replace('Z5', 'z5')+');', '']
    (folder/'ggq3-CF4.h').write_text('\n'.join(lines))
    print('Wrote', folder/'ggq3-CF4.h')


if __name__ == '__main__':
    export(Path(sys.argv[1]))
