"""Compare spin-three FORM logs, the printed table and both all-N predictions."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from polarized_predictions import moment


def check():
    if not __debug__:
        raise RuntimeError('Run without -O')
    def run(tool):
        return subprocess.check_output([sys.executable,'-B',HERE/tool],text=True)
    print(run('audit.py'),end='')
    table = HERE.parents[1]/'spin-three-poles.tex'
    assert run('table.py') == table.read_text()
    ref = json.loads((HERE/'comparison.json').read_text())
    for name,checksum in ref['references'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==checksum
    def at_three(rows):
        return sp.expand(sum(v*(sp.Symbol(k.lower()) if k!='rational' else 1)
                             for k,v in moment(rows,3).items()))
    gq = json.loads((HERE.parent/'reports/lux-polarized-v1/full-result.json').read_text())
    assert at_three(gq['sectors']) == sp.sympify(ref['direct']['M'])
    for tag,source in [('Larin','larin'),('M','M')]:
        photon = json.loads((ROOT/'03-polarized-photon-evolution/anc/31'/(source+'-result.json')).read_text())
        assert -16*at_three(photon['sectors']['A:CF^3']) == sp.sympify(ref['direct'][tag])
    print('Spin-three table, all-N QCD moment and both photon projections verified.')


if __name__ == '__main__':
    check()
