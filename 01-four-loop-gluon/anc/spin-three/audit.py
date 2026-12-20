"""Verify the reductions in reductions.zip, without a local FORM installation."""
import hashlib
import json
import re
from zipfile import ZipFile

import sympy as sp
from replay import ROOT, expr, ep, poles, replay


def sha(data):
    return hashlib.sha256(data).hexdigest()


def parse(data):
    # Terminal FORM output is a short, flat Laurent polynomial.
    value, = re.findall(rb'\bF\s*=([^;]*);',data)
    text = b''.join(value.split()).decode()
    assert re.fullmatch(r'(?:[0-9+*/^\-]|ep|z[2-7])+',text)
    return expr(text.replace('^','**'))


def audit(archive, data):
    single = 'runs/spin3-pilot-v1/'
    grouped = 'runs/spin3-production-v1/'
    lower = 'reports/spin3-pilot-v1/'
    read = archive.read
    assert archive.testzip() is None
    assert len(set(archive.namelist())) == len(archive.namelist())

    def individual(rec):
        for part in ('trace','reduction'):
            meta = rec[part]
            path = single+meta['log']
            source = read(path[:-4]+'.frm')
            assert source.startswith(b'#-\n') and sha(source[3:]) == meta['input']
            log = read(path)
            assert sha(log) == meta['output']
        return parse(log)

    for kind, counts in [('q',(3,20,158)), ('g',(1,4,30))]:
        for n,count in enumerate(counts,1):
            info = json.loads(read(lower+kind+str(n)+'.json'))
            assert len(info['graphs']) == count
            total = 0
            for i,rec in enumerate(info['graphs']):
                value = individual(rec)
                assert i == rec.get('ordering',i) and value == expr(rec['value'])
                total += value
            assert expr(total) == expr(info['bare']) == expr(data[kind][n])
    print('Lower-order FORM sums verified.')
    refs = json.loads(read(lower+'subtraction.json'))
    assert data['predicted_higher_poles'] == refs['required_bare_gq_poles']
    assert data['Z_NS'] == refs['Z_NS']
    pilots = json.loads(read(lower+'sample.json'))['cases'] + [json.loads(read(grouped+'crossed.json'))]
    by_id = {p['index']:p for p in pilots}
    assert sorted(by_id) == [0,36,96,292]
    # The grouped decks factor out the common d-dimensional denominator.
    # Check by multiplication to avoid using the production series division.
    d = 4-2*ep
    denom = -4*(d+1)*(d-1)*(d-2)*(d-3)
    seen = set()
    for group in data['groups']:
        name = group['source']
        assert name not in seen
        seen.add(name)
        ids = [c['id'] for c in group['classes']]
        weights = [len(c['members']) for c in group['classes']]
        value = expr(group['weighted_poles'])
        if name.startswith('pilot-'):
            i, = ids
            assert name == 'pilot-%03d'%i
            rec = by_id[i]
            assert rec['pairs'] == group['classes'][0]['pairs']
            assert rec['marked'] == group['classes'][0]['mark']
            assert value == weights[0]*individual(rec)
            prefix = single
        else:
            prefix = grouped+name+'/'
            record = json.loads(read(prefix+'result.json'))
            assert ids == record['indices'] and weights == record['multiplicities']
            assert value == expr(record['bare'])
            raw = parse(read(prefix+'reduce.log'))
            assert expr(raw-poles(denom*value)) == 0, name
        for file,digest in group['hashes'].items():
            assert sha(read(prefix+file)) == digest
    assert len(seen) == 51
    print('All 51 four-loop reduction records verified.')
    return replay(data)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    data = json.loads((ROOT/'bare-inputs.json').read_text())
    with ZipFile(ROOT/'reductions.zip') as archive:
        answer = audit(archive,data)
    comparison = json.loads((ROOT/'comparison.json').read_text())
    assert comparison['direct'] == answer
    for tag,suffix in [('M',''),('Larin','_Larin')]:
        assert expr(answer[tag]) == expr(comparison['DIS'+suffix])
    print('Both direct moments agree with the DIS values.')
