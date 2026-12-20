"""Compare the manuscripts' numerical and moment tables with their input records."""
import csv
from decimal import Decimal
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent
ONE, TWO, THREE = [next(ROOT.glob(f'0{i}-*')) for i in (1, 2, 3)]


def read(path):
    return json.loads(path.read_text())


def table(path, label=None):
    text = path.read_text()
    if label:
        text = text.split(r'\label{tab:'+label+'}')[0]
        assert r'\label{tab:'+label+'}' in path.read_text(), label
    body = text.rsplit(r'\midrule', 1)[1].split(r'\bottomrule')[0]
    rows = body.replace('$', '').replace(r'\(', '').replace(r'\)', '').split(r'\\')
    return [[cell.strip() for cell in row.split('&')] for row in rows if '&' in row]


def paired(rows, records):
    records = list(records)
    assert len(rows) == len(records), (len(rows), len(records))
    return zip(rows, records)


def compare(actual, expected):
    assert len(actual) == len(expected), (actual, expected)
    for cell, value in zip(actual, expected):
        cell = re.sub(r'\\times10\^\{(-?\d+)\}', r'e\1', cell)
        if cell == '0':
            assert Decimal(cell) == Decimal(str(value)), (cell, value)
        else:
            precision = Decimal(cell).as_tuple().exponent
            assert Decimal(str(value)).quantize(Decimal(1).scaleb(precision)) == Decimal(cell), (cell, value)


def check_csv(rows, path, scale):
    with path.open() as stream:
        data = {float(row[0]): list(map(float, row[1:])) for row in list(csv.reader(stream))[1:]}
    for row in rows:
        x = float(row[0].replace(r'3\,10^{-4}', '3e-4').replace('10^{-4}', '1e-4')
                  .replace('10^{-3}', '1e-3').replace('10^{-2}', '1e-2'))
        compare(row[1:], [scale*v for v in data[x][:len(row)-1]])


def exact(cell, target):
    text = cell.replace(r'\zeta_', 'Z').replace(' ', '')
    text = re.sub(r'\\t?frac\{([^{}]+)\}\{([^{}]+)\}',r'((\1)/(\2))',text)
    text = re.sub(r'(?<=[0-9)])Z', '*Z', text)
    assert re.fullmatch(r'[-0-9+*/()Z^]+', text), cell
    assert sp.expand(sp.sympify(text)-sp.sympify(target)) == 0, (cell, target)


def spin_table(rows, values):
    seen = set()
    for source, colour, cell in rows:
        if source:
            channel = source.split('^')[0].replace('_','').replace('H','G')
        colour = colour.replace('C_', 'C').replace('T_F','TF').replace('n_f','NF').replace(' ','*')
        if channel in ('Dg','Dq'):
            colour = 'D33/NA' if channel == 'Dg' else 'D33/NC'
        key = channel+':'+colour
        exact(cell, values[key])
        seen.add(key)
    assert seen == values.keys()


def printed_diagonal(path):
    """Read the two colour polynomials as typeset, with d^abc d^abc = 16 D33."""
    tex = re.search(r'b_3\^\\gamma\s*&=(.*?)\.', path.read_text(), re.S)[1]
    tex = re.sub(r'\\(?:left|right|bigg|notag|quad|\\)|\s|&', '', tex)
    tex = re.sub(r'\\frac\{(\d+)\}\{(\d+)\}', r'(\1/\2)', tex)
    tex = tex.replace('[', '(').replace(']', ')')
    for token, name in [(r'\CF', 'CF'), (r'\CA', 'CA'), ('T_F', 'TF'), ('n_f', 'NF'),
                        ('N_c', 'dR'), ('E_2', 'sum_e2'), ('E_1^2', 'sum_e_sq'),
                        ('D_{33}', 'dabc2/16'), (r'\zeta_3', 'Z3')]:
        tex = tex.replace(token, '('+name+')')
    return sp.sympify(re.sub(r'(?<=[0-9)])\(', '*(', tex))


def photon_diagonal():
    data = read(ONE/'anc/pgammagamma.json')
    assert data == read(THREE/'anc/pgammagamma.json')
    general = sp.sympify(data['generic']['(3,1)'])
    assert sp.expand(printed_diagonal(ONE/'row.tex')-general) == 0
    for scheme in ('larin', 'M'):
        src = (THREE/f'anc/31/DPgamma31-{scheme}-N.frm').read_text()
        expr = re.search(r'L DPgamgam31N\s*=\s*([^;]+);', src)[1]
        form = sp.sympify(expr, locals={key:sp.sympify(value) for key,value in
                          {'NC':'dR', 'SQ2':'sum_e2', 'E1':'e1', 'z3':'Z3', 'D33':'dabc2/16'}.items()})
        assert sp.expand(form-general.subs('sum_e_sq',sp.Symbol('e1')**2)) == 0, scheme

    colours = dict(CF=sp.Rational(4,3), CA=3, TF=sp.Rational(1,2), dR=3, dabc2=sp.Rational(40,3))
    assert sp.expand(general.subs(colours)-printed_diagonal(THREE/'paper.tex')) == 0
    charges = [sp.Rational(q,3) for q in (2,-1,-1,2,-1,2)]
    for order in ('(0,1)', '(1,1)', '(2,1)', '(3,1)'):
        su3 = sp.sympify(data['generic'][order]).subs(colours)
        record = data['SU3'][order]
        split = sum(sp.Symbol(k)*sp.sympify(record[k+'_coefficient']) for k in ('sum_e2','sum_e_sq'))
        assert sp.expand(su3-split) == 0, order
        for n in range(3,7):
            q = charges[:n]
            b = su3.subs(dict(NF=n, sum_e2=sum(x*x for x in q), sum_e_sq=sum(q)**2))
            row = record[f'nf={n}']
            assert sp.expand(b-sp.sympify(row['exact'])) == 0, (order,n)
            assert abs(float(b.subs('Z3',sp.zeta(3)))-row['value']) < 1e-13, (order,n)
    exact((THREE/'paper.tex').read_text().split(r'b_3^\gamma=')[1].split(r'\)')[0],
          data['SU3']['(3,1)']['nf=3']['exact'])


def gluon():
    anc = ONE/'anc'
    spin_table(table(ONE/'spin.tex'),read(anc/'n2-result.json')['sectors'])
    check_csv(table(ONE/'conversion.tex','matching'),anc/'matching.csv',1e6)
    check_csv(table(ONE/'paper.tex','gg-refit'),anc/'refit-shifts.csv',1e6)
    sizes = read(anc/'reports/lux-note-v2/additional-checks.json')['checks']['moment_fraction']['rows']
    for cells, row in paired(table(ONE/'size-table.tex'),sizes):
        compare(cells,[row[k] for k in ('N','CF4_part_SU3','full_nf4','ratio_nf3','ratio_nf4','ratio_nf5')])
    pol = read(anc/'reports/lux-note-v3/polarized-checks.json')['form_file_values']['values']
    for cells in table(ONE/'pol-table.tex'):
        for n, stripped, dressed in (cells[:3],cells[3:]):
            if n:
                value = 4.5 if n=='1' else pol[n]['numeric']
                compare([stripped,dressed],[value,value*(4/3)**4])
    numeric = read(anc/'quark-quadrature.json')['independent_numerical_moments']
    for cells, row in paired(table(ONE/'numeric-table.tex'),numeric):
        compare(cells,[row['N'],row['P_moment'],row['absolute_error']])
    source = (ONE/'paper.tex').read_text()
    moments = read(anc/'gg_moments.json')
    compare(re.findall(r'\$(-?\d+\.\d+)\$',source.split('$N$ & 24 & 26 & 28')[1].split(r'\bottomrule')[0]),
            [moments[str(n)]['total'] for n in (24,26,28)])
    regular = read(anc/'values.json')
    grid = dict(zip(map(float,regular['x']),regular['P_gg3_CF3nf_regular']))
    compare(re.findall(r'\$(-?\d+\.\d+)\$',source.split('$8H_2(x)$')[1].split(r'\bottomrule')[0]),
            [grid[x] for x in (.001,.01,.1,.5,.99)])


def mixed():
    anc = TWO/'anc'
    data = read(anc/'mixed_matrix_photon_exact_validation_v1.json')
    matrix = next(m['numeric_matrix'] for m in data['physical_even_moment_checks'] if m['N']==2)
    for cells, row in paired(table(TWO/'matrix.tex'),matrix):
        compare(cells[1:],row)
    with (anc/'comparison.csv').open() as stream:
        for cells, row in paired(table(TWO/'comparison.tex'),csv.DictReader(stream)):
            x, q, _, g, _, dq, dg = map(float,row.values())
            compare(cells,[x,q,dq,x*g,x*dg])
    for col, name in enumerate(('quark','gluon'),1):
        controls = read(next(anc.glob('incoming_photon_'+name+'_CFCA*.json')))['six_published_moment_controls']
        for cells, control in paired(table(TWO/'moments.tex'),controls):
            assert int(cells[0]) == control['N']
            exact(cells[col], next(v for k,v in control.items() if k.startswith('P21_')))
    rows = subprocess.check_output([sys.executable,anc/'evaluator/spin2_benchmark.py'],text=True).splitlines()
    for cells, row in paired(table(TWO/'paper.tex','spin2evolution'),csv.reader(rows[1:-1])):
        compare(cells[1:],row[1:])
    fitted = anc/'evaluator/results'
    data = np.genfromtxt(fitted/'fitted_benchmark.csv', delimiter=',', names=True)
    info = read(fitted/'fitted_benchmark.json')
    assert np.all(np.diff(data['x']) > 0)
    assert all(np.isfinite(data[name]).all() for name in data.dtype.names)
    assert np.all(data['photon'] < 0) and np.all(data['u'] > 0)
    for prefix, key in [('refine_', 'max_abs_quadrature_change'),
                        ('pchip_', 'max_abs_interpolation_change')]:
        assert np.allclose(info[key], [max(abs(data[prefix+p])) for p in info['partons']],
                           rtol=1e-12, atol=0)
    source = (TWO/'fitted-slopes.tex').read_text()
    cells = re.search(r'are respectively \$\(([^)]+)\)\\times10\^\{-6\}\$', source)[1]
    row = data[data['x'] == .01].item()
    columns = dict(zip(data.dtype.names, row))
    compare(cells.replace(r'\,', '').split(','),
            [1e6*columns[k] for k in ('photon','g','u','d')])
    grids = read(anc/'evaluator/results/xspace_benchmark.json')
    lo, hi = grids['400'], grids['800']
    assert np.allclose(lo['x'],hi['x'][1::2],rtol=1e-12,atol=0)
    assert np.max(abs(np.array(hi['delta_xf'])[:,1::2]-lo['delta_xf'])) < 7.2e-10
    assert abs(hi['momentum']-1)<4.55e-8
    assert np.max(abs(np.array(hi['valence'])-[2,1,0,0,0])) < 3.4e-7
    spin = np.array([float(row[-1])*1e-6 for row in csv.reader(rows[1:-1])])
    assert np.max(abs(spin-hi['momentum_shift'])) < 2.1e-12
    with tempfile.TemporaryDirectory() as tmp:
        for path in anc.glob('incoming_photon*.json'):
            shutil.copy(path,tmp)
        subprocess.run([sys.executable,anc/'coefficients.py'],cwd=tmp,check=True)
        assert (Path(tmp)/'coefficients.tex').read_text() == (TWO/'coefficients.tex').read_text()


def gluon_benchmark(anc, source):
    lower = read(anc/'21/alln-result.json')['moments']['3']
    upper = read(anc/'31/gluon-moments.json')['3']
    zeta = {f'Z{i}': sp.zeta(i) for i in range(2,7)}
    for nf,*cells in table(source,'benchmark'):
        n = int(nf)
        e2 = sp.Rational({3:6,4:10,5:11}[n],9)
        e1sq = sp.Rational({3:0,4:4,5:1}[n],9)
        colours = dict(CF=sp.Rational(4,3),CA=3,TF=sp.S.Half,NF=n)

        def connected(data):
            return e2*sum(sp.sympify(key[2:],locals=colours)*sp.sympify(value,locals=zeta)
                          for key,value in data.items() if key.startswith('G:'))

        disc = e1sq*sp.Rational(5,48)*sp.sympify(upper['Dg:D33/NA'],locals=zeta)
        born = -e2/2*sp.sympify('10*(1/3-1/4)+2*(-5/9+1/16)+4*(1/27+1/64)')
        compare(cells,[v.evalf(20) for v in (born,connected(lower),connected(upper)+disc,disc)])

    t, ell = sp.symbols('t ell')
    rows = table(source,'gluon-endpoints')
    assert len(rows)==6
    formulas = source.read_text().split('The disconnected coefficients are')[1].split(r'\end{align*}')[0]
    for colour,*entries in rows:
        name = re.sub(r'[_^ ]','',colour).replace('nf','NF')
        if '33' in name:
            name = 'Dg'
        else:
            name = 'G'+name
        checks = read(anc/f'31/DPh31{name}.json')['checks']
        for power, (entry, end) in enumerate(zip(entries,('small_x','large_x'))):
            poly = sp.Poly(sp.sympify(checks[end]['expression']),t,ell)
            (pt,pl), coeff = min(poly.terms(), key=lambda pair:(pair[0][0],-pair[0][1]))
            assert pt==power
            suffix = f'L_{power}' + (f'^{pl}' if pl>1 else '')
            assert entry.endswith(suffix)
            cell = entry[:-len(suffix)].strip()
            if name=='Dg':
                assert cell == f'c_{power}'
                cell = formulas.split(cell+'&=')[1].split(',')[0].split('.')[0].strip()
                cell = cell.replace('\n','').replace('16(','16*(')
            exact(cell,coeff)


def connected_ratio(anc, source):
    from polarized_predictions import moment

    ratio = anc/'connected-ratio'
    spin_one = read(ratio/'spin-one.json')
    result = read(ratio/'connected-ratio.json')
    inverse = read(ratio/'x-checks.json')
    expected = spin_one['continued']
    assert spin_one['all_poles_cancel'] and spin_one['integrals_agree']
    assert expected.keys() == inverse.keys() == result['sectors'].keys()
    assert result['checks']['ratio_Larin_minus_M_known'] == '0 in all three colours'
    z2, z4 = sp.symbols('Z2 Z4')
    for colour, cell in table(source, 'ratio-spin-one'):
        key = colour.replace('C_', 'C').replace('T_F', 'TF').replace('n_f', 'NF')
        key = re.sub(r'(?<!^)(?=CF|CA|TF|NF)', '*', key)
        exact(cell, expected[key])
    for key, rows in result['sectors'].items():
        check = inverse[key]
        assert check['all_N_forward_inverse_residual'] == '0'
        assert all(value == '0' for value in check['distribution_and_boundary_residuals'])
        assert sp.expand(sp.sympify(check['first_moment']).subs(z2**2, 5*z4/2)
                         - sp.sympify(expected[key])) == 0
        for n, target in result['moments'][key].items():
            value = sum(v * (1 if k == 'rational' else sp.Symbol(k))
                        for k, v in moment(rows, int(n)).items())
            assert sp.expand(value - sp.sympify(target)) == 0


def polarized():
    anc = THREE/'anc'
    subprocess.run([sys.executable, '-B', anc/'check_conversion.py'], check=True)
    isovector = read(anc/'31/bb10-isovector.json')['values']
    rows = table(THREE/'paper.tex','isovector')
    assert len(rows) == 6
    for x, *values in rows:
        compare(values, [1e4*v for v in isovector[x]])
    source = THREE/'paper.tex'
    connected_ratio(anc, THREE/'connected-ratio.tex')
    gluon_benchmark(anc, source)
    spin_table(table(source,'spinone'),read(anc/'21/first-moments.json'))
    first = read(anc/'31/spin-one.json')['M']
    spin_table(table(source,'quark-first'), {k:v for k,v in first.items() if k.startswith(('A:','B:','Dq:'))})
    check_csv(table(source,'polmatch'),anc/'matching/matching.csv',1e6)
    bb10 = read(anc/'31/bb10-photon-source.json')['values']
    for x,*cells in table(source,'bb10-quarks'):
        compare(cells,[1e4*bb10[x][k]['2'] for k in ('quark','gluon','total')])
    target = read(anc/'odd-predictions.json')
    for n,*cells in table(source,'oddmom'):
        compare(cells,[target[n][k]['total'] for k in ('gq','gg')])
    sectors = read(anc/'31/quark-x-checks.json')
    assert len(sectors)==10
    for k, record in sectors.items():
        assert record['all_N_forward_inverse_residual']=='0'
        zetas = {f'Z{i}':sp.zeta(i) for i in range(2,7)}
        assert sp.expand(sp.sympify(record['first_moment'],locals=zetas)
                         -sp.sympify(read(anc/'31/spin-one.json')['Larin'][k],locals=zetas))==0
    assert all(v['large_x']['expression']=='0' for k,v in sectors.items() if k.startswith('B:'))
    t, ell = sp.symbols('t ell')
    for end,degree,value in [('small_x',6,-sp.Rational(67,1080)),('large_x',5,-sp.Rational(1,12))]:
        poly = sp.Poly(sp.sympify(sectors['A:CF^3'][end]['expression']).subs(t,0),ell)
        assert poly.degree()==degree and poly.LC()==value, (end,poly.LC())
    matching = read(anc/'matching/polarized-B2.json')
    assert len(matching['boundary'])==6 and all(matching['boundary'].values())
    inversion = read(anc/'matching/matching-x-checks.json')
    assert inversion.keys()==matching['M'].keys() and len(inversion)==6
    for row in [*inversion.values(),*sectors.values()]:
        assert row['all_N_forward_inverse_residual']=='0'
        assert set(row['distribution_and_boundary_residuals'])=={'0'}
    threshold = read(ONE/'anc/reports/lux-polarized-v1/xspace-and-endpoints.json')['large_x']
    assert sp.expand(16*sp.sympify(sectors['A:CF^3']['large_x']['expression'])
                     -sp.sympify(threshold['expression']))==0


if __name__ == '__main__':
    subprocess.run([sys.executable, '-B', ONE/'anc/spin-three/check_release.py'], check=True)
    for check in (photon_diagonal,gluon,mixed,polarized):
        check()
        print(check.__name__, 'tables verified')
