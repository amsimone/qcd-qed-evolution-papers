"""Replay the spin-three Abelian subtraction and higher-pole checks (SymPy)."""
import json
from pathlib import Path
import sympy as sp

ep, z2, z3, z4, z5 = sp.symbols('ep z2 z3 z4 z5')
ROOT = Path(__file__).resolve().parent


def expr(x):
    return sp.expand(sp.sympify(x).subs(z2**2, 5*z4/2))


def poles(x):
    return sum(expr(x).coeff(ep, -j)/ep**j for j in range(1, 5))


def enumerate_graphs():
    """Open a line at the first free position. Disallow a cut with no open line."""
    def walk(pos, open_lines, edges):
        if pos == 8:
            if not open_lines:
                yield tuple(sorted(edges))
            return
        if pos and not open_lines:
            return
        if len(edges) + len(open_lines) < 4:
            yield from walk(pos+1, open_lines+(pos,), edges)
        for i in open_lines:
            yield from walk(pos+1, tuple(j for j in open_lines if j!=i), edges+((i,pos),))

    return [(p,m) for p in sorted(walk(0,(),())) for m in range(4)]


def reflect(pairing, mark):
    rev = [(7-b,7-a) for a,b in pairing]
    return tuple(sorted(rev)), sorted(rev).index(rev[mark])


def accumulate(groups):
    graphs = enumerate_graphs()
    assert len(graphs) == len(set(graphs)) == 296
    full, reps, bare = [], [], 0
    for group in groups:
        for rec in group['classes']:
            i = rec['id']
            p,m = graphs[i]
            assert p == tuple(map(tuple,rec['pairs'])) and m == rec['mark']
            orbit = sorted({i, graphs.index(reflect(p,m))})
            assert i == orbit[0] and orbit == rec['members']
            reps.append(i)
            full.extend(orbit)
        # Each group coefficient includes its reflection multiplicities.
        value = expr(group['weighted_poles'])
        assert expr(value - poles(value)) == 0
        bare += value
    assert len(reps) == len(set(reps)) == 161
    assert sorted(full) == list(range(296))
    return expr(bare)


def renormalize(q, g, z_finite):
    """Minimal subtraction with the external quark field applied first.

    Convention d=4-2 ep, gamma=-M[P]. Only CF^L, hence beta=0 and Zgg=1.
    """
    # Feynman-gauge field renormalization from 2302.00022, App. D.
    field = [1, -1/ep, 1/(2*ep**2) + 3/(4*ep),
             -1/(6*ep**3) - 3/(4*ep**2) - 1/(2*ep)]

    def dress(f):
        return [expr(sum(z*f[i-j] for j,z in enumerate(field[:i+1]))) for i in range(len(f))]

    q, g = dress(q), dress(g)
    assert q[0] == 1 and g[0] == 0
    zq, zg = [1], [0]
    for n in range(1,4):
        zq.append(-poles(sum(zq[j]*q[n-j] for j in range(n))))
    for n in range(1,5):
        zg.append(-poles(g[n]+sum(zg[j]*q[n-j] for j in range(1,n))))
    gammas = []
    for z in [zq, zg]:
        gamma = [0]
        for n in range(1,len(z)):
            gamma.append(n*sp.expand(z[n]).coeff(ep,-1))
            test = expr(n*ep*z[n]-sum(gamma[j]*zq[n-j] for j in range(1,n+1)))
            if test != 0:
                raise ValueError(f'Pole recurrence failed at loop {n}: {test}')
        gammas.append(gamma)
    # M quark finite factor through three loops, gluon unchanged.
    m = [0]
    for n in range(1,5):
        m.append(expr(gammas[1][n]-sum(m[j]*z_finite[n-j] for j in range(1,n))))
    assert gammas[0][1:] == [sp.Rational(25,6), -sp.Rational(2035,432), 110*z3/3-sp.Rational(244505,15552)]
    assert m[1:4] == [-sp.Rational(5,6), sp.Rational(2675,432), -40*z3/3-sp.Rational(139945,7776)]
    return gammas[1][4], m[4]


def replay(data):
    bare = accumulate(data['groups'])
    q, g, z = [[expr(v) for v in data[k]] for k in ('q','g','Z_NS')]
    for j in (4,3,2):
        assert bare.coeff(ep,-j) == expr(data['predicted_higher_poles'][str(j)])
    larin, standard = renormalize(q,g+[bare],z)
    return dict(bare=str(bare), Larin=str(larin), M=str(standard))


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to enable the verification checks.')
    result = replay(json.loads((ROOT/'bare-inputs.json').read_text()))
    print('All 296 diagrams counted once. Lower orders and higher poles verified.')
    for tag,value in result.items():
        print(tag,value)
    comparison = ROOT/'comparison.json'
    if comparison.exists():
        ref = json.loads(comparison.read_text())
        assert ref['direct'] == result
        for scheme,suffix in [('Larin','_Larin'),('M','')]:
            delta=expr(result[scheme])-expr(ref['DIS'+suffix])
            assert delta == expr(ref['difference'+suffix]) == 0
            print('Direct minus DIS',scheme,delta)


if __name__ == '__main__':
    main()
