"""Finite B2 convolutions in Papers 1 and 3 using the HPL evaluator from Paper 2."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.special import beta, expit, roots_legendre
import sympy as sp

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / '02-mixed-three-loop-matrix/anc/evaluator/src'))
from lux_xspace_input import form_bodies, parse_formula, zeta_values, HPLSystem, H, X


def kernels(path, prefix, nf):
    bodies = form_bodies(path)
    cf, ca, tf = 4 / 3, 3, 0.5
    colours = {'ACFCA': cf*ca, 'ACFTFNF': cf*tf*nf, 'ACF2': cf**2,
               'BCFTF': cf*tf, 'GCATF': ca*tf, 'GCFTF': cf*tf}
    terms = {key: value*zeta_values(parse_formula(bodies[prefix+key+'x']))
             for key, value in colours.items()}
    expressions = [sum(v for k,v in terms.items() if k.startswith(c)) for c in 'ABG']
    atoms = sorted(set().union(*(e.atoms(H) for e in expressions)), key=str)
    words = [tuple(map(int,h.args[0])) for h in atoms]
    system = HPLSystem(words)
    functions = sp.lambdify((X,*atoms), [e.evalf(18) for e in expressions], "numpy", cse=True)

    def evaluate(z):
        values = np.array([[row[w] for w in words] for row in map(system.values,z)])
        return np.array(functions(z,*values.T))

    return evaluate


def unpolarized(y):
    singlet = .6*y**(-1.3)*(1-y)**3.5*(1+5*y**.8)
    gluon = 1.6*y**(-1.3)*(1-y)**4.5*(1-.6*y**.3)
    return np.array([5*singlet/18, 10*singlet/9, 10*gluon/9])


def polarized(y):
    def fit(eta, a, b, slope=0.):
        norm = eta / (beta(a,1+b) + slope*beta(a+1,1+b))
        return norm*y**(a-1)*(1-y)**b*(1+slope*y)

    u = fit(.928,.239,3.031,27.64)
    d = fit(-.342,.128,4.055,44.26)
    sea = fit(-.066,.365,8.08)
    gluon = fit(.462,1.365,5.610)
    return np.array([(4*u+d)/9 + 4*sea/3, (u+d+6*sea)*2/3, gluon*2/3])


def convolve(x, evaluate, densities, order, upper):
    # z=expit(t), dz/z=(1-z)dt. The last panel covers the threshold logarithms.
    nodes, weights = roots_legendre(order)
    edges = np.linspace(np.log(x/(1-x)),upper,25)
    width = np.diff(edges)/2
    t = (edges[:-1,None]+width[:,None]*(1+nodes)).ravel()
    z = expit(t)
    integrand = evaluate(z)*densities(x/z)
    parts = integrand @ (expit(-t)*np.outer(width,weights).ravel())
    return x*np.array([parts[0]+parts[1],parts[2],parts.sum()])


def benchmark(folder, name, prefix, nf, alpha_s, densities):
    evaluate = kernels(folder/name,prefix,nf)
    factor = (alpha_s/(4*np.pi))**2 / (128*2*np.pi)
    rows = []
    for x in (.001,.01,.03,.1,.3,.5):
        low = factor*convolve(x,evaluate,densities,16,30.)
        high = factor*convolve(x,evaluate,densities,32,33.)
        delta = np.max(abs(high-low))
        assert np.isfinite(high).all() and delta < 2e-10, (x,low,high)
        rows.append([x,*high,delta])
    with (folder/'matching.csv').open('w',newline='') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(['x','quark','gluon','total','max_refinement'])
        writer.writerows(rows)


if __name__ == '__main__':
    benchmark(ROOT/'01-four-loop-gluon/anc','B2-x.frm','Btwo',4,.2,unpolarized)
    benchmark(ROOT/'03-polarized-photon-evolution/anc/matching','DB2-M-x.frm','DBtwo',3,.3,polarized)
