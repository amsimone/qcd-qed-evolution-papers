"""Read-only, bounded intake of the LUX all-N and x-space photon export."""

import ast
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import sympy as sp

from mvv_input import X, N, H, S, harmonic
def expand_word(word):
    output = []
    for a in word:
        a = int(a)
        output.extend((0,) * (abs(a) - 1) + (1 if a > 0 else -1,) if a else (0,))
    return tuple(output)

def __getattr__(name):
    # Real numerical APIs remain available when their optional dependencies
    # are installed. Exact parsing does not import them eagerly.
    import importlib
    modules = {'HPLSystem': 'hpl_numeric', 'NumericDistribution': 'numeric_kernels',
               'PhotonRowKernels': 'mixed_matrix_kernels', 'CONVENTION': 'mixed_matrix_kernels',
               'REQUIRED_PHOTON': 'mixed_matrix_kernels'}
    if name not in modules:
        raise AttributeError(name)
    value = getattr(importlib.import_module(modules[name]), name)
    globals()[name] = value
    return value


ROOT = Path(__file__).resolve().parents[1]
PACKET = ROOT/'external/lux-photon-row-xspace-v1'
REPORTS = PACKET/'reports/lux-photon-row-xspace-v1'
ZETAS = {f'z{k}': sp.Symbol(f'Z{k}') for k in range(2, 7)}
EXTRA_CONSTANTS = {name: sp.Symbol(name) for name in ('ln2', 'li4half', 'li5half', 'li6half', 's6', 'Sinf')}
SECTORS = {'gammaq_CF2': 'PACF2', 'gammaq_CFCA': 'PACFCA', 'gammaq_external_nf': 'PACFTFNF',
           'gammaq_internal_trace': 'PBCFTF', 'gammag_CF': 'PGCFTF', 'gammag_CA': 'PGCATF'}


def parse_formula(text, extra=None):
    """FORM arithmetic, harmonic functions and named constants only."""
    if not isinstance(text, str) or len(text) > 250000:
        raise ValueError('Invalid formula length')
    text = text.replace('[1-x]', '(1-x)').replace('[1+x]', '(1+x)').replace('^', '**')
    tree = ast.parse(' '.join(text.split()), mode='eval')
    names = {'x': X, 'N': N, 'R': sp.Tuple(), **ZETAS, **EXTRA_CONSTANTS, **(extra or {})}
    def walk(node):
        if isinstance(node, ast.Expression): return walk(node.body)
        if isinstance(node, ast.Constant) and type(node.value) is int: return sp.Integer(node.value)
        if isinstance(node, ast.Name) and node.id in names: return names[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = walk(node.operand); return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp):
            a, b = walk(node.left), walk(node.right)
            if isinstance(node.op, ast.Add): return a+b
            if isinstance(node.op, ast.Sub): return a-b
            if isinstance(node.op, ast.Mult): return a*b
            if isinstance(node.op, ast.Div) and b != 0: return a/b
            if isinstance(node.op, ast.Pow) and b.is_Integer and -32 <= b <= 32: return a**b
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
            args = [walk(a) for a in node.args]
            if node.func.id == 'R' and all(a.is_Integer for a in args): return sp.Tuple(*args)
            if node.func.id == 'den' and len(args) == 1: return 1/args[0]
            if node.func.id in ('H', 'S') and len(args) == 2 and isinstance(args[0], sp.Tuple):
                indices = tuple(map(int, args[0]))
                if not all(abs(a) <= 6 and (node.func.id == 'H' or a != 0) for a in indices):
                    raise ValueError('Invalid harmonic indices')
                if sum(abs(a) if a else 1 for a in indices) > 6: raise ValueError('Harmonic weight too large')
                if node.func.id == 'H':
                    if args[1] not in (X, sp.S.One): raise ValueError('Unexpected HPL argument')
                    return H(sp.Tuple(*expand_word(indices)), args[1])
                shift = sp.expand(args[1]-N)
                if not shift.is_Integer or abs(shift) > 3: raise ValueError('Unexpected harmonic-sum shift')
                return S(sp.Tuple(*indices), args[1]) if indices else sp.S.One
        raise ValueError('Unsupported exported formula syntax: '+ast.dump(node))
    return walk(tree)


def form_bodies(path):
    text = '\n'.join(line for line in Path(path).read_text().splitlines() if not line.startswith('*'))
    return dict(re.findall(r'\bL\s+([A-Za-z0-9_]+)\s*=\s*(.*?);', text, re.S))


def zeta_values(expression):
    return expression.xreplace({symbol: sp.zeta(int(name[1:])) for name, symbol in ZETAS.items()})


@lru_cache(None)
def raw_expressions(space):
    suffix = {'x': 'x', 'N': 'N'}[space]
    bodies = form_bodies(REPORTS/f'Pgamma21-{space}.frm')
    return {name: parse_formula(bodies[tag+suffix]) for name, tag in SECTORS.items()}


@lru_cache(None)
def shifted_harmonic(indices, shift):
    if not indices: return sp.S.One
    if shift == 0: return S(sp.Tuple(*indices), N)
    a = indices[0]
    if shift > 0:
        sign = -1 if a < 0 and shift % 2 else 1
        return shifted_harmonic(indices, shift-1)+sign*shifted_harmonic(indices[1:], shift)/(N+shift)**abs(a)
    sign = -1 if a < 0 and (shift+1) % 2 else 1
    return shifted_harmonic(indices, shift+1)-sign*shifted_harmonic(indices[1:], shift+1)/(N+shift+1)**abs(a)


@lru_cache(None)
def signed_stuffle(a, b):
    if not a: return {b: 1}
    if not b: return {a: 1}
    result = defaultdict(int)
    for idx, c in signed_stuffle(a[1:], b).items(): result[(a[0],)+idx] += c
    for idx, c in signed_stuffle(a, b[1:]).items(): result[(b[0],)+idx] += c
    merged = (1 if a[0]*b[0] > 0 else -1)*(abs(a[0])+abs(b[0]))
    for idx, c in signed_stuffle(a[1:], b[1:]).items(): result[(merged,)+idx] -= c
    return dict(result)


def all_N_residual(expression):
    """Exact QQ(N) zero after even-branch shifts and signed weak stuffles."""
    expression = expression.replace(lambda f: f.func == S,
        lambda f: shifted_harmonic(tuple(map(int, f.args[0])), int(sp.expand(f.args[1]-N))))
    expression = sp.expand(expression).subs({ZETAS['z4']: sp.Rational(2, 5)*ZETAS['z2']**2,
                                           ZETAS['z6']: sp.Rational(8, 35)*ZETAS['z2']**3})
    constants = tuple(ZETAS.values())+tuple(EXTRA_CONSTANTS.values())
    domain = sp.QQ.frac_field(N); result = defaultdict(lambda: domain.zero)
    for term in sp.Add.make_args(sp.expand(expression)):
        powers = term.as_powers_dict(); scalar = term; product = {(): 1}
        const_powers = tuple(int(powers.get(c, 0)) for c in constants)
        for c, p in zip(constants, const_powers): scalar /= c**p
        for atom, power in powers.items():
            if atom.func != S: continue
            if not power.is_Integer or power < 0: raise ValueError('Invalid harmonic product')
            scalar /= atom**power; idx = tuple(map(int, atom.args[0]))
            for _ in range(int(power)):
                output = defaultdict(int)
                for word, coefficient in product.items():
                    for combined, weight in signed_stuffle(word, idx).items(): output[combined] += coefficient*weight
                product = dict(output)
        coefficient = domain.from_sympy(sp.cancel(scalar))
        for idx, weight in product.items(): result[(const_powers, idx)] += coefficient*weight
    return {str(key): str(value) for key, value in result.items() if value}


def all_N_moment(name, n):
    if not isinstance(n, int) or n < 4 or n % 2:
        raise ValueError('Use even N>=4; N=2 is controlled by the separate removable-pole moment packet')
    expression = raw_expressions('N')[name].subs(N, n)
    expression = expression.replace(lambda f: f.func == S,
                                    lambda f: harmonic(tuple(map(int, f.args[0])), int(f.args[1])))
    return sp.simplify(zeta_values(expression))


def normalize_hpls(expression):
    return expression.replace(lambda f: f.func == H,
                              lambda f: H(sp.Tuple(*expand_word(tuple(f.args[0]))), f.args[1]))


def zero_in_QQx(expression):
    atoms = sorted(expression.atoms(H), key=str)+list(ZETAS.values())
    poly = sp.Poly(sp.expand(expression), *atoms, domain=sp.QQ.frac_field(X))
    return poly.is_zero


class LuxPhotonXEvaluator:
    def __init__(self, rtol=3e-13, atol=2e-14, require_checked=True):
        if require_checked:
            path = ROOT/'results/lux_photon_row_xspace_intake.json'; report = json.loads(path.read_text())
            if report.get('status') != 'LUX_all_N_xspace_packet_replayed_and_checked':
                raise ValueError('A checked all-N/x-space LUX intake is required')
            for fn, digest in report['input_sha256'].items():
                p = Path(fn); p = p if p.is_absolute() else ROOT/p
                if hashlib.sha256(p.read_bytes()).hexdigest() != digest: raise ValueError('Stale LUX x-space input: '+fn)
        expressions = {key: zeta_values(expr) for key, expr in raw_expressions('x').items()}
        self.hpls = sorted(set().union(*(e.atoms(H) for e in expressions.values())), key=str)
        self.hpl = __getattr__('HPLSystem')([tuple(h.args[0]) for h in self.hpls], rtol=rtol, atol=atol)
        variables = sp.symbols(f'h0:{len(self.hpls)}'); self.functions = {}
        for name, expr in expressions.items():
            expr = expr.xreplace({z: sp.Float(z.evalf(18), 18) for z in expr.atoms(sp.zeta)})
            self.functions[name] = sp.lambdify((X, *variables), expr.xreplace(dict(zip(self.hpls, variables))), 'numpy', cse=True)
        self.last_x = None

    def values(self, x):
        if self.last_x != x:
            hs = self.hpl.values(x); args = [hs[expand_word(tuple(h.args[0]))] for h in self.hpls]
            self.last_values = {key: float(fn(x, *args)) for key, fn in self.functions.items()}
            self.last_x = x
        return self.last_values

    def distribution(self, name):
        if name not in self.functions: raise ValueError('Unknown LUX photon component')
        return __getattr__('NumericDistribution')(lambda x: self.values(x)[name], 0.0, 0.0)

    def photon_row(self):
        PhotonRowKernels = __getattr__('PhotonRowKernels')
        REQUIRED_PHOTON = __getattr__('REQUIRED_PHOTON')
        CONVENTION = __getattr__('CONVENTION')
        return PhotonRowKernels({key: self.distribution(key) for key in REQUIRED_PHOTON}, CONVENTION,
                                'Pinned LUX all-N/x-space packet; checked by lux_photon_row_xspace_intake.json')
