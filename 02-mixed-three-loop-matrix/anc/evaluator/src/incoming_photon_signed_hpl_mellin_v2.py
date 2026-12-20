"""Exact Mellin transforms and triangular inversion for Laurent-polynomial HPL kernels.

M_N[H_0v]=(H_0v(1)-M_N[H_v])/N,
M_N[H_1v]=sum_(k=1)^N M_k[H_v]/N,
M_N[H_-1v]=((1-(-1)^N)H_-1v(1)-(-1)^N sum (-1)^k M_k[H_v])/N.
These integration-by-parts identities introduce no fitted moment data.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import product
import sympy as sp
from mvv_input import N, S, THETA, DELTA

Z2, Z3, LN2, LI4 = sp.symbols('Z2 Z3 ln2 li4half')
X = sp.Symbol('x')
CONSTANT_ENV = {'z2': Z2, 'z3': Z3, 'Z2': Z2, 'Z3': Z3,
                'ln2': LN2, 'li4half': LI4, 'x': X, 'N': N,
                'S': S, 'theta': THETA, 'delta': DELTA, 'harmonic': sp.harmonic}


def signed_merge(a, b):
    return (1 if a*b > 0 else -1)*(abs(a)+abs(b))


@lru_cache(None)
def stuffle(a, b):
    if not a: return {b: sp.S.One}
    if not b: return {a: sp.S.One}
    out = defaultdict(lambda: sp.S.Zero)
    for w, c in stuffle(a[1:], b).items(): out[(a[0],)+w] += c
    for w, c in stuffle(a, b[1:]).items(): out[(b[0],)+w] += c
    for w, c in stuffle(a[1:], b[1:]).items(): out[(signed_merge(a[0], b[0]),)+w] -= c
    return dict(out)


@lru_cache(None)
def shifted_sum(indices, shift):
    if not indices: return {(): sp.S.One}
    out = defaultdict(lambda: sp.S.Zero); out[indices] = sp.S.One
    a, tail = indices[0], indices[1:]
    sign = 1 if a > 0 else -1
    steps = range(1, shift+1) if shift >= 0 else range(shift+1, 1)
    for j in steps:
        factor = sp.Integer(sign)**j/(N+j)**abs(a)*(1 if shift >= 0 else -1)
        for w, c in shifted_sum(tail, j).items(): out[w] += factor*c
    return {w: sp.cancel(c) for w, c in out.items() if c != 0}


def normalize_constants(value):
    return sp.expand(value.xreplace({sp.pi**2: 6*Z2, sp.pi**4: 36*Z2**2,
        sp.zeta(3): Z3, sp.zeta(4): sp.Rational(2, 5)*Z2**2,
        sp.log(2): LN2, sp.polylog(4, sp.Rational(1, 2)): LI4}))


def canonical_vector(expression):
    expression = normalize_constants(expression)
    def special(node):
        return isinstance(node, sp.Function) and node.func.__name__ == 'S21'
    expression = expression.replace(special, lambda node: S(sp.Tuple(2, 1), node.args[0]))
    expression = expression.replace(lambda a: a.func == sp.harmonic,
        lambda a: S(sp.Tuple(int(a.args[1]) if len(a.args) > 1 else 1), a.args[0]))
    for node in expression.atoms(sp.Function):
        if node.func == THETA:
            shift = sp.simplify(node.args[0]-N)
            assert shift.is_Integer and 4+shift >= 0
        if node.func == DELTA:
            root = sp.simplify(N-node.args[0]); assert root.is_Integer and root < 4
    expression = expression.replace(lambda a: a.func == THETA, lambda a: sp.S.One)
    expression = expression.replace(lambda a: a.func == DELTA, lambda a: sp.S.Zero)
    def shifted(node):
        indices, argument = tuple(map(int, node.args[0])), node.args[1]
        shift = sp.simplify(argument-N); assert shift.is_Integer
        return sum(c*(S(sp.Tuple(*w), N) if w else 1) for w, c in shifted_sum(indices, int(shift)).items())
    expression = expression.replace(lambda a: a.func == S, shifted)
    def parity(node):
        offset = sp.expand(node.exp).subs(N, 0)
        slope = sp.expand(node.exp).coeff(N)
        assert slope.is_Integer and offset.is_Integer and sp.expand(node.exp-slope*N-offset) == 0
        return sp.Integer(-1)**offset
    expression = expression.replace(lambda a: a.is_Pow and a.base == -1 and a.exp.has(N), parity)
    expression = sp.expand(expression)
    atoms = sorted([a for a in expression.atoms(sp.Function) if a.func == S], key=str)
    if not atoms: return {(): sp.cancel(expression)} if expression else {}
    out = defaultdict(lambda: sp.S.Zero)
    for powers, coefficient in sp.Poly(expression, *atoms).terms():
        terms = {(): sp.S.One}
        for atom, power in zip(atoms, powers):
            for _ in range(power):
                expanded = defaultdict(lambda: sp.S.Zero)
                for w, c in terms.items():
                    for u, d in stuffle(w, tuple(map(int, atom.args[0]))).items(): expanded[u] += c*d
                terms = dict(expanded)
        for w, c in terms.items(): out[w] += coefficient*c
    return {w: sp.cancel(c) for w, c in out.items() if sp.cancel(c) != 0}


def add_vector(target, source, factor=1):
    for w, c in source.items():
        target[w] = sp.cancel(target.get(w, 0)+factor*c)
        if not target[w]: del target[w]


class MellinBasis:
    def __init__(self, endpoints):
        self.endpoints = endpoints

    @lru_cache(None)
    def word(self, word):
        if not word: return {(1, 1, ()): sp.S.One}
        first, tail = word[0], self.word(word[1:])
        out = defaultdict(lambda: sp.S.Zero)
        if first == 0:
            out[1, 1, ()] += self.endpoints[word]
            for (sign, power, indices), c in tail.items(): out[sign, power+1, indices] -= c
        elif first == 1:
            for (sign, power, indices), c in tail.items(): out[1, 1, (sign*power,)+indices] += c
        else:
            endpoint = self.endpoints[word]
            out[1, 1, ()] += endpoint; out[-1, 1, ()] -= endpoint
            for (sign, power, indices), c in tail.items(): out[-1, 1, (-sign*power,)+indices] -= c
        return {key: sp.expand(c) for key, c in out.items() if sp.expand(c) != 0}

    @lru_cache(None)
    def basis(self, shift, word):
        out = {}
        for (sign, power, indices), c in self.word(word).items():
            for w, factor in shifted_sum(indices, shift).items():
                add_vector(out, {w: c*sp.Integer(sign)**shift*factor/(N+shift)**power})
        return out

    def polynomial_kernel(self, rows):
        out = {}
        for row in rows:
            value = sp.sympify(row['coefficient'], locals=CONSTANT_ENV)
            # The incoming-gluon subtraction has genuine 1/x terms.
            # Multiplication by x certifies the allowed minimum power -1.
            for (power,), c in sp.Poly(sp.cancel(value*X), X).terms():
                add_vector(out, self.basis(power-1, tuple(row['word'])), c)
        return out

    def invert(self, target, maximum_weight=4, shifts=(-1, 0, 1, 2)):
        lookup = {}
        for size in range(maximum_weight+1):
            for word in product((-1, 0, 1), repeat=size):
                terms = self.word(word)
                weight = max(sum(map(abs, w)) for sign, power, w in terms)
                leading = [(sign, p, w, c) for (sign, p, w), c in terms.items() if sum(map(abs, w)) == weight]
                # The nonconstant highest-weight harmonic term is unique.
                if len(leading) != 1: continue
                sign, power, indices, coefficient = leading[0]
                for shift in shifts:
                    key = indices, power, shift
                    assert key not in lookup
                    lookup[key] = word, coefficient*sp.Integer(sign)**shift
        rest = dict(target); output = defaultdict(lambda: sp.S.Zero)
        while rest:
            indices = max(rest, key=lambda w: (sum(map(abs, w)), len(w), w))
            expression = sp.apart(rest[indices], N)
            for term in sp.Add.make_args(expression):
                numerator, denominator = term.as_numer_denom()
                factors = sp.factor_list(denominator, N)[1]
                assert len(factors) == 1, ('Non-simple Mellin pole or endpoint distribution', indices, term)
                factor, power = factors[0]
                assert sp.degree(factor, N) == 1
                root = sp.solve(factor, N)[0]; shift = -root
                assert shift.is_Integer
                coefficient = sp.cancel(term*(N+shift)**power)
                assert not coefficient.has(N)
                key = indices, power, int(shift)
                assert key in lookup, ('Unsupported inverse Mellin basis element', key)
                word, leading = lookup[key]
                amplitude = sp.cancel(coefficient/leading)
                output[int(shift), word] += amplitude
                add_vector(rest, self.basis(int(shift), word), -amplitude)
            assert indices not in rest, ('Inverse Mellin elimination did not reduce its leading term', indices)
        rows = defaultdict(lambda: sp.S.Zero)
        for (shift, word), c in output.items(): rows[word] += c*X**shift
        return {word: sp.expand(c) for word, c in rows.items() if sp.expand(c) != 0}


def vector_json(vector):
    return [{'harmonic_indices': list(w), 'coefficient': str(c)} for w, c in sorted(vector.items())]
