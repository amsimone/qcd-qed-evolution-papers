"""Small exact-arithmetic tools for reproducible Mellin reconstruction audits."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, gcd
import sympy as sp


@lru_cache(None)
def harmonic(indices, n):
    """Physics convention: weakly nested sums; a negative index alternates."""
    if not indices:
        return Q(1)
    if n == 0:
        return Q(0)
    a = indices[0]
    return harmonic(indices, n - 1) + Q((-1 if a < 0 and n % 2 else 1), n ** abs(a)) * harmonic(indices[1:], n)


@lru_cache(None)
def binomial_sum(indices, n):
    return sum(((-1) ** (n + k) * comb(n, k) * comb(n + k, k) * harmonic(indices, k)
                for k in range(1, n + 1)), Q(0))


def compositions(weight):
    if weight == 0:
        yield ()
    else:
        for first in range(1, weight + 1):
            for rest in compositions(weight - first):
                yield (first,) + rest


def indices_of_weight(weight, binomial=False):
    for parts in compositions(weight):
        signs = [(1,) if a == 1 or binomial else (1, -1) for a in parts]
        for choice in product(*signs):
            yield tuple(a * s for a, s in zip(parts, choice))


def value(term, n):
    """Terms are (prefactor, power/shift, harmonic indices, sum convention)."""
    prefactor, power, indices, kind = term
    eta = Q(1, n) - Q(1, n + 1)
    nu = Q(1, n - 1) - Q(1, n + 2)
    if prefactor == "one":
        p = Q(1)
    elif prefactor == "eta":
        p = eta ** power
    elif prefactor == "nu":
        p = nu ** power
    elif prefactor == "D":
        shift, exponent = power
        p = Q(1, (n + shift) ** exponent)
    elif prefactor == "NN1":
        p = Q(n * (n + 1))
    elif prefactor == "eta_B1power":
        ep, hp = power
        p = eta ** ep * (2 * harmonic((1,), n)) ** hp
    else:
        raise ValueError(prefactor)
    h = binomial_sum(indices, n) if kind == "binomial" and indices else harmonic(indices, n)
    return p * h


def label(term):
    prefactor, power, indices, kind = term
    prefix = {"one": "1", "eta": "eta^" + str(power), "nu": "nu^" + str(power),
              "NN1": "N*(N+1)"}.get(prefactor)
    if prefactor == "D":
        prefix = "D(%s)^%s" % power
    if prefactor == "eta_B1power":
        prefix = "eta^%s*B(1)^%s" % power
    if indices:
        suffix = ("B" if kind == "binomial" else "S") + str(indices)
        return suffix if prefix == "1" else prefix + "*" + suffix
    return prefix


def basis(max_weight, binomial=False):
    """A stated ansatz, not an assertion that this is the full QCD function space.

    Mixed eta/nu products are unnecessary: eta*nu=(nu-3*eta)/2.
    The generic standard basis uses shifts -1,0,1,2 and excludes index -1.
    """
    kind = "binomial" if binomial else "standard"
    terms = []
    for w in range(max_weight + 1):
        for indices in indices_of_weight(w, binomial):
            terms.append(("one", 0, indices, kind))
            for p in range(1, max_weight - w + 1):
                if binomial:
                    terms.extend([(t, p, indices, kind) for t in ["eta", "nu"]])
                else:
                    terms.extend(("D", (shift, p), indices, kind) for shift in [-1, 0, 1, 2])
    return terms


def matrix(terms, ns):
    return [[value(t, n) for t in terms] for n in ns]


def lcm(a, b):
    return abs(a * b) // gcd(a, b)


def integer_row(row):
    denominator = 1
    for x in row:
        denominator = lcm(denominator, x.denominator)
    out = [int(x * denominator) for x in row]
    divisor = 0
    for x in out:
        divisor = gcd(divisor, abs(x))
    return [x // (divisor or 1) for x in out]


def modular_rank(rows, prime):
    """A full row rank modulo a good prime proves full row rank over Q."""
    a = [[(x.numerator * pow(x.denominator, -1, prime)) % prime for x in row] for row in rows]
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, prime)
        a[rank] = [(x * inv) % prime for x in a[rank]]
        for i in range(rank + 1, len(a)):
            if a[i][col]:
                factor = a[i][col]
                a[i] = [(x - factor * y) % prime for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def lattice_candidates(rows, ys, normalization, penalty=10**8):
    """Integer-relation lattice; targets enter only through training moments.

    The last coefficient is the normalization (convention -1). The appended
    residual coordinates must be exactly zero before accepting a candidate.
    LLL simplicity is a heuristic, not a uniqueness certificate.
    """
    eqs = [integer_row(row + [y / normalization]) for row, y in zip(rows, ys)]
    d = len(rows[0]) + 1
    lattice = sp.Matrix([[int(i == j) for j in range(d)] + [penalty * e[i] for e in eqs]
                         for i in range(d)])
    reduced = lattice.lll(delta=sp.Rational(3, 4))
    candidates = []
    for row in reduced.tolist():
        v = [int(x) for x in row[:d]]
        if any(row[d:]) or v[-1] == 0:
            continue
        coeff = [Q(-x, v[-1]) * normalization for x in v[:-1]]
        if any(sum((a * c for a, c in zip(r, coeff)), Q(0)) != y for r, y in zip(rows, ys)):
            raise AssertionError("LLL candidate fails training equations")
        candidates.append({"coefficients": coeff, "integer_relation": v,
                           "squared_norm": sum(x*x for x in v)})
    return sorted(candidates, key=lambda c: c["squared_norm"])
