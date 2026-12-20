"""Exact weak-sum quasi-shuffle algebra and the Omega parity certificate.

The sufficient parity criterion is Theorem 2 of arXiv:0901.1256v3.
This proves a property of an expression; it does not establish that QCD
satisfies the assumed eigenvalue reciprocity relation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import sympy as s
from qed_symmetry import N, HARMONICS


def wedge(a, b):
    return (1 if a*b > 0 else -1)*(abs(a)+abs(b))


@lru_cache(None)
def shuffle(a, b):
    """S_a S_b, using weak (inclusive) nested harmonic sums."""
    if not a:
        return {b: 1}
    if not b:
        return {a: 1}
    out = defaultdict(int)
    for idx, c in shuffle(a[1:], b).items():
        out[(a[0],)+idx] += c
    for idx, c in shuffle(a, b[1:]).items():
        out[(b[0],)+idx] += c
    for idx, c in shuffle(a[1:], b[1:]).items():
        out[(wedge(a[0], b[0]),)+idx] -= c
    return {idx: c for idx, c in out.items() if c}


@lru_cache(None)
def omega(idx):
    """Expand Omega_idx into ordinary harmonic sums, exactly."""
    if len(idx) < 2:
        return {idx: Q(1)}
    out = defaultdict(Q)
    for tail, c in omega(idx[1:]).items():
        out[(idx[0],)+tail] += c
        out[(wedge(idx[0], tail[0]),)+tail[1:]] -= c/2
    return dict(out)


def admissible(idx):
    return all((a > 0 and a % 2 == 1) or (a < 0 and a % 2 == 0) for a in idx)


def linearize(expr):
    """Convert products of sums to a linear form over QQ(N)."""
    atoms = sorted(expr.free_symbols & HARMONICS.keys(), key=str)
    domain = s.QQ.frac_field(N)
    polynomial = s.Poly(expr, *atoms, domain=domain)
    out = defaultdict(lambda: domain.zero)
    for powers, coefficient in polynomial.rep.to_dict().items():
        products = {(): 1}
        for atom, power in zip(atoms, powers):
            for _ in range(power):
                nxt = defaultdict(int)
                for left, c in products.items():
                    for idx, d in shuffle(left, HARMONICS[atom]).items():
                        nxt[idx] += c*d
                products = dict(nxt)
        for idx, c in products.items():
            out[idx] += coefficient*c
    return domain, {idx: c for idx, c in out.items() if c}


def decompose(linear, domain):
    """Triangular, unique rewrite in the full Omega basis."""
    remainder = dict(linear)
    out = {}
    while remainder:
        idx = max(remainder, key=lambda i: (len(i), i))
        c = remainder.pop(idx)
        if not c:
            continue
        out[idx] = c
        for j, q in omega(idx).items():
            if j == idx:
                assert q == 1
                continue
            remainder[j] = remainder.get(j, domain.zero)-c*q.numerator/q.denominator
            if not remainder[j]:
                del remainder[j]
    return out


def certificate(expr):
    domain, linear = linearize(expr)
    parts = decompose(linear, domain)
    # Re-expand independently of the triangular subtraction's remainder.
    rebuilt = defaultdict(lambda: domain.zero)
    for idx, c in parts.items():
        for j, q in omega(idx).items():
            rebuilt[j] += c*q.numerator/q.denominator
    assert all(rebuilt[i] == linear.get(i, domain.zero) for i in set(rebuilt) | set(linear))
    bad_indices = [idx for idx in parts if not admissible(idx)]
    bad_coefficients = []
    for idx, c in parts.items():
        reflected = domain.from_sympy(domain.to_sympy(c).subs(N, -1-N))
        if c != reflected:
            bad_coefficients.append(idx)
    return {
        'exact_reexpansion_residual': '0',
        'ordinary_harmonic_terms': len(linear),
        'omega_terms': len(parts),
        'inadmissible_omega_indices': [list(i) for i in bad_indices],
        'noninvariant_rational_coefficients': [list(i) for i in bad_coefficients],
        'positive_parity_certificate': not bad_indices and not bad_coefficients,
        'criterion': 'All Omega indices positive odd or negative even; every QQ(N) prefactor invariant under N -> -1-N.',
        'theorem': 'https://arxiv.org/html/0901.1256v3#S2.SS1',
        'omega_coefficients': [dict(indices=list(i), coefficient=str(domain.to_sympy(c))) for i, c in sorted(parts.items())],
        'qualification': 'A sufficient all-N expression identity and large-J parity certificate; QCD eigenvalue reciprocity remains an assumption.',
    }
