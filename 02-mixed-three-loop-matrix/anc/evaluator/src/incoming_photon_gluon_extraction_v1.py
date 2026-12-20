"""Exact Stieltjes reconstruction gates for the incoming-photon gluon kernel.

The discontinuity alone does not determine rational or endpoint terms.
The origin, endpoint and infinity checks below supply that missing gate.
No finite set of published target moments is used in the construction.
"""

from collections import defaultdict
from functools import lru_cache
import sympy as sp

import incoming_photon_hpl_discontinuity_v1 as inv
import incoming_photon_signed_hpl_mellin_v2 as mellin
from mvv_input import harmonic


class IncompleteBareAmplitude(ValueError):
    """A partial sum must never be exported as a physical kernel."""


def require_complete(packet, manifest):
    total = manifest['physical_targets_total']
    if not (packet.get('bare_amplitude_complete') is True
            and packet['physical_targets_without_exact_bare_UV'] == 0
            and packet['physical_targets_with_exact_bare_UV'] == total
            and manifest['physical_targets_without_exact_bare_UV'] == 0
            and manifest['physical_targets_with_exact_bare_UV'] == total
            and manifest['remaining_original_reduced_master_remainder_terms'] == 0
            and not any(packet['remaining_physical_bare_UV_target_indices'].values())
            and not any(manifest['remaining_physical_bare_UV_target_indices'].values())):
        raise IncompleteBareAmplitude('The complete weighted gluon bare UV amplitude is required')


def endpoint_table(packet):
    return {tuple(r['word']): sp.sympify(r['value'], locals=mellin.CONSTANT_ENV)
            for r in packet['finite_HPL_endpoint_table']}


def normalize(value, endpoints):
    replacements = {s: endpoints[w] for s, w in inv.ENDPOINT_WORDS.items() if w in endpoints}
    return mellin.normalize_constants(sp.expand(value).xreplace(replacements))


def decode(rows, variable=mellin.X):
    out = defaultdict(lambda: sp.S.Zero)
    env = dict(mellin.CONSTANT_ENV, z=inv.Z, pi=sp.pi, zeta=sp.zeta)
    for row in rows:
        word = tuple(row['word'])
        assert all(a in (-1, 0, 1) for a in word)
        out[word] += sp.sympify(row['coefficient'], locals=env).subs(inv.X, variable)
    return {w: sp.cancel(c) for w, c in out.items() if sp.cancel(c) != 0}


def encode(values):
    return [{'word': list(w), 'coefficient': str(c)} for w, c in sorted(values.items()) if c]


def difference(left, right):
    return {w: c for w in set(left) | set(right)
            if (c := sp.cancel(left.get(w, 0)-right.get(w, 0))) != 0}


def interior(rows, endpoints):
    values = inv.stieltjes_even_interior(rows)
    result = {w: sp.cancel(normalize(c, endpoints).subs(inv.X, mellin.X))
              for w, c in values.items()}
    assert all(not any(str(s).startswith('HPL_at_one_') for s in c.free_symbols)
               for c in result.values()), 'A finite continuation endpoint needs exact reduction'
    return {w: c for w, c in result.items() if c}


def laurent_polynomial(value, variable):
    """Prove all rational poles are at zero, retaining every Laurent power."""
    numerator, denominator = sp.cancel(value).as_numer_denom()
    terms = sp.Poly(denominator, variable).terms()
    assert len(terms) == 1, ('Nonzero rational pole needs a separate certificate', value)
    (shift,), factor = terms[0]
    return {int(power-shift): sp.cancel(c/factor)
            for (power,), c in sp.Poly(numerator, variable).terms() if c}


def _integral_monomial(power, log_power):
    """Primitive of x**(power-1)*log(x)**log_power, zero analytic constant."""
    if power == 0:
        return {(0, log_power+1): sp.Rational(1, log_power+1)}
    return {(power, log_power-j): (-1)**j*sp.factorial(log_power)
            /sp.factorial(log_power-j)/sp.Integer(power)**(j+1)
            for j in range(log_power+1)}


@lru_cache(None)
def word_series(word, maximum):
    """Independent exact HPL power/log germ, including trailing-zero words."""
    if maximum < 0:
        return {}
    if not word:
        return {(0, 0): sp.S.One}
    first, tail = word[0], word_series(word[1:], maximum)
    out = defaultdict(lambda: sp.S.Zero)
    for (power, log_power), c in tail.items():
        if first == 0:
            factors = [(power, sp.S.One)]
        else:
            factors = [(power+k+1, sp.Integer(first)**k)
                       for k in range(maximum-power)]
        for exponent, factor in factors:
            for key, integral in _integral_monomial(exponent, log_power).items():
                if key[0] <= maximum:
                    out[key] += c*factor*integral
    return {k: sp.expand(c) for k, c in out.items() if sp.expand(c) != 0}


def local_series(values, variable, maximum=2):
    result = defaultdict(lambda: sp.S.Zero)
    for word, coefficient in values.items():
        for shift, c in laurent_polynomial(coefficient, variable).items():
            for (power, logs), value in word_series(word, maximum-shift).items():
                if power+shift <= maximum:
                    result[power+shift, logs] += c*value
    return {k: sp.expand(c) for k, c in result.items() if sp.expand(c) != 0}


def generating_certificate(rows, endpoints):
    """Exclude cut-invisible additions without a finite-moment fit.

    Only the alphabet 0,+/-1 and rational poles at zero are admitted here.
    Exact germs prove the origin is removable and the function decays at
    infinity. HPLs then have at most logarithmic growth at the two cut ends.
    """
    values = decode(rows, inv.Z)
    assert all(not w or w[-1] != 0 for w in values), 'Use the analytic origin word form'
    growth = [max(laurent_polynomial(c, inv.Z)) for c in values.values()]
    reflected = {tuple(-a for a in w): (-1)**sum(a != 0 for a in w)*c.subs(inv.Z, -inv.Z)
                 for w, c in values.items()}
    assert not difference(values, reflected), 'The generating function is not exactly even'
    origin = local_series(values, inv.Z, 2)
    assert not any(p < 0 or q for p, q in origin), 'The origin has a pole or logarithm'
    assert not any(p % 2 for p, q in origin), 'An odd origin coefficient survived'
    if not growth or max(growth) < 0:
        infinity = 'Each rational coefficient vanishes at infinity; HPL growth is logarithmic.'
    else:
        # Allow cancellations between different continued HPLs, rather than
        # imposing termwise decay as an unnecessary restriction on the basis.
        upper = defaultdict(lambda: sp.S.Zero)
        for word, c in values.items():
            for w, factor in inv.invert_word_upper(word).items():
                upper[w] += c.subs(inv.Z, 1/mellin.X)*factor
        upper = {w: normalize(c, endpoints) for w, c in upper.items()}
        germ = local_series(upper, mellin.X, 0)
        assert not germ, ('Infinity decay not certified', {str(k): str(v) for k, v in germ.items()})
        infinity = 'Exact continued power/log germ has no nondecaying term at infinity.'
    return {'exact_even_reflection_residual': [], 'origin_negative_power_and_log_residuals': [],
            'rational_poles_only_at_zero': True, 'HPL_cut_end_growth_at_most_logarithmic': True,
            'infinity_decay': infinity,
            'origin_coefficients': [{'power': p, 'log_power': q, 'value': str(c)}
                                    for (p, q), c in sorted(origin.items())],
            'reconstruction_argument': 'The density has the same Stieltjes cut jump. Its x-weight is '
                'integrable and its transform decays at infinity. The difference has no cuts, '
                'has removable origin and cut ends (at most logarithmic growth), and vanishes '
                'at infinity. Liouville therefore excludes rational, polynomial and endpoint additions.'}


def evaluate(vector, spin):
    return sp.simplify(sum(c.subs(mellin.N, spin)*harmonic(w, spin) for w, c in vector.items()))


def derive(packet, manifest, endpoints, subtraction, moment_function, progress=lambda *args: None):
    require_complete(packet, manifest)
    basis = mellin.MellinBasis(endpoints)
    poles = packet['known_even_partial_bare_poles']
    assert set(poles) <= {'-3', '-2', '-1'}, 'Artificial higher poles have not canceled'
    densities, vectors, certificates = {}, {}, {}
    for epsilon in (-3, -2, -1):
        rows = poles.get(str(epsilon), [])
        progress('certifying_complete_bare_generating_pole', epsilon)
        certificates[str(epsilon)] = generating_certificate(rows, endpoints)
        densities[epsilon] = interior(rows, endpoints)
        # This proves that x*f(x) is integrable at zero and that no rational
        # endpoint singularity (plus/delta distribution) was silently dropped.
        for c in densities[epsilon].values():
            assert min(laurent_polynomial(c, mellin.X)) >= -1, 'Uncancelled density more singular than 1/x'
        vectors[epsilon] = basis.polynomial_kernel(encode(densities[epsilon]))
    residuals = {}
    for epsilon in (-3, -2):
        label = 'required_bare_pole_'+str(epsilon)
        required = {tuple(r['harmonic_indices']): sp.sympify(r['coefficient'], locals=mellin.CONSTANT_ENV)
                    for r in subtraction['even_N_harmonic_sums'][label]}
        residual = dict(vectors[epsilon]); mellin.add_vector(residual, required, -1)
        assert not residual, ('All-N gluon RG higher-pole mismatch', epsilon, len(residual))
        required_x = decode(subtraction['xspace_HPL'][label])
        assert not difference(densities[epsilon], required_x), ('Independent x-space RG mismatch', epsilon)
        residuals[str(epsilon)] = []
    progress('extracting_complete_gluon_MS_kernel', -1)
    known = {tuple(r['harmonic_indices']): sp.sympify(r['coefficient'], locals=mellin.CONSTANT_ENV)
             for r in subtraction['even_N_harmonic_sums']['P21_known_MS_remainder']}
    physical = {w: sp.Rational(3, 8)*c for w, c in vectors[-1].items()}
    mellin.add_vector(physical, known)
    physical_x = decode(subtraction['xspace_HPL']['P21_known_MS_remainder'])
    for w, c in densities[-1].items():
        physical_x[w] = sp.expand(physical_x.get(w, 0)+sp.Rational(3, 8)*c)
    physical_x = {w: sp.cancel(c) for w, c in physical_x.items() if sp.cancel(c) != 0}
    roundtrip = basis.polynomial_kernel(encode(physical_x)); mellin.add_vector(roundtrip, physical, -1)
    assert not roundtrip, 'Exact gluon x-space/Mellin roundtrip failed'
    moments = []
    for spin in (2, 4, 6, 8, 10, 12):
        expected = mellin.normalize_constants(-moment_function(spin)['g2_CFCA']/8)
        actual = evaluate(physical, spin)
        assert sp.simplify(actual-expected) == 0, ('Independent published gluon moment', spin, actual, expected)
        moments.append({'N': spin, 'P21_CFCA_Nc_charge_trace_stripped': str(actual), 'residual': '0'})
    return {'P21_xspace_HPL': encode(physical_x), 'P21_even_N_harmonic_sums': mellin.vector_json(physical),
            'bare_xspace_poles': {str(k): encode(v) for k, v in densities.items()},
            'all_N_RG_higher_pole_residuals': residuals, 'xspace_RG_higher_pole_residuals': residuals,
            'bare_stieltjes_reconstruction_certificates': certificates,
            'exact_Mellin_inverse_residual': [], 'six_published_moment_controls': moments}
