"""Symbolic checks for the known Larin-to-M rotation and the isovector source."""
from hashlib import sha256
import sympy as sp

from evaluate_moments import ANC, N, read, moments

# Zeta values for the integrated HPLs. The powers of pi can be kept exact.
ZETA = {f'Z{i}': sp.zeta(i) for i in range(2, 8)}


def as_polynomial(block):
    """Treat each harmonic sum as a formal generator. No products are needed here."""
    out = 0
    for label, rows in block.items():
        constant = 1 if label == 'rational' else sp.sympify(label)
        for row in rows:
            idx = row['indices']
            harmonic = sp.Symbol('S'+str(tuple(idx))) if idx else 1
            out += constant*sp.sympify(row['prefactor'], locals={'N': N})*harmonic
    return out


def pure_singlet():
    # Expand P_L = P_M S_q directly, rather than expanding S_q^{-1}.
    # z1 and p1 below have CF stripped, t2 and B2 have CF*TF stripped.
    # t2 = z_ps^(2)/nf from MVV (arXiv:1409.5131), Appendix A.
    z1 = -8/(N*(N+1))
    t2 = 8*(2/N**3 + 1/(N+1)**3 - 3/N**2 + 1/(N+1)**2 + 2/N - 2/(N+1))
    assert t2.subs(N, 1) == 3
    # p1 = 2 A_M^(1) from the Abelian part of Delta P_gq^(1).
    s1, s11 = sp.Symbol('S(1,)'), sp.Symbol('S(1, 1)')
    p1 = (N+2)*(2*N**2*(N+1)*(3*N+1)*s1 - 4*N**2*(N+1)**2*s11
                - 9*N**4 - 12*N**3 + 7*N + 2)/(N**3*(N+1)**3)
    b2 = as_polynomial(read('21','alln-result.json')['sectors']['B:CF*TF'])
    larin = read('31','larin-result.json')['sectors']
    m = read('31','M-result.json')
    assert m['missing_additive_B_term'] == '-(2/N-1/(N+1))*zps3/(8*NF)'
    assert set(m['pure_singlet_known_terms']) == {'B:CF^2*TF','B:CF*CA*TF','B:CF*TF^2*NF'}
    for key, known in m['pure_singlet_known_terms'].items():
        diff = 8*(as_polynomial(known)-as_polynomial(larin[key]))
        if key == 'B:CF^2*TF':
            diff += 4*z1*b2 + p1*t2
        assert sp.cancel(diff) == 0, key


def shifts():
    info = read('31','quark-M-shift-checks.json')
    for name, digest in info['SHA256'].items():
        assert sha256((ANC/'31'/name).read_bytes()).hexdigest() == digest, name
    larin = read('31','quark-x-checks.json')
    first = read('31','spin-one.json')['M']
    cf, ca, tf, nf = sp.symbols('CF CA TF NF')
    z3 = sp.sympify(read('31','axial-first-moment.json')['zps3_N1'])
    shift = sp.Poly(sp.cancel(-3*z3/(16*nf)), cf, ca, tf, nf)
    assert info['sectors'].keys() == larin.keys() and len(larin) == 10
    for key, row in info['sectors'].items():
        value = row['shift_first_moment']
        if key in ('B:CF*CA*TF','B:CF*TF^2*NF','Dq:D33/NC'):
            assert row['identical_to_Larin_before_zps3'] and value == '0'
        else:
            assert row['all_N_forward_inverse_residual'] == '0'
            assert row['distribution_and_boundary_residuals'] == ['0']*3
        add = shift.coeff_monomial(sp.sympify(key[2:])) if key.startswith('B:') else 0
        assert sp.expand(add-sp.sympify(row['axial_addition_at_one'])) == 0
        total = sum(sp.sympify(item,locals=ZETA) for item in
                    (larin[key]['first_moment'], value, str(add)))
        assert row['M_first_moment'] == first[key]
        assert sp.expand(total-sp.sympify(first[key], locals=ZETA)) == 0, key


def isovector():
    info = read('31','bb10-isovector.json')
    assert info['nf'] == 3 and info['E1'] == 0 and info['scheme'] == 'M'
    assert info['quark_parameters'] == read('31','bb10-photon-source.json')['quark_parameters']
    assert max(info['max_absolute_refinement']) < 7e-13
    assert max(v for run in info['absolute_moment_residuals'] for order in run.values()
               for v in order.values()) < 1.1e-12
    colour = dict(CF=sp.Rational(4,3), CA=3, TF=sp.Rational(1,2), NF=3)
    for n in (1,3,5):
        data, _ = moments(3,'M',n)
        a = sum(sp.sympify(k[2:],locals=colour)*v for k,v in data.items() if k.startswith('A:'))
        assert sp.expand(a.subs(ZETA)-sp.sympify(info['exact_A3_moments'][str(n)])) == 0


if __name__ == '__main__':
    pure_singlet()
    shifts()
    isovector()
    print('Verified the known pure-singlet shift, ten spin-one limits and three isovector moments.')
