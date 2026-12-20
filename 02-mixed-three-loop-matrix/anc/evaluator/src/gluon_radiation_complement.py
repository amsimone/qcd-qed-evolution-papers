"""Conditional quark-to-gluon completion from an outgoing-photon row.

All coefficients use alpha_s/(2*pi), alpha/(2*pi), with TF explicit.
This module supplies relations and an input interface. It does not
generate the missing photon functions or claim a completed all-x row.
"""

from functools import lru_cache
import sympy as sp

from mvv_input import N, X, integer_moment
from pure_singlet_reconstruction import qcd_coeff
from gluon_internal_charge import mellin_derivation, xspace_reconstruction
from pure_singlet_insertion import N as INSERTION_N


@lru_cache(None)
def radiation_inputs(space="x", n=None):
    """Return exact known P coefficients needed by the complement.

    ``space='N'`` returns Mellin[P], with gamma's minus sign already
    applied. An integer n selects an even singlet-source moment.
    """
    if space not in ("x", "N"):
        raise ValueError("space must be x or N")
    if n is not None and (space != "N" or not isinstance(n, int) or n < 2 or n % 2):
        raise ValueError("Use an even integer n>=2 in N space")
    source = "Pgq2" if space == "x" else "ggq2"
    sign = 1 if space == "x" else -1
    rows = {
        "CF2_gluon": sign*qcd_coeff(source, 3)/4,
        "CFCA_combined": sign*qcd_coeff(source, 2, 1)/8,
        # The source absorbs TF in nf: restore TF before degree-three /8.
        # There is one total-mark coefficient, not a factor two for A+B.
        "matter_combined": sign*qcd_coeff(source, 2, 0, 1)/4,
    }
    if space == "x":
        b = xspace_reconstruction()
        rows["gluon_internal_trace"] = b["kernel"].subs(b["x"], X)
    else:
        rows["gluon_internal_trace"] = mellin_derivation()["P_moment_2pi"].subs(INSERTION_N, N)
    if n is not None:
        rows = {key: integer_moment(value, n) for key, value in rows.items()}
    return rows


def complete_gluon_from_quark(photon, space="x", n=None):
    """Colour-stripped gluon row conditional on the supplied photon row.

    Photon keys: gammaq_CFCA, gammaq_external_nf, gammaq_internal_trace.
    They must be P coefficients in the same representation and convention.
    The highest-CF gluon coefficient is supplied independently from QCD.
    """
    known = radiation_inputs(space, n)
    return {
        "gq_CF2_Qj2": known["CF2_gluon"],
        "gq_CF_CA_Qj2": known["CFCA_combined"] - photon["gammaq_CFCA"],
        "gq_CF_TF_nf_Qj2": (known["matter_combined"] - known["gluon_internal_trace"]
                            - photon["gammaq_external_nf"] - photon["gammaq_internal_trace"]),
        "gq_CF_TF_sumQi2": known["gluon_internal_trace"],
    }


def radiation_ms_identity():
    """Noncommuting singlet MS test, with all new single poles unknown.

    Equal quark charges select the sum of the external-nf and internal-
    trace sectors. Only lower entries capable of entering the outgoing
    gauge/quark column at s^2 e are needed. Photon-column entries cannot
    enter this column at first order in e.
    """
    s, e, cf, ca, tf, nf, ep = sp.symbols("s e CF CA TF nf epsilon")
    q0, r0, u0, d0, df = sp.symbols("q0 r0 u0 d0 df")
    qff, qfa, qfn, rff, rfa, rfn = sp.symbols("qFF qFA qFn rFF rFA rFn")
    daa, daf, dff, uf, ua, photon_g, mixed_gg = sp.symbols("dAA dAF dFF uF uA photon_g mixed_gg")
    r3, r2a, ra2, r2n, ran, rn2 = sp.symbols("RFFF RFFA RFAA RFFn RFAn RFnn")
    new_g = sp.symbols("new_g_CF2 new_g_CFCA new_g_matter")
    new_p = sp.symbols("new_photon_CF2 new_photon_CFCA new_photon_matter")
    b0, bf, b1, b1a, b1f = sp.symbols("b0 bf b1 b1a b1f")

    def solve(mixed):
        g = [sp.zeros(3) for _ in range(4)]
        g[1][0, 0] = s*cf*q0 + (e*q0 if mixed else 0)
        g[1][1, 0] = s*cf*r0
        g[1][0, 1] = s*tf*nf*u0
        g[1][1, 1] = s*(ca*d0 + tf*nf*df)
        g[2][0, 0] = s*s*(cf*cf*qff + cf*ca*qfa + cf*tf*nf*qfn)
        g[2][1, 0] = s*s*(cf*cf*rff + cf*ca*rfa + cf*tf*nf*rfn)
        g[2][1, 1] = s*s*(ca*ca*daa + ca*tf*nf*daf + cf*tf*nf*dff)
        g[2][0, 1] = s*s*tf*nf*(cf*uf + ca*ua)
        g[3][1, 0] = s**3*(cf**3*r3 + cf*cf*ca*r2a + cf*ca*ca*ra2
                            + cf*cf*tf*nf*r2n + cf*ca*tf*nf*ran + cf*tf*tf*nf*nf*rn2)
        if mixed:
            g[1][2, 0] = e*r0
            g[2][0, 0] += 2*s*e*cf*qff
            g[2][1, 0] += s*e*cf*rff
            g[2][1, 1] += s*e*tf*nf*mixed_gg
            g[2][0, 1] += s*e*tf*nf*uf
            g[2][2, 0] = s*e*cf*rff
            g[2][2, 1] = s*e*tf*nf*photon_g
            for row, new in ((1, new_g), (2, new_p)):
                g[3][row, 0] += s*s*e*(cf*cf*new[0] + cf*ca*new[1] + cf*tf*nf*new[2])
        z = [sp.eye(3)]
        for degree in (1, 2, 3):
            numerator = sum((g[j]*z[degree-j] for j in range(1, degree+1)), sp.zeros(3))
            numerator -= (b0*ca + bf*tf*nf)*s*s*z[degree-1].diff(s)
            if degree >= 2:
                numerator -= (b1*ca*ca + b1a*ca*tf*nf + b1f*cf*tf*nf)*s**3*z[degree-2].diff(s)
                if mixed:
                    numerator -= b1f*tf*nf*s*s*e*z[degree-2].diff(s)
            z.append(numerator.applyfunc(lambda x: sp.expand(x/(degree*ep))))
        return z

    pure, mixed = solve(False), solve(True)
    pure_poly = sp.Poly(sp.expand(pure[3][1, 0]).coeff(s, 3), cf, ca, tf, nf)
    mixed_poly = sp.Poly(sp.expand(mixed[3][1, 0]+mixed[3][2, 0]).coeff(s, 2).coeff(e, 1), cf, ca, tf, nf)
    rows = []
    for k, (src, dst, weight, new_source) in enumerate((
            (cf**3, cf**2, 3, r3), (cf**2*ca, cf*ca, 1, r2a),
            (cf**2*tf*nf, cf*tf*nf, 1, r2n))):
        raw = sp.expand(weight*pure_poly.coeff_monomial(src)-mixed_poly.coeff_monomial(dst))
        # The known O(s e) identity is dFF = mixed_gg + photon_g.
        residual = sp.expand(raw.subs(dff, mixed_gg+photon_g))
        expected = (weight*new_source-new_g[k]-new_p[k])/(3*ep)
        assert sp.expand(residual-expected) == 0
        assert residual.coeff(ep, -2) == residual.coeff(ep, -3) == 0
        rows.append({"QCD_colour": str(src), "mixed_colour": str(dst),
                     "total_mark_weight": weight,
                     "double_pole_before_lower_identity": str(sp.factor(raw.coeff(ep, -2))),
                     "higher_pole_residuals": ["0", "0"],
                     "unknown_simple_pole_difference": str(expected)})
    return {"rows": rows, "lower_identity": "dFF = mixed_gg + photon_g",
            "scope": "Linear QED, equal-charge singlet probe for the summed matter sector; generic noncommuting MS recursion with symbolic QCD and mixed beta coefficients.",
            "simple_poles_fixed_by_RG": False}
