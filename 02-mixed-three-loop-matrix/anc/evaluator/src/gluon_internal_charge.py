"""All-N internal-charge gluon-from-quark sector from a polarization insertion.

The photon is inside the two-loop fermion polarization; the bilinear
gluon operator lies on either connecting gauge segment. CF TF sum Qi^2
is stripped. No momentum-sum constraint fixes the new simple pole.
"""

from functools import lru_cache
import sympy as sp

from pure_singlet_insertion import N,outer_jets
from vacuum_polarization import SHIFT
from positive_hpl_mellin import basis_moment,polynomial_to_sums
from pure_singlet_reconstruction import reconstruct
from numeric_kernels import NumericDistribution


@lru_cache(None)
def mellin_derivation():
    ep=sp.Symbol('epsilon')
    p20=-sp.Integer(2);p21=SHIFT-sp.Rational(20,3)
    # The gauge bilinear gives twice J1. There are two positions for
    # the polarization, one on each side of the operator insertion.
    o0={k:2*v for k,v in outer_jets(N,0)[0].items()}
    o2={k:2*v for k,v in outer_jets(N,2)[0].items()}
    # Known mixed coupling CT and gluon-operator CT are each +2/ep.
    # Keep Laurent coefficients explicitly: expanding rational-N
    # denominators can hide epsilon powers inside additive denominators.
    z2=sp.factor(-(2*p20*o2[-1]+4*o0[-1]))
    z1=sp.factor(-(2*p20*o2[0]+2*p21*o2[-1]+4*o0[0]))
    gamma=sp.factor(3*z1)
    # beta_s,mixed=-4 TF sumQ2, gamma_gg,mixed=4 TF sumQ2.
    lo_gq=-o0[-1]
    higher=sp.factor(z2-sp.Rational(8,3)*lo_gq)
    assert higher==0
    return {'gamma_4pi':gamma,'P_moment_2pi':sp.factor(-gamma/8),
            'double_pole':z2,'double_pole_residual':higher,
            'p20':p20,'p21':p21,'Z_coupling_plus_operator':4/ep}


@lru_cache(None)
def xspace_reconstruction():
    target=polynomial_to_sums(mellin_derivation()['P_moment_2pi'])
    candidates=[(power,word,z) for power in (-1,0,1,2)
                for word,z in (((),0),((0,),0),((1,),0),((),3))]
    transforms=[basis_moment(*c) for c in candidates]
    coefficients,metadata=reconstruct(target,transforms)
    keys=set(target).union(*(d for d in transforms))
    residuals={key:sp.factor(sum(c*d.get(key,0) for c,d in zip(coefficients,transforms))
                              -target.get(key,0)) for key in keys}
    assert all(v==0 for v in residuals.values())
    x=sp.Symbol('x',positive=True);kernel=sp.S.Zero;terms=[]
    for (power,word,z),c in zip(candidates,coefficients):
        if not c:continue
        h=sp.log(x) if word==(0,) else -sp.log(1-x) if word==(1,) else sp.S.One
        kernel+=c*x**power*h*(sp.zeta(z) if z else 1)
        terms.append({'x_power':power,'word':word,'zeta_weight':z,'coefficient':str(c)})
    return {'x':x,'kernel':sp.expand(kernel),'terms':terms,'reconstruction':metadata,
            'Mellin_identity_residuals':residuals}


def internal_charge_distribution():
    d=xspace_reconstruction();f=sp.lambdify(d['x'],d['kernel'].subs(sp.zeta(3),float(sp.zeta(3))),'numpy')
    return NumericDistribution(lambda x:float(f(x)),0.0,0.0)
