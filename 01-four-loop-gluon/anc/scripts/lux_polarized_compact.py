"""Exact Lyndon-basis refinement of the polarized inverse."""
from collections import defaultdict
import json
import sympy as s
from lux_refine import group, expression, lyndon, product_words, factors
from lux_xspace import HPL, form_expr, parse_form_body
from lux_endpoints import letters
from lux_polarized import OUT


def compact():
    body=(OUT/'DPgq3-CF4.h').read_text().split('L DPgq3CF4 = -(',1)[1].rsplit(');',1)[0]
    original=-parse_form_body(body);domain,grouped=group(original);simple=expression(domain,grouped)
    reduced=s.expand(simple.xreplace({a:lyndon(letters(HPL[a])) for a in simple.free_symbols.intersection(HPL)}))
    domain,reduced_groups=group(reduced);reduced=expression(domain,reduced_groups)
    rebuilt=defaultdict(lambda:domain.zero);expected=defaultdict(lambda:domain.zero)
    for key,c in reduced_groups.items():
        words=[];constants=[]
        for a,k in key:
            if a in HPL:words += [letters(HPL[a])]*k
            else:constants.append((a,k))
        for w,m in product_words(words).items():rebuilt[tuple(constants),w] += c*domain.from_sympy(m)
    for key,c in grouped.items():
        constants=[];word=()
        for a,k in key:
            if a in HPL:assert k==1;word=letters(HPL[a])
            else:constants.append((a,k))
        expected[tuple(constants),word] += c
    assert all(rebuilt.get(k,domain.zero)==expected.get(k,domain.zero) for k in rebuilt.keys()|expected.keys())
    primitives=sorted({letters(HPL[a]) for a in reduced.free_symbols.intersection(HPL)})
    assert all(len(factors(w))==1 for w in primitives)
    (OUT/'DPgq3-CF4-collected.h').write_text('* Polarized CF4 P_gq^(3), standard M scheme.\nL DPgq3CF4 = '+form_expr(simple)+';\n')
    (OUT/'DPgq3-CF4-Lyndon.h').write_text('* Polarized CF4 P_gq^(3), standard M scheme; shuffle products.\nL DPgq3CF4 = '+form_expr(reduced)+';\n')
    record=dict(original_HPL_words=len(original.free_symbols.intersection(HPL)),Lyndon_primitives=len(primitives),
                nonlogarithmic_primitives=sum(len(w)>1 for w in primitives),primitive_words=primitives,
                complete_exact_shuffle_residual='0',linear_monomials=len(grouped),product_monomials=len(reduced_groups))
    (OUT/'shuffle-check.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({k:v for k,v in record.items() if k!='primitive_words'},indent=2),flush=True)


if __name__=='__main__':compact()
