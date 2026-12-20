"""Restricted, non-evaluating parser for the archived MVV FORM expressions.

Only integer arithmetic, named symbols, and the documented FORM function
names are allowed. There is no Python eval or execution of source text.
Endpoint symbols in x-space preserve the original distribution convention.
"""

import ast
from functools import lru_cache
from pathlib import Path
import re

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "external" / "mvv2004" / "hepres.h"
CF, CA, NF, N, X = sp.symbols("cf ca nf N x")
S, H = sp.Function("S", commutative=True), sp.Function("H", commutative=True)
THETA, DELTA, DELTA_X = (sp.Function(n) for n in ("theta", "delta", "delta_x"))
DM, DP = sp.symbols("den_1mx den_1px")
DABC = sp.Symbol("dabc2_over_nc")


def _parse(expression):
    expression = expression.replace("[1-x]", "one_minus_x").replace("[1+x]", "one_plus_x")
    expression = expression.replace("[dabc^2/n]", "dabc2_over_nc")
    expression = " ".join(expression.replace("^", "**").split())
    tree = ast.parse(expression, mode="eval")
    names = {"cf": CF, "ca": CA, "nf": NF, "N": N, "x": X,
             "one_minus_x": 1 / DM, "one_plus_x": 1 / DP, "dabc2_over_nc": DABC,
             **{f"z{k}": sp.zeta(k) for k in range(2, 6)}}
    functions = {"R": lambda *args: sp.Tuple(*args), "S": S, "H": H,
                 "theta": THETA, "delta": DELTA, "delta_": DELTA_X,
                 "den": lambda arg: 1 / arg}

    def walk(node):
        if isinstance(node, ast.Expression):
            return walk(node.body)
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return sp.Integer(node.value)
        if isinstance(node, ast.Name) and node.id in names:
            return names[node.id]
        if isinstance(node, ast.UnaryOp):
            if isinstance(node.op, ast.USub):
                return -walk(node.operand)
            if isinstance(node.op, ast.UAdd):
                return walk(node.operand)
        if isinstance(node, ast.BinOp):
            a, b = walk(node.left), walk(node.right)
            if isinstance(node.op, ast.Add): return a + b
            if isinstance(node.op, ast.Sub): return a - b
            if isinstance(node.op, ast.Mult): return a * b
            if isinstance(node.op, ast.Div): return a / b
            if isinstance(node.op, ast.Pow): return a**b
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in functions and not node.keywords):
            return functions[node.func.id](*(walk(a) for a in node.args))
        raise ValueError(f"Unsupported FORM expression node: {ast.dump(node)}")

    return walk(tree)


@lru_cache(None)
def expressions():
    text = "\n".join(line for line in SOURCE.read_text().splitlines()
                     if not line.startswith("*"))
    return {name: _parse(body) for name, body in
            re.findall(r"\bL\s+(\w+)\s*=\s*(.*?);", text, flags=re.S)}


def colour_coeff(name, cf, ca=0, nf=0):
    return sp.Poly(expressions()[name], CF, CA, NF).coeff_monomial(CF**cf * CA**ca * NF**nf)


@lru_cache(None)
def harmonic(indices, n):
    """Nested harmonic sums S_(a,b,...)(N), including alternating signs."""
    if not indices:
        return sp.S.One
    if n < 0:
        raise ValueError("Negative harmonic-sum argument")
    a, rest = indices[0], indices[1:]
    return sum(((-1 if a < 0 and j % 2 else 1) * harmonic(rest, j)
                / sp.Integer(j)**abs(a) for j in range(1, n + 1)), sp.S.Zero)


def integer_moment(expression, n):
    """Evaluate the author's integer-N formula, respecting its parity domain.

    The caller must use even N for plus and odd N for minus expressions.
    A vanishing N=1 from an explicit theta factor is encoded source data,
    not a new independent conservation-law derivation.
    """
    out = expression.subs(N, sp.Integer(n))
    out = out.replace(lambda a: a.func == THETA,
                      lambda a: sp.Integer(1 if a.args[0] >= 0 else 0))
    out = out.replace(lambda a: a.func == DELTA,
                      lambda a: sp.Integer(1 if a.args[0] == 0 else 0))
    out = out.replace(lambda a: a.func == S,
                      lambda a: harmonic(tuple(map(int, a.args[0])), int(a.args[1])))
    return sp.simplify(out)
