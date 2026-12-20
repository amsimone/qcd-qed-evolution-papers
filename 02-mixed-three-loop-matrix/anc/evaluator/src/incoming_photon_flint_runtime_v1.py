"""Install an explicit exact-runtime import variant in this process only."""

import ast
import importlib.util
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def install():
    assert 'lux_xspace_input' not in sys.modules
    original = ROOT/'src/lux_xspace_input.py'
    variant = ROOT/'src/lux_xspace_input_exact_runtime_v1.py'
    old, new = [ast.parse(p.read_text()) for p in (original, variant)]
    for name in ('parse_formula', 'normalize_hpls', 'all_N_residual'):
        a, b = [next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
                for tree in (old, new)]
        assert ast.dump(a) == ast.dump(b), ('Exact runtime changed mathematical code', name)
    numerical = ast.parse((ROOT/'src/hpl_numeric.py').read_text())
    a, b = [next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'expand_word')
            for tree in (numerical, new)]
    assert ast.dump(a) == ast.dump(b)
    spec = importlib.util.spec_from_file_location('lux_xspace_input', variant)
    module = importlib.util.module_from_spec(spec)
    sys.modules['lux_xspace_input'] = module
    spec.loader.exec_module(module)
    return [Path(__file__), original, variant, ROOT/'src/hpl_numeric.py']
