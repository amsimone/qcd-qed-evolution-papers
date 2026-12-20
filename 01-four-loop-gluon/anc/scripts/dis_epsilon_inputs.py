"""Read the published bare DIS epsilon coefficients, arXiv:2208.14325v1.

Only a bounded arithmetic grammar is accepted; no downloaded code is run.
The source uses epsilon=D-4, whereas the photon calculation uses D=4-2e.
All returned coefficients have the indicated CF power stripped.
"""
from functools import lru_cache
import re
import sympy as s
from direct_abelian import ROOT
from qed_symmetry import N, H, HARMONICS

SOURCE = ROOT/'external/arxiv-2208.14325v1'
Z = {k: s.Symbol('Z'+str(k)) for k in [2, 3, 5]}


def clean(text):
    text = re.sub(r'%[^\n]*', '', text)
    text = re.sub(r'\\(?:nonumber|Biggl|Biggr|Bigg|biggl|biggr|bigl|bigr|big|left|right|times)\b',
                  lambda m: '*' if m[0] == r'\times' else '', text)
    text = text.replace('\\\\', '').replace('&', '').replace('~', '').strip().rstrip(',.')
    text = text.replace(r'\{', '{').replace(r'\}', '}')
    return text


class Arithmetic:
    """Recursive arithmetic with TeX fractions, braces and juxtaposition."""
    def __init__(self, text, env):
        self.env = dict(env)
        def harmonic(match):
            idx = tuple(map(int, (match[1] or match[2]).split(',')))
            key = 'h'+str(len(self.env)); self.env[key] = H(idx)
            return key+' '
        text = re.sub(r'S_\{([-\d,]+)\}|S_(-?\d)(?!\d)', harmonic, text)
        text = re.sub(r'\\zeta_(?:\{([235])\}|([235]))', lambda m: 'Z'+(m[1] or m[2])+' ', text)
        text = re.sub(r'P_(?:\{(\d+)\}|(\d+))', lambda m: 'P'+(m[1] or m[2])+' ', text)
        text = clean(text)
        self.tokens = re.findall(r'\\frac|[A-Za-z][A-Za-z0-9]*|\d+|[+\-*/^(){}\[\]]', text)
        if re.sub(r'\s+', '', text) != ''.join(self.tokens):
            raise ValueError('Unsupported TeX arithmetic '+text[:120])
        self.at = 0

    def peek(self):
        return self.tokens[self.at] if self.at < len(self.tokens) else ''

    def pop(self):
        result = self.peek(); self.at += 1
        if not result: raise ValueError('Unexpected end of arithmetic')
        return result

    def parse(self):
        value = self.sum()
        if self.at != len(self.tokens): raise ValueError('Trailing arithmetic '+str(self.tokens[self.at:]))
        return value

    def sum(self):
        value = self.product()
        while self.peek() in ['+', '-']:
            op = self.pop(); rhs = self.product()
            value = value+rhs if op == '+' else value-rhs
        return value

    def product(self):
        value = self.power()
        while self.peek() and self.peek() not in ['+', '-', ')', '}', ']']:
            op = self.peek()
            if op in ['*', '/']: self.pop()
            rhs = self.power()
            value = value/rhs if op == '/' else value*rhs
        return value

    def power(self):
        if self.peek() in ['+', '-']:
            sign = self.pop()
            return self.power() if sign == '+' else -self.power()
        value = self.atom()
        if self.peek() == '^':
            self.pop(); exponent = self.atom()
            if not exponent.is_Integer or not 0 <= exponent <= 25: raise ValueError('Unsupported power')
            value = value**exponent
        return value

    def atom(self):
        token = self.pop()
        if token in ['(', '{', '[']:
            value = self.sum()
            if self.pop() != {'(': ')', '{': '}', '[': ']'}[token]: raise ValueError('Unbalanced group')
            return value
        if token == r'\frac':
            numerator = self.atom(); denominator = self.atom()
            return numerator/denominator
        if token.isdigit(): return s.Integer(token)
        if token in self.env: return self.env[token]
        raise ValueError('Unsupported arithmetic symbol '+token)


@lru_cache(None)
def polynomials(loops):
    name = 'poly_l1.tex' if loops == 1 else 'poly_l2-F2uFL.tex'
    text = (SOURCE/'formulae'/name).read_text()
    pieces = list(re.finditer(r'P_\{?(\d+)\}?\s*&=&', text))
    out = {}
    for i, match in enumerate(pieces):
        body = text[match.end():pieces[i+1].start() if i+1 < len(pieces) else len(text)]
        body = re.sub(r'\\end\{eqnarray\}', '', body)
        out['P'+match[1]] = Arithmetic(body, {'N': N}).parse()
    return out


@lru_cache(None)
def bare(label, loops):
    name = 'eqs_l1.tex' if loops == 1 else 'eqs_l2-F2uFL.tex'
    text = (SOURCE/'formulae'/name).read_text()
    marker = '%%%texparser:LHS:'+label+'%%%'
    if marker not in text: raise ValueError('Missing DIS coefficient '+label)
    body = text.split(marker, 1)[1].split('%%%texparser:LHS:', 1)[0].split('&=&', 1)[1]
    color = r'\textcolor{blue}{C_F}' if loops == 1 else r'\textcolor{blue}{C_F^2}'
    body = body.split(color, 1)[1].split('~', 1)[0]
    env = dict(N=N, **{'Z'+str(k): v for k, v in Z.items()}, **polynomials(loops))
    return s.expand(Arithmetic(body, env).parse())


def zeta3(expr):
    """Explicit pure-zeta3 coefficient for generic even N, before exceptions."""
    return s.expand(expr).coeff(Z[3], 1).subs({Z[2]: 0, Z[5]: 0})


@lru_cache(None)
def finite_three(name):
    """Independent finite CF^3 DIS input from the 2022 ancillary file."""
    if name not in ['CqF2NS', 'CqFLNS']: raise ValueError(name)
    text = (SOURCE/'anc/Nspace.m').read_text().split(name+'[N] ->', 1)[1]
    start = text.index('CF^3*')+len('CF^3*')
    assert text[start] == '('
    level = 0
    for end in range(start, len(text)):
        if text[end] == '(': level += 1
        if text[end] == ')': level -= 1
        if level == 0: break
    body = text[start:end+1].replace('Log[Q2/mu2]', '0')
    env = {'N': N, **{'z'+str(k): v for k, v in Z.items()}}
    def harmonic(match):
        idx = tuple(map(int, match[1].replace(' ', '').split(',')))
        key = 'h'+str(len(env)); env[key] = H(idx)
        return key
    body = re.sub(r'S\[([-\d,\s]+),\s*n\]', harmonic, body)
    body = re.sub(r'\bn\b', 'N', body)
    return s.expand(Arithmetic(body, env).parse())


def paper_special_three(name):
    """Use the paper's N=2 values; its FORM attachment disagrees there."""
    if name not in ['c2qq3', 'cLqq3']: raise ValueError(name)
    text = (ROOT/'external/arxiv-hep-ph-0504242v1/MVV6.tex').read_text()
    body = text.split('%%L %%tex'+name+' =', 1)[1].split(r'\theta(N-4)', 1)[0]
    body = body.split(r'\colour4colour{\cf^3}', 1)[1]
    body = re.search(r'\\biggl\((.*?)\\biggr\)', body, re.S)[1]
    body = re.sub(r'\{(\d+)\s*\\over\s*(\d+)\}', r'(\1)/(\2)', body)
    body = re.sub(r'\\z([345])\b', r'Z\1', body).replace(r'\*', '*')
    return Arithmetic(body, {'Z3': Z[3], 'Z4': s.Symbol('Z4'), 'Z5': Z[5]}).parse()


def manual_zeta3_controls():
    """Independent, short transcription of every relevant printed zeta3 term."""
    h = H((1,)); q0 = 4*h-3-2/(N*(N+1))
    p87 = 198*N**7+765*N**6+114*N**5-2865*N**4-3904*N**3-324*N**2+1984*N+1632
    p36 = N**5-10*N**4-37*N**3-6*N**2+56*N+48
    return {
        'cF2q12': -s.Rational(7, 12)*q0,
        'cFLq12': s.Integer(0),
        'cF2qNS20': 48*h-24*(3*N**2-N+2)/(N*(N+1)),
        'cFLqNS20': 96/(N+1),
        'cF2qNS21': 4*p87/(3*(N-2)*N**2*(N+1)**2*(N+2)*(N+3))
            -4*(-40+165*N+21*N**2)/(3*N*(N+1))*h-s.Rational(16, 3)*h**2
            +48*H((2,))+144*H((-2,)),
        'cFLqNS21': -48*p36/((N-2)*N*(N+1)**2*(N+2)*(N+3))-192*h/(N+1),
    }
