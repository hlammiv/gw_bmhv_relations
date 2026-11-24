"""Track F7: numerical evaluation of the two-loop gamma5-odd fermion loop of theory B at fixed internal photon
momentum K = (k, kh), external legs at khat_e = 0 (net injected transverse momentum Khat = 0).

Odd part of one cyclic sequence (gen_form.py), proper time t_i = T x_i:
   F_seq = (1/16pi^2)(1/2) int_simplex d^4x int_0^inf dT T^2 e^{-T Delta} sum_{mA,mB,k} C_{mA mB k}(s_i, ep) (2T)^{-k}
           W^{type}_{mA mB}(T a, T(1-a)),
   a = sum_{arc A} x_i,  W_{2jA, 2jB} = (-d/dtA)^jA (-d/dtB)^jB W_00 (tf7_transverse), photon propagator 1/K^2 omitted.
Momentum routing: q_i = q_{i-1} - P_i, r_i = -(P_1 + ... + P_i), s_i = r_i - sum_j x_j r_j, Delta = sum x r^2 - R^2.
P(I1) = k, P(I2) = -k, P(e_j) = p_j (4D parts).  Euclidean dot products, eps_1234 = +1 (FORM e_).
"""
import itertools
import os
import re
from math import factorial
import numpy as np
import sympy as sp
from scipy.special import roots_legendre

import gen_form as GF
import tf7_transverse as TF

HERE = os.path.dirname(os.path.abspath(__file__))
VECS = ['s1', 's2', 's3', 's4', 's5', 'ep1', 'ep2', 'ep3']


# ------------------------------------------------------------------ FORM output -> python
def parse(fn):
    txt = open(fn).read()
    body = txt[txt.index('F =') + 3:]
    body = body[:body.rindex(';')]
    out = {}
    rest = []
    lines = body.split('\n')
    i = 0
    while i < len(lines):
        L = lines[i]
        mm = re.match(r'^\s*\+\s*([A-Za-z0-9^*]+)\s*\*\s*\($', L)
        if mm:
            key = mm.group(1)
            terms = []
            i += 1
            while not re.match(r'^\s*\)\s*$', lines[i]):
                terms.append(lines[i].strip())
                i += 1
            out[_key(key)] = ' '.join(terms)
        elif L.strip():
            rest.append(L.strip())
        i += 1
    if rest:
        out[(0, 0, 0)] = ' '.join(rest)
    return out


def _key(s):
    mA = mB = k = 0
    for f in s.split('*'):
        b, _, e = f.partition('^')
        e = int(e) if e else 1
        if b == 'dA':
            mA = e
        elif b == 'dB':
            mB = e
        elif b == 'h':
            k = e
    return (mA, mB, k)


def to_python(expr):
    e = expr.replace('i_', '1j').replace('^', '**')
    e = re.sub(r'e_\((\w+),(\w+),(\w+),(\w+)\)', lambda m: f"EP['{m.group(1)},{m.group(2)},{m.group(3)},{m.group(4)}']", e)
    e = re.sub(r'\b(\w+)\.(\w+)\b', lambda m: f"DT['{m.group(1)}','{m.group(2)}']", e)
    return e


class Lazy(dict):
    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    def __missing__(self, key):
        v = self.fn(key)
        self[key] = v
        return v


_EPS = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    _EPS[p] = np.linalg.det(np.eye(4)[list(p)])


def make_env(V):
    """V: dict name -> (npts, 4) arrays."""
    DT = Lazy(lambda k: np.einsum('pi,pi->p', V[k[0]], V[k[1]]))
    EP = Lazy(lambda k: np.linalg.det(np.stack([V[x] for x in k.split(',')], axis=1)))   # eps_{abcd} v1^a..v4^d
    return {'DT': DT, 'EP': EP}


_cache = {}


def compiled(typ, seq):
    key = (typ, seq)
    if key not in _cache:
        fn = GF.run_one(seq, typ)
        br = parse(fn)
        _cache[key] = {k: compile(to_python(v), f'{typ}{k}', 'eval') for k, v in br.items()}
    return _cache[key]


# ------------------------------------------------------------------ transverse factors (stable form)
oA, oB = sp.symbols('oA oB', positive=True)


def _wtab(maxj=2):
    bf = TF.base_functions()
    u, v, w, lam, n = TF.u, TF.v, TF.w, TF.lam, TF.n
    tab = {}
    for name, f0 in (('EE', bf['W00']), ('cc', bf['C00'])):
        f = f0.subs({u: 1 - oA, v: 1 - oB})
        for jA in range(maxj + 1):
            for jB in range(maxj + 1):
                g = f
                for _ in range(jA):
                    g = -2 * w * (1 - oA) * sp.diff(g, oA)     # d/dtA = 2w(1-oA) d/doA
                for _ in range(jB):
                    g = -2 * w * (1 - oB) * sp.diff(g, oB)
                tab[(name, 2 * jA, 2 * jB)] = sp.lambdify((oA, oB, lam, w, n), g, "numpy")
    return tab


WTAB = None


def wfun(typ, mA, mB, tA, tB, lam, w, n):
    global WTAB
    if WTAB is None:
        WTAB = _wtab()
    oa = -np.expm1(-2 * w * tA)
    ob = -np.expm1(-2 * w * tB)
    val = WTAB[(typ, mA, mB)](oa, ob, lam, w, n)
    return np.broadcast_to(val, np.broadcast(tA, tB).shape)


# ------------------------------------------------------------------ simplex rule (as calc/trackF6na/tf6_common.py)
def simplex_rule(dim, order):
    g, wg = roots_legendre(order)
    g = 0.5 * (g + 1)
    wg = 0.5 * wg
    V = np.eye(dim + 1)
    nodes, wts = [], []
    for perm in itertools.permutations(range(dim + 1)):
        verts = [V[list(perm[:j + 1])].mean(0) for j in range(dim + 1)]
        A = verts[0]
        M = np.array([verts[j + 1] - verts[j] for j in range(dim)])
        vol = abs(np.linalg.det(np.array([verts[j + 1][:dim] - A[:dim] for j in range(dim)]))) / factorial(dim)
        grids = np.meshgrid(*([g] * dim), indexing='ij')
        wgr = np.meshgrid(*([wg] * dim), indexing='ij')
        U = [x.ravel() for x in grids]
        WU = np.prod([x.ravel() for x in wgr], axis=0)
        pt = np.zeros((len(WU), dim + 1))
        cum = np.ones(len(WU))
        jac = np.ones(len(WU))
        for j in range(dim):
            cum = cum * U[j]
            pt += cum[:, None] * M[j][None, :]
            jac *= U[j]**(dim - 1 - j)
        pt += A
        nodes.append(pt)
        wts.append(WU * jac * vol * factorial(dim))   # sums to the simplex volume 1/dim!
    return np.vstack(nodes), np.concatenate(wts)


_rules = {}


def rule(dim, order):
    if (dim, order) not in _rules:
        _rules[(dim, order)] = simplex_rule(dim, order)
    return _rules[(dim, order)]


TY, TW = roots_legendre(64)


# ------------------------------------------------------------------ one sequence
def momenta(seq, k, p):
    P = {'I1': k, 'I2': -k, 'e1': p[0], 'e2': p[1], 'e3': p[2]}
    r = []
    acc = np.zeros(4)
    for v in seq:
        acc = acc - P[v]
        r.append(acc.copy())
    return np.array(r)


def F_seq(typ, seq, k, kh2, p, eps_list, w=1.0, n=1.0, order=6, chunk=6000, tlo=1e-9, tspan=60.0):
    """Odd part of one sequence, type EE or cc, at internal photon (k, |kh|^2 = kh2); external momenta p (3,4);
    eps_list: list of polarization triples (3,4).  Returns complex array (len(eps_list),), photon propagator not
    included."""
    code = compiled(typ, seq)
    pos2 = seq.index('I2')
    r = momenta(seq, k, p)
    X, WX = rule(4, order)
    lam = kh2 / (2 * w)
    total = np.zeros(len(eps_list), complex)
    for c0 in range(0, len(WX), chunk):
        x = X[c0:c0 + chunk]
        wx = WX[c0:c0 + chunk]
        R = x @ r
        s = r[None, :, :] - R[:, None, :]
        Delta = x @ np.einsum('ij,ij->i', r, r) - np.einsum('pi,pi->p', R, R)
        Delta = np.maximum(Delta, 1e-300)
        a = x[:, :pos2].sum(1)
        ylo = np.log(tlo) * np.ones_like(Delta)
        yhi = np.log(tspan / Delta)
        half = 0.5 * (yhi - ylo)
        y = (ylo + half)[:, None] + half[:, None] * TY[None, :]
        T = np.exp(y)
        wT = half[:, None] * TW[None, :] * T                # dT = T dy
        base = wT * T**2 * np.exp(-T * Delta[:, None])
        tA = T * a[:, None]
        tB = T * (1 - a)[:, None]
        Jd = {}
        for key in code:
            mA, mB, kk = key
            Wv = wfun(typ, mA, mB, tA, tB, lam, w, n)
            Jd[key] = (base * (2 * T)**(-kk) * Wv).sum(1)
        for ie, ep in enumerate(eps_list):
            V = {f's{i + 1}': s[:, i, :] for i in range(5)}
            for j in range(3):
                V[f'ep{j + 1}'] = np.broadcast_to(ep[j], (len(wx), 4))
            env = make_env(V)
            acc = np.zeros(len(wx), complex)
            for key, cc in code.items():
                acc += eval(cc, {}, env) * Jd[key]
            total[ie] += (wx * acc).sum()
    return total / (16 * np.pi**2) / 2


def F_all(k, kh2, p, ep, types=('EE', 'cc'), seqs=None, **kw):
    """dict (typ, seq) -> value."""
    seqs = seqs or GF.sequences()
    return {(t, s): F_seq(t, s, k, kh2, p, ep, **kw) for t in types for s in seqs}


def classify(seq):
    pos2 = seq.index('I2')
    return 'SE' if pos2 in (1, 4) else 'V'
