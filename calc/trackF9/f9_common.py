"""Track F9: evaluator for the two-loop gamma5-odd three-photon function of theory B at fixed internal photon
momentum K = (k, kh), external legs at khat_e = 0.  Proper-time form of Track F7 (eq. (1) of trackF_twoloop_odd.tex)
with the level sums done exactly through the closed-form arc factors, plus

  * type 'LL': both internal vertices contracted with K (the longitudinal / xi part of the photon propagator),
        vertex 1 = kslash (x) E + 1 (x) (kh.c E),   vertex 2 = -kslash (x) E^dag - 1 (x) (kh.c E^dag),
    transverse factors from [DD, E(kh)] = i kh.c E(kh) (checked against Fock matrices in a0_transverse_long.py):
        T_00(a,b) = W(a,b),  T_10(a,b) = i [W(a,b+1) + W(a+1,b)],  T_01(a,b) = -i [W(a+1,b) - W(a,b+1)],
        T_11(a,b) = W(a+2,b) - W(a,b+2) = -kh^2 C_par(a,b),
    W(a,b) = Str[(-1)^F E DD^a e^{-tA H} E^dag DD^b e^{-tB H}] (zero unless a, b even), T_ij: i (j) = 1 if vertex 1 (2)
    carries its transverse part.
  * a layer-resolving rule in the Feynman parameters (a = sum_{arc A} x mapped by a logistic variable), needed at
    large |K| (soft-fermion layers a ~ p^2/K^2), as in calc/refF9/pent.py, here with the numerical T integral.

Conventions as calc/trackF7/tf7_eval.py: r_i = -(P_1+..+P_i), s_i = r_i - sum_j x_j r_j, Delta = sum x r^2 - R^2,
F_seq = (1/32 pi^2) int d^4x int dT T^2 e^{-T Delta} sum C (2T)^{-j} W(Ta, T(1-a)); photon propagator omitted.
"""
import itertools
import os
import re
import subprocess
import sys
from math import factorial
import numpy as np
import sympy as sp
from scipy.special import roots_legendre

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
WORK = os.path.join(HERE, 'fw')
RES = os.path.join(HERE, 'results')


def sequences():
    return [('I1',) + p for p in itertools.permutations(('I2', 'e1', 'e2', 'e3'))]


def seqname(seq):
    return ''.join({'I1': 'A', 'I2': 'B', 'e1': '1', 'e2': '2', 'e3': '3'}[v] for v in seq)


def classify(seq):
    return 'SE' if seq.index('I2') in (1, 4) else 'V'


# ------------------------------------------------------------------ FORM
def frm(seq, typ):
    pos2 = seq.index('I2')
    factors = ['g5_(1)']
    for i, v in enumerate(seq):
        if v == 'I1':
            factors.append({'EE': 'g_(1,al)', 'cc': 'gi_(1)', 'LL': '(g_(1,kk)+c1*gi_(1))'}[typ])
        elif v == 'I2':
            factors.append({'EE': 'g_(1,al)', 'cc': 'gi_(1)', 'LL': '(-g_(1,kk)+c2*gi_(1))'}[typ])
        else:
            factors.append(f'g_(1,ep{v[1]})')
        X = 'dA' if i < pos2 else 'dB'
        factors.append(f'(-i_*(g_(1,l)+g_(1,s{i + 1}))+{X}*gi_(1))')
    body = '*'.join(factors)
    return f"""{HDR}
Vectors l,s1,s2,s3,s4,s5,ep1,ep2,ep3,kk;
Indices al;
Symbols dA,dB,h,c1,c2;
Tensor tl;
CFunction ff;
Local F = {body};
.sort
trace4,1;
.sort
totensor l,tl;
id tl(?a) = ff(nargs_(?a))*tl(?a);
id ff(1)*tl(?a) = 0;
id ff(3)*tl(?a) = 0;
id ff(5)*tl(?a) = 0;
id ff(2)*tl(?a) = h*dd_(?a);
id ff(4)*tl(?a) = h^2*dd_(?a);
contract;
.sort
Format 255;
Bracket c1,c2,dA,dB,h;
Print +s;
.end
"""


def run_form(seq, typ):
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(RES, exist_ok=True)
    name = f'{typ}_{seqname(seq)}'
    out = os.path.join(RES, name + '.txt')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    fn = os.path.join(WORK, name + '.frm')
    open(fn, 'w').write(frm(seq, typ))
    r = subprocess.run([FORM, '-q', '-w1', fn], cwd=WORK, capture_output=True, text=True)
    if r.returncode != 0 or 'F =' not in r.stdout:
        raise RuntimeError(name + '\n' + r.stdout[-2000:] + r.stderr[-2000:])
    open(out, 'w').write(r.stdout)
    return out


def _key(s):
    d = dict(c1=0, c2=0, dA=0, dB=0, h=0)
    for f in s.split('*'):
        b, _, e = f.partition('^')
        d[b] = int(e) if e else 1
    return (d['c1'], d['c2'], d['dA'], d['dB'], d['h'])


def parse(fn):
    txt = open(fn).read()
    body = txt[txt.index('F =') + 3:]
    body = body[:body.rindex(';')]
    out, rest = {}, []
    lines = body.split('\n')
    i = 0
    while i < len(lines):
        L = lines[i]
        mm = re.match(r'^\s*\+\s*([A-Za-z0-9^*]+)\s*\*\s*\($', L)
        if mm:
            terms = []
            i += 1
            while not re.match(r'^\s*\)\s*$', lines[i]):
                terms.append(lines[i].strip())
                i += 1
            out[_key(mm.group(1))] = ' '.join(terms)
        elif L.strip():
            rest.append(L.strip())
        i += 1
    if rest:
        out[(0, 0, 0, 0, 0)] = ' '.join(rest)
    return out


def to_python(expr):
    e = expr.replace('i_', '1j').replace('^', '**')
    e = re.sub(r'e_\((\w+),(\w+),(\w+),(\w+)\)', lambda m: f"EP['{m.group(1)},{m.group(2)},{m.group(3)},{m.group(4)}']", e)
    e = re.sub(r'\b([A-Za-z]\w*)\.([A-Za-z]\w*)\b', lambda m: f"DT['{m.group(1)}','{m.group(2)}']", e)
    return e


class Lazy(dict):
    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    def __missing__(self, key):
        v = self.fn(key)
        self[key] = v
        return v


def make_env(V):
    DT = Lazy(lambda k: np.einsum('pi,pi->p', V[k[0]], V[k[1]]))
    EP = Lazy(lambda k: np.linalg.det(np.stack([V[x] for x in k.split(',')], axis=1)))
    return {'DT': DT, 'EP': EP}


_cache = {}


def transverse_index(typ, key):
    """bracket key (c1, c2, mA, mB, j) -> (prefactor name, table name, jA, jB) or None if the transverse factor is 0.
    prefactor: 1, 'n', 1j, -1j, '-kh2'."""
    i1, i2, a, b, _ = key
    ea, eb = a % 2 == 0, b % 2 == 0
    if typ == 'EE':
        return (1, 'W', a // 2, b // 2) if ea and eb else None
    if typ == 'cc':
        return ('n', 'C', a // 2, b // 2) if ea and eb else None
    if (i1, i2) == (0, 0):
        return (1, 'W', a // 2, b // 2) if ea and eb else None
    if (i1, i2) == (1, 0):
        if not ea and eb:
            return (1j, 'W', (a + 1) // 2, b // 2)
        if ea and not eb:
            return (1j, 'W', a // 2, (b + 1) // 2)
        return None
    if (i1, i2) == (0, 1):
        if not ea and eb:
            return (-1j, 'W', (a + 1) // 2, b // 2)
        if ea and not eb:
            return (1j, 'W', a // 2, (b + 1) // 2)
        return None
    return ('-kh2', 'C', a // 2, b // 2) if ea and eb else None


def compiled(typ, seq):
    key = (typ, seq)
    if key not in _cache:
        br = parse(run_form(seq, typ))
        out = {}
        for k, v in br.items():
            ti = transverse_index(typ, k)
            if ti is not None:
                out[k] = (ti, compile(to_python(v), f'{typ}{k}', 'eval'))
        _cache[key] = out
    return _cache[key]


# ------------------------------------------------------------------ transverse factors
oA, oB, lam_s, w_s = sp.symbols('oA oB lam w', positive=True)
_WT = {}


def _build_tables(maxtot=3):
    s = oA + oB - oA * oB                         # 1 - uv with u = 1-oA, v = 1-oB
    W00 = sp.exp(-lam_s * oA * oB / s)
    C00 = (oA - oB) / s * W00                     # (v-u)/(1-uv) W00
    for name, f0 in (('W', W00), ('C', C00)):
        row = {(0, 0): f0}
        for jA in range(maxtot + 1):
            for jB in range(maxtot + 1 - jA):
                if (jA, jB) == (0, 0):
                    continue
                if jA > 0:
                    g = -2 * w_s * (1 - oA) * sp.diff(row[(jA - 1, jB)], oA)     # -d/dtA
                else:
                    g = -2 * w_s * (1 - oB) * sp.diff(row[(jA, jB - 1)], oB)
                row[(jA, jB)] = g
        for kk, g in row.items():
            _WT[(name,) + kk] = sp.lambdify((oA, oB, lam_s, w_s), g, 'numpy', cse=True)


def wfun(name, jA, jB, oa, ob, lam, w):
    if not _WT:
        _build_tables()
    return _WT[(name, jA, jB)](oa, ob, lam, w) + 0 * oa


# ------------------------------------------------------------------ Feynman-parameter rules
def duffy_simplex(dim, g):
    """barycentric subdivision, Duffy collapse; points (N, dim+1), weights summing to 1/dim!."""
    if dim == 0:
        return np.ones((1, 1)), np.ones(1)
    t, wt = roots_legendre(g)
    t = 0.5 * (t + 1); wt = 0.5 * wt
    U = np.array(list(itertools.product(t, repeat=dim)))
    WU = np.prod(np.array(list(itertools.product(wt, repeat=dim))), axis=1)
    Y = np.cumprod(U, axis=1)
    jac = np.prod([U[:, k] ** (dim - 1 - k) for k in range(dim)], axis=0)
    E = np.eye(dim + 1)
    pts, wts = [], []
    volsub = 1.0 / factorial(dim) / factorial(dim + 1)
    for perm in itertools.permutations(range(dim + 1)):
        V = np.array([E[list(perm[:j + 1])].mean(0) for j in range(dim + 1)])
        Xp = V[0][None, :] + sum(Y[:, k:k + 1] * (V[k + 1] - V[k])[None, :] for k in range(dim))
        pts.append(Xp)
        wts.append(WU * jac * volsub * factorial(dim))
    return np.vstack(pts), np.concatenate(wts)


def layer_rule(pA, pB, g_in, n_tau, tau_max):
    """x = (a y, (1-a) z), y in simplex_{pA-1}, z in simplex_{pB-1}, a = 1/(1+e^{-tau}); d^{p-1}x =
    a^{pA-1}(1-a)^{pB-1} da dy dz, da = a(1-a) dtau."""
    yA, wA = duffy_simplex(pA - 1, g_in)
    yB, wB = duffy_simplex(pB - 1, g_in)
    tt, wt = roots_legendre(n_tau)
    tau = tau_max * tt; wtau = tau_max * wt
    a = 1 / (1 + np.exp(-tau)); b = 1 / (1 + np.exp(tau))
    pts, wts, aa, bb = [], [], [], []
    for ia in range(n_tau):
        jac = a[ia] ** (pA - 1) * b[ia] ** (pB - 1) * a[ia] * b[ia] * wtau[ia]
        PA = np.repeat(a[ia] * yA, len(yB), axis=0)
        PB = np.tile(b[ia] * yB, (len(yA), 1))
        pts.append(np.hstack([PA, PB]))
        wts.append(jac * np.outer(wA, wB).ravel())
        aa.append(np.full(len(PA), a[ia])); bb.append(np.full(len(PA), b[ia]))
    return np.vstack(pts), np.concatenate(wts), np.concatenate(aa), np.concatenate(bb)


_rules = {}


def get_rule(spec, pos2):
    """spec = ('duffy', order) or ('layer', g_in, n_tau, tau_max).  Returns X (N,5), W, a, 1-a."""
    key = (spec, pos2)
    if key not in _rules:
        if spec[0] == 'duffy':
            X, W = duffy_simplex(4, spec[1])
            a = X[:, :pos2].sum(1)
            _rules[key] = (X, W, a, X[:, pos2:].sum(1))
        else:
            _rules[key] = layer_rule(pos2, 5 - pos2, spec[1], spec[2], spec[3])
    return _rules[key]


def momenta(seq, k, p):
    P = {'I1': k, 'I2': -k, 'e1': p[0], 'e2': p[1], 'e3': p[2]}
    r, acc = [], np.zeros(4)
    for v in seq:
        acc = acc - P[v]
        r.append(acc.copy())
    return np.array(r)


_TN = {}


def F_seq(typ, seq, k, kh2, p, eps_list, w=1.0, n=1.0, spec=('duffy', 5), nT=64, chunk=4000, tlo=1e-10, tspan=50.0,
          split=False):
    """Odd part of one sequence.  typ: 'EE', 'cc' (sum over the n transverse polarizations), 'LL' (both internal
    vertices contracted with K).  Returns complex array (len(eps_list),); photon propagator not included.
    split=True: returns (4, len(eps_list)), the parts with (c1, c2) = (0,0), (1,0), (0,1), (1,1) (type LL: which
    internal vertices carry their transverse part)."""
    code = compiled(typ, seq)
    pos2 = seq.index('I2')
    r = momenta(seq, k, p)
    X, WX, AA, BB = get_rule(spec, pos2)
    lam = kh2 / (2 * w)
    if nT not in _TN:
        _TN[nT] = roots_legendre(nT)
    TY, TW = _TN[nT]
    need = sorted(set(ti[1:] for ti, _ in code.values()))
    total = np.zeros((4, len(eps_list)), complex)
    rr = np.einsum('ij,ij->i', r, r)
    for c0 in range(0, len(WX), chunk):
        x = X[c0:c0 + chunk]; wx = WX[c0:c0 + chunk]; a = AA[c0:c0 + chunk]; b = BB[c0:c0 + chunk]
        R = x @ r
        s = r[None, :, :] - R[:, None, :]
        # Delta = sum_i x_i |r_i - R|^2 (positive form; avoids cancellation in the thin layers)
        Delta = np.einsum('pi,pi->p', x, np.einsum('pia,pia->pi', s, s))
        Delta = np.maximum(Delta, 1e-300)
        Deff = Delta + a * b * kh2
        ylo = np.log(tlo / Deff)
        yhi = np.log(tspan / Delta)
        half = 0.5 * (yhi - ylo)
        y = (ylo + half)[:, None] + half[:, None] * TY[None, :]
        T = np.exp(y)
        base = half[:, None] * TW[None, :] * T ** 3 * np.exp(-T * Delta[:, None])     # dT T^2 = T^3 dy
        oa = -np.expm1(-2 * w * T * a[:, None])
        ob = -np.expm1(-2 * w * T * b[:, None])
        Wv = {nd: wfun(nd[0], nd[1], nd[2], oa, ob, lam, w) for nd in need}
        V = {f's{i + 1}': s[:, i, :] for i in range(5)}
        V['kk'] = np.broadcast_to(k, (len(wx), 4))
        Jd = {}
        for key, (ti, _) in code.items():
            jk = (ti[1:], key[4])
            if jk not in Jd:
                Jd[jk] = (base * (2 * T) ** (-key[4]) * Wv[ti[1:]]).sum(1)
        for ie, ep in enumerate(eps_list):
            for j in range(3):
                V[f'ep{j + 1}'] = np.broadcast_to(ep[j], (len(wx), 4))
            env = make_env(V)
            acc = np.zeros((4, len(wx)), complex)
            for key, (ti, cc) in code.items():
                pre = {'n': n, '-kh2': -kh2}.get(ti[0], ti[0])
                acc[key[0] + 2 * key[1]] += pre * eval(cc, {}, env) * Jd[(ti[1:], key[4])]
            total[:, ie] += acc @ wx
    total = total / (32 * np.pi ** 2)
    return total if split else total.sum(0)


if __name__ == '__main__':
    for t in ('EE', 'cc', 'LL'):
        for s in sequences():
            print(run_form(s, t), len(compiled(t, s)))
