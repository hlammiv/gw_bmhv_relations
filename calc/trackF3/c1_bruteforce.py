"""C1: the Wick engine tf3_wick against explicit matrices at n = 1, 2, 3 (fixed, oblique ell and kap).

Explicit matrices: tf2_sparse.LevelTransverse (total-level truncation N_B + N_F <= L, DD exact, only E truncated);
verified there and by the referee (refF4/r5).  Every chain needed for the vertex at khat_e != 0, the self-energy
column folded with E(khat_e), the transverse-polarization vertex and the charge-mismatch insertions (-1)^F is
evaluated both ways.  Also checks gauss_average() against direct numerical integration over ell at n = 1 and n = 2.
"""
import sys, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackF2'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sy
from scipy.integrate import quad, dblquad
from tf2_sparse import LevelTransverse
import tf3_wick as W

ok = True
def report(name, dev, tol):
    global ok
    good = bool(dev < tol); ok &= good
    print(f"   {name}: {dev:.1e}  {'OK' if good else 'FAIL'}", flush=True)

u1s, u2s = sy.symbols('u1 u2')
wv = 1.3
U = {u1s: 0.55, u2s: 0.35}


def brute(factors, T, vecs):
    """explicit-matrix value of <0| prod factors |0>; named indices summed over components."""
    dim = T.dim
    cache = brute.cache.setdefault(id(T), {})
    def el_apply(e, assign, vec):
        if e[0] == 'E':
            key = ('E', tuple(sorted(e[1].items())))
            if key not in cache:
                v = sum(float(cf) * vecs[b] for b, cf in e[1].items())
                cache[key] = T.E(v * np.sqrt(2 * wv))
            return cache[key] @ vec
        if e[0] == 'H':
            uB = complex(sy.sympify(e[1]).subs(U)); uF = complex(sy.sympify(e[2]).subs(U))
            return (uB**T.NB * uF**T.Fdeg) * vec
        kind, idx = e[1], e[2]
        ops = {'a': T.a, 'ad': T.ad, 'p': T.psi, 'pd': T.psid}[kind]
        if idx[0] == 'n':
            return ops[assign[idx[1]]] @ vec
        v = sum(complex(sy.sympify(cf).subs(W.w, wv)) * vecs[b] for b, cf in idx[1].items())
        return sum(v[d] * (ops[d] @ vec) for d in range(T.n))
    total = 0
    for cf, els in W.expand_chain(factors):
        names = sorted({e[2][1] for e in els if e[0] == 'op' and e[2][0] == 'n'})
        for vals in itertools.product(range(T.n), repeat=len(names)):
            assign = dict(zip(names, vals))
            vec = T.vac.astype(complex)
            for e in reversed(els):
                vec = el_apply(e, assign, vec)
            total += complex(sy.sympify(cf).subs(W.w, wv)) * (T.vac @ vec)
    return total
brute.cache = {}


def engine(factors, vecs):
    g = W.chain_value(factors)
    l, k = vecs['l'], vecs['k']
    sub = {W.ll: l @ l, W.lk: l @ k, W.kk: k @ k, W.w: wv, **U}
    tot = 0
    for logW, poly in g.items():
        tot += complex(poly.subs(sub).subs(W.n, len(l))) * np.exp(complex(logW.subs(sub)))
    return tot


def chains():
    """(label, factor list) for a representative set of chains (E_e = E(kap) at the external vertex)."""
    out = []
    lv, ke, ml = {'l': 1}, {'k': 1}, {'l': -1}
    r = sy.sqrt(2 * W.w)
    for b2, b1 in itertools.product((0, 1), repeat=2):
        D2 = W.DD() if b2 else W.one(); D1 = W.DD() if b1 else W.one()
        a = W.fresh()
        # 4D polarizations, internal Feynman
        out.append((f'4D  b={b2}{b1}', [W.E(lv), D2, W.Hev(u2s), W.E(ke), D1, W.Hev(u1s), W.E(ml)]))
        out.append((f'tr  b={b2}{b1}', [W.E(lv), W.c(a), W.DD() if b2 else W.one(), W.Hev(u2s), W.E(ke),
                                        W.DD() if b1 else W.one(), W.Hev(u1s), W.c(a), W.E(ml)]))
        # gauge: ell.c on both sides
        out.append((f'lc-lc b={b2}{b1}', [W.E(lv), W.lin((r, W.c(('v', lv)))), W.DD() if b2 else W.one(), W.Hev(u2s),
                                           W.E(ke), W.DD() if b1 else W.one(), W.Hev(u1s), W.lin((r, W.c(('v', lv)))), W.E(ml)]))
        # mismatch insertions: (-1)^F next to internal and external vertices
        out.append((f'par b={b2}{b1}', [W.E(lv), W.parity(), W.DD() if b2 else W.one(), W.Hev(u2s), W.parity(), W.E(ke),
                                        W.DD() if b1 else W.one(), W.Hev(u1s), W.parity(), W.E(ml)]))
    # external transverse polarization kap.c, with one or two DD
    for b2, b1 in itertools.product((0, 1), repeat=2):
        a = W.fresh()
        out.append((f'ext kap.c 4D b={b2}{b1}', [W.E(lv), W.DD() if b2 else W.one(), W.Hev(u2s), W.c(('v', ke)), W.E(ke),
                                                W.DD() if b1 else W.one(), W.Hev(u1s), W.E(ml)]))
        out.append((f'ext kap.c tr b={b2}{b1}', [W.E(lv), W.c(a), W.DD() if b2 else W.one(), W.Hev(u2s), W.c(('v', ke)), W.E(ke),
                                                W.DD() if b1 else W.one(), W.Hev(u1s), W.c(a), W.E(ml)]))
    # self-energy folded with E_e on the left or right
    for b in (0, 1):
        a = W.fresh()
        out.append((f'Sigma E_e left  4D b={b}', [W.E(ke), W.E(lv), W.DD() if b else W.one(), W.Hev(u1s), W.E(ml)]))
        out.append((f'Sigma E_e right tr b={b}', [W.E(lv), W.c(a), W.DD() if b else W.one(), W.Hev(u1s), W.c(a), W.E(ml), W.E(ke)]))
    return out


cases = [(1, 40, np.array([0.45]), np.array([-0.6])),
         (2, 18, np.array([0.4, -0.3]), np.array([0.35, 0.5])),
         (3, 10, np.array([0.3, -0.2, 0.25]), np.array([0.2, 0.3, -0.25]))]
for nn, L, lvec, kvec in cases:
    T = LevelTransverse(nn, L, wv)
    vecs = {'l': lvec, 'k': kvec}
    print(f"n = {nn}: dim {T.dim}", flush=True)
    dev = 0
    for lab, F in chains():
        b = brute(F, T, vecs); e = engine(F, vecs)
        dev = max(dev, abs(b - e))
        if abs(b - e) > 1e-8:
            print('      mismatch', lab, b, e)
    report(f"all {len(chains())} chains, engine vs explicit matrices (max abs dev)", dev, 1e-9 if nn < 3 else 1e-7)

# Gaussian average vs direct integration over lhat at n = 1, 2 (one chain with ell^4 structure)
print("gauss_average vs direct lhat integration")
sv = 0.37
lv, ke, ml = {'l': 1}, {'k': 1}, {'l': -1}
r = sy.sqrt(2 * W.w)
F = [W.E(lv), W.lin((r, W.c(('v', lv)))), W.DD(), W.Hev(u2s), W.E(ke), W.DD(), W.Hev(u1s), W.lin((r, W.c(('v', lv)))), W.E(ml)]
g = W.chain_value(F)
ga = W.gauss_average(g)
for nn, kvec in ((1, np.array([0.7])), (2, np.array([0.5, -0.4]))):
    a0 = 1 - U[u1s] * U[u2s]; sg = sv + a0 / (2 * wv)
    val = complex(ga.subs({W.n: nn, W.kk: kvec @ kvec, W.w: wv, W.sig: sg, W.s: sv, **U}))
    fl = [(sy.lambdify((W.ll, W.lk), p.subs({W.kk: kvec @ kvec, W.w: wv, W.n: nn, **U})),
           sy.lambdify((W.ll, W.lk), lw.subs({W.kk: kvec @ kvec, W.w: wv, **U}))) for lw, p in g.items()]
    def f(lh):
        l = lh / np.sqrt(2 * wv); a, b = l @ l, l @ kvec
        return sum(complex(P(a, b)) * np.exp(complex(Lw(a, b))) for P, Lw in fl).real * np.exp(-sv * lh @ lh)
    if nn == 1:
        num = quad(lambda x: f(np.array([x])), -12, 12, epsabs=1e-12, limit=200)[0] / (2 * np.pi)
    else:
        num = dblquad(lambda y, x: f(np.array([x, y])), -9, 9, -9, 9, epsabs=1e-10)[0] / (2 * np.pi)**2
    num *= (4 * np.pi)**(nn / 2) * sg**(nn / 2)
    report(f"n = {nn}: closed form {val.real:+.10f} vs quadrature {num:+.10f}", abs(val - num), 1e-8)

print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
