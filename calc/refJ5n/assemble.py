"""Referee J5n: assemble own bare functions, check locality, renormalize (minimal subtraction of the remaining local
poles), compare with the worker's renormalized functions, own RG extraction of b2 (C_A S2^2 colour).
Inputs: res2.pkl (one/two loop), res3_<S>_<grp>.pkl (three loop), eng1 (one-loop ghost loop)."""
import sys, os, pickle, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sympy as sp
from graphs1 import T_ghostloop, Gt as Gt1an
ep, L, xi, z2, z3 = sp.symbols('ep L xi z2 z3')
CA, C2, S2, a = sp.symbols('CA C2 S2 a')
u1, u2 = sp.symbols('u1 u2')
K = {'CA': (519 * xi**2 + 712 * xi - 16231) / sp.Integer(86400)}        # E11 (KS/L convention), kinetic -K
LAM2_L7 = -(1 / (4 * ep**2) + (33 * xi**2 - 241 * xi - 1072) / (1440 * ep))  # minus L7 C_AS2 vertex poles (BMHV), as quoted
r2 = pickle.load(open(os.path.join(HERE, 'res2.pkl'), 'rb'))
r3 = {}
for f in glob.glob(os.path.join(HERE, 'res3_*_*.pkl')):
    s, g = os.path.basename(f)[5:-4].split('_', 1)
    r3[(s, g)] = pickle.load(open(f, 'rb'))
out = []
def P(*x):
    s = ' '.join(str(y) for y in x); print(s); out.append(s)


def colpart(e, mono):
    """coefficient of a colour monomial (CA^i C2^j S2^k) in e"""
    e = sp.expand(e)
    Pl = sp.Poly(e, CA, C2, S2)
    return sp.expand(Pl.as_dict().get(mono, 0))


def poles_split(e):
    e = sp.expand(e)
    pol = sum(e.coeff(ep, -k) * ep**-k for k in range(1, 5))
    fin = e.coeff(ep, 0)
    return sp.expand(pol), sp.expand(fin)


def boxCA(e):
    return colpart(e, (1, 0, 2)) * CA * S2**2 if e.has(S2**2) else colpart(e, (1, 0, 1)) * CA * S2


R = {}
for s in 'BN':
    lam1 = -(3 + xi) * CA / (4 * ep)
    # one loop
    T1 = r2[(s, 'T1gl')] + T_ghostloop(s) + r2[(s, 'T1bub')]
    # tree-level BM one-loop S2 GG counterterm (transverse part): -P.X_s
    T1 += S2 * ((-sp.Rational(2, 3) / ep + sp.Rational(5, 6) - sp.Rational(1, 3)) if s == 'B' else -sp.Rational(2, 3) / ep)
    # two loop C_A S2
    bub = r2[(s, 'bub1')]
    T2 = (r2[(s, 'TA2')] + r2[(s, 'TB2')] + colpart(r2[(s, 'box2')], (1, 0, 1)) * CA * S2 + r2[(s, 'tri2')]
          + 2 * lam1 * bub)
    Gt1 = r2[(s, 'Gt1')]; Gt2 = r2[(s, 'GtA2')]
    V1 = r2[(s, 'V1')]; V2 = r2[(s, 'VA2')] + r2[(s, 'VB2')] + r2[(s, 'vtri2')]
    have3 = all((s, g) in r3 for g in ('TA', 'TB', 'TC', 'Db', 'Ds', 'Tb', 'Ts', 'E', 'F', 'GtA', 'VA', 'VB', 'Vb', 'Vs'))
    fun = {'T': [T1, T2], 'Gt': [Gt1, Gt2], 'V': [V1, V2]}
    if have3:
        S = lambda g: sp.expand(sum(r3[(s, g)].values()))
        D = colpart(S('Db') + S('Ds'), (1, 0, 2)) * CA * S2**2 + S('Tb') + S('Ts')
        kin = r2[(s, 'kin')]
        G = 2 * (u2 / ep**2 + u1 / ep) * CA * S2 * r2[(s, 'bub2')] + (K['CA'] * CA * S2 * kin if s == 'B' else 0)
        T3 = S('TA') + S('TB') + S('TC') + D + S('E') + S('F') + G
        T3 = colpart(T3, (1, 0, 2)) * CA * S2**2
        # locality fixes u1, u2
        pol, _ = poles_split(T3)
        eqs = [c for c in sp.Poly(sp.expand(pol * ep**4), L, ep).coeffs()] if False else []
        Pp = sp.Poly(sp.expand(pol * ep**4), L)
        eqs = [sp.expand(c) for (k,), c in Pp.terms() if k > 0]
        eqs = [sp.Poly(e_, ep).coeffs() for e_ in eqs]
        eqs = [c for cs in eqs for c in cs]
        sol = sp.solve(eqs, [u1, u2], dict=True)
        P(s, 'two-loop C_AS2 vertex counterterm from three-loop locality:', sol)
        if sol:
            lam2 = sp.expand(sol[0][u2] / ep**2 + sol[0][u1] / ep)
            P(s, '   lambda2 =', lam2, ('; L7 value (BMHV) = %s ; diff = %s' % (LAM2_L7, sp.simplify(lam2 - LAM2_L7))) if s == 'B' else '')
            T3 = sp.expand(T3.subs(sol[0]))
        fun['T'].append(T3)
        fun['Gt'].append(colpart(S('GtA'), (1, 0, 2)) * CA * S2**2)
        fun['V'].append(colpart(S('VA') + S('VB') + S('Vb') + S('Vs'), (1, 0, 2)) * CA * S2**2)
    for f, lst in fun.items():
        Rf = 1
        for n, e in enumerate(lst, 1):
            pol, fin = poles_split(e)
            nonloc = sp.expand(pol - pol.subs(L, 0))
            P(s, f, 'order', n, 'non-local poles:', 'none' if nonloc == 0 else nonloc)
            P(s, f, 'order', n, 'local poles:', sp.factor_terms(sp.collect(pol, ep)))
            Rf += a**n * fin
        R[(s, f)] = sp.expand(Rf)
pickle.dump(R, open(os.path.join(HERE, 'R_own.pkl'), 'wb'))

# compare with the worker's renormalized functions
sys.argv = ['x', os.path.join(HERE, '..', 'trackJ5n', 'analysis.out')]
import re
COL = {'CA': CA, 'S2': S2, 'CAS2': CA * S2, 'C2S2': C2 * S2, 'S2^2': S2**2, 'CAS2^2': CA * S2**2, 'C2S2^2': C2 * S2**2}
W = {}
cur = None
for l in open(sys.argv[1]).read().split('\n'):
    m = re.search(r'\] ([BN]) (T|Gt|V) order (\d) (\S+): non-local', l)
    if m: cur = (m.group(1), m.group(2), int(m.group(3)), m.group(4)); continue
    if cur and 'finite' in l:
        W[cur] = sp.sympify(l.split(':', 1)[1], locals={'xi': xi, 'L': L, 'z3': z3}); cur = None
mon = {'CA': (1, 0, 0), 'S2': (0, 0, 1), 'CAS2': (1, 0, 1), 'CAS2^2': (1, 0, 2)}
for (s, f, n, c), w in sorted(W.items()):
    if c not in mon or (s, f) not in R: continue
    mine = colpart(sp.expand(R[(s, f)]).coeff(a, n), mon[c])
    if n == 3 and not mine: continue
    d = sp.simplify(sp.expand(mine - w))
    P('compare', s, f, n, c, 'EQUAL' if d == 0 else 'DIFF: %s' % d)
open(os.path.join(HERE, 'assemble.out'), 'w').write('\n'.join(out) + '\n')
