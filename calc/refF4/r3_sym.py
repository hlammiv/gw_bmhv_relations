"""Symbolic Gaussian averages for the core-coupled (a2) photon: gamma^mu coefficient (mu perpendicular to p)
of  (Feynman)  gamma^nu N gamma_nu  and (gauge part)  kslash N kslash,  N in {qslash g^mu qslash, g^mu, 2 q^mu qslash},
with k = (1-x) p + l, q = x p - l, <l_i l_j> = S delta_ij, |p| = 1 along axis 3, mu = 0."""
import sympy as sp, itertools, pickle
x, S = sp.symbols('x S', positive=True)
I = sp.I
s0 = sp.eye(2); sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -I], [I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
Z = sp.zeros(2)
def blk(a, b, c, d): return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
G = [blk(Z, -I * s, I * s, Z) for s in (sx, sy, sz)] + [blk(Z, s0, s0, Z)]
for a in range(4):
    for b in range(4):
        assert sp.simplify(G[a] * G[b] + G[b] * G[a] - 2 * (a == b) * sp.eye(4)) == sp.zeros(4)
l = sp.symbols('l0:4')
p = [0, 0, 0, 1]
k = [(1 - x) * p[i] + l[i] for i in range(4)]
q = [x * p[i] - l[i] for i in range(4)]
sl = lambda v: sum((v[i] * G[i] for i in range(4)), sp.zeros(4))
mu = 0
N = {'qgq': sl(q) * G[mu] * sl(q), 'g': G[mu], 'qq': 2 * q[mu] * sl(q)}
def gauss(expr):
    P = sp.Poly(sp.expand(expr), *l)
    out = 0
    for mon, c in P.terms():
        if any(e % 2 for e in mon): continue
        m = 1
        for e in mon:
            m *= {0: 1, 2: S, 4: 3 * S**2, 6: 15 * S**3}[e]
        out += c * m
    return sp.expand(out)
res = {}
for key, Nm in N.items():
    feyn = sum((G[nu] * Nm * G[nu] for nu in range(4)), sp.zeros(4))
    gauge = sl(k) * Nm * sl(k)
    res[('F', key)] = gauss((G[mu] * feyn).trace() / 4)
    res[('X', key)] = gauss((G[mu] * gauge).trace() / 4)
    print(key, ' Feynman:', res[('F', key)], '   gauge:', res[('X', key)])
pickle.dump({kk: str(v) for kk, v in res.items()}, open('r3_sym.pkl', 'wb'))
