"""Track J6: evaluate the one-loop fermion-sector breaking  M_a = (i/16 pi^2)(x_a pslash + y_a qslash)
(FORM output a1_delta.out, tags -> generator words) for one SM family (u,d,nu,e; three colours),
Dirac pairing, with evanescent gauge couplings That^b.  Background-field Ward identity (CFV 2205.10381).

Counterterm  L_fct = psibar_X gbar^mu ( K_X i d_mu + G_X^a A^a_mu ) psi_X ,
      [T_X^a, K_X] = x_X^a/16pi^2 ,   G_X^a = K_X T_X^a + y_X^a/16pi^2 .
Conventions: L = psibar i dslash psi + psibar gbar^mu (T_L^a P_L + T_R^a P_R) psi A^a_mu + psibar ghat^mu That^a psi Ahat^a_mu,
gauge propagator -i[g - (1-xi) k k/k^2]/k^2  (xi = 1 Feynman).
"""
import re, sys, itertools
import sympy as sp

gs, g, gp, xi = sp.symbols('g_s g gp xi', positive=True)
cg, cz, cs = sp.symbols('c_gamma c_Z c_s')       # evanescent photon, Z, gluon switches
sw, cw = gp / sp.sqrt(g**2 + gp**2), g / sp.sqrt(g**2 + gp**2)
e = g * sw

# ---------------- fermion space: (u_r,u_g,u_b,d_r,d_g,d_b,nu,e)
def gm():
    l = [sp.zeros(3, 3) for _ in range(8)]
    I = sp.I
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -I; l[1][1, 0] = I
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -I; l[4][2, 0] = I
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -I; l[6][2, 1] = I
    l[7] = sp.diag(1, 1, -2) / sp.sqrt(3)
    return [m / 2 for m in l]

def emb(q2, l2):
    """q2: 2x2 flavour matrix on (u,d) (x) colour unit; l2: 2x2 on (nu,e)"""
    M = sp.zeros(8, 8)
    for i in range(2):
        for j in range(2):
            for c in range(3):
                M[3 * i + c, 3 * j + c] = q2[i, j]
            M[6 + i, 6 + j] = l2[i, j]
    return M

def col(t):
    M = sp.zeros(8, 8)
    for i in range(2):
        for a in range(3):
            for b in range(3):
                M[3 * i + a, 3 * i + b] = t[a, b]
    return M

s1 = sp.Matrix([[0, 1], [1, 0]]) / 2
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2
s3 = sp.Matrix([[1, 0], [0, -1]]) / 2
Q = emb(sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3)), sp.diag(0, -1))
T3 = emb(s3, s3)
YL = emb(sp.eye(2) / 6, -sp.eye(2) / 2)
YR = Q.copy()                                   # Y_R = Q (nu_R sterile)
Z8 = sp.zeros(8, 8)
names = ['G%d' % i for i in range(1, 9)] + ['W1', 'W2', 'Z', 'A']
TL = [gs * col(t) for t in gm()] + [g * emb(s1, s1), g * emb(s2, s2), (g / cw) * (T3 - sw**2 * Q), e * Q]
TR = [gs * col(t) for t in gm()] + [Z8, Z8, (g / cw) * (-sw**2 * Q), e * Q]
# check: Z and A are the rotation of (W3,B)
assert sp.simplify(cw * g * T3 - sw * gp * YL - TL[10]) == Z8 and sp.simplify(sw * g * T3 + cw * gp * YL - TL[11]) == Z8
assert sp.simplify(-sw * gp * YR - TR[10]) == Z8 and sp.simplify(cw * gp * YR - TR[11]) == Z8
TH = [cs * gs * col(t) for t in gm()] + [Z8, Z8, cz * (-sw * gp) * Q, cg * e * Q]
NB = 12

def simp(M):
    return M.applyfunc(lambda z: sp.factor(sp.simplify(z)))

# structure constants from the (faithful) left-handed representation: [T^a,T^b] = i f^{abc} T^c
def structure_constants():
    cols = [sp.Matrix(list(TL[c])) for c in range(NB)]
    A = sp.Matrix.hstack(*cols)
    AtA_inv = (A.H * A).inv()
    f = {}
    for a in range(NB):
        for b in range(a + 1, NB):
            C = TL[a] * TL[b] - TL[b] * TL[a]
            if C == Z8:
                continue
            v = AtA_inv * (A.H * sp.Matrix(list(C)))
            v = v.applyfunc(sp.simplify)
            assert (A * v - sp.Matrix(list(C))).applyfunc(sp.simplify) == sp.zeros(64, 1)
            for c in range(NB):
                if v[c] != 0:
                    f[(a, b, c)] = sp.simplify(v[c] / sp.I)
                    f[(b, a, c)] = -f[(a, b, c)]
    return f

F = structure_constants()

# ---------------- parse FORM output
def parse(fn='a1_delta.out'):
    txt = open(fn).read()
    res = {}
    for nm in ('mL', 'mR'):
        body = txt.split(nm + ' =')[1].split(';')[0]
        parts = re.split(r'\+\s*([pq])\(rho\)\s*\*\s*\(', body)
        for k in range(1, len(parts), 2):
            mom = parts[k]
            expr = parts[k + 1].rsplit(')', 1)[0]
            res[(nm[1], mom)] = sp.expand(sp.sympify(expr.replace('\n', ' ')))
    return res

TAGS = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR w1 w2 w3')
l1, r1, h1, l2, r2, h2, aL, aR, w1, w2, w3 = TAGS
XI = sp.Symbol('xi')

def word(mon, a, bs=range(12)):
    """generator word (summed over internal boson b) for a tag monomial"""
    tags = [t for t in TAGS if mon.has(t)]
    tot = Z8
    for b in bs:
        left = {l2: TL[b], r2: TR[b], h2: TH[b]}
        right = {l1: TL[b], r1: TR[b], h1: TH[b]}
        L = [left[t] for t in tags if t in left]
        R = [right[t] for t in tags if t in right]
        A = {aL: TL[a], aR: TR[a]}
        Am = [A[t] for t in tags if t in A]
        if w3 in tags:
            mid = Z8
            for c in range(NB):
                if (a, b, c) in F:
                    mid = mid + sp.I * F[(a, b, c)] * TH[c]
        elif w1 in tags:
            mid = TH[b] * Am[0]
        elif w2 in tags:
            mid = Am[0] * TH[b]
        else:
            mid = Am[0]
        M = mid
        if L: M = L[0] * M
        if R: M = M * R[0]
        tot = tot + M
    return tot

def evaluate(expr, a, bs=range(12)):
    expr = sp.expand(expr)
    tot = Z8
    for term in sp.Add.make_args(expr):
        c, mon = term.as_independent(*TAGS)
        tot = tot + c.subs(XI, xi) * word(mon, a, bs)
    return tot

if __name__ == '__main__':
    res = parse()
    print('tags per structure:', {k: len(sp.Add.make_args(v)) for k, v in res.items()})
    import pickle
    out = {}
    GROUPS = {'g': range(0, 8), 'W': (8, 9), 'Z': (10,), 'A': (11,)}
    for X in 'LR':
        for a in range(NB):
            if 1 <= a <= 7:
                continue            # one gluon direction suffices (G1); others by colour symmetry
            for gname, bs in GROUPS.items():
                out[(X, 'x', a, gname)] = evaluate(res[(X, 'p')], a, bs).applyfunc(sp.simplify)
                out[(X, 'y', a, gname)] = evaluate(res[(X, 'q')], a, bs).applyfunc(sp.simplify)
        print('done', X, flush=True)
    pickle.dump(out, open('a2_xy.pkl', 'wb'))
