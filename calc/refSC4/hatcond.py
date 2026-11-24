"""refSC4 (referee of SC4): conditional hat moments at p-hat != 0, own derivation.

k_i = alpha_i p + x_i, x_i perp p (n = d-1 dims), p^2 = 1, eta = phat^2.
  khat_i.khat_j = eta a_i a_j + a_i V_j + a_j V_i + X_ij,  khat_i.phat = eta a_i + V_i,
  X_ij = x_i A x_j,  V_i = v.x_i,  A = P' + (1-eta) w w^T (P' rank d-5),  v = sqrt(eta(1-eta)) w.
Wanted: T(a,b,c,e,f) = E[X11^a X12^b X22^c V1^e V2^f | Gram G of x1,x2] (uniform O(n) orbit).

Method (different from SC4's nested spheres and from refL7's Weingarten): for i.i.d. standard Gaussian x_i the
conditional law given G is the uniform orbit, so T = sum_j c_j G^{beta_j} is fixed by the moment equations
E_gauss[P * G^beta'] = sum_j c_j E_gauss[G^beta_j G^beta'] for all invariants beta' of the same bidegree.
The Gaussian side is computed by splitting R^n = w (+) range(P') (+) R^3 (the barred directions perp p):
x_i = (a_i, y_i, z_i), X = Y + (1-eta) a a^T, V = s a, G = a a^T + Y + Z, with independent blocks:
a_i ~ N(0,1), Y ~ Wishart_2(k=d-5), Z ~ Wishart_2(k=3); Wishart_2(k) moments from W11 = r^2, W12 = r t,
W22 = t^2 + u, r^2 ~ chi2_k, t ~ N(0,1), u ~ chi2_{k-1}.
"""
import sys, itertools, functools, pickle
import sympy as sp

d, eta, s = sp.symbols('d eta s')
t1 = 1 - eta


def dfact(m):           # (m-1)!! for even m, E[N(0,1)^m]
    if m % 2:
        return 0
    r = 1
    for j in range(1, m, 2):
        r *= j
    return r


def chi(k, q):          # E[(chi2_k)^q]
    r = sp.Integer(1)
    for u in range(q):
        r *= (k + 2 * u)
    return r


@functools.lru_cache(None)
def wish(k, i, j, l):   # E[W11^i W12^j W22^l], W ~ Wishart_2(I, k)
    if j % 2:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for c in range(l + 1):
        tot += sp.binomial(l, c) * dfact(j + 2 * c) * chi(k - 1, l - c)
    return sp.expand(chi(k, i + j // 2) * tot)


# polynomial algebra over block variables: monomial key (pa1, pa2, Y11,Y12,Y22, Z11,Z12,Z22)
def pmul(P, Q):
    out = {}
    for k1, c1 in P.items():
        for k2, c2 in Q.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            out[k] = out.get(k, 0) + c1 * c2
    return out


def ppow(P, m):
    r = {(0,) * 8: sp.Integer(1)}
    for _ in range(m):
        r = pmul(r, P)
    return r


def var(idx, c=1):
    k = [0] * 8
    for i in idx:
        k[i] += 1
    return {tuple(k): sp.sympify(c)}


def padd(*Ps):
    out = {}
    for P in Ps:
        for k, c in P.items():
            out[k] = out.get(k, 0) + c
    return out


# a1 -> idx0, a2 -> idx1
G11 = padd(var([0, 0]), var([2]), var([5]))
G12 = padd(var([0, 1]), var([3]), var([6]))
G22 = padd(var([1, 1]), var([4]), var([7]))
X11 = padd(var([0, 0], t1), var([2]))
X12 = padd(var([0, 1], t1), var([3]))
X22 = padd(var([1, 1], t1), var([4]))
V1 = var([0], s)
V2 = var([1], s)


def expect(P):
    tot = sp.Integer(0)
    kY = d - 5
    for k, c in P.items():
        pa1, pa2, y11, y12, y22, z11, z12, z22 = k
        e = dfact(pa1) * dfact(pa2)
        if e == 0:
            continue
        wy = wish(kY, y11, y12, y22)
        if wy == 0:
            continue
        wz = wish(3, z11, z12, z22)
        if wz == 0:
            continue
        tot += c * e * wy * wz
    return tot


def basis(D1, D2):
    if (D1 - D2) % 2:
        return []
    return [((D1 - j) // 2, j, (D2 - j) // 2) for j in range(D1 % 2, min(D1, D2) + 1, 2)]


@functools.lru_cache(None)
def gpoly(b):
    return pmul(pmul(ppow(G11, b[0]), ppow(G12, b[1])), ppow(G22, b[2]))


@functools.lru_cache(None)
def gram_wishart(b1, b2):        # E[G^b1 G^b2] with G ~ Wishart(k = n = d-1): direct formula
    return wish(d - 1, b1[0] + b2[0], b1[1] + b2[1], b1[2] + b2[2])


@functools.lru_cache(None)
def table(a, b, c, e, f):
    """returns dict {(i,j,l): coefficient} : E[...|G] = sum coeff G11^i G12^j G22^l; exact in eta, d."""
    D1, D2 = 2 * a + b + e, b + 2 * c + f
    bs = basis(D1, D2)
    if not bs:
        return {}
    P = pmul(pmul(pmul(ppow(X11, a), ppow(X12, b)), pmul(ppow(X22, c), ppow(V1, e))), ppow(V2, f))
    rhs = sp.Matrix([expect(pmul(P, gpoly(bb))) for bb in bs])
    M = sp.Matrix([[gram_wishart(b1, b2) for b1 in bs] for b2 in bs])
    sol = M.LUsolve(rhs)
    out = {}
    for bb, cc in zip(bs, sol):
        cc = sp.factor(sp.expand(sp.simplify(cc)).subs(s ** 2, eta * (1 - eta)))
        cc = sp.factor(sp.expand(cc.subs(s, sp.sqrt(eta * (1 - eta)))))
        if cc != 0:
            out[bb] = cc
    return out


def checks():
    ok = True
    n, m = d - 1, d - 4
    T = table(1, 0, 0, 0, 0)
    ok &= sp.simplify(T[(1, 0, 0)] - (m - eta) / n) == 0
    T = table(0, 0, 0, 2, 0)
    ok &= sp.simplify(T[(1, 0, 0)] - eta * (1 - eta) / n) == 0
    T = table(2, 0, 0, 0, 0)
    ok &= sp.simplify(T[(2, 0, 0)].subs(eta, 0) - m * (m + 2) / (n * (n + 2))) == 0
    # X12 given G: E[x1 A x2] = G12 tr(A)/n
    T = table(0, 1, 0, 0, 0)
    ok &= sp.simplify(T[(0, 1, 0)] - (m - eta) / n) == 0
    # eta = 0 and A = full projector would give X = G: check sum rule E[(X11+ Z11-part)] not available; instead
    # E[X11 X22 - X12^2 | G] at eta=0 = det G * m(m-1)/(n(n-1))
    A = table(1, 0, 1, 0, 0); B = table(0, 2, 0, 0, 0)
    G11s, G12s, G22s = sp.symbols('G11 G12 G22')
    ev = lambda TT: sum(cv * G11s ** k[0] * G12s ** k[1] * G22s ** k[2] for k, cv in TT.items())
    ex = sp.simplify((ev(A) - ev(B)).subs(eta, 0) - (G11s * G22s - G12s ** 2) * m * (m - 1) / (n * (n - 1)))
    ok &= ex == 0
    return ok


if __name__ == '__main__':
    if sys.argv[1] == 'check':
        print('exact identity checks:', 'PASS' if checks() else 'FAIL')
    elif sys.argv[1] == 'mc':
        import numpy as np
        rng = np.random.default_rng(int(sys.argv[2]))
        dd, et, Ns = 8, 0.3, 400000
        n = dd - 1
        # explicit: p = e0 direction in R^d with p^2 = 1; hat space = last d-4 coordinates; phat^2 = eta
        p = np.zeros(dd); p[0] = np.sqrt(1 - et); p[4] = np.sqrt(et)
        H = np.diag([0, 0, 0, 0] + [1] * (dd - 4)).astype(float)
        # fixed x1, x2 perp p with a chosen Gram, random O(n) rotation in p-perp
        Q, _ = np.linalg.qr(np.column_stack([p] + [rng.standard_normal(dd) for _ in range(dd - 1)]))
        basisperp = Q[:, 1:]
        g = np.array([[1.3, 0.4], [0.4, 0.9]])
        Lc = np.linalg.cholesky(g)
        res = {}
        mons = [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (2, 0, 0, 0, 0), (1, 0, 1, 0, 0), (0, 2, 0, 0, 0), (0, 0, 0, 1, 1),
                (1, 1, 0, 1, 1), (0, 0, 2, 2, 0), (2, 1, 0, 0, 0), (1, 1, 1, 0, 0)]
        acc = {mm: [] for mm in mons}
        for _ in range(Ns // 1000):
            Z = rng.standard_normal((1000, n, n))
            Qs, Rs = np.linalg.qr(Z)
            Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
            base = np.zeros((n, 2)); base[0, 0] = Lc[0, 0]; base[0, 1] = Lc[1, 0]; base[1, 1] = Lc[1, 1]
            xs = np.einsum('ij,sjk,kl->sil', basisperp, Qs, base)
            x1, x2 = xs[:, :, 0], xs[:, :, 1]
            ph = H @ p
            vv = ph - et * p
            X11v = np.einsum('si,ij,sj->s', x1, H, x1); X12v = np.einsum('si,ij,sj->s', x1, H, x2)
            X22v = np.einsum('si,ij,sj->s', x2, H, x2)
            V1v = x1 @ vv; V2v = x2 @ vv
            for mm in mons:
                acc[mm].append(X11v ** mm[0] * X12v ** mm[1] * X22v ** mm[2] * V1v ** mm[3] * V2v ** mm[4])
        G11s, G12s, G22s = g[0, 0], g[0, 1], g[1, 1]
        mx = 0
        for mm in mons:
            arr = np.concatenate(acc[mm])
            T = table(*mm)
            ex = float(sum(cv.subs({d: dd, eta: et}) * G11s ** k[0] * G12s ** k[1] * G22s ** k[2] for k, cv in T.items()))
            pull = (arr.mean() - ex) / (arr.std() / np.sqrt(len(arr)))
            mx = max(mx, abs(pull))
            print(mm, 'MC %.6f +- %.6f  exact %.6f  pull %.2f' % (arr.mean(), arr.std() / np.sqrt(len(arr)), ex, pull))
        print('max |pull| = %.2f' % mx)
