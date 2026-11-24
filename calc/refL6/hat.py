"""refL6: conditional hat moments, own derivation (not copied from calc/refL5 or calc/trackL6).

Two loop momenta k1, k2 in d = 4 - 2 ep Euclidean dims, external Q purely 4-dim, Q^2 = 1.  The integrand (apart from
the hat products) is invariant under O(d-1) rotations fixing Q, so the hat products h_ij = khat_i . khat_j may be
averaged over a uniformly random (d-4)-plane inside the (d-1)-dim space orthogonal to Q:
    E[h11^a h12^b h22^c | G] = P_abc(G),   G_ij = k_i.k_j - (k_i.Q)(k_j.Q)   (transverse Gram).
P_abc is a homogeneous polynomial of degree n = a+b+c in G11, G12, G22.  It is fixed by the Gaussian-test-function
identity  E[ X^(abc) phi(X+Y) ] = E[ P_abc(G) phi(G) ]  for all degree-n monomials phi, where X ~ W_2(d-4),
Y ~ W_2(3) independent (hat and 4-dim-transverse parts of two iid Gaussian vectors), G = X + Y ~ W_2(d-1).
Wishart moments by the Bartlett decomposition W11 = A^2, W12 = A Z, W22 = Z^2 + C^2 with A^2 ~ chi^2_n,
Z ~ N(0,1), C^2 ~ chi^2_(n-1).
"""
import sys, pickle, itertools, os
import sympy as sp

d = sp.Symbol('d')


def chi2mom(n, r):
    out = sp.Integer(1)
    for t in range(r):
        out *= (n + 2 * t)
    return out


def gmom(s):          # E[Z^s]
    if s % 2:
        return sp.Integer(0)
    out = sp.Integer(1)
    for t in range(1, s, 2):
        out *= t
    return out


_wc = {}


def wish(n, i, j, k):
    """E[W11^i W12^j W22^k], W ~ W_2(n, identity)"""
    key = (n, i, j, k)
    if key in _wc:
        return _wc[key]
    if j % 2:
        return sp.Integer(0)
    tot = 0
    for m in range(k + 1):
        tot += sp.binomial(k, m) * gmom(j + 2 * m) * chi2mom(n - 1, k - m)
    val = sp.expand(chi2mom(n, i + j // 2) * tot)
    _wc[key] = val
    return val


def monos(n):
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)]


def table(nmax):
    """{(a,b,c): {(al,be,ga): coeff(d)}} for a+b+c <= nmax"""
    out = {(0, 0, 0): {(0, 0, 0): sp.Integer(1)}}
    h, D3 = d - 4, 3
    for n in range(1, nmax + 1):
        ms = monos(n)
        from sympy.polys.matrices import DomainMatrix
        K = sp.QQ.frac_field(d)
        M = DomainMatrix([[K.from_sympy(wish(d - 1, m[0] + t[0], m[1] + t[1], m[2] + t[2])) for m in ms] for t in ms],
                         (len(ms), len(ms)), K)
        Minv = M.inv()
        for (a, b, c) in ms:
            rhs = []
            for t in ms:
                i, j, k = t
                tot = 0
                for i1 in range(i + 1):
                    for j1 in range(j + 1):
                        for k1 in range(k + 1):
                            cf = sp.binomial(i, i1) * sp.binomial(j, j1) * sp.binomial(k, k1)
                            tot += cf * wish(h, a + i1, b + j1, c + k1) * wish(D3, i - i1, j - j1, k - k1)
                rhs.append(sp.expand(tot))
            R = DomainMatrix([[K.from_sympy(x)] for x in rhs], (len(ms), 1), K)
            sol = (Minv * R).to_Matrix()
            out[(a, b, c)] = {m: sp.factor(s) for m, s in zip(ms, sol) if s != 0}
        print('degree %d done' % n, flush=True)
    return out


def check_mc(tab, dim=9, nsamp=200000, seed=1):
    """Monte Carlo at integer d: random (d-4)-plane in R^(d-1) for fixed u1, u2"""
    import numpy as np
    rng = np.random.default_rng(seed)
    Dp = dim - 1
    u1 = rng.normal(size=Dp)
    u2 = rng.normal(size=Dp)
    G = {(1, 1): u1 @ u1, (1, 2): u1 @ u2, (2, 2): u2 @ u2}
    acc = {}
    for _ in range(nsamp // 1000):
        Z = rng.normal(size=(1000, Dp, dim - 4))
        Qm, _r = np.linalg.qr(Z)                     # orthonormal basis of a random (d-4)-plane
        a1 = np.einsum('sij,i->sj', Qm, u1)
        a2 = np.einsum('sij,i->sj', Qm, u2)
        h11, h12, h22 = (a1 * a1).sum(1), (a1 * a2).sum(1), (a2 * a2).sum(1)
        for key in tab:
            a, b, c = key
            acc[key] = acc.get(key, 0.0) + (h11 ** a * h12 ** b * h22 ** c).sum()
    worst = 0
    for key, poly in tab.items():
        mc = acc[key] / (nsamp // 1000 * 1000)
        ex = float(sum(cf.subs(d, dim) * G[(1, 1)] ** m[0] * G[(1, 2)] ** m[1] * G[(2, 2)] ** m[2] for m, cf in poly.items()))
        rel = abs(mc - ex) / max(abs(ex), 1e-12)
        worst = max(worst, rel)
        print('  MC d=%d %s exact %.6g MC %.6g rel %.2e' % (dim, key, ex, mc, rel))
    return worst


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    tab = table(nmax)
    pickle.dump(tab, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hat.pkl'), 'wb'))
    # analytic one-vector check: E[h11^a | u2 = 0] = G11^a prod (h+2j)/(D'+2j)
    for a in range(1, nmax + 1):
        ref = 1
        for j in range(a):
            ref *= (d - 4 + 2 * j) / (d - 1 + 2 * j)
        got = tab[(a, 0, 0)].get((a, 0, 0), 0)
        print('one-vector check a=%d:' % a, sp.simplify(got - ref) == 0)
    print('E[h12] =', tab[(0, 1, 0)], ' E[h11 h22] =', tab[(1, 0, 1)])
    if len(sys.argv) > 2:
        small = {k: v for k, v in tab.items() if sum(k) <= 3}
        w = check_mc(small)
        print('MC worst relative deviation (deg<=3):', w)
