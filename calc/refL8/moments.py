"""Referee refL8: isotropic projection moments (own derivation, no worker code).

Problem: k_perp, l_perp live in the n = d-1 dimensional space orthogonal to the
(barred) external momentum Q.  The barred subspace orthogonal to Q is a rank
r = 3 projector P inside that space.  Under the angular average (O(n)
invariance of the loop integrals with all external vectors along Q),
    E[ (kPk)^a (kPl)^b (lPl)^c ]
is a polynomial in Gkk = k_perp.k_perp, Gkl, Gll with coefficients rational in n.
Formula: for slot pattern sigma (a perfect matching of 2j slots),
    E = sum_{pi,rho} r^{cyc(sigma,pi)} (G^{-1})_{pi rho} prod_{(s,t) in rho} u_s.u_t,
    G_{pi rho} = n^{cyc(pi,rho)}  (Brauer Gram matrix).
This is NOT the worker's hat-moment construction (they project on the
(d-4)-dim hat space); here the barred rank-3 space is used directly.
"""
import itertools, sys, random
import sympy as sp

n, r = sp.symbols('n r')


def matchings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def cycles(m1, m2):
    adj = {}
    for (a, b) in m1:
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    for (a, b) in m2:
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    seen = set(); c = 0
    for s in adj:
        if s in seen:
            continue
        c += 1
        stack = [s]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            stack.extend(adj[x])
    return c


_cache = {}


def weights(j):
    """Return (matchings list, Ginv) for 2j slots."""
    if j in _cache:
        return _cache[j]
    slots = list(range(2 * j))
    M = list(matchings(slots))
    from sympy.polys.matrices import DomainMatrix
    K = sp.QQ.frac_field(n)
    G = DomainMatrix([[K.convert(n ** cycles(M[i], M[k])) for k in range(len(M))]
                      for i in range(len(M))], (len(M), len(M)), K)
    Ginv = G.inv().to_Matrix()
    _cache[j] = (M, Ginv)
    return M, Ginv


Gkk, Gkl, Gll = sp.symbols('Gkk Gkl Gll')


def moment(a, b, c):
    j = a + b + c
    if j == 0:
        return sp.Integer(1)
    lab = []
    sigma = []
    s = 0
    for (cnt, (u, v)) in ((a, ('k', 'k')), (b, ('k', 'l')), (c, ('l', 'l'))):
        for _ in range(cnt):
            lab += [u, v]
            sigma.append((s, s + 1))
            s += 2
    M, Ginv = weights(j)
    vsig = sp.Matrix([r ** cycles(sigma, m) for m in M])
    w = Ginv * vsig  # G symmetric
    gsym = {('k', 'k'): Gkk, ('k', 'l'): Gkl, ('l', 'k'): Gkl, ('l', 'l'): Gll}
    res = 0
    for i, m in enumerate(M):
        prod = 1
        for (x, y) in m:
            prod *= gsym[(lab[x], lab[y])]
        res += w[i] * prod
    res = sp.expand(res)
    P = sp.Poly(res, Gkk, Gkl, Gll)
    return sum(sp.factor(sp.cancel(co)) * Gkk ** e[0] * Gkl ** e[1] * Gll ** e[2]
               for e, co in P.terms())


def table(jmax=3):
    out = {}
    for a in range(jmax + 1):
        for b in range(jmax + 1 - a):
            for c in range(jmax + 1 - a - b):
                out[(a, b, c)] = moment(a, b, c)
    return out


def mc_check(nval=7, rval=3, trials=200000, seed=2):
    """Monte-Carlo check of the formula at integer n, r."""
    import numpy as np
    rng = np.random.default_rng(seed)
    kv = rng.normal(size=nval); lv = rng.normal(size=nval)
    vals = {'Gkk': kv @ kv, 'Gkl': kv @ lv, 'Gll': lv @ lv}
    acc = {}
    pats = [(1, 0, 0), (0, 1, 0), (2, 0, 0), (1, 1, 0), (0, 2, 0), (1, 0, 1), (3, 0, 0), (1, 1, 1), (0, 3, 0), (2, 0, 1), (0, 2, 1)]
    for p in pats:
        acc[p] = 0.0
    for _ in range(trials):
        Om, _r = np.linalg.qr(rng.normal(size=(nval, nval)))
        Pm = Om[:, :rval] @ Om[:, :rval].T
        kk = kv @ Pm @ kv; kl = kv @ Pm @ lv; ll = lv @ Pm @ lv
        for p in pats:
            acc[p] += kk ** p[0] * kl ** p[1] * ll ** p[2]
    rows = []
    for p in pats:
        exact = float(moment(*p).subs({n: nval, r: rval, Gkk: vals['Gkk'], Gkl: vals['Gkl'], Gll: vals['Gll']}))
        rows.append((p, acc[p] / trials, exact))
    return rows


if __name__ == '__main__':
    tab = table(3)
    # identity check r = n: E = product of full transverse dot products
    ok = True
    for (a, b, c), v in tab.items():
        if sp.simplify(v.subs(r, n) - Gkk ** a * Gkl ** b * Gll ** c) != 0:
            ok = False; print('r=n identity FAIL', a, b, c)
    print('r = n identity check:', 'PASS' if ok else 'FAIL')
    for row in mc_check():
        print('MC', row[0], 'MC=%.4f exact=%.4f' % (row[1], row[2]))
    print('E[kPk] =', tab[(1, 0, 0)])
    print('E[(kPl)^2] =', sp.factor(tab[(0, 2, 0)]))


# ---------------------------------------------------------------- p-hat != 0
eta, W2 = sp.symbols('eta W2')


def moment_w(al, be, a, b, c, maxeta=1):
    """E over O(n) (n = d-1, space orthogonal to the full external p) of
    (w.k)^al (w.l)^be (k Pb k)^a (k Pb l)^b (l Pb l)^c, where Pb = barred
    projector restricted to p-perp = P3 + eta w^ w^ (eigenvalues 1 x3, eta on
    w^ = w/|w|), w = pbar_perp, |w|^2 = W2.  Returns polynomial in Gkk,Gkl,Gll,
    eta, W2, truncated at total eta order maxeta (W2 counts as order eta)."""
    lab = []; pairs = []; singles = []
    s = 0
    for _ in range(al):
        lab.append('k'); singles.append(s); s += 1
    for _ in range(be):
        lab.append('l'); singles.append(s); s += 1
    for (cnt, (u, v)) in ((a, ('k', 'k')), (b, ('k', 'l')), (c, ('l', 'l'))):
        for _ in range(cnt):
            lab += [u, v]; pairs.append((s, s + 1)); s += 2
    if s % 2:
        return sp.Integer(0)
    if s == 0:
        return sp.Integer(1)
    j = s // 2
    M, Ginv = weights(j)
    sigadj = {}
    for (x, y) in pairs:
        sigadj[x] = y; sigadj[y] = x

    def value(pi):
        padj = {}
        for (x, y) in pi:
            padj[x] = y; padj[y] = x
        seen = set(); val = sp.Integer(1)
        # open paths start at singles
        for st in singles:
            if st in seen:
                continue
            m = 0; x = st; seen.add(x)
            while True:
                y = padj[x]; seen.add(y)
                if y in sigadj:
                    m += 1; x = sigadj[y]; seen.add(x)
                else:
                    break
            val *= W2 * eta ** m
        for st in range(s):
            if st in seen:
                continue
            m = 0; x = st
            while True:
                seen.add(x); y = padj[x]; seen.add(y); m += 1; x = sigadj[y]
                if x == st:
                    break
            val *= (3 + eta ** m)
        return val
    vsig = sp.Matrix([value(m) for m in M])
    w = Ginv * vsig
    gsym = {('k', 'k'): Gkk, ('k', 'l'): Gkl, ('l', 'k'): Gkl, ('l', 'l'): Gll}
    res = 0
    for i, m in enumerate(M):
        prod = 1
        for (x, y) in m:
            prod *= gsym[(lab[x], lab[y])]
        res += w[i] * prod
    res = sp.expand(res)
    # truncate in eta (W2 is O(eta))
    t = sp.Symbol('t')
    res = sp.expand(res.subs({eta: t * eta, W2: t * W2}))
    res = sum(res.coeff(t, k) for k in range(maxeta + 1))
    P = sp.Poly(sp.expand(res), Gkk, Gkl, Gll, eta, W2)
    return sum(sp.factor(sp.cancel(co)) * Gkk ** e[0] * Gkl ** e[1] * Gll ** e[2] * eta ** e[3] * W2 ** e[4]
               for e, co in P.terms())


def mc_check_w(nval=7, etav=0.3, trials=200000, seed=3):
    """MC check of moment_w: fixed w-hat = e_0 with eigenvalue eta, rank-3
    projector on a random 3-plane orthogonal to e_0; k, l random rotations."""
    import numpy as np
    rng = np.random.default_rng(seed)
    kv = rng.normal(size=nval); lv = rng.normal(size=nval)
    w2 = 1.7
    pats = [(1, 1, 0, 0, 0), (2, 0, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (1, 1, 0, 1, 0), (2, 0, 1, 0, 0), (0, 0, 2, 0, 0), (1, 1, 1, 0, 1), (2, 2, 0, 0, 0), (0, 0, 1, 1, 1)]
    acc = {p: 0.0 for p in pats}
    e0 = np.zeros(nval); e0[0] = 1
    for _ in range(trials):
        Om, _r = np.linalg.qr(rng.normal(size=(nval, nval)))
        k = Om @ kv; l = Om @ lv  # random rotation of the pair
        B = rng.normal(size=(nval - 1, 3))
        Qb, _r = np.linalg.qr(B)
        P3 = np.zeros((nval, nval)); P3[1:, 1:] = Qb @ Qb.T
        Pb = P3 + etav * np.outer(e0, e0)
        wk = np.sqrt(w2) * k[0]; wl = np.sqrt(w2) * l[0]
        kk = k @ Pb @ k; kl = k @ Pb @ l; ll = l @ Pb @ l
        for p in pats:
            acc[p] += wk ** p[0] * wl ** p[1] * kk ** p[2] * kl ** p[3] * ll ** p[4]
    rows = []
    for p in pats:
        ex = moment_w(*p, maxeta=10)
        ex = float(ex.subs({n: nval, eta: etav, W2: w2, Gkk: kv @ kv, Gkl: kv @ lv, Gll: lv @ lv}))
        rows.append((p, acc[p] / trials, ex))
    return rows
