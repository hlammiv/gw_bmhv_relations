"""Track L7: Monte-Carlo test (integer dimensions) of the hat-moment rules with an evanescent external momentum used
in gen.form_program.  Exact (all orders in eta) version of the rules:
    khat_i.khat_j = h_ij - eta t_i t_j + eta a_i a_j + s (a_i t_j + a_j t_i),   khat_i.phat = eta a_i + s t_i,
    s = sqrt(eta (1-eta)),  E[t_{i1}..t_{i2r} | h] = sum over pairings prod h / (m (m+2) .. (m+2r-2)),
    E[h-monomial | G] from hatmom.pkl (conditional Wishart moments, n = d-1, m = d-4).
Monte Carlo: d = 8 (4 barred + 4 hat), p = cos(th) e_0 + sin(th) e_4 (|p| = 1, eta = sin^2 th), k_i = a_i p + x_i,
x_i Haar-isotropic in the 7-dim complement of p with fixed Gram G; hat parts computed directly.
Also checks the O(eta) truncation used in FORM: d/d(eta) at eta = 0 of the exact rule = the truncated rule."""
import os, sys, pickle, itertools
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
tab = pickle.load(open(os.path.join(HERE, 'hatmom.pkl'), 'rb'))
m = sp.Symbol('m')
h11, h12, h22, t1, t2, eta, s, lam = sp.symbols('h11 h12 h22 t1 t2 eta s lam')
G11, G12, G22, a1, a2 = sp.symbols('G11 G12 G22 a1 a2')
H = {(1, 1): h11, (1, 2): h12, (2, 2): h22}


def hh(i, j):
    return H[(min(i, j), max(i, j))]


def t_average(expr):
    """E[. | h] over t (pairings)"""
    expr = sp.expand(expr)
    out = 0
    if expr == 0:
        return sp.Integer(0)
    for term in sp.Add.make_args(expr):
        c1 = sp.degree(term, t1); c2 = sp.degree(term, t2)
        rest = term / (t1 ** c1 * t2 ** c2)
        labs = [1] * c1 + [2] * c2
        if len(labs) % 2:
            continue
        r = len(labs) // 2
        tot = 0
        def pairings(L):
            if not L:
                yield []
                return
            a = L[0]
            for k in range(1, len(L)):
                for rest_ in pairings(L[1:k] + L[k + 1:]):
                    yield [(a, L[k])] + rest_
        for pr in pairings(labs):
            tot += sp.Mul(*[hh(i, j) for i, j in pr])
        den = sp.Mul(*[m + 2 * j for j in range(r)])
        out += rest * tot / den
    return sp.expand(out)


def h_average(expr):
    expr = sp.expand(expr)
    out = 0
    if expr == 0:
        return sp.Integer(0)
    for term in sp.Add.make_args(expr):
        e = (sp.degree(term, h11), sp.degree(term, h12), sp.degree(term, h22))
        rest = term / (h11 ** e[0] * h12 ** e[1] * h22 ** e[2])
        if e == (0, 0, 0):
            out += rest
            continue
        out += rest * sum(c * G11 ** g[0] * G12 ** g[1] * G22 ** g[2] for g, c in tab[e].items())
    return sp.expand(out)


def rules(exact=True):
    if exact:
        Hm = {(i, j): hh(i, j) - eta * [t1, t2][i - 1] * [t1, t2][j - 1] + eta * [a1, a2][i - 1] * [a1, a2][j - 1]
              + s * ([a1, a2][i - 1] * [t1, t2][j - 1] + [a1, a2][j - 1] * [t1, t2][i - 1]) for i in (1, 2) for j in (1, 2)}
        Hp = {i: eta * [a1, a2][i - 1] + s * [t1, t2][i - 1] for i in (1, 2)}
    else:   # FORM rules: eta = lam^2, s = lam, truncated at lam^2
        Hm = {(i, j): hh(i, j) + lam ** 2 * ([a1, a2][i - 1] * [a1, a2][j - 1] - [t1, t2][i - 1] * [t1, t2][j - 1])
              + lam * ([a1, a2][i - 1] * [t1, t2][j - 1] + [a1, a2][j - 1] * [t1, t2][i - 1]) for i in (1, 2) for j in (1, 2)}
        Hp = {i: lam ** 2 * [a1, a2][i - 1] + lam * [t1, t2][i - 1] for i in (1, 2)}
    return Hm, Hp


MONOS = {'H11': lambda Hm, Hp: Hm[(1, 1)], 'H12': lambda Hm, Hp: Hm[(1, 2)], 'H11*H22': lambda Hm, Hp: Hm[(1, 1)] * Hm[(2, 2)],
         'H12^2': lambda Hm, Hp: Hm[(1, 2)] ** 2, 'Hp1^2': lambda Hm, Hp: Hp[1] ** 2, 'Hp1*Hp2': lambda Hm, Hp: Hp[1] * Hp[2],
         'Hp1*Hp2*H12': lambda Hm, Hp: Hp[1] * Hp[2] * Hm[(1, 2)], 'H11*Hp2^2': lambda Hm, Hp: Hm[(1, 1)] * Hp[2] ** 2,
         'H11^2*H22': lambda Hm, Hp: Hm[(1, 1)] ** 2 * Hm[(2, 2)], 'Hp1': lambda Hm, Hp: Hp[1],
         'H12*Hp1^2*Hp2^2': lambda Hm, Hp: Hm[(1, 2)] * Hp[1] ** 2 * Hp[2] ** 2}


def predict(name, vals, exact=True):
    Hm, Hp = rules(exact)
    e = MONOS[name](Hm, Hp)
    if not exact:
        e = sp.expand(e)
        e = sum(e.coeff(lam, k) * lam ** k for k in range(3))
    v = h_average(t_average(e))
    return v.subs(vals)


def mc(nsamp, d, eta_v, a, Gm, rng):
    n = d - 1
    th = np.arcsin(np.sqrt(eta_v))
    p = np.zeros(d); p[0] = np.cos(th); p[4] = np.sin(th)
    # orthonormal basis of the complement of p
    M = np.eye(d); M[:, 0] = p
    Q, _ = np.linalg.qr(M)
    perp = Q[:, 1:]                       # d x n
    Lc = np.linalg.cholesky(Gm)           # Gm = Lc Lc^T
    hatmask = np.zeros(d); hatmask[4:] = 1
    res = {k: 0.0 for k in MONOS}
    batch = 20000
    done = 0
    while done < nsamp:
        Z = rng.standard_normal((batch, n, 2))
        Qs, _ = np.linalg.qr(Z)           # Haar 2-frames (up to signs, irrelevant for isotropy)
        X = Qs @ Lc.T                      # columns x_i with Gram Gm
        x = np.einsum('dn,bni->bdi', perp, X)
        k = x + p[None, :, None] * np.array(a)[None, None, :]
        kh = k * hatmask[None, :, None]
        ph = p * hatmask
        Hm = {(i, j): np.einsum('bd,bd->b', kh[:, :, i - 1], kh[:, :, j - 1]) for i in (1, 2) for j in (1, 2)}
        Hp = {i: kh[:, :, i - 1] @ ph for i in (1, 2)}
        for nm, f in MONOS.items():
            res[nm] += f(Hm, Hp).sum()
        done += batch
    return {k: v / done for k, v in res.items()}


if __name__ == '__main__':
    rng = np.random.default_rng(1234)
    d = 8
    eta_v, a = 0.3, (0.7, -0.4)
    Gm = np.array([[1.3, 0.45], [0.45, 0.8]])
    vals = {m: d - 4, eta: sp.Rational(3, 10), s: sp.sqrt(sp.Rational(3, 10) * sp.Rational(7, 10)), a1: sp.Rational(7, 10),
            a2: sp.Rational(-2, 5), G11: sp.Rational(13, 10), G12: sp.Rational(45, 100), G22: sp.Rational(8, 10)}
    est = mc(400000, d, eta_v, a, Gm, rng)
    ok = True
    print('MC (d = 8, 4e5 samples) vs exact rule:')
    for nm in MONOS:
        pr = float(predict(nm, vals))
        rel = abs(est[nm] - pr) / max(abs(pr), 1e-3)
        good = rel < 0.02
        ok &= good
        print('  %-18s rule %+.5f  MC %+.5f  rel.dev %.4f %s' % (nm, pr, est[nm], rel, 'PASS' if good else 'FAIL'))
    # truncated rule = first-order Taylor coefficient of the exact rule (symbolic m, G, a)
    print('O(eta) truncation (symbolic):')
    for nm in MONOS:
        Hm, Hp = rules(True)
        ex = h_average(t_average(MONOS[nm](Hm, Hp)))
        ex = sp.expand(ex.subs(s, sp.sqrt(eta * (1 - eta))))
        ser = sp.expand(sp.series(ex, eta, 0, 2).removeO())
        Hm2, Hp2 = rules(False)
        e2 = sp.expand(MONOS[nm](Hm2, Hp2)); e2 = sum(e2.coeff(lam, k) * lam ** k for k in range(3))
        tr = sp.expand(h_average(t_average(e2)).subs(lam, sp.sqrt(eta)))
        good = sp.simplify(ser - tr) == 0
        ok &= good
        print('  %-18s %s' % (nm, 'PASS' if good else 'FAIL'))
    print('summary:', 'PASS' if ok else 'FAIL')
