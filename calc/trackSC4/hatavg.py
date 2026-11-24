"""SC4 hat moments at an evanescent external momentum (own derivation; nothing imported from trackL*/refL*).

Euclidean, p^2 = 1, n = d-1 dims orthogonal to p, m = d-4 hat dims, eta = phat^2.
k_i = alpha_i p + x_i (x_i orthogonal to p, Gram G_ij = x_i.x_j), i = 1, 2.
  khat_i.khat_j = eta a_i a_j + a_i V_j + a_j V_i + X_ij ,  khat_i.phat = eta a_i + V_i ,
  X_ij = x_i.A.x_j,  V_i = v.x_i,  A = Pi Phat Pi,  v = Pi phat   (Pi = projector on p-perp).
In p-perp: A = Q' + (1-eta) w w^T (Q' a rank m-1 projector orthogonal to the unit vector w), v = beta w,
beta^2 = eta (1-eta).  Needed: E[X11^a X12^b X22^c V1^e V2^f | G]  (average over the O(n) orientation of x1, x2).

Method (nested spheres; different from a Wishart moment matching or a Weingarten inversion):
  x1 = r1 u, x2 = r2 (c u + s y),  r1^2 = G11, r2^2 = G22, c = G12/(r1 r2), s^2 = 1 - c^2,
  u uniform on S^{n-1}; given u, y uniform on the unit sphere of u-perp (dim n-1).
  (1) y-average: y = Pi_u g / |Pi_u g| with g ~ N(0, 1_n); |Pi_u g|^2 ~ chi^2_{n-1} independent of the direction, so
      E_y[f_k(y)] = E_g[f_k(Pi_u g)] / ((n-1)(n+1)...(n+k-3)) for f_k homogeneous of even degree k.
      Coordinates: w; H' = span(u_H') + rest (m-2 dims); R = span(u_R) + rest; u = (u_w, a, b) in these blocks.
      Then u.g = u_w g_w + a g_1 + b g_2, u.A.g = (1-eta) u_w g_w + a g_1, g.A.g = (1-eta) g_w^2 + g_1^2 + chi,
      w.g = g_w, with g_w, g_1, g_2 standard normal and chi ~ chi^2_{m-2}: plain one-dimensional Gaussian moments.
  (2) u-average: (u_w^2, a^2, b^2) ~ Dirichlet(1/2, (m-1)/2, (n-m)/2).
The result is exact in eta and m, n; it is then truncated: lam = sqrt(eta), V_i = lam v_i,
  HT(a,b,c,0,0) = E[X^...] to O(eta);  HT(a,b,c,e,f) (e+f = 2) = E[X^... V1^e V2^f]/eta at eta -> 0.
Usage: python3 -I hatavg.py DEG  -> hattab.h (FORM CTable HT), hattab.pkl.   python3 -I hatavg.py mc -> Monte Carlo check.
"""
import sys, pickle, itertools, functools, time
import sympy as sp

m, n, eta, beta = sp.symbols('m n eta beta')
uw, a_, b_ = sp.symbols('uw a b')
gw, g1, g2, chi = sp.symbols('gw g1 g2 chi')
G11, G12, G22 = sp.symbols('G11 G12 G22')
r1, r2, c_, s_ = sp.symbols('r1 r2 c s')
ep = sp.Symbol('ep')


def dfact(k):          # (k-1)!! for even k: E[g^k]
    r = 1
    for j in range(k - 1, 0, -2):
        r *= j
    return r


def poch(x, k):
    r = sp.Integer(1)
    for j in range(k):
        r *= (x + j)
    return r


Quu = (1 - eta) * uw ** 2 + a_ ** 2


from sympy.polys.rings import ring
from sympy.polys.domains import QQ
RG, Rm, Reta, Ruw, Ra, Rb, Rgw, Rg1, Rg2, Rchi = ring('m,eta,uw,a,b,gw,g1,g2,chi', QQ)
RU = ring('m,eta,uw,a,b', QQ)[0]
_TRUNC = [None]          # max eta power kept (None: exact)


def trunc(P, k):
    """drop eta powers > k (index 1 of the monomial)"""
    if k is None:
        return P
    return P.ring({mon: c for mon, c in P.items() if mon[1] <= k})


def mulT(P, Q, k):
    return trunc(P * Q, k)


def powT(P, e, k):
    out = P.ring.one
    for _ in range(e):
        out = mulT(out, P, k)
    return out


@functools.lru_cache(None)
def Ey_num(I, J, Lw, k):
    """numerator of E_y[(u.A.y)^I (y.A.y)^J (w.y)^Lw | u] (polynomial in m, eta, uw, a, b); the denominator is
    (n-1)(n+1)...(n+D-3), D = I + 2J + Lw (applied by the caller)"""
    if (I + 2 * J + Lw) % 2:
        return RU.zero
    Quu = (1 - Reta) * Ruw ** 2 + Ra ** 2
    su = Ruw * Rgw + Ra * Rg1 + Rb * Rg2
    uAg = (1 - Reta) * Ruw * Rgw + Ra * Rg1
    gAg = (1 - Reta) * Rgw ** 2 + Rg1 ** 2 + Rchi
    f = mulT(mulT(powT(uAg - Quu * su, I, k), powT(gAg - 2 * su * uAg + su ** 2 * Quu, J, k), k),
             powT(Rgw - Ruw * su, Lw, k), k)
    acc = {}
    for mon, cf in f.items():
        m_, e_, u_, a_p, b_p, e1, e2, e3, e4 = mon
        if e1 % 2 or e2 % 2 or e3 % 2:
            continue
        val = cf * dfact(e1) * dfact(e2) * dfact(e3)
        # E[chi^e4] = 2^e4 ((m-2)/2)_e4 = prod_{j<e4} (m-2+2j): polynomial in m
        pm = RU.one
        for j in range(e4):
            pm = pm * (RU.gens[0] - 2 + 2 * j)
        term = RU({(m_, e_, u_, a_p, b_p): val}) * pm
        key = None
        acc_poly = acc.get(0, RU.zero)
        acc[0] = acc_poly + term
    return acc.get(0, RU.zero)


def Eu_ring(P):
    """Dirichlet average over u of a polynomial in uw, a, b (coefficients in m, eta) -> sympy expression"""
    mS = m
    tot = 0
    groups = {}
    for mon, cf in P.items():
        m_, e_, u_, a_p, b_p = mon
        if u_ % 2 or a_p % 2 or b_p % 2:
            continue
        key = (u_ // 2, a_p // 2, b_p // 2)
        groups.setdefault(key, []).append((m_, e_, cf))
    for (i, j, kk), lst in groups.items():
        coef = sum(sp.Rational(cf.numerator, cf.denominator) * mS ** m_ * eta ** e_ for m_, e_, cf in lst)
        tot += coef * poch(sp.Rational(1, 2), i) * poch((mS - 1) / 2, j) * poch(sp.Rational(3, 2), kk) \
            / poch((mS + 3) / 2, i + j + kk)
    return tot


@functools.lru_cache(None)
def moment(a, b, c, e, f, k=None):
    """E[X11^a X12^b X22^c V1^e V2^f | G] with n = m + 3; eta kept to order k (None: exact); beta^2 = eta(1-eta)
    is written explicitly as the symbol beta (e + f even)"""
    from math import comb, factorial
    QuuU = (1 - RU.gens[1]) * RU.gens[2] ** 2 + RU.gens[3] ** 2
    uwU = RU.gens[2]
    bykey = {}
    # X12^b = (r1 r2)^b sum_b1 C(b,b1) c^(b-b1) s^b1 Quu^(b-b1) Quy^b1
    # X22^c = r2^2c sum_{n1+n2+n3=c} c!/(n1!n2!n3!) c^(2n1) (2 c s)^n2 s^(2 n3) Quu^n1 Quy^n2 Qyy^n3
    # V2^f  = r2^f beta^f sum_f1 C(f,f1) c^(f-f1) s^f1 uw^(f-f1) yw^f1
    for b1 in range(b + 1):
        for n1 in range(c + 1):
            for n2 in range(c + 1 - n1):
                n3 = c - n1 - n2
                for f1 in range(f + 1):
                    cf = comb(b, b1) * factorial(c) // (factorial(n1) * factorial(n2) * factorial(n3)) * 2 ** n2 * comb(f, f1)
                    pc = (b - b1) + 2 * n1 + n2 + (f - f1)
                    ps = b1 + n2 + 2 * n3 + f1
                    if ps % 2:
                        continue
                    A = a + (b - b1) + n1
                    B = e + (f - f1)
                    I, J, Lw = b1 + n2, n3, f1
                    key = (pc, ps)
                    num = Ey_num(I, J, Lw, k)
                    if num == 0:
                        continue
                    term = trunc(powT(QuuU, A, k) * uwU ** B * num, k) * cf
                    bykey[key] = bykey.get(key, RU.zero) + term
    p1 = 2 * a + b + e
    p2 = b + 2 * c + f
    acc = {}
    for (pc, ps), P in bykey.items():
        norm = sp.Integer(1)
        for j in range(ps // 2):
            norm *= (m + 3 - 1 + 2 * j)
        val = Eu_ring(P) / norm
        if val == 0:
            continue
        ss = sp.Poly(sp.expand((1 - c_ ** 2) ** (ps // 2) * c_ ** pc), c_)
        for (q,), cq in ss.terms():
            A1, A2 = p1 - q, p2 - q
            assert A1 % 2 == 0 and A2 % 2 == 0
            key = (A1 // 2, q, A2 // 2)
            acc[key] = acc.get(key, 0) + val * cq
    out = {}
    for key, v in acc.items():
        v = sp.factor(sp.together(v))
        if v == 0:
            continue
        assert min(key) >= 0, ('non-polynomial moment', (a, b, c, e, f), key, v)
        out[key] = v
    return out          # coefficient of G11^i G12^j G22^l, times beta^(e+f)


def as_expr(d):
    return sum(v * G11 ** i * G12 ** j * G22 ** l for (i, j, l), v in d.items())


def truncated(a, b, c, e, f):
    """HT entry: (eta^0 part, eta^1 part), each a dict G-monomial -> rational function of m.
    The x1 <-> x2 symmetry (X11 <-> X22, V1 <-> V2, G11 <-> G22) is used to keep the y-degree low."""
    k = 1 if e + f == 0 else 0
    if (c, f) > (a, e):
        d0 = moment(c, b, a, f, e, k)
        d = {(l, j, i): v for (i, j, l), v in d0.items()}
    else:
        d = moment(a, b, c, e, f, k)
    out = ({}, {})
    for key, v in d.items():
        nu, de = sp.fraction(sp.together(v))
        assert not de.has(eta)
        nu = sp.Poly(sp.expand(nu), eta)
        for (pw,), cf in nu.terms():
            if pw <= k:
                x = sp.factor(cf / de)
                if x != 0:
                    out[pw][key] = x       # e + f = 2: beta^2/eta -> 1 at eta = 0, so the eta^0 coefficient
    return out


def fmt_rat(x):
    x = sp.factor(sp.together(x.subs(m, -2 * ep)))
    nu, de = sp.fraction(x)
    return 'rat(%s,%s)' % (str(sp.expand(nu)).replace('**', '^'), str(sp.expand(de)).replace('**', '^'))


def entry_str(pair):
    terms = []
    for k, d in enumerate(pair):
        for (i, j, l), cf in sorted(d.items()):
            terms.append('%s*%sG11^%d*G12^%d*G22^%d' % (fmt_rat(cf), 'lam^2*' if k else '', i, j, l))
    return '+'.join(terms) if terms else '0'


def table(deg):
    out = {}
    keys = []
    for tot in range(0, deg + 1):
        for a in range(tot + 1):
            for b in range(tot + 1 - a):
                c = tot - a - b
                keys.append((a, b, c, 0, 0))
                if tot <= deg - 1:
                    for e, f in ((2, 0), (1, 1), (0, 2)):
                        keys.append((a, b, c, e, f))
    t0 = time.time()
    for k in keys:
        out[k] = truncated(*k)
    print('table to degree %d: %d entries, %.0fs' % (deg, len(keys), time.time() - t0), flush=True)
    with open('hattab.h', 'w') as fh:
        fh.write('* SC4 hatavg.py: HT(a,b,c,e,f) = E[X11^a X12^b X22^c v1^e v2^f | G], truncated at lam^2 (lam^2 = eta)\n')
        fh.write('CTable,sparse,HT(5);\n')
        for k in keys:
            fh.write('Fill HT(%d,%d,%d,%d,%d) = %s;\n' % (k + (entry_str(out[k]),)))
    pickle.dump({k: tuple({kk: str(vv) for kk, vv in x.items()} for x in v) for k, v in out.items()},
                open('hattab.pkl', 'wb'))
    return out


def mc_check():
    """Monte Carlo at integer d = 8 (n = 7, m = 4), eta = 0.3, exact formula vs. Haar sampling"""
    import numpy as np
    import sys as _s
    seed = int(_s.argv[2]) if len(_s.argv) > 2 else 12345
    rng = np.random.default_rng(seed)
    nn, mm, et = 7, 4, 0.3
    x1 = np.zeros(nn); x2 = np.zeros(nn)
    x1[:3] = [0.7, -0.4, 0.9]; x2[:3] = [0.2, 1.1, -0.5]; x2[3] = 0.3
    Gv = {G11: x1 @ x1, G12: x1 @ x2, G22: x2 @ x2}
    Amat = np.zeros((nn, nn)); Amat[0, 0] = 1 - et
    for i in range(1, mm):
        Amat[i, i] = 1.0
    vv = np.zeros(nn); vv[0] = np.sqrt(et * (1 - et))
    mons = [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (2, 0, 0, 0, 0), (1, 1, 1, 0, 0), (0, 2, 1, 0, 0), (0, 0, 0, 2, 0),
            (0, 0, 0, 1, 1), (1, 0, 0, 1, 1), (0, 1, 1, 0, 2), (2, 1, 0, 1, 1), (1, 2, 1, 0, 0), (0, 0, 3, 2, 0),
            (3, 0, 1, 0, 0), (1, 1, 1, 1, 1), (0, 3, 1, 0, 0), (2, 0, 2, 0, 0), (1, 1, 2, 0, 2), (0, 2, 2, 1, 1)]
    Ns = 1000000
    acc = {k: [] for k in mons}
    for chunk in range(10):
        Z = rng.standard_normal((Ns // 10, nn, nn))
        Qm, Rm = np.linalg.qr(Z)
        Qm = Qm * np.sign(np.diagonal(Rm, axis1=1, axis2=2))[:, None, :]
        y1 = Qm @ x1; y2 = Qm @ x2          # rotated x's, A and v fixed
        X11 = np.einsum('si,ij,sj->s', y1, Amat, y1); X12 = np.einsum('si,ij,sj->s', y1, Amat, y2)
        X22 = np.einsum('si,ij,sj->s', y2, Amat, y2); V1 = y1 @ vv; V2 = y2 @ vv
        for k in mons:
            a, b, c, e, f = k
            acc[k].append(X11 ** a * X12 ** b * X22 ** c * V1 ** e * V2 ** f)
    print('seed %d; Monte Carlo check, d = 8 (n = 7, m = 4), eta = 0.3, %d Haar samples' % (seed, Ns))
    worst = 0
    for k in mons:
        arr = np.concatenate(acc[k])
        mean, err = arr.mean(), arr.std() / np.sqrt(len(arr))
        ex = as_expr(moment(*k)).subs({m: mm, eta: et}).subs(Gv) * np.sqrt(et * (1 - et)) ** (k[3] + k[4])
        ex = float(ex)
        pull = (mean - ex) / err if err > 0 else 0
        worst = max(worst, abs(pull))
        print('  %s  exact %.6f  MC %.6f +- %.6f  pull %.2f' % (k, ex, mean, err, pull))
    print('max |pull| = %.2f  %s' % (worst, 'PASS' if worst < 4 else 'FAIL'))
    # exact sanity relations
    s1 = sp.simplify(as_expr(moment(1, 0, 0, 0, 0)) - G11 * (m - eta) / (m + 3))
    s2 = sp.simplify(as_expr(moment(0, 0, 0, 2, 0)) - G11 / (m + 3))
    print('E[X11] = G11 (m - eta)/n: %s' % ('PASS' if s1 == 0 else 'FAIL %s' % s1))
    print('E[V1^2] = G11 beta^2/n: %s' % ('PASS' if s2 == 0 else 'FAIL %s' % s2))
    # p-hat = 0 limit vs. the elementary single-vector moment E[(x.P x)^2] = G11^2 m(m+2)/(n(n+2))
    s3 = sp.simplify(as_expr(moment(2, 0, 0, 0, 0)).subs(eta, 0) - G11 ** 2 * m * (m + 2) / ((m + 3) * (m + 5)))
    print('E[X11^2] at eta = 0 = G11^2 m(m+2)/(n(n+2)): %s' % ('PASS' if s3 == 0 else 'FAIL %s' % s3))


def table_keys(keys, fn='hattab.h'):
    t0 = time.time()
    out = {}
    for k in sorted(keys, key=lambda x: (sum(x[:3]), x)):
        out[k] = truncated(*k)
    with open(fn, 'w') as fh:
        fh.write('* SC4 hatavg.py: HT(a,b,c,e,f) = E[X11^a X12^b X22^c v1^e v2^f | G], truncated at lam^2 (lam^2 = eta)\n')
        fh.write('CTable,sparse,HT(5);\n')
        for k in sorted(out):
            fh.write('Fill HT(%d,%d,%d,%d,%d) = %s;\n' % (k + (entry_str(out[k]),)))
    pickle.dump({k: tuple({kk: str(vv) for kk, vv in x.items()} for x in v) for k, v in out.items()},
                open(fn.replace('.h', '.pkl'), 'wb'))
    print('%d entries, %.0fs' % (len(out), time.time() - t0), flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'mc':
        mc_check()
    elif sys.argv[1] == 'keys':
        # keys file: lines "a b c e f"; all entries with total X degree <= the max are added for safety
        ks = set()
        for line in open(sys.argv[2]):
            if line.strip():
                ks.add(tuple(int(x) for x in line.split()))
        table_keys(ks)
    else:
        table(int(sys.argv[1]))
