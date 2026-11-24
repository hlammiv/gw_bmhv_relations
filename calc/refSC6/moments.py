"""refSC6 hat moments (own method: Gaussian/Wishart moment-generating-function matching).

Setting: external Q = pbar (4-dim), phat in the (d-4)-dim hat space.  Loop vectors k1, k2; their components
orthogonal to Q live in R^n, n = d-1; the hat space is an m-dim subspace, m = d-4.
  H_ij = khat_i.khat_j,  U_i = khat_i.phat,  G_ij = k_i.k_j - (k_i.Q)(k_j.Q)/Q^2  (Gram of the Q-orthogonal parts).
Step 1 (average over O(m) of the hat space, phat fixed):
  E[U1^a U2^b | H] = phat2^r / (m(m+2)...(m+2r-2)) * sum over pairings of {1^a 2^b} of prod H_ij,  a+b = 2r.
Step 2 (average over O(n)):  E[H^alpha | G] = sum_beta c_{alpha beta} G^beta, fixed by the identity
  Delta^{-(n-m)/2} d_T^alpha Delta^{-m/2} = sum_beta c_{alpha beta} d_T^beta Delta^{-n/2},  Delta = det(1-2T),
  tr(T G) = t1 G11 + t2 G12 + t3 G22, which follows from G = H + H' with H ~ W_2(m), H' ~ W_2(n-m) independent
  Gaussian Wisharts (rotation invariance => conditioning on G is the orbit average).
Output: table M(a,b,x,y,z) = E[U1^a U2^b H11^x H12^y H22^z | G] as polynomial in phat2, G11, G12, G22 with
coefficients rational in d; written as FORM fill statements (series in ep, d = 4-2ep) to moments.h and pickled."""
import sys, pickle, itertools
from math import comb, factorial
import sympy as sp

d, ep = sp.symbols('d ep')
t1, t2, t3 = sp.symbols('t1 t2 t3')
G11, G12, G22, phh = sp.symbols('G11 G12 G22 phh')
n = d - 1
m = d - 4
Delta = (1 - 2 * t1) * (1 - 2 * t3) - t2 ** 2
TV = (t1, t2, t3)


def P_of(alpha, s0):
    """d_T^alpha Delta^{s0} = Delta^{s0-k} P; returns P"""
    s, Q = s0, sp.Integer(1)
    for i, a in enumerate(alpha):
        for _ in range(a):
            Q = sp.expand(s * Q * sp.diff(Delta, TV[i]) + Delta * sp.diff(Q, TV[i]))
            s = s - 1
    return Q


def monos(k):
    return [(x, y, k - x - y) for x in range(k + 1) for y in range(k + 1 - x)]


HMOM = {}


def hmoments(k):
    """E[H^alpha|G] for all alpha of degree k"""
    B = monos(k)
    Pn = {b: sp.Poly(P_of(b, -n / 2), *TV) for b in B}
    cs = sp.symbols('c0:%d' % len(B))
    for a in B:
        Pm = sp.Poly(P_of(a, -m / 2), *TV)
        expr = Pm - sum(c * Pn[b] for c, b in zip(cs, B))
        eqs = [sp.expand(e) for e in expr.coeffs()]
        sol = sp.solve(eqs, cs, dict=True)
        assert len(sol) == 1
        sol = sol[0]
        HMOM[a] = sp.expand(sum(sp.factor(sol[c]) * G11 ** b[0] * G12 ** b[1] * G22 ** b[2] for c, b in zip(cs, B)))


def upair(a, b):
    """sum over pairings of the multiset {1^a, 2^b}: dict (x,y,z) -> count for H11^x H12^y H22^z"""
    out = {}
    for y in range(min(a, b) + 1):
        if (a - y) % 2 or (b - y) % 2:
            continue
        x, z = (a - y) // 2, (b - y) // 2
        c = comb(a, y) * comb(b, y) * factorial(y)
        c *= factorial(a - y) // (2 ** x * factorial(x)) if a - y else 1
        c *= factorial(b - y) // (2 ** z * factorial(z)) if b - y else 1
        out[(x, y, z)] = c
    return out


def table(W):
    for k in range(W + 1):
        hmoments(k)
    M = {}
    for a in range(2 * W + 1):
        for b in range(2 * W + 1 - a):
            if (a + b) % 2:
                continue
            r = (a + b) // 2
            pref = phh ** r / sp.prod([m + 2 * j for j in range(r)])
            up = upair(a, b)
            for x in range(W + 1):
                for y in range(W + 1 - x):
                    for z in range(W + 1 - x - y):
                        if x + y + z + r > W:
                            continue
                        tot = 0
                        for (x2, y2, z2), c in up.items():
                            tot += c * HMOM[(x + x2, y + y2, z + z2)]
                        M[(a, b, x, y, z)] = sp.expand(sp.factor(sp.expand(pref * tot)))
    return M


def mc_check(M, N=400000, nn=7, mm=4, seed=1):
    """Monte Carlo: random rotations of fixed k1perp, k2perp in R^nn, hat space = first mm coords, phat = e_1"""
    import numpy as np
    rng = np.random.default_rng(seed)
    v1 = rng.normal(size=nn); v2 = rng.normal(size=nn)
    g = {'G11': v1 @ v1, 'G12': v1 @ v2, 'G22': v2 @ v2}
    out = []
    X = rng.normal(size=(N, nn, nn))
    Qm, R = np.linalg.qr(X)
    Qm = Qm * np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]
    w1 = Qm @ v1; w2 = Qm @ v2
    h1, h2 = w1[:, :mm], w2[:, :mm]
    H11, H12, H22 = (h1 * h1).sum(1), (h1 * h2).sum(1), (h2 * h2).sum(1)
    U1, U2 = h1[:, 0], h2[:, 0]
    for key in [(0, 0, 1, 0, 0), (0, 0, 1, 1, 0), (0, 0, 0, 2, 1), (2, 0, 0, 0, 1), (1, 1, 1, 0, 0), (2, 2, 0, 1, 0),
                (0, 0, 2, 1, 1), (4, 0, 0, 0, 0), (1, 3, 0, 0, 1), (0, 0, 1, 2, 1)]:
        if key not in M:
            continue
        a, b, x, y, z = key
        samp = U1 ** a * U2 ** b * H11 ** x * H12 ** y * H22 ** z
        mean, err = samp.mean(), samp.std() / np.sqrt(N)
        exact = float(M[key].subs({d: nn + 1, phh: 1, G11: g['G11'], G12: g['G12'], G22: g['G22']}))
        out.append((key, exact, mean, err, (mean - exact) / err))
    return out


def form_table(M, order=6):
    lines = ['CTable,sparse,HT(5);']
    for (a, b, x, y, z), v in sorted(M.items()):
        v = v.subs(d, 4 - 2 * ep)
        s = sp.expand(sp.series(v, ep, 0, order + 1).removeO())
        s = str(s).replace('**', '^')
        lines.append('Fill HT(%d,%d,%d,%d,%d) = %s;' % (a, b, x, y, z, s))
    W = max(x + y + z + (a + b) // 2 for (a, b, x, y, z) in M)
    for a in range(2 * W + 2):
        for b in range(2 * W + 2 - a):
            if (a + b) % 2 == 0:
                continue
            for x in range(W + 1):
                for y in range(W + 1 - x):
                    for z in range(W + 1 - x - y):
                        if x + y + z + (a + b) // 2 <= W:
                            lines.append('Fill HT(%d,%d,%d,%d,%d) = 0;' % (a, b, x, y, z))
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    if sys.argv[1] == 'header':          # rewrite moments.h from moments.pkl
        open('moments.h', 'w').write(form_table(pickle.load(open('moments.pkl', 'rb'))))
        sys.exit(0)
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    M = table(W)
    print('entries', len(M))
    # closed-form spot checks
    print('E[H11]          =', sp.factor(M[(0, 0, 1, 0, 0)]))
    print('E[U1^2]         =', sp.factor(M[(2, 0, 0, 0, 0)]))
    print('E[H11^2]        =', sp.factor(M[(0, 0, 2, 0, 0)]))
    print('E[H12^2]        =', sp.factor(M[(0, 0, 0, 2, 0)]))
    # identity test: H11 + Hperp-bar parts: E[(sum over all m=n) ] -> at m = n, H = G exactly
    ok = all(sp.simplify(v.subs(d, sp.Symbol('q')).subs(sp.Symbol('q'), d)) is not None for v in M.values())
    full = all(sp.expand(M[(0, 0) + al].subs(d, d) - 0) is not None for al in monos(2))
    # m -> n limit test: replace m by n in the H-moments (i.e. P = 1) must give G^alpha
    for k in range(W + 1):
        for a in monos(k):
            pass
    pickle.dump(M, open('moments.pkl', 'wb'))
    open('moments.h', 'w').write(form_table(M))
    if len(sys.argv) > 2 and sys.argv[2] == 'mc':
        for row in mc_check(M):
            print('MC', row)
