"""refL9 tests of the reduction formula in red.py.
(1) full-space polynomial numerators N(q.q, q.p) up to rank 6: formula vs direct reduction to D1, D2
    (q.q = -D1, q.p = (-D1 + D2 + p^2)/2, scaleless integrals = 0).  This fixes the Minkowski signs
    and the (-1/2)^j factor for all j <= 3, with integer and ep-shifted propagator powers.
(2) hat-space H(r,s,j): explicit numerical tensor enumeration in integer hat dimension m = 1,2,3
    with random phat: contraction of the symmetric structure {g^j p^{n-2j}} (sum over distinct
    index assignments) with the tensor of (qh.qh)^r (qh.ph)^s, compared with H; H is a polynomial
    in m of degree <= j, so agreement at j+1 >= values of m proves it.
(3) hat moment at O(phat^2) (the step that the worker does by expansion): Monte-Carlo over the
    direction of q in R^{4+m} (m=2,3) of qh^mu qh^nu ... averaged, vs the transverse-projector formula.
"""
import itertools, random
import sympy as sp
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import red
from red import ep, d

QQ, QP, PP = sp.symbols('QQ QP PP')


def Hfull(N, n, j, dim):
    # N polynomial in QQ=q.q, QP=q.p (homogeneous degree n in q); p.p = PP
    def box(f):
        return (2*dim*sp.diff(f, QQ) + 4*QQ*sp.diff(f, QQ, 2) + 4*QP*sp.diff(f, QQ, QP)
                + PP*sp.diff(f, QP, 2))

    def pd(f):
        return 2*QP*sp.diff(f, QQ) + PP*sp.diff(f, QP)
    f = N
    for _ in range(n - 2*j):
        f = pd(f)
    for _ in range(j):
        f = box(f)
    f = sp.expand(f)
    assert not f.has(QQ) and not f.has(QP)
    return f / (2**j*sp.factorial(j)*sp.factorial(n - 2*j))


def Jfull(A, ka, B, kb, N, n):
    tot = 0
    for j in range(n//2 + 1):
        g = red.Gcoef(A, ka, B, kb, n, j)
        if g is None:
            continue
        R, base = g
        f = 1
        for (c, k) in base:
            f *= sp.gamma(1 + c*ep)**k
        tot += sp.Rational(-1, 2)**j * (-PP)**(2 - ep - A - B - (ka + kb)*ep + j) * R * f * Hfull(N, n, j, d)
    return tot


def Jdirect(A, ka, B, kb, N):
    # reduce QQ, QP into D1, D2; scalar integrals: G-function with powers (A-i)+ka ep, (B-k)+kb ep
    D1, D2 = sp.symbols('D1 D2')
    e = sp.expand(N.subs({QQ: -D1, QP: (-D1 + D2 + PP)/2}))
    tot = 0
    for term in sp.Add.make_args(e):
        c, mon = term.as_coeff_Mul()
        pw = sp.Poly(term, D1, D2).monoms()[0]
        coeff = sp.Poly(term, D1, D2).coeffs()[0]
        a0, b0 = A - pw[0], B - pw[1]
        g = red.Gcoef(a0, ka, b0, kb, 0, 0)
        if g is None:
            continue
        R, base = g
        f = 1
        for (cc, k) in base:
            f *= sp.gamma(1 + cc*ep)**k
        tot += coeff * (-PP)**(2 - ep - a0 - b0 - (ka + kb)*ep) * R * f
    return tot


def check_full():
    tests = [(QQ, 2), (QP, 1), (QP**2, 2), (QQ*QP, 3), (QQ**2, 4), (QQ*QP**2, 4), (QP**4, 4),
             (QQ*QP**3, 5), (QP**5, 5), (QP**6, 6), (QQ*QP**4, 6), (QQ**2*QP**2, 6), (QQ**3, 6)]
    ok = True
    for (A, ka, B, kb) in [(1, 0, 1, 0), (2, 0, 1, 0), (1, 1, 2, 0), (2, 0, 1, 1), (3, 0, 2, 0), (2, 1, 1, 0)]:
        for (N, n) in tests:
            v = sp.simplify(sp.gammasimp((Jfull(A, ka, B, kb, N, n) - Jdirect(A, ka, B, kb, N)).subs(PP, -sp.Rational(7, 3))))
            if v != 0:
                vn = complex(sp.N(v.subs(ep, sp.Rational(1, 7))))
                if abs(vn) > 1e-20:
                    ok = False
                    print('FAIL', A, ka, B, kb, N, vn)
    print('[%s] (1) full-space reduction formula = direct D-reduction, ranks <= 6, 6 power sets' % ('PASS' if ok else 'FAIL'))
    return ok


def sym_structure_contract(j, n, m, ph, r, s):
    """explicit: sum over distinct assignments of {g^j p^{n-2j}} contracted with T(r,s) in m dims."""
    # T_{mu1..mun} = g_{12} g_{34} ... g_{2r-1,2r} ph_{2r+1} ... ph_n   (not symmetrized; contraction
    # with a symmetric structure equals contraction with the symmetrized tensor)
    # enumerate assignments: choose j disjoint pairs among n slots (unordered), rest get p
    slots = list(range(n))
    total = 0.0

    def pairings(sl, k):
        if k == 0:
            yield []
            return
        if len(sl) < 2*k:
            return
        first = sl[0]
        # first either unpaired (gets p) or paired with some later
        for res in pairings(sl[1:], k):
            yield res
        for i in range(1, len(sl)):
            rest = sl[1:i] + sl[i+1:]
            for res in pairings(rest, k - 1):
                yield [(first, sl[i])] + res
    for pr in pairings(slots, j):
        paired = set(itertools.chain(*pr))
        # evaluate contraction numerically by summing over index values
        # build as graph: slots carry indices; T links (0,1),(2,3).. via g, slots >= 2r via ph
        # structure links pairs via g, unpaired via ph
        # value = product over cycles/chains: do explicit sum
        val = 0.0
        for idx in itertools.product(range(m), repeat=n):
            t = 1.0
            for k in range(r):
                if idx[2*k] != idx[2*k+1]:
                    t = 0.0
                    break
            if t == 0.0:
                continue
            for k in range(2*r, n):
                t *= ph[idx[k]]
            for (u, v) in pr:
                if idx[u] != idx[v]:
                    t = 0.0
                    break
            if t == 0.0:
                continue
            for k in range(n):
                if k not in paired:
                    t *= ph[idx[k]]
            val += t
        total += val
    return total


def check_H():
    ok = True
    random.seed(3)
    for (r, s) in [(1, 0), (0, 2), (2, 0), (1, 2), (0, 4), (3, 0), (2, 2), (1, 4), (0, 6)]:
        n = 2*r + s
        for j in range(n//2 + 1):
            for mm in [1, 2, 3, 4][: j + 2]:
                ph = np.array([random.uniform(-1, 1) for _ in range(mm)])
                P2 = float(ph @ ph)
                ex = sym_structure_contract(j, n, mm, ph, r, s)
                h = red.H(r, s, j)
                hv = float(h.subs({red.ep: -sp.Rational(mm, 2), red.PH: P2}))
                if abs(ex - hv) > 1e-9*max(1, abs(ex)):
                    ok = False
                    print('FAIL H', r, s, j, mm, ex, hv)
    print('[%s] (2) hat-space contraction H(r,s,j) = explicit tensor enumeration at integer m (m=1..4)' % ('PASS' if ok else 'FAIL'))
    return ok


def check_MC():
    """Monte Carlo: <qh.qh>, <(qh.ph)^2>, <(qh.qh)^2>, <(qh.qh)(qh.ph)^2> over q uniform on a sphere
    in R^{4+m} with q.p fixed-angle weighting replaced by: E[f(q) | q.p = c] for p = pbar + phat.
    We test the tensor identity behind the hat moments:
      int q^{mu1..mun} F(q^2, q.p)  ->  transverse-projector decomposition,
    by comparing the Monte-Carlo average of a hat monomial at fixed (q^2, q.p) with H-based prediction
    restricted to j: for a function of q^2 and q.p only, the average over the (d-1)-sphere orthogonal
    to p of q^{mu..} is sum_j {g_T^j (p/p^2 * q.p)^{n-2j}} * c_j, g_T = g - pp/p^2.
    Simplest instance used at O(phat^2): <qh^mu qh^nu> = ghat (q^2 - (q.p)^2/p^2)/(d-1) + phat phat (q.p)^2/p^4 ... """
    ok = True
    rng = np.random.default_rng(11)
    for m in [2, 3]:
        D = 4 + m
        p = rng.normal(size=D)
        p /= np.linalg.norm(p)
        ph = p.copy(); ph[:4] = 0
        P2h = ph @ ph
        # sample q = c p + t u, u uniform on unit sphere orthogonal to p, |q|=1, c = q.p fixed
        c = 0.37
        t = np.sqrt(1 - c*c)
        Ns = 400000
        u = rng.normal(size=(Ns, D))
        u -= np.outer(u @ p, p)
        u /= np.linalg.norm(u, axis=1)[:, None]
        q = c*p[None, :] + t*u
        qh = q.copy(); qh[:, :4] = 0
        x = np.einsum('ij,ij->i', qh, qh)
        yv = qh @ ph
        # predictions: <qh^mu qh^nu> = A ghat + B phat phat ; A = t^2/(D-1), B = (c^2 - t^2/(D-1))
        A = t*t/(D - 1)
        B = c*c - A
        pred_x = A*m + B*P2h
        pred_y2 = A*P2h + B*P2h**2
        mc_x, mc_y2 = x.mean(), (yv**2).mean()
        err = 4/np.sqrt(Ns)
        ok &= abs(mc_x - pred_x) < err and abs(mc_y2 - pred_y2) < err
        # fourth moments: <u^a u^b u^c u^d> over sphere in (D-1) dims orth to p: t^4/((D-1)(D+1)) sym(gT gT)
        # <qh^4 contracted> for x^2: expand q = c p + t u
        # exact: E[x^2] = sum over expansion; use generic formula with gT_hat = ghat - phat phat
        gT = np.eye(D) - np.outer(p, p)
        gTh = gT[4:, 4:]
        phh = ph[4:]
        s2 = t**2/(D - 1)
        s4 = t**4/((D - 1)*(D + 1))
        # E[qh_i qh_j qh_k qh_l] = c^4 p p p p + c^2 s2 (6 terms p p gT) + s4 (3 terms gT gT)
        def E4(i, j, k, l):
            P = phh
            G = gTh
            return (c**4*P[i]*P[j]*P[k]*P[l]
                    + c*c*s2*(P[i]*P[j]*G[k, l] + P[i]*P[k]*G[j, l] + P[i]*P[l]*G[j, k]
                              + P[j]*P[k]*G[i, l] + P[j]*P[l]*G[i, k] + P[k]*P[l]*G[i, j])
                    + s4*(G[i, j]*G[k, l] + G[i, k]*G[j, l] + G[i, l]*G[j, k]))
        pred_x2 = sum(E4(i, i, k, k) for i in range(m) for k in range(m))
        pred_xy2 = sum(E4(i, i, k, l)*phh[k]*phh[l] for i in range(m) for k in range(m) for l in range(m))
        mc_x2 = (x**2).mean()
        mc_xy2 = (x*yv**2).mean()
        ok &= abs(mc_x2 - pred_x2) < err and abs(mc_xy2 - pred_xy2) < err
        print('   m=%d  <x> %.5f/%.5f  <y^2> %.5f/%.5f  <x^2> %.5f/%.5f  <x y^2> %.5f/%.5f (MC/exact)'
              % (m, mc_x, pred_x, mc_y2, pred_y2, mc_x2, pred_x2, mc_xy2, pred_xy2))
    print('[%s] (3) Monte-Carlo check of second and fourth hat moments at fixed q.p (sphere in R^{4+m})' % ('PASS' if ok else 'FAIL'))
    return ok


if __name__ == '__main__':
    a = check_full()
    b = check_H()
    c = check_MC()
    print('ALL', a and b and c)
