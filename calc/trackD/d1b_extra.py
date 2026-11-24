"""Track D, additions after the referee report (all one loop, same conventions/engine as d1_currents.py).

(N1) No local fix: a d-dependent normalization c(d) = 1 + c1 (d-4) of the local current/density.
     Axial: vertex + wave function has no pole, so nothing changes.  Pseudoscalar: pole 3/eps, so
     delta = 8 - 6 c1 (a finite counterterm written as an eps-dependent normalization).
(N2) Covariant but non-exact hat:  R' = 2 Dhat_A (D_A^2)^-1  (scalar covariant Laplacian),
     ghat' = g5 (1 - R' Dslash_A).  Exact relation  S_A Gamma (ghat' - ghat5[A]) S_A = S_A Gamma g5 (R_A - R'),
     so with q = p + l (loop momentum k := q below) and the O(g) vertices derived in the note,
        Lambda' - Lambda_V g5 = 2 a_s C_F INT  gamma^al kslash Gamma g5 E_be pslash D_{al be}(l) / (K^2 L p^2),
        E_be = [kslash gamma_be pslash]_even - khat-slash (p+k)_be + ghat_be K,
     [X]_even = (X + g5 X g5)/2.   E_be l_be = 0 (checked numerically), so the result is xi independent.
     Control: dropping the last two terms of E gives g5(1 - R_0 Dslash_A); adding the vertex g5 R_0 V turns
     this into the free hat and must give back delta_R = 1 + xi (axial), 3 + xi (pseudoscalar).
(N3) Gluon coupled through gbar^al only (4-dimensional vertex).
(L)  Local, evanescent, gauge-covariant R_loc = c Dhat_A / mu^2 (allowed because the renormalization scale
     exists):  ghat_loc = g5 (1 - R_loc Dslash_A), current gamma^mu ghat_loc.  With the standard action.
     One-loop: free piece with gluon exchange + local seagull; they combine to
        delta_loc - delta_HV = -(c p^2/mu^2) INT sum_{al hat} g_al kslash g^mu g5 g_al pslash /(K L) + gauge part.
"""
import numpy as np
import sympy as sp
from bmhv import Alg, K, L, dsym, eps
from d1_currents import amplitude, lim, pole_and_finite, xi

c_loc = sp.Symbol('c')


def ev(A, X):
    return (X + A.g5 @ X @ A.g5) / 2


def check_transverse():
    rng = np.random.default_rng(5); worst = 0
    for n in (2, 4):
        A = Alg(n)
        p = np.zeros(A.D); p[:4] = rng.normal(size=4)
        l = rng.normal(size=A.D); k = p + l
        sl = lambda v: sum(v[i] * A.g[i] for i in range(A.D))
        kh = sum(k[i] * A.g[i] for i in range(4, A.D))
        tot = sum(l[i] * (ev(A, sl(k) @ A.g[i] @ sl(p)) - kh * (p[i] + k[i]) + (A.g[i] if i >= 4 else 0) * (k @ k))
                  for i in range(A.D))
        worst = max(worst, abs(tot).max())
    assert worst < 1e-10
    print(f"[ok] E_be l_be = 0 (transversality of the R' - R_A vertex): {worst:.1e}")


def n2_terms(A, Gam, full=True, gauge=False):
    g3 = A.g[3]; G5 = Gam @ A.g5; t = []
    for a in range(A.D):
        ga = A.g[a]
        t.append((1, sp.Integer(1), [ga, 'k', G5, 'k', ga, g3, g3]))
        t.append((1, sp.Integer(1), [ga, 'k', G5, A.g5, 'k', ga, g3, A.g5, g3]))
        if full and a >= 4:
            t.append((1, 2 * K, [ga, 'k', G5, ga, g3]))
    if full:
        t.append((1, sp.Integer(-2), [g3, 'k', G5, 'kh', g3]))
        t.append((1, sp.Integer(-2), ['k', 'k', G5, 'kh', g3]))
    if gauge:   # only used for the free-R control: E -> [k g p]_even gives g5(1 - R_0 Dslash_A); the free hat
        # g5(1 - R_0 Dslash_0) differs by the vertex g5 R_0(q) V, added here (no external propagator factor)
        for a in range(A.D):
            t.append((1, sp.Integer(-2), [A.g[a], 'k', G5, 'kh', A.g[a]]))
        t.append((2, 2 * (1 - xi), ['l', 'k', G5, 'kh', 'l']))
        t.append((2, -(1 - xi), ['l', 'k', G5, 'k', 'l', g3, g3]))
        t.append((2, -(1 - xi), ['l', 'k', G5, A.g5, 'k', 'l', g3, A.g5, g3]))
    return t


def bar_gluon(A, inner):
    t = [(1, sp.Integer(1), [A.g[a]] + inner + [A.g[a]]) for a in range(4)]
    g3 = A.g[3]
    # lbar-slash X lbar-slash with lbar = kbar - p
    t += [(2, -(1 - xi), ['kb'] + inner + ['kb']), (2, (1 - xi), ['kb'] + inner + [g3]),
          (2, (1 - xi), [g3] + inner + ['kb']), (2, -(1 - xi), [g3] + inner + [g3])]
    return t


def loc_terms(A, Gam):
    g3 = A.g[3]; G5 = Gam @ A.g5
    t = [(1, -c_loc * K, [A.g[a], 'k', G5, A.g[a], g3]) for a in range(4, A.D)]
    # gauge part of the surviving seagull piece: + (1-xi) K/L^2 * lslash k G5 lhat-slash pslash, lhat = khat
    t.append((2, (1 - xi) * c_loc * K, ['l', 'k', G5, 'kh', g3]))
    return t


if __name__ == '__main__':
    check_transverse()
    print("\n(N2) covariant non-exact hat R' = 2 Dhat_A (D_A^2)^-1:")
    res = {}
    for mu, lab in ((0, 'mu perp p'), (3, 'mu || p')):
        gm = lambda A: A.g[mu]
        ctrl = amplitude(lambda A: n2_terms(A, gm(A), full=False, gauge=True), lambda A: gm(A) @ A.g5)
        full = amplitude(lambda A: n2_terms(A, gm(A)), lambda A: gm(A) @ A.g5)
        res[mu] = lim(full)
        print(f"  axial, {lab}: control (free R) -> {lim(ctrl)} [must be 1+xi];  delta' -> {res[mu]}"
              f"   [exact in d: {sp.factor(sp.gammasimp(sp.simplify(full)))}]")
        assert sp.simplify(lim(ctrl) - (1 + xi)) == 0
    ctrl = amplitude(lambda A: n2_terms(A, A.one, full=False, gauge=True), lambda A: A.g5)
    full = amplitude(lambda A: n2_terms(A, A.one), lambda A: A.g5)
    print(f"  pseudoscalar: control -> {lim(ctrl)} [must be 3+xi];  delta' -> {lim(full)}")
    assert sp.simplify(lim(ctrl) - (3 + xi)) == 0
    print(f"  => axial delta' differs between the two Lorentz structures: {res[0]} vs {res[3]}: nonlocal remainder"
          f" ({res[0]} g^mu + {sp.simplify(res[3]-res[0])} p^mu pslash/p^2) g5")

    print("\n(N3) gluon coupled through gbar^al only:")
    for mu, lab in ((0, 'mu perp p'), (3, 'mu || p')):
        gm = lambda A: A.g[mu]
        r = {}
        for name, inner, basis in (('V', lambda A: ['k', gm(A), 'k'], lambda A: gm(A)),
                                   ('A_HV', lambda A: ['k', gm(A) @ A.g5, 'k'], lambda A: gm(A) @ A.g5),
                                   ('A_sym', lambda A: ['k', gm(A) @ A.g5, 'kb'], lambda A: gm(A) @ A.g5),
                                   ('V_GW', lambda A: ['k', gm(A), 'kb'], lambda A: gm(A))):
            r[name] = amplitude(lambda A: bar_gluon(A, inner(A)), basis)
        pv, fv = pole_and_finite(r['V'])
        print(f"  {lab}: V pole {pv}, finite {fv};  A_HV - V g5 -> {lim(r['A_HV'] - r['V'])};  "
              f"V_GW - V -> {lim(r['V_GW'] - r['V'])};  A_sym - V_GW g5 -> {lim(r['A_sym'] - r['V_GW'])}")
        assert sp.simplify(sp.gammasimp(r['A_sym'] - r['V_GW'])) == 0

    print("\n(L) local evanescent R_loc = c Dhat_A/mu^2 (units: p^2/mu^2 -> 1):")
    for mu, lab in ((0, 'mu perp p'), (3, 'mu || p')):
        gm = lambda A: A.g[mu]
        d = amplitude(lambda A: loc_terms(A, gm(A)), lambda A: gm(A) @ A.g5)
        print(f"  axial, {lab}: delta_loc - delta_HV -> {sp.factor(lim(d))}  x p^2/mu^2")
    d = amplitude(lambda A: loc_terms(A, A.one), lambda A: A.g5)
    print(f"  pseudoscalar: delta_loc - delta_HV -> {sp.factor(lim(d))}  x p^2/mu^2")

    print("\n(N1) pseudoscalar with normalization 1 + c1 (d-4): delta = 8 - 6 c1 (pole of S vertex 3+xi minus w.f. xi, times -2 c1)")
    print("done")
