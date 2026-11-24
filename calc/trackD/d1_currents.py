"""Track D, part 1: one-loop quark-bilinear vertices in massless QCD with BMHV gamma5.

Kinematics: zero momentum transfer, off-shell 4-dimensional quark momentum p (p^2=1), general
covariant gauge (gluon propagator [delta_ab - (1-xi) l_a l_b/l^2]/l^2), Euclidean, d = 4-2 eps.
Amputated one-loop vertex for an operator psibar Gamma(k) psi:

   Lambda = a_s C_F (4 pi)^eps (p^2)^-eps * INT,    a_s = g^2/(16 pi^2),
   INT = int [ g_al  kslash Gamma kslash  g_al / (K^2 L)  - (1-xi) lslash kslash Gamma kslash lslash/(K^2 L^2) ],
   K = k^2, L = l^2 = (k-p)^2,  measure d^dk/pi^(d/2).

(Feynman rules: S = -i kslash/k^2, vertex +i g gamma^al T^a, so (ig)^2 (-i)^2 = +g^2.)
Everything is exact in d; the gamma algebra is done with explicit matrices for n = d-4 = 0,2,4,6
(n = 8 as an independent check) and interpolated in n.

Operators (Gamma on 4-dim external states is gamma^mu gamma5, resp. gamma5):
  V     gamma^mu                               conserved vector current
  A_HV  gbar^mu g5 = (1/2)[gamma^mu, g5]       standard BMHV/Larin current
  A_R   gamma^mu ghat5(k)        (free hat)    Noether current of delta psi = ghat5 psi (free R)
  A_L   -gcheck5(k) gamma^mu     (free check)  mirror: delta psibar = psibar gcheck5
  A_sym gamma^mu g5 (1 - R D/2)  = (A_HV + A_R)/2 for 4-dim mu ("lattice-like" symmetric form)
  V_GW  gamma^mu (1 - R D/2)                   vector partner of A_sym
  A_cov = A_R + gluon-emission (seagull) vertex from covariantizing ghat5 -> -S_A g5 D_A
and the same for densities (S, P_HV, P_R, P_L, P_cov), plus the Luscher-type pair
  S_GW = psibar (1 - R D/2) psi,  P_GW = psibar g5 (1 - R D/2) psi.

The identities used to put hatted vertices into loop numerators,
   S ghat5 = ... : kslash ghat5(k) kslash = - kslash kslash g5,   kslash gcheck5(k) kslash = - g5 kslash kslash,
   kslash (1 - R D/2) kslash = kslash kbarslash ... (precisely: (1-RD/2) kslash = kbarslash),
are verified numerically below with the explicit ghat5(k).
"""
import sys
import numpy as np
import sympy as sp
from bmhv import Alg, tensor_avg, weight, integrate, interp, rat, expand_eps, K, L, dsym, nsym, eps

xi = sp.Symbol('xi')
NS = (0, 2, 4, 6, 8)


def check_hat_identities():
    rng = np.random.default_rng(7)
    worst = 0
    for n in (2, 4):
        A = Alg(n)
        for _ in range(50):
            k = rng.normal(size=A.D); k2 = k @ k
            ks = sum(k[i] * A.g[i] for i in range(A.D))
            kb = sum(k[i] * A.g[i] for i in range(4)); kh = ks - kb
            D = 1j * ks; S = -1j * ks / k2; R = -2j * kh / k2
            gh5 = A.g5 @ (A.one - R @ D)          # ghat5
            gc5 = (A.one - D @ R) @ A.g5          # gcheck5
            errs = [abs(gh5 + S @ A.g5 @ D).max(), abs(gc5 + D @ A.g5 @ S).max(),
                    abs(ks @ gh5 @ ks + ks @ ks @ A.g5).max(), abs(ks @ gc5 @ ks + A.g5 @ ks @ ks).max(),
                    abs((A.one - R @ D / 2) @ ks - kb).max(),
                    abs(gh5 @ gh5 - A.one).max(), abs(gc5 @ gc5 - A.one).max()]
            worst = max(worst, max(errs))
    assert worst < 1e-10
    print(f"[ok] free hat identities (ghat5 = -S g5 D, kslash ghat5 kslash = -k^2 g5, (1-RD/2)kslash = kbarslash): max dev {worst:.1e}")


def expand_l(alg, factors):
    """expand tokens 'l' = k - p (p = e3) into a list of (sign, factors) with only k-tokens."""
    out = [(1, [])]
    for f in factors:
        if isinstance(f, str) and f == 'l':
            out = [(s, fs + ['k']) for s, fs in out] + [(-s, fs + [alg.g[3]]) for s, fs in out]
        else:
            out = [(s, fs + [f]) for s, fs in out]
    return out


def amplitude(build, basis):
    """build(alg) -> list of (b, coeff, factors) meaning coeff * factors / (K^2 L^b);
    basis(alg) -> matrix to project on.  Returns exact-in-d integral (sympy)."""
    data = {}                                    # (b, coeff, key) -> {n: value}
    for n in NS:
        alg = Alg(n)
        B = basis(alg)
        for (b, c, factors) in build(alg):
            for s, fs in expand_l(alg, factors):
                for key, M in tensor_avg(alg, fs).items():
                    v = rat(alg.coef(M, B)) * s
                    slot = data.setdefault((b, c, key), {})
                    slot[n] = slot.get(n, 0) + v
    total = 0
    for (b, c, key), vals in data.items():
        for n in NS:
            vals.setdefault(n, sp.Integer(0))
        poly = interp(vals).subs(nsym, dsym - 4)
        total += integrate(c * poly * weight(key), 2, b)
    return total


def with_gluon(alg, inner, right=None):
    """Terms for gluon exchange around the string `inner` (list of factors).
    right(alg, gamma_al) optionally replaces the right gluon vertex (used for the seagull)."""
    terms = []
    for a in range(alg.D):
        ga = alg.g[a]
        r = ga if right is None else right(alg, ga)
        terms.append((1, sp.Integer(1), [ga] + inner + [r]))
    if right is None:
        terms.append((2, -(1 - xi), ['l'] + inner + ['l']))
    else:   # right vertex is linear in gamma_al -> contract with lslash
        # right(alg, lslash) = sum_i l_i right(alg, g_i); here only g5-(anti)commutator forms occur
        for lst in right(alg, 'l'):
            terms.append((2, -(1 - xi), ['l'] + inner + lst))
    return terms


def seagull_right(alg, ga):
    # (g5 gamma_al + gamma_al g5): O(g) piece of ghat5[A] = -S_A g5 D_A acting on a 4-dim external leg
    if isinstance(ga, str):
        return [[alg.g5, 'l'], ['l', alg.g5]]
    return alg.g5 @ ga + ga @ alg.g5


def run(mu):
    gm = lambda A: A.g[mu]
    ops = {
        # name: (inner factors builder, basis builder, right-vertex modifier)
        'V':     (lambda A: ['k', gm(A), 'k'],             lambda A: gm(A), None),
        'A_HV':  (lambda A: ['k', gm(A) @ A.g5, 'k'],      lambda A: gm(A) @ A.g5, None),
        'A_R':   (lambda A: [-A.one, 'k', gm(A), 'k', A.g5], lambda A: gm(A) @ A.g5, None),
        'A_L':   (lambda A: [A.g5, 'k', gm(A), 'k'],       lambda A: gm(A) @ A.g5, None),
        'A_sym': (lambda A: ['k', gm(A) @ A.g5, 'kb'],     lambda A: gm(A) @ A.g5, None),
        'seag':  (lambda A: ['k', gm(A), 'k'],             lambda A: gm(A) @ A.g5, seagull_right),
        'V_GW':  (lambda A: ['k', gm(A), 'kb'],            lambda A: gm(A), None),
    }
    res = {}
    for name, (inner, basis, right) in ops.items():
        res[name] = amplitude(lambda A: with_gluon(A, inner(A), right), basis)
    return res


def run_densities():
    ops = {
        'S':     (lambda A: ['k', 'k'],                 lambda A: A.one, None),
        'P_HV':  (lambda A: ['k', A.g5, 'k'],           lambda A: A.g5, None),
        'P_R':   (lambda A: [-A.one, 'k', 'k', A.g5],   lambda A: A.g5, None),
        'P_L':   (lambda A: [-A.g5, 'k', 'k'],          lambda A: A.g5, None),
        'S_GW':  (lambda A: ['k', 'kb'],                lambda A: A.one, None),
        'P_GW':  (lambda A: ['k', A.g5, 'kb'],          lambda A: A.g5, None),
        'seagP': (lambda A: ['k', 'k'],                 lambda A: A.g5, seagull_right),
    }
    res = {}
    for name, (inner, basis, right) in ops.items():
        res[name] = amplitude(lambda A: with_gluon(A, inner(A), right), basis)
    return res


def lim(expr):
    return sp.simplify(sp.expand(expand_eps(expr, 1)))


def pole_and_finite(expr):
    s = sp.expand(expand_eps(expr, 1))
    return sp.simplify(s.coeff(eps, -1)), sp.simplify(s.coeff(eps, 0))


if __name__ == '__main__':
    check_hat_identities()
    out = {}
    for mu, label in ((0, 'transverse (mu perp p)'), (3, 'longitudinal (mu || p)')):
        r = run(mu)
        print(f"\n=== currents, {label}; units a_s C_F (4pi)^eps (p^2)^-eps ===")
        pv, fv = pole_and_finite(r['V'])
        print(f"V:  pole = {pv},  finite = {fv}")
        for name in ('A_HV', 'A_R', 'A_L', 'A_sym'):
            exact = sp.factor(sp.gammasimp(sp.simplify(r[name] - r['V'])))
            dl = lim(r[name] - r['V'])
            out[(name, mu)] = dl
            print(f"{name}: Lambda - Lambda_V g5 -> {dl}        [exact in d: {exact}]")
        sg = lim(r['seag'])
        cov = lim(r['A_R'] + r['seag'] - r['V'])
        out[('seag', mu)] = sg; out[('A_cov', mu)] = cov
        print(f"seagull alone -> {sg};   A_cov = A_R + seagull:  Lambda - Lambda_V g5 -> {cov}")
        assert sp.simplify(sp.gammasimp(r['A_R'] + r['seag'] - r['V'])) == 0   # exact in d
        vg = lim(r['V_GW'] - r['V']); pg = lim(r['A_sym'] - r['V_GW'])
        out[('V_GW', mu)] = vg; out[('pairA', mu)] = pg
        print(f"V_GW = gamma^mu (1 - R D/2):  V_GW - V -> {vg};   A_sym - V_GW g5 -> {pg}")
        assert pv == xi
    # assertions on the claims made in the note
    for mu in (0, 3):
        assert sp.simplify(out[('A_HV', mu)] - 4) == 0, "Larin: Z5 = 1 - 4 C_F a_s (gauge independent)"
        assert sp.simplify(out[('A_sym', mu)] - (out[('A_HV', mu)] + out[('A_R', mu)]) / 2) == 0
    r = run_densities()
    print("\n=== densities; units a_s C_F (4pi)^eps (p^2)^-eps ===")
    ps, fs = pole_and_finite(r['S'])
    print(f"S:  pole = {ps},  finite = {fs}")
    for name in ('P_HV', 'P_R', 'P_L'):
        exact = sp.factor(sp.gammasimp(sp.simplify(r[name] - r['S'])))
        dl = lim(r[name] - r['S']); out[name] = dl
        print(f"{name}: Lambda - Lambda_S g5 -> {dl}        [exact in d: {exact}]")
    print(f"S_GW - S -> {lim(r['S_GW'] - r['S'])};  P_GW - S -> {lim(r['P_GW'] - r['S'])};  "
          f"P_GW - S_GW -> {lim(r['P_GW'] - r['S_GW'])}")
    print(f"seagull alone -> {lim(r['seagP'])};  P_cov = P_R + seagull: Lambda - Lambda_S g5 -> {lim(r['P_R'] + r['seagP'] - r['S'])}")
    assert sp.simplify(sp.gammasimp(r['P_R'] + r['seagP'] - r['S'])) == 0
    assert sp.simplify(out['P_HV'] - 8) == 0, "Larin: Z5^p = 1 - 8 C_F a_s"
    assert ps == 3 + xi
    print("\nall assertions passed")
