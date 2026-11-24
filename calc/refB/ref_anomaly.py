"""Referee recomputation (independent of calc/trackB): ABJ coefficient from the evanescent-operator insertion.

MINKOWSKI, metric (+,-,-,-,[-...]), L = psibar i gamma^mu (d_mu + i e A_mu) psi, weight e^{iS}.
g5 = i g^0 g^1 g^2 g^3;  BMHV: {g5, gbar}=0, [g5, ghat]=0;  j5^mu = psibar gbar^mu g5 psi.
<psi psibar>_A = (dslash + i e Aslash)^{-1} =: S_A,  free S(p) = i pslash/p^2  (psi ~ e^{-ipx}).
Regularized identity (derived from the EOM, verified below as a vertex identity):
     d_mu j5^mu = 2 psibar g5 ghat^mu d_mu psi   (Ahat = 0)      =>   <d.j5> = -2 tr[g5 dhat-slash S_A](x,x).
O(A^2), A = a1 e^{-ik1x} + a2 e^{-ik2x} (4-dim):
     <d.j5>|_{a1 a2} = -2 e^{-i(k1+k2)x} int d^dp/(2pi)^d [T_12(p) + T_21(p)],
     T_12 = tr[g5 (-i phat-slash) S(p+k1+k2) (ie a2-slash) S(p+k1) (ie a1-slash) S(p)].
Step 1 (explicit matrices, n=2,4): T_12 D1 D2 D3 / phat^2 is independent of p; call it C_12.
Step 2: int d^dp/(2pi)^d phat^2/(D1 D2 D3) (Minkowski) = i * J_E,  J_E -> -1/(32 pi^2)   (Wick rotation: d^dp = i d^dp_E,
        phat^2 = -phat_E^2, D = -D_E), J_E evaluated here analytically (sympy) and numerically via the two-step route.
Step 3: compare with the E.B cross term of the same plane waves, convention-free statement
        d_mu j5^mu = kappa * (e^2/2pi^2) E.B ; physical expectation (Landau-level counting for g5=+1 right-handed): kappa=+1.
        Also expressed through eps^{mu nu rho sigma} F_{mu nu} F_{rho sigma} for both sign conventions of eps.
"""
import itertools
import numpy as np
import sympy as sp

rng = np.random.default_rng(20261117)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1.0])


def euclid(dim):
    """my own construction: Hermitian, anticommuting, square to one."""
    m = dim // 2; out = []
    for k in range(m):
        for s in (sy, sx):  # deliberately a different ordering from the author's
            mats = [np.eye(2)] * (m - k - 1) + [s] + [sz] * k
            g = mats[0]
            for o in mats[1:]:
                g = np.kron(g, o)
            out.append(g)
    return out


def setup(n):
    E = euclid(4 + n); d = 4 + n
    eta = np.array([1.0] + [-1.0] * (d - 1))
    gam = [E[0]] + [1j * E[i] for i in range(1, d)]            # gamma^mu, upper index
    for a in range(d):
        for b in range(d):
            assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * eta[a] * (a == b) * np.eye(len(E[0])))
    g5 = 1j * gam[0] @ gam[1] @ gam[2] @ gam[3]
    assert np.allclose(g5 @ g5, np.eye(len(g5))) and np.allclose(g5, g5.conj().T)
    for a in range(d):
        s = +1 if a < 4 else -1
        assert np.allclose(g5 @ gam[a] + s * gam[a] @ g5, 0)
    return gam, eta, g5


def lc(*idx):
    return float(sp.LeviCivita(*idx))


for n in (2, 4):
    gam, eta, g5 = setup(n); d = 4 + n; N = len(g5)
    tr = lambda M: 4.0 * np.trace(M) / N
    sl = lambda v: sum(v[m] * eta[m] * gam[m] for m in range(d))       # v^mu given, slash = v_mu gamma^mu
    hat = lambda v: sum(v[m] * eta[m] * gam[m] for m in range(4, d))
    dot = lambda u, v: float(np.sum(u * eta * v)) if np.isrealobj(u) and np.isrealobj(v) else np.sum(u * eta * v)
    S = lambda p: 1j * sl(p) / dot(p, p)
    e = 0.61
    # trace convention check
    t0123 = tr(gam[0] @ gam[1] @ gam[2] @ gam[3] @ g5)
    print(f"n={n}: tr[g^0 g^1 g^2 g^3 g5] = {t0123:.3f}   (so tr[g^m g^n g^r g^s g5] = -4i eps^(mnrs) with eps^(0123)=+1)")
    # vertex identity behind the regularized Ward identity: with q = p' - p four-dimensional
    #   -i qslash_bar g5 ... check  (-i p'slash) g5 + g5 (-i pslash) relation
    w = 0
    for _ in range(20):
        p = rng.normal(size=d); q = np.r_[rng.normal(size=4), np.zeros(n)]; pp = p + q
        # current vertex for d_mu(psibar gbar^mu g5 psi): psibar(p') ~ e^{+ip'x}, psi(p) ~ e^{-ipx}  -> i(p'-p)_mu gbar^mu g5
        lhs = 1j * sl(q) @ g5
        # EOM operators: psibar(p') [ i p'slash ] and [ -i pslash ] psi(p)  (Dslash0 = -i pslash on psi)
        rhs = (1j * sl(pp)) @ g5 - g5 @ (-1j * sl(p)) + 2 * g5 @ (-1j * hat(p))
        # i.e. i q g5 = (psibar EOM) g5 + g5 (psi EOM) + 2 g5 (-i phat):  d.j5 = EOM terms + 2 psibar g5 dhat-slash psi
        w = max(w, np.abs(lhs - rhs).max())
    print(f"      vertex identity  i qbar-slash g5 = i p'slash g5 + g5 i pslash - 2i g5 phat-slash : {w:.1e}")
    assert w < 1e-12
    worst = 0; ratios = []
    for trial in range(6):
        k1 = np.r_[rng.normal(size=4), np.zeros(n)]; k2 = np.r_[rng.normal(size=4), np.zeros(n)]
        a1 = np.r_[rng.normal(size=4), np.zeros(n)]; a2 = np.r_[rng.normal(size=4), np.zeros(n)]

        def C(ka, aa, kb, ab):
            vals = []
            for _ in range(8):
                p = rng.normal(size=d)
                T = tr(g5 @ (-1j * hat(p)) @ S(p + ka + kb) @ (1j * e * sl(ab)) @ S(p + ka) @ (1j * e * sl(aa)) @ S(p))
                ph2 = dot(np.r_[np.zeros(4), p[4:]], np.r_[np.zeros(4), p[4:]])
                vals.append(T * dot(p, p) * dot(p + ka, p + ka) * dot(p + ka + kb, p + ka + kb) / ph2)
            vals = np.array(vals)
            return vals.mean(), np.abs(vals - vals.mean()).max() / abs(vals.mean())
        c12, s12 = C(k1, a1, k2, a2); c21, s21 = C(k2, a2, k1, a1); worst = max(worst, s12, s21)
        # Minkowski loop integral: int d^dp/(2pi)^d phat^2/(D1D2D3) = i*J_E, J_E = -1/(32 pi^2)
        divj5 = -2 * (c12 + c21) * (1j * (-1 / (32 * np.pi ** 2)))            # coefficient of e^{-i(k1+k2)x}
        # fields of the plane waves (coefficient of e^{-ikx}); d_mu -> -i k_mu ; lower components a_mu = eta a^mu
        def EB(k, a):
            kl, al = eta[:4] * k[:4], eta[:4] * a[:4]
            Evec = np.array([(-1j) * (kl[0] * al[i] - kl[i] * al[0]) for i in (1, 2, 3)])           # E^i = F_{0i}
            F = lambda i, j: (-1j) * (kl[i] * al[j] - kl[j] * al[i])
            Bvec = np.array([-F(2, 3), -F(3, 1), -F(1, 2)])                                         # F_{ij} = -eps_{ijk} B^k
            Fl = np.array([[(-1j) * (kl[m] * al[nn] - kl[nn] * al[m]) for nn in range(4)] for m in range(4)])
            return Evec, Bvec, Fl
        E1, B1, F1 = EB(k1, a1); E2, B2, F2 = EB(k2, a2)
        EdotB = E1 @ B2 + E2 @ B1                                                                    # cross term of E.B
        epsFF = sum(lc(*ix) * (F1[ix[0], ix[1]] * F2[ix[2], ix[3]] + F2[ix[0], ix[1]] * F1[ix[2], ix[3]])
                    for ix in itertools.permutations(range(4)))                                     # eps^{0123}=+1, F lower
        ratios.append((divj5 / (e ** 2 / (2 * np.pi ** 2) * EdotB), divj5 / (e ** 2 / (16 * np.pi ** 2) * epsFF), epsFF / EdotB))
    print(f"      pointwise reduction T D1D2D3/phat^2 independent of p: max rel spread {worst:.1e}")
    assert worst < 1e-9
    r = np.array(ratios)
    print("      <d.j5> / [(e^2/2pi^2) E.B]                 =", np.round(r[:, 0], 10))
    print("      <d.j5> / [(e^2/16pi^2) eps^{mnrs}F_mn F_rs] =", np.round(r[:, 1], 10), " (eps^{0123}=+1)")
    print("      eps^{mnrs}F_mn F_rs / E.B                   =", np.round(r[:, 2], 10), " (eps^{0123}=+1: -8)")
    assert np.allclose(r[:, 0], r[0, 0]) and np.allclose(r[:, 1], r[0, 1])

# ---- the loop integral J_E, analytic --------------------------------------------------------------
eps, Dl = sp.symbols('epsilon Delta', positive=True)
d = 4 - 2 * eps; n = -2 * eps
tad = sp.gamma(1 + d / 2) * sp.gamma(3 - 1 - d / 2) / ((4 * sp.pi) ** (d / 2) * sp.gamma(d / 2) * sp.gamma(3)) * Dl ** (d / 2 + 1 - 3)
JE = sp.limit(sp.simplify(n / d * tad), eps, 0)     # times int_simplex 2 dx dy = 1
print("J_E = lim (n/d) int d^dl/(2pi)^d l^2/(l^2+Delta)^3 =", JE)
assert sp.simplify(JE + sp.Rational(1, 32) / sp.pi ** 2) == 0

# ---- J_E numerically, with a different organisation from the author's: integrate over phat FIRST ----
# int d^n phat/(2pi)^n phat^2/(phat^2 + A)^3 = (n/2) Gamma(2-n/2)/( (4pi)^{n/2} Gamma(3) ) A^{n/2-2},  A = lbar^2 + Delta
# then the 4D integral int d^4 lbar/(2pi)^4 A^{n/2-2} needs n<0 (eps>0) -- convergent for eps>0: honest 4D integral.
from mpmath import mp, mpf, quad, gamma as G, pi as PI
mp.dps = 25
for e_ in ("0.3", "0.1", "0.03", "0.01"):
    e_ = mpf(e_); nn = -2 * e_; Delta = mpf("1.7")
    pref = (nn / 2) * G(2 - nn / 2) / ((4 * PI) ** (nn / 2) * G(3))
    T = 40 / e_   # r = e^t; tail beyond e^T is < e^{-80}
    four = 2 * PI ** 2 / (2 * PI) ** 4 * quad(lambda t: mp.exp(4 * t) * (mp.exp(2 * t) + Delta) ** (nn / 2 - 2), [-40, 0, 3] + [T * k / 16 for k in range(1, 17)])
    print(f"   eps={float(e_):5.2f}: 32 pi^2 J_E (hat-first, then honest 4D integral) = {float(32 * PI**2 * pref * four):+.6f}")
print("=> J_E -> -1/(32 pi^2), hence  <d_mu j5^mu> = +(e^2/2pi^2) E.B  [kappa printed above]")
