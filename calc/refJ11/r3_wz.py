"""Referee J11, part 3: Wess-Zumino consistency of the two-term anomaly of BM 2004.14398 / BS 2303.09120.

Independent torus engine (exact trig-polynomial fields).  su(3) fundamental (and a reducible check).
Transformation delta_c G = d c + i kappa g [c, G]  (matrix form, G = G^a T^a):
  BM  (s G^a = d c^a + g f^{abc} G^b c^c)  ->  kappa = +1
  BS  (s G^a = d c^a + g f^{abc} c^b G^c)  ->  kappa = -1
The commutator vector field is computed and the composite parameter c12 is verified numerically
(no sign is assumed).  Then A[c] = a F_d + b F_D is tested:  delta_{c1} A[c2] - delta_{c2} A[c1] = A[c12].
"""
import itertools
import numpy as np

N = 9   # derivatives act only on single fields (IBP); stencil points G + t delta G have |k|<=2, so integrands have |k|<=7 < 9: grid sums exact
rng = np.random.default_rng(424242)
kgrid = np.fft.fftfreq(N, d=1.0 / N)
X = np.meshgrid(*([2 * np.pi * np.arange(N) / N] * 4), indexing="ij")
K = np.meshgrid(*([kgrid] * 4), indexing="ij")
P = N ** 4


def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


EPS = [(p, perm_sign(p)) for p in itertools.permutations(range(4))]


def rand_scalar(nm=2):
    f = np.zeros((N,) * 4)
    for _ in range(nm):
        k = rng.integers(-1, 2, size=4)
        c = rng.normal() + 1j * rng.normal()
        f = f + 2 * np.real(c * np.exp(1j * sum(k[i] * X[i] for i in range(4))))
    return (f + rng.normal()).reshape(P)


def dd(F, mu):
    sh = F.shape
    G = F.reshape((N,) * 4 + sh[1:])
    kk = K[mu].reshape((N,) * 4 + (1,) * (len(sh) - 1))
    return np.fft.ifftn(1j * kk * np.fft.fftn(G, axes=(0, 1, 2, 3)), axes=(0, 1, 2, 3)).reshape(sh)


def integ(F):
    return F.sum() * (2 * np.pi) ** 4 / P


def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l / 2


T = su3(); n = 8
f = np.zeros((n, n, n)); d = np.zeros((n, n, n), complex)
for a, b, c in itertools.product(range(n), repeat=3):
    f[a, b, c] = (-2j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c])).real
    d[a, b, c] = np.trace(T[a] @ (T[b] @ T[c] + T[c] @ T[b]))
d = d.real
Dtr = np.zeros((n, n, n, n))
for a, b, c, e in itertools.product(range(n), repeat=4):
    s = 0
    for p, sg in [((b, c, e), 1), ((c, e, b), 1), ((e, b, c), 1), ((c, b, e), -1), ((b, e, c), -1), ((e, c, b), -1)]:
        s += sg * np.trace(T[a] @ T[p[0]] @ T[p[1]] @ T[p[2]])
    Dtr[a, b, c, e] = (-1j * s).real   # (-i) 3! Tr[T^a T^[b T^c T^d]]  (3! * 1/3! = 1)
Dhalf = 0.5 * (np.einsum("abx,xcd->abcd", d, f) + np.einsum("acx,xdb->abcd", d, f) + np.einsum("adx,xbc->abcd", d, f))
Dfull = 2 * Dhalf
print("check BM: (-i)3!Tr[T^a T^[b T^c T^d]] = 1/2 (d f + d f + d f):", np.allclose(Dtr, Dhalf))
print("check:    BS (DabcdRelation) without 1/2 = 2 x BM's D:", np.allclose(Dfull, 2 * Dtr))
ok = np.allclose(Dtr, Dhalf)


def tomat(comp):
    return np.einsum("ap,aij->pij", comp, T)


def frommat(M):
    # components: X^a = 2 tr(T^a X)
    return 2 * np.einsum("aji,pij->ap", T, M)


def com(A, B):
    return np.einsum("pij,pjk->pik", A, B) - np.einsum("pij,pjk->pik", B, A)


def delta(G, c, kappa, g):
    """G: (4, n, P) components; c: (n, P). returns (4, n, P)"""
    cm = tomat(c)
    return np.array([dd(c.T, m).T + frommat(1j * kappa * g * com(cm, tomat(G[m]))) for m in range(4)])


def F_d(G, c):
    dG = [[dd(G[m].T, r).T for m in range(4)] for r in range(4)]  # dG[r][m] = d_r G_m
    tot = 0
    for (mu, nu, rho, sig), s in EPS:
        tot = tot + s * np.einsum("abc,ap,bp,cp->p", d, c, dG[rho][mu], dG[sig][nu], optimize=True)
    return integ(tot)


def F_D(G, c, D=Dtr):
    tot = 0
    for (mu, nu, rho, sig), s in EPS:
        # D^{abcd} c_a d_sig(G^b_mu G^c_nu G^d_rho) -> integrate by parts: -d_sig c_a * G G G
        dc = dd(c.T, sig).T
        tot = tot - s * np.einsum("abcd,ap,bp,cp,dp->p", D, dc, G[mu], G[nu], G[rho], optimize=True)
    return integ(tot)


def F_BSexplicit_d(G, c):
    # eps_{mnrs} c_a d^m( d^n G_b^r G_c^s )  == eps^{mnrs} c_a d_m(d_n G_r G_s)  (all four indices moved)
    tot = 0
    for (mu, nu, rho, sig), s in EPS:
        inner = np.einsum("abc,bp,cp->ap", d, dd(G[rho].T, nu).T, G[sig])
        tot = tot - s * np.einsum("ap,ap->p", dd(c.T, mu).T, inner)  # IBP: derivatives only on single fields
    return integ(tot)


def F_BSexplicit_D(G, c, D):
    tot = 0
    for (mu, nu, rho, sig), s in EPS:
        inner = np.einsum("abcd,bp,cp,dp->ap", D, G[nu], G[rho], G[sig], optimize=True)
        tot = tot - s * np.einsum("ap,ap->p", dd(c.T, mu).T, inner)  # IBP: derivatives only on single fields
    return integ(tot)


def var(func, G, dG, h=0.5):
    v = {t: func(G + t * h * dG) for t in (-2, -1, 1, 2)}
    return (v[-2] - 8 * v[-1] + 8 * v[1] - v[2]) / (12 * h)


g = 0.7
for kappa, label in ((+1, "BM 2004.14398"), (-1, "BS 2303.09120")):
    print(f"== {label}: kappa = {kappa:+d}")
    rows = []
    for cfg in range(3):
        G = np.array([[rand_scalar() for a in range(n)] for m in range(4)]) * 0.5
        c1 = np.array([rand_scalar(1) for a in range(n)]); c2 = np.array([rand_scalar(1) for a in range(n)])
        d1 = delta(G, c1, kappa, g); d2 = delta(G, c2, kappa, g)
        # commutator vector field  W = (d delta_2 G / dG)[delta_1 G] - (d delta_1 G/dG)[delta_2 G]
        lin = lambda c, Xv: np.array([frommat(1j * kappa * g * com(tomat(c), tomat(Xv[m]))) for m in range(4)])
        W = lin(c2, d1) - lin(c1, d2)
        c12 = frommat(1j * kappa * g * com(tomat(c2), tomat(c1)))
        if cfg == 0:
            print("   commutator closes with c12 = i kappa g [c2, c1]:", np.allclose(W, delta(G, c12, kappa, g)))
        # WZ residual for each structure separately: R_X = delta1 X[c2] - delta2 X[c1] - X[c12]
        def R(Xf):
            return var(lambda GG: Xf(GG, c2), G, d1) - var(lambda GG: Xf(GG, c1), G, d2) - Xf(G, c12)
        rows.append([R(F_d), R(F_D)])
    rows = np.array(rows)
    ratios = -rows[:, 0] / rows[:, 1]   # a R_d + b R_D = 0 -> b/a = -R_d/R_D
    print("   WZ-fixed b/a on 3 configs:", np.round(ratios, 10), "  kappa g/6 =", kappa * g / 6)
    ok &= np.allclose(ratios, kappa * g / 6)
    # printed expressions (common prefactor -g^2/16pi^2 removed, S2 -> 1)
    if kappa == 1:
        a, b = g / 3, g ** 2 / 18        # BM: (S2/3) d ... int g ...  + D/(3*3!) int g^2 ...
    else:
        a, b = -g / 3, g ** 2 / 18       # BS l.8862-8864
    print(f"   printed: b/a = {b/a:+.6f}; WZ needs {kappa*g/6:+.6f}: {'consistent' if np.isclose(b/a, kappa*g/6) else 'INCONSISTENT'}")
    ok &= np.isclose(b / a, kappa * g / 6)
    # printed with an S2(R) = 1/2 (fundamental) factor in the d term only
    print(f"   with S2(R)=1/2 kept in the d term only: b/a = {b/(a*0.5):+.6f} -> {'consistent' if np.isclose(b/(a*0.5), kappa*g/6) else 'INCONSISTENT'}")
    if kappa == -1:
        # BS eq.(ABJexplicit) literally: L eps c d^m(-g d d^n G^r G^s + g^2 D'/12 G G G), D' = dfs (no 1/2)
        for Dname, DD in (("D' = d f + d f + d f (BS DabcdRelation)", Dfull), ("D' = BM D", Dtr)):
            rr = []
            for cfg in range(2):
                G = np.array([[rand_scalar() for a in range(n)] for m in range(4)]) * 0.5
                c1 = np.array([rand_scalar(1) for a in range(n)]); c2 = np.array([rand_scalar(1) for a in range(n)])
                d1 = delta(G, c1, kappa, g); d2 = delta(G, c2, kappa, g)
                c12 = frommat(1j * kappa * g * com(tomat(c2), tomat(c1)))
                Af = lambda GG, c: -g * F_BSexplicit_d(GG, c) + g ** 2 / 12 * F_BSexplicit_D(GG, c, DD)
                res = var(lambda GG: Af(GG, c2), G, d1) - var(lambda GG: Af(GG, c1), G, d2) - Af(G, c12)
                scale = abs(var(lambda GG: Af(GG, c2), G, d1))
                rr.append(abs(res) / scale)
            print(f"   BS (ABJexplicit) with {Dname}: relative WZ residual = {np.max(rr):.2e}")
            if Dname.startswith("D' = d"):
                ok &= np.max(rr) < 1e-9
print("\nALL PASS" if ok else "\nSOME FAIL")
